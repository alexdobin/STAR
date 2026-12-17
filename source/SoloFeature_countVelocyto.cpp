#include "SoloFeature.h"
#include "TimeFunctions.h"
#include "SoloCommon.h"
#include "ErrorWarning.h"
#include "systemFunctions.h"
#include <bitset>

namespace {

const uint32 velocytoTrMask=((uint32)1<<velocytoTypeGeneBitShift)-1;

uint64 velocytoHash(uint64 value)
{//murmur3 fmix64
    value ^= value >> 33;
    value *= 0xff51afd7ed558ccdULL;
    value ^= value >> 33;
    value *= 0xc4ceb9fe1a85ec53ULL;
    value ^= value >> 33;
    return value;
};

class VelocytoReader {
    fstream &stream;
    Parameters &P;
    string fileName;
    const uint32 &nTrAnnotated; //Trans.nTr, read only when a record exists: without records the transcripts may not be loaded
    vector<char> buffer;
    uint64 pos=0, end=0;

    bool available(uint64 size)
    {//retain an unfinished record when refilling the block
        if (end-pos>=size)
            return true;
        if (stream.eof())
            return false;
        uint64 tail=end-pos;
        if (tail>0)
            memmove(buffer.data(), buffer.data()+pos, tail);
        pos=0;
        end=tail;
        if (buffer.size()<size)
            buffer.resize(size);
        stream.read(buffer.data()+end, buffer.size()-end);
        end+=stream.gcount();
        if (stream.bad() || (stream.fail() && !stream.eof()))
            corrupt();
        return end>=size;
    };

public:
    VelocytoReader(fstream &streamIn, Parameters &Pin, const string &name, const uint32 &nTrIn)
        : stream(streamIn), P(Pin), fileName(name), nTrAnnotated(nTrIn), buffer(16ULL*1024*1024)
    {
        stream.flush();
        stream.clear();
        stream.seekg(0,ios::beg);
    };

    void corrupt()
    {
        exitWithError("EXITING because of fatal ERROR: Velocyto temporary file " + fileName + " is truncated or corrupt\n"
                      "SOLUTION: re-run STAR to regenerate the Velocyto temporary files",
                      std::cerr, P.inOut->logMain, EXIT_CODE_INPUT_FILES, P);
    };

    bool next(uint64 &iRead, vector<uint32> &record)
    {
        const uint64 headerSize=sizeof(uint64)+sizeof(uint32);
        if (!available(headerSize)) {
            if (end!=pos)
                corrupt();
            return false;
        };
        uint32 nTr;
        memcpy(&iRead, buffer.data()+pos, sizeof(iRead));
        memcpy(&nTr, buffer.data()+pos+sizeof(iRead), sizeof(nTr));
        if (nTr==0 || nTr>nTrAnnotated)
            corrupt();
        uint64 recordSize=headerSize+(uint64)nTr*sizeof(uint32);
        if (!available(recordSize))
            corrupt();
        record.resize(nTr);
        memcpy(record.data(), buffer.data()+pos+headerSize, (uint64)nTr*sizeof(uint32));
        for (auto value : record) {
            if ((value & velocytoTrMask)>=nTrAnnotated)
                corrupt();
        };
        pos+=recordSize;
        return true;
    };
};

class VelocytoLists {
    Parameters &P;
    vector<uint64> hashes;
    vector<uint32> table;

public:
    //List 0 is empty; every other list occupies [start[id],start[id+1]).
    vector<uint32> values;
    vector<uint64> start;

    VelocytoLists(Parameters &Pin) : P(Pin), hashes(1,0), table(1<<16,0), start(2,0) {};

    uint32 intern(const vector<uint32> &list)
    {//list must be external storage: appending can reallocate values
        if (list.empty())
            return 0;
        uint64 hash=14695981039346656037ULL;
        for (auto value : list) {
            hash ^= value;
            hash *= 1099511628211ULL;
        };
        hash=velocytoHash(hash);
        uint64 slot=hash & (table.size()-1);
        while (table[slot]!=0) {
            uint32 id=table[slot];
            if (hashes[id]==hash && start[id+1]-start[id]==list.size()
                && equal(list.begin(), list.end(), values.begin()+start[id]))
                return id;
            slot=(slot+1) & (table.size()-1);
        };
        if (hashes.size()>=0xFFFFFFFEULL)
            exitWithError("BUG: Velocyto transcript list count exceeds 0xFFFFFFFE\n"
                          "SOLUTION: contact the STAR developers", std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
        uint32 id=hashes.size();
        values.insert(values.end(), list.begin(), list.end());
        start.push_back(values.size());
        hashes.push_back(hash);
        table[slot]=id;
        if (hashes.size()-1>table.size()/2) {
            table.assign(table.size()*2,0);
            for (uint32 ii=1; ii<hashes.size(); ii++) {
                uint64 newSlot=hashes[ii] & (table.size()-1);
                while (table[newSlot]!=0)
                    newSlot=(newSlot+1) & (table.size()-1);
                table[newSlot]=ii;
            };
        };
        return id;
    };
};

class VelocytoUMIs {
public:
    //Each cell owns one region; slots pack UMI in the high word and list id in the low word.
    vector<uint64> slots, cellStart, cellNslots;
    vector<uint32> cellNumi;

    VelocytoUMIs(const vector<uint32> &indCB, const vector<uint32> &cbReadCount)
        : cellStart(indCB.size()), cellNslots(indCB.size()), cellNumi(indCB.size(),0)
    {
        uint64 total=0;
        for (uint32 iCB=0; iCB<indCB.size(); iCB++) {
            uint64 nRec=cbReadCount[indCB[iCB]];
            cellStart[iCB]=total;
            cellNslots[iCB]=nRec+nRec/2+1;
            total+=cellNslots[iCB];
        };
        slots.resize(total,(uint64)-1);
    };

    uint64 find(uint32 iCB, uintUMI umi) const
    {
        uint64 slot=velocytoHash(umi)%cellNslots[iCB];
        uint64 start=cellStart[iCB];
        while (slots[start+slot]!=(uint64)-1 && (slots[start+slot]>>32)!=umi) {
            if (++slot==cellNslots[iCB])
                slot=0;
        };
        return start+slot;
    };

    void grow(uint32 iCB)
    {//append a larger region; abandon the old one
        uint64 oldStart=cellStart[iCB], oldSize=cellNslots[iCB];
        cellStart[iCB]=slots.size();
        cellNslots[iCB]=2*oldSize+1;
        slots.resize(slots.size()+cellNslots[iCB],(uint64)-1);
        for (uint64 ii=oldStart; ii<oldStart+oldSize; ii++) {
            uint64 value=slots[ii];
            if (value!=(uint64)-1)
                slots[find(iCB,value>>32)]=value;
        };
    };
};

}; //namespace

void SoloFeature::countVelocyto()
{//velocyto counting gets info from Gene counting
    time_t rawTime;

    nReadPerCB.resize(nCB);
    VelocytoLists lists(P);
    VelocytoUMIs umis(indCB,readFeatSum->cbReadCount);
    vector<uint32> record, intersection;
    const vector<readInfoStruct> *geneReadInfo=NULL; //Gene's corrected CB/UMI per read, looked up at the first record: without records Gene is not needed

    time(&rawTime);
    *logOut << timeMonthDayTime(rawTime) << " ... Velocyto counting: allocated arrays" <<endl;

    //////////// input records
    uint64 nRecords=0, nRecordsCB=0;
    for (int iThread=0; iThread<P.runThreadN; iThread++) {
        VelocytoReader reader(*readFeatAll[iThread]->streamReads, P, P.outFileTmp+"/soloVelocyto_"+to_string(iThread), Trans.nTr);
        uint64 iRead;
        while (reader.next(iRead,record)) {
            ++nRecords;
            if (geneReadInfo==NULL) {
                if (pSolo.featureInd[SoloFeatureTypes::Gene]<0)
                    exitWithError("EXITING because of fatal PARAMETERS error: --soloFeatures Velocyto requires Gene\n"
                                  "SOLUTION: add Gene to --soloFeatures", std::cerr, P.inOut->logMain, EXIT_CODE_PARAMETER, P);
                geneReadInfo=&soloFeatAll[pSolo.featureInd[SoloFeatureTypes::Gene]]->readInfo;
            };
            if (iRead>=geneReadInfo->size())
                reader.corrupt();
            uintCB cb=(*geneReadInfo)[iRead].cb;
            uintUMI umi=(*geneReadInfo)[iRead].umi;
            if (cb==(uintCB)-1 || umi==(uintUMI)-1)
                continue;
            ++nRecordsCB;
            if (cb>=indCBwl.size() || indCBwl[cb]==(uint32)-1)
                exitWithError("BUG: Velocyto read has a cell barcode that was not detected, iRead=" + to_string(iRead) + "\n"
                              "SOLUTION: contact the STAR developers", std::cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
            uint32 iCB=indCBwl[cb];
            nReadPerCB[iCB]++;//simple estimate

            uint64 slot=umis.find(iCB,umi);
            if (umis.slots[slot]==(uint64)-1) {
                if ((uint64)umis.cellNumi[iCB]+1>umis.cellNslots[iCB]*3/4) {
                    umis.grow(iCB);
                    slot=umis.find(iCB,umi);
                };
                umis.slots[slot]=((uint64)umi<<32) | lists.intern(record);
                ++umis.cellNumi[iCB];
                continue;
            };
            uint32 id=umis.slots[slot];
            if (id==0)
                continue;

            intersection.clear();
            uint64 iold=lists.start[id], inew=0;
            while (iold<lists.start[id+1] && inew<record.size()) {
                uint32 a=lists.values[iold], b=record[inew];
                if ((a & velocytoTrMask)<(b & velocytoTrMask)) {
                    ++iold;
                } else if ((a & velocytoTrMask)>(b & velocytoTrMask)) {
                    ++inew;
                } else {
                    intersection.push_back(a|b);
                    ++iold;
                    ++inew;
                };
            };
            if (intersection.size()!=lists.start[id+1]-lists.start[id]
                || !equal(intersection.begin(), intersection.end(), lists.values.begin()+lists.start[id]))
                umis.slots[slot]=((uint64)umi<<32) | lists.intern(intersection);
        };
    };

    uint64 nUMIs=0;
    for (auto n : umis.cellNumi)
        nUMIs+=n;
    time(&rawTime);
    *logOut << timeMonthDayTime(rawTime) << " ... Velocyto counting: finished input"
            << "; records: " << nRecords << ", with CB/UMI: " << nRecordsCB
            << "; UMIs: " << nUMIs << "; UMI slots: " << umis.slots.size()
            << "; distinct transcript lists: " << lists.start.size()-1
            << ", their transcripts: " << lists.values.size() <<endl;

    //Classify each distinct transcript list once.
    vector<uint32> listGene(lists.start.size()-1,(uint32)-1);
    vector<uint8> listCategory(listGene.size(),0);
    for (uint32 id=1; id<listGene.size(); id++) {
        uint32 geneI=Trans.trGene[lists.values[lists.start[id]] & velocytoTrMask];

        //for each transcript, are all UMIs:
        bool exonModel=false;   //purely exonic
        bool intronModel=false; //purely intronic
        bool spanModel=true; //spanning model for all UMIs
        bool mixedModel=false;  //both intronic and exonic, but not spanning

        for (uint64 ii=lists.start[id]; ii<lists.start[id+1]; ii++) {//cycle over transcripts in this list
            uint32 packed=lists.values[ii];
            if (Trans.trGene[packed & velocytoTrMask] != geneI) {//multigene
                geneI=(uint32)-1;
                break;
            };

            bitset<velocytoTypeGeneBits> gV (packed >> velocytoTypeGeneBitShift);

            mixedModel  |= ((gV.test(AlignVsTranscript::Intron) && gV.test(AlignVsTranscript::Concordant)) || gV.test(AlignVsTranscript::ExonIntron)) && !gV.test(AlignVsTranscript::ExonIntronSpan);//has exon and intron, but no span
            spanModel   &= gV.test(AlignVsTranscript::ExonIntronSpan);
            exonModel   |= gV.test(AlignVsTranscript::Concordant) && !gV.test(AlignVsTranscript::Intron) && !gV.test(AlignVsTranscript::ExonIntron);//has only-exons model
            intronModel |= gV.test(AlignVsTranscript::Intron) && !gV.test(AlignVsTranscript::ExonIntron) && !gV.test(AlignVsTranscript::Concordant);//has only-introns model, this includes span
        };

        listGene[id]=geneI;
        if (geneI+1==0) //multigene
            continue;

        if (exonModel && !intronModel && !mixedModel) {// all models are only-exons
            listCategory[id]=0; //spliced
        } else if ( spanModel ||
                ( (intronModel || mixedModel) && !exonModel)
                  ) {//all models are only-spans. Not sure if this ever happens, should be simplified. Intron or mixed, but not exon
            listCategory[id]=1;//unspliced
        } else {//all other combinations are mixed models, i.e. both only-exons and only-introns, only-exons and mixed
            listCategory[id]=2;//ambiguous
        };

    };

    /////////////////////////// counts for each CB
    nUMIperCB.resize(nCB,0);
    nGenePerCB.resize(nCB,0);

    countMatStride=4; //spliced/unspliced/ambiguous
    countCellGeneUMI.resize(nReadsMapped*countMatStride/5+16); //5 is heuristic, will be resized if needed
    countCellGeneUMIindex.resize(nCB+1);
    countCellGeneUMIindex[0]=0;
    vector<array<uint32,3>> geneC(Trans.nGe, array<uint32,3>{{0,0,0}});
    vector<uint32> touchedGenes;

    for (uint32 iCB=0; iCB<nCB; iCB++) {//main collapse cycle
        touchedGenes.clear();
        uint64 end=umis.cellStart[iCB]+umis.cellNslots[iCB];
        for (uint64 slot=umis.cellStart[iCB]; slot<end; slot++) {
            uint64 value=umis.slots[slot];
            uint32 id=value;
            if (value==(uint64)-1 || id==0 || listGene[id]==(uint32)-1)
                continue;
            uint32 geneI=listGene[id];
            if (geneC[geneI][0]==0 && geneC[geneI][1]==0 && geneC[geneI][2]==0)
                touchedGenes.push_back(geneI);
            ++geneC[geneI][listCategory[id]];
            nUMIperCB[iCB]++;
        };

        countCellGeneUMIindex[iCB+1] = countCellGeneUMIindex[iCB];

        if (nUMIperCB[iCB]==0) //no UMIs counted for this CB
            continue;

        sort(touchedGenes.begin(), touchedGenes.end());
        nGenePerCB[iCB]+=touchedGenes.size();
        readFeatSum->stats.V[readFeatSum->stats.yesUMIs] += nUMIperCB[iCB];
        ++readFeatSum->stats.V[readFeatSum->stats.yesCellBarcodes];

        if (countCellGeneUMI.size() < countCellGeneUMIindex[iCB+1] + touchedGenes.size()*countMatStride) //allocated vector too small
            countCellGeneUMI.resize(countCellGeneUMI.size()*2);

        for (auto geneI : touchedGenes) {
            countCellGeneUMI[countCellGeneUMIindex[iCB+1]+0]=geneI;
            for (uint32 ii=0;ii<3;ii++)
                countCellGeneUMI[countCellGeneUMIindex[iCB+1]+1+ii]=geneC[geneI][ii];
            countCellGeneUMIindex[iCB+1] += countMatStride;
            geneC[geneI]={{0,0,0}};
        };
    };

    //for now only unique mappers are considered for velocyto
    nReadPerCBtotal = nReadPerCB;
    nReadPerCBunique = nReadPerCB;

    time(&rawTime);
    *logOut << timeMonthDayTime(rawTime) << " ... Velocyto counting: finished collapsing UMIs" <<endl;
    *logOut << "RAM for solo feature "<< SoloFeatureTypes::Names[featureType] <<"\n"
                     <<  linuxProcMemory() << flush;
};
