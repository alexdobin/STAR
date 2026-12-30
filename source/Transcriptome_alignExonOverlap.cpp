#include "Transcriptome.h"
#include "ReadAlign.h"
#include "serviceFuns.cpp"
#include "AlignVsTranscript.h"
#include "ReadAnnotations.h"
#include <bitset>

int32 alignBlocksOverlapExons(Transcript &aG, uint32 i1, uint32 i1end, uint16 exN1, uint32 *exSE1, uint64 trStart1, bool ext, bool &sjConcord);
uint64 alignBasesOutsideTranscript(Transcript &aG, uint64 trS1, uint64 trE1);

void Transcriptome::alignExonOverlap(uint nA, Transcript **aAll, int32 strandType, uint64 extMax, ReadAnnotFeature &annFeat)
{
    //GeneFull_Ex50pAS:        extMax=0, a transcript has to contain the entire align
    //GeneFull_Ex50pAS_Ext100: extMax>0, an align can also extend past the transcript ends by up to extMax bases, if >50% of its bases are exonic. Multimappers are counted only if they are exonic.
    bool ext = extMax>0;

    struct GeneStrOverlapAlign {
        uint32 g;
        int32 ov;
        uint32 ia;
        uint32 exl;
        bool str;
        bool sjc;
    };
    //vector<GeneStrOverlapAlign> vGeStrOvAl;
    //vGeStrOvAl.reserve(256); //TODO: check if this affects speed


    typedef array<bool,7> OverlapTypes;
    struct GeneInfo1 {
        uint32 g;
        uint32 ia;
        OverlapTypes ot; //overlap types, prioritized
    };
    vector<GeneInfo1> vGeneInfo1;
    vGeneInfo1.reserve(256); //TODO: check if this affects speed
    OverlapTypes otAS={false,true,false,false,true,false,true}; //which OverlapTypes is antisense, it will not be counted

    /*//GeneFullClosest3p
    uint64 minDist3p=(uint64)-1;
    uint32 minDist3pGene=(uint32)-1;
    */

    for (uint32 iag=0; iag<nA; iag++) {
        
        Transcript &aG=*aAll[iag];

        //TODO: this only works if PE mates do not protrude. It's better to find the min-start max-end genomic coordinates for all exons.
        uint64 aGstart=aG.exons[0][EX_G];
        uint64 aGend=aG.exons[aG.nExons-1][EX_G]+aG.exons[aG.nExons-1][EX_L]-1;

        uint64 trSlast=aGstart, trEfirst=aGend; //transcripts have to start at or before trSlast and end at or after trEfirst, i.e. contain the entire align
        uint32 nEx1=aG.nExons; //number of align blocks in one scan of the exons
        if (ext) {//transcripts have to overlap the align
            for (uint64 iex=0; iex<aG.nExons; iex++) {//for PE reads, the 1st and the last blocks are not always the leftmost and the rightmost
                trSlast  = max(trSlast,  (uint64) (aG.exons[iex][EX_G]+aG.exons[iex][EX_L]-1));
                trEfirst = min(trEfirst, (uint64) aG.exons[iex][EX_G]);
            };
            nEx1=1; //mates are scanned separately: the 2nd mate can start in an exon that the 1st mate has already passed
            while (nEx1<aG.nExons && aG.exons[nEx1][EX_iFrag]==aG.exons[0][EX_iFrag])
                ++nEx1;
        };

        //binary search through transcript starts
        uint32 tr1=binarySearch1a<uint>(trSlast, trS, nTr);//tr1 has the maximum transcript start such that it is still <= trSlast
        if (tr1==(uint32) -1) 
            continue; //this alignment is outside of range of all transcripts

        ++tr1;
        do {//cycle back through all the transcripts
            --tr1;
            if ( trEfirst>trE[tr1] ) //this transcript ends too early
                continue;

            uint64 nExt = ext ? alignBasesOutsideTranscript(aG, trS[tr1], trE[tr1]) : 0;
            if ( nExt>extMax )
                continue;
                 
            bool str1 = int(strandType==0 ? aG.Str : 1-aG.Str) == (trStr[tr1]-1);
            str1 = str1 || (strandType==-1);

            /*
            //GeneFullClosest3p
            if ( str1 ) {
                uint64 dist3p = ( aG.Str==0 ? trE[tr1]-aGend : aGstart-trS[tr1] );
                if ( dist3p < minDist3p ) {
                    minDist3p = dist3p;
                    minDist3pGene = trGene[tr1];
                    continue;
                };
            };
            */

            bool sjConcord;
            int32 nOverlap = alignBlocksOverlapExons(aG, 0, nEx1, trExN[tr1], exSE+2*trExI[tr1], trS[tr1], ext, sjConcord);
            if (nEx1<aG.nExons) {//2nd mate
                bool sjConcord2;
                nOverlap += alignBlocksOverlapExons(aG, nEx1, aG.nExons, trExN[tr1], exSE+2*trExI[tr1], trS[tr1], ext, sjConcord2);
                sjConcord = sjConcord && sjConcord2;
            };
            if ( nOverlap>=0 ) {

                int exl=0;
                for (uint64 iex=0; iex<aG.nExons;iex++)
                    exl += aG.exons[iex][EX_L];

                //vGeStrOvAl.push_back({trGene[tr1], nOverlap, iag, exl, str1, sjConcord});
                
                bool inside = nExt==0; //the transcript contains the entire align
                vGeneInfo1.push_back({trGene[tr1], iag, {
                                                            inside && str1 && nOverlap==exl && sjConcord,
                                                            inside && !str1 && nOverlap==exl && sjConcord,
                                                            inside && str1 && nOverlap>exl/2,
                                                            !inside && str1 && nOverlap>exl/2,
                                                            !str1 && nOverlap>exl/2,
                                                            inside && str1,
                                                            inside && !str1
                                                        } 
                                     });

                /* matches Gene
                vGeneInfo1.push_back({trGene[tr1], iag, {
                                                            str1 && nOverlap==exl && sjConcord, 
                                                            false, 
                                                            false, 
                                                            false
                                                        } 
                                     });
                */

                /* matches GeneFull_ExonOverIntron
                vGeneInfo1.push_back({trGene[tr1], iag, {
                                                            str1 && nOverlap==exl && sjConcord, 
                                                            false, 
                                                            false, 
                                                            str1
                                                        } 
                                     });                                     
                */

                /*

                bool sjann=true;
                for (uint64 iex=0; iex<aG.nExons-1;iex++)
                    sjann = sjann & (aG.canonSJ[iex]<0 || aG.sjAnnot[iex]!=0);

                if ( str1 && nOverlap==exl && sjConcord ) {//this should match geneConcordant
                    annFeat.fSet.insert(trGene[tr1]);
                };
                */               
            };

            //cout << trGene[tr1] <<" "<< nOverlap << " " <<flush;
        } while (trEmax[tr1]>=trEfirst && tr1>0);
    };

    /*
    {//GeneFullClosest3p
        annFeat.fSet={};
        annFeat.fAlign = {};
        annFeat.fAlign.resize(nA);
        if (nA==1 && minDist3pGene!=(uint32)-1) {
            annFeat.fSet.insert(minDist3pGene);
            annFeat.fAlign[0].insert(minDist3pGene);
        };
        return;
    };
    */

    {//prune geneFull_Ex50pAS according to priorities
        /*
        bool bTranscr = false; //transcriptomic
        bool bExonic = false; //sense, exonic: >=50% exonic
        bool bExonicAS = false; 
        bool bIntronic = false; //sense, intronic
        for (auto &v1: vGeStrOvAl) {
            if ( v1.str ) {//sense
                if (v1.ov==v1.exl && v1.sjc) {
                    bTranscr = true;
                    break; //this is the highest priority
                } else if (v1.ov>=v1.exl/2) {
                    bExonic = true;
                } else {
                    bIntronic = true;
                };
            } else if (v1.ov>=v1.exl/2) {
                bExonicAS = true;
            };
        };
        

        for (auto &v1: vGeneInfo1) {
            if ( v1.tr ) {//sense
                bTranscr = true;
                break; //this is the highest priority
            } else if ( v1.ex ) {
                bExonic = true;
            } else if ( v1.as ) {
                bExonicAS = true;
            } else if (v1.in) {
                bIntronic = true;
            };
        };
        if (bTranscr) {
            for (auto &v1: vGeneInfo1)
                if ( v1.tr )
                    annFeat.fSet.insert(v1.g);
        } else if (bExonic) {
            for (auto &v1: vGeneInfo1)
                if ( v1.ex )
                    annFeat.fSet.insert(v1.g);
        } else if (bIntronic) {
            for (auto &v1: vGeneInfo1)
                if ( v1.in )
                    annFeat.fSet.insert(v1.g);
        };
        */

        OverlapTypes otFinal={};
        for ( auto &v1: vGeneInfo1 ) {
            for ( uint32 it=0; it<otFinal.size(); it++ ) {
                if ( v1.ot[it] ) {
                    otFinal[it] = true;
                    break; //lower it are prioritized over higher
                };
           };
        };

        if (otFinal[0]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic;
        } else if (otFinal[1]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::exonicAS;
        } else if (otFinal[2] || otFinal[3]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic50p;
        } else if (otFinal[4]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::exonic50pAS;
        } else if (otFinal[5]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::intronic;
        } else if (otFinal[6]) {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::intronicAS;
        } else {
            annFeat.ovType = ReadAnnotFeature::overlapTypes::intergenic; //intergenic. i.e. no overlap with genes
        };

        // annFeat.fSet={};
        // annFeat.fAlign = {};
        annFeat.fAlign.resize(nA);
        for ( uint32 it=0; it<otFinal.size(); it++ ) {
            if ( otFinal[it] ) {
                if (otAS[it])
                    return; //AS reads are not counted TODO: add to stats
                if (ext && nA>1 && annFeat.ovType==ReadAnnotFeature::overlapTypes::intronic)
                    return; //multimappers are counted only if they are exonic
                for ( auto &v1: vGeneInfo1 ) {
                    if ( v1.ot[it] ) {
                        annFeat.fSet.insert(v1.g);
                        annFeat.fAlign[v1.ia].insert(v1.g);
                    };
                };
                break;//first otFinal wins
            };
        };      
    };
};

uint64 alignBasesOutsideTranscript(Transcript &aG, uint64 trS1, uint64 trE1)
{//calculate the number of align bases before the start trS1 and after the end trE1 of the transcript
    uint64 nOut=0;
    for (uint64 iex=0; iex<aG.nExons; iex++) {
        uint64 rs1 = aG.exons[iex][EX_G];
        uint64 re1 = aG.exons[iex][EX_G]+aG.exons[iex][EX_L];//1st base after the end
        if (rs1<trS1)
            nOut += min(re1,trS1) - rs1;
        if (re1>trE1+1)
            nOut += re1 - max(rs1,trE1+1);
    };
    return nOut;
};

int32 alignBlocksOverlapExons(Transcript &aG, uint32 i1, uint32 i1end, uint16 exN1, uint32 *exSE1, uint64 trStart1, bool ext, bool &sjConcord)
{//calculate overlap between blocks of align (from i1 to i1end-1) and transcript. ext=true: the align can extend past the transcript ends

    uint32 i2=0;
    int32 nOverlap = 0;
    sjConcord = true;
    //trStart1 += exSE1[0]; //not really needed since exSE1[0]=0
    uint64 trEnd1 = trStart1 + exSE1[2*exN1-1] + 1;//1st base after the end

    while (i1<i1end && i2<exN1) {//scan through all blocks and exons
        uint64 rs1 = aG.exons[i1][EX_G];
        uint64 re1 = aG.exons[i1][EX_G]+aG.exons[i1][EX_L];//1st base after the end

        uint64 rs2 = trStart1 + exSE1[2*i2];
        uint64 re2 = trStart1 + exSE1[2*i2+1] + 1;

        if (!ext && (rs1 < trStart1 || re1 > trEnd1)) //this can happen for PE reads, when the 2nd mate protrudes to the left of the first or vice versa
            return -1;

        if (rs1>=re2) {//t1 block is on the right to t2, no hope of overlap
            i2++;
            if (i1>0 && aG.canonSJ[i1-1]>=0)
                sjConcord = false; //only 1st align block does not have to match exon start
        } else if (rs2>=re1) {//t2 block is on the right to t1, no hope of overlap
            i1++;
            sjConcord = false;
        } else {//overlap
            nOverlap += min(re1,re2) - max(rs1,rs2);

            if (i1>0 && rs1!=rs2 && aG.canonSJ[i1-1]>=0 )
                sjConcord = false;
            
            if (i1<aG.nExons-1 && re1!=re2 && aG.canonSJ[i1]>=0 )
                sjConcord = false;                

            if (re1>=re2) 
                i2++;//1 is on the right of 2
            if (re2>=re1) 
                i1++;//2 is on the right of 1
        };
    };
    return nOverlap;
};