#include "ReadAlign.h"
#include "SoloAlignOut.h"
#include "ErrorWarning.h"
#include <stdexcept>

void ReadAlign::soloAlignRecord()
{
    const SoloReadBarcode &bar=*soloRead->readBar;
    if (bar.cbMatch<0) return;
    try {
        const auto check=[](bool valid, const char *message) {
            if (!valid) throw runtime_error(message);
        };
        check(bar.cbMatch<=255, "barcode candidate count exceeds u8");
        check(bar.umiB<=numeric_limits<uint32>::max(), "UMI exceeds u32");
        check(nTr>0 && static_cast<uint64>(nTr)<=numeric_limits<uint32>::max(), "alignment count exceeds u32");
        check(P.pSolo.cbWLsize>0, "empty barcode whitelist");
        uint32 cb=0;
        vector<pair<uint32,char>> candidates;
        if (bar.cbMatch<=1) {
            check(!bar.cbMatchInd.empty() && bar.cbMatchInd[0]<P.pSolo.cbWLsize
                  && bar.cbMatchInd[0]<=numeric_limits<uint32>::max(), "barcode index out of range");
            cb=bar.cbMatchInd[0];
        } else {
            istringstream in(bar.cbMatchString);
            for (int32 i=0; i<bar.cbMatch; ++i) {
                uint32 idx; char qual;
                check(bool(in >> idx >> qual), "invalid barcode candidates");
                check(idx<P.pSolo.cbWLsize, "barcode candidate out of range");
                candidates.push_back({idx, qual});
            }
        }
        vector<SoloAlignAln> alignments;
        alignments.reserve(nTr);
        for (uint i=0; i<nTr; ++i) {
            const Transcript &tr=*trMult[i];
            check(tr.nExons>0 && tr.Chr<genOut.nChrReal && tr.Str<=1, "invalid alignment");
            check(tr.exons[0][EX_G]>=genOut.chrStart[tr.Chr], "negative alignment start");
            uint64 start=tr.exons[0][EX_G]-genOut.chrStart[tr.Chr];
            check(tr.Chr<=numeric_limits<uint32>::max() && start<=numeric_limits<uint32>::max(),
                  "reference or start exceeds u32");
            SoloAlignAln a;
            a.ref=tr.Chr; a.start=start; a.strand=tr.Str;
            const auto cigar=[&](uint64 len, uint32 op) {
                check(len>0 && len<=0x0fffffff, "CIGAR length out of range");
                check(a.cigar.size()<255, "CIGAR count exceeds u8");
                a.cigar.push_back((static_cast<uint32>(len)<<4) | op);
            };
            // Copy of alignBAM's mapped, single-end mate (Mate=leftMate=iEx1=0).
            const uint64 trimL=clipMates[0][tr.Str==0 ? 0 : 1].clippedN;
            const uint64 trimL1=trimL+tr.exons[0][EX_R]
                -(tr.exons[0][EX_R]<readLength[0] ? 0 : readLength[0]+1);
            if (trimL1>0) cigar(trimL1, 4);
            const char *R=Read1[tr.roStr==0 ? 0 : 2];
            for (uint iex=0; iex<tr.nExons; ++iex) {
                if (iex>0) {
                    const uint64 gapG=tr.exons[iex][EX_G]-(tr.exons[iex-1][EX_G]+tr.exons[iex-1][EX_L]);
                    const uint64 gapR=tr.exons[iex][EX_R]-tr.exons[iex-1][EX_R]-tr.exons[iex-1][EX_L];
                    if (gapR>0) cigar(gapR, 1);
                    if (tr.canonSJ[iex-1]>=0 || tr.sjAnnot[iex-1]==1) cigar(gapG, 3);
                    else if (gapG>0) cigar(gapG, 2);
                }
                if (tr.exons[iex][EX_L]>0) cigar(tr.exons[iex][EX_L], 0);
                for (uint ii=0; ii<tr.exons[iex][EX_L]; ++ii) {
                    const uint8 r=R[ii+tr.exons[iex][EX_R]], g=genOut.G[ii+tr.exons[iex][EX_G]];
                    if (r!=g || r==4 || g==4) {
                        const uint64 pos=trimL+tr.exons[iex][EX_R]+ii;
                        check(pos<=65535, "mismatch position exceeds u16");
                        check(a.mm.size()<65535, "mismatch count exceeds u16");
                        const uint8 code=(r<4 && g<4) ? ((int(r)-int(g)) & 3) : 4+min(r,uint8(4));
                        a.mm.push_back({static_cast<uint16>(pos),code});
                    }
                }
            }
            const uint64 trimR1=(tr.exons[0][EX_R]<readLength[0] ? readLengthOriginal[0]
                : readLength[0]+1+readLengthOriginal[0])
                -tr.exons[tr.nExons-1][EX_R]-tr.exons[tr.nExons-1][EX_L]-trimL;
            if (trimR1>0) cigar(trimR1, 4);
            alignments.push_back(std::move(a));
        }
        string &rec=soloAlignOut->recordBuffer;
        rec.clear();
        soloAlignRecordPack(rec, cb, static_cast<uint32>(bar.umiB), readFilesIndex, uint8(bar.cbMatch), candidates, alignments);
        const uint32 bin=bar.cbMatch>=2 ? soloAlignBinsN : static_cast<uint64>(cb)*soloAlignBinsN/P.pSolo.cbWLsize;
        soloAlignOut->addRecord(bin, rec);
    } catch (const exception &e) {
        exitWithError(string("BUG: cannot record saved alignment: ")+e.what(), cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    } catch (...) {
        exitWithError("BUG: cannot record saved alignment: unknown exception", cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    }
}
