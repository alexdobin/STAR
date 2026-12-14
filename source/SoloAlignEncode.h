#ifndef SOLO_ALIGN_ENCODE_H
#define SOLO_ALIGN_ENCODE_H
#include <array>
#include "SoloAlignRecord.h"
namespace soloAlignDetail {void varint32(string &s, uint64 v);}
vector<pair<uint32,uint32>> soloAlignGroupBins(const vector<uint64> &binBytes, uint64 target);
struct SoloAlignBlockCols {
    array<string,16> raw;
    array<uint64,16> rawSize; // Retained after compression releases the raw columns.
    uint32 nCB, firstCB, lastCB;
    uint64 nUMI, nGroup, nRead, nAlign, nMM;
};
void soloAlignEncodeBlock(const vector<const char*> &sortedReads, bool multiRun,
                          uint32 refBytes, SoloAlignBlockCols &out);
#endif
