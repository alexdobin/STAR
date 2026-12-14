#ifndef SOLO_ALIGN_RECORD_H
#define SOLO_ALIGN_RECORD_H
#include "IncludeDefine.h"

struct SoloAlignAln {
    uint32 ref, start;
    uint8 strand;
    vector<uint32> cigar;
    vector<pair<uint16,uint8>> mm;
};
uint64 soloAlignRecordSize(const char *rec, uint64 avail);
bool soloAlignAlnLess(const SoloAlignAln &a, const SoloAlignAln &b);
void soloAlignRecordPack(string &buf, uint32 cb, uint32 umi, uint32 run, uint8 cbMatch,
                         const vector<pair<uint32,char>> &cand, vector<SoloAlignAln> &aln);
// The comparator and encoder accept records already checked by soloAlignRecordSize.
bool soloAlignRecordLess(const char *a, const char *b);

// Shared byte-wise primitives; no alignment or host-endianness assumptions.
namespace soloAlignDetail {
inline uint64 get(const char *p, unsigned n) {
    uint64 v=0; for(unsigned i=0;i<n;++i) v |= static_cast<uint64>(uint8(p[i])) << (8*i); return v;
}
inline void put(string &s, uint64 v, unsigned n) {
    for(unsigned i=0;i<n;++i) {s.push_back(char(v & 255)); v >>= 8;}
}
inline const char *alignments(const char *p) {
    return p+17+(uint8(p[16])>=2 ? 5*uint8(p[16]) : 0);
}
inline const char *next(const char *p) {return p+12+4*uint8(p[9])+3*get(p+10,2);}
SoloAlignAln unpack(const char *p);
}
#endif
