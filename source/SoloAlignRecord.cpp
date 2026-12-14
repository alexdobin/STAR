#include <stdexcept>
#include "SoloAlignRecord.h"
using namespace soloAlignDetail;

uint64 soloAlignRecordSize(const char *rec, uint64 avail) {
    if(rec==NULL || avail<17) return 0;
    uint64 n=get(rec+12,4), offset=17;
    if(n==0) return 0;
    if(uint8(rec[16])>=2) offset+=5*uint8(rec[16]);
    if(offset>avail || n>(avail-offset)/12) return 0;
    for(uint64 i=0;i<n;++i) {
        if(avail-offset<12) return 0;
        const char *p=rec+offset;
        unsigned nc=uint8(p[9]); uint64 nm=get(p+10,2);
        uint64 size=12+4*nc+3*nm;
        if(size>avail-offset || uint8(p[8])>1 || nc==0) return 0;
        for(unsigned c=0;c<nc;++c) {
            uint64 op=get(p+12+4*c,4);
            if((op&15)>4 || (op>>4)==0) return 0;
        }
        const char *mm=p+12+4*nc;
        for(uint64 m=0;m<nm;++m) {
            if(uint8(mm[3*m+2])<1 || uint8(mm[3*m+2])>8 ||
               (m && get(mm+3*m,2)<=get(mm+3*(m-1),2))) return 0;
        }
        offset+=size;
    }
    return offset;
}
bool soloAlignAlnLess(const SoloAlignAln &a, const SoloAlignAln &b) {
    if(a.ref!=b.ref) return a.ref<b.ref;
    if(a.start!=b.start) return a.start<b.start;
    if(a.strand!=b.strand) return a.strand<b.strand;
    if(a.cigar!=b.cigar) return a.cigar<b.cigar;
    return a.mm<b.mm;
}
void soloAlignRecordPack(string &buf, uint32 cb, uint32 umi, uint32 run, uint8 cbMatch,
                         const vector<pair<uint32,char>> &cand, vector<SoloAlignAln> &aln) {
    if(aln.empty() || aln.size()>numeric_limits<uint32>::max() || (cbMatch>=2 && cand.size()!=cbMatch))
        throw invalid_argument("invalid saved-alignment record counts");
    for(const auto &a:aln) {
        if(a.strand>1 || a.cigar.empty() || a.cigar.size()>255 || a.mm.size()>65535)
            throw invalid_argument("invalid saved-alignment fields");
        for(auto op:a.cigar) if((op&15)>4 || (op>>4)==0) throw invalid_argument("invalid CIGAR op");
        for(size_t i=0;i<a.mm.size();++i)
            if(a.mm[i].second<1 || a.mm[i].second>8 || (i && a.mm[i-1].first>=a.mm[i].first))
                throw invalid_argument("invalid mismatch");
    }
    sort(aln.begin(),aln.end(),soloAlignAlnLess);
    put(buf,cb,4); put(buf,umi,4); put(buf,run,4); put(buf,aln.size(),4); put(buf,cbMatch,1);
    if(cbMatch>=2) for(const auto &c:cand) {put(buf,c.first,4); put(buf,uint8(c.second),1);}
    for(const auto &a:aln) {
        put(buf,a.ref,4); put(buf,a.start,4); put(buf,a.strand,1);
        put(buf,a.cigar.size(),1); put(buf,a.mm.size(),2);
        for(auto c:a.cigar) put(buf,c,4);
        for(auto m:a.mm) {put(buf,m.first,2); put(buf,m.second,1);}
    }
}
SoloAlignAln soloAlignDetail::unpack(const char *p) {
    SoloAlignAln a; a.ref=get(p,4); a.start=get(p+4,4); a.strand=uint8(p[8]);
    unsigned nc=uint8(p[9]), nm=get(p+10,2); p+=12;
    a.cigar.reserve(nc); a.mm.reserve(nm);
    for(unsigned i=0;i<nc;++i,p+=4) a.cigar.push_back(get(p,4));
    for(unsigned i=0;i<nm;++i,p+=3) a.mm.push_back({get(p,2),uint8(p[2])});
    return a;
}
bool soloAlignRecordLess(const char *a, const char *b) {
    for(unsigned f=0;f<12;f+=4) if(get(a+f,4)!=get(b+f,4)) return get(a+f,4)<get(b+f,4);
    uint64 na=get(a+12,4), nb=get(b+12,4);
    a=alignments(a); b=alignments(b);
    for(uint64 i=0;i<min(na,nb);++i) {
        for(unsigned f=0;f<8;f+=4) if(get(a+f,4)!=get(b+f,4)) return get(a+f,4)<get(b+f,4);
        if(uint8(a[8])!=uint8(b[8])) return uint8(a[8])<uint8(b[8]);
        unsigned ca=uint8(a[9]), cb=uint8(b[9]);
        for(unsigned j=0;j<min(ca,cb);++j)
            if(get(a+12+4*j,4)!=get(b+12+4*j,4)) return get(a+12+4*j,4)<get(b+12+4*j,4);
        if(ca!=cb) return ca<cb;
        unsigned ma=get(a+10,2), mb=get(b+10,2);
        const char *pa=a+12+4*ca, *pb=b+12+4*cb;
        for(unsigned j=0;j<min(ma,mb);++j) {
            if(get(pa+3*j,2)!=get(pb+3*j,2)) return get(pa+3*j,2)<get(pb+3*j,2);
            if(uint8(pa[3*j+2])!=uint8(pb[3*j+2])) return uint8(pa[3*j+2])<uint8(pb[3*j+2]);
        }
        if(ma!=mb) return ma<mb;
        a=next(a); b=next(b);
    }
    return na<nb;
}
