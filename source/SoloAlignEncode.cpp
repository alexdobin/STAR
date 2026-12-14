#include <unordered_map>
#include <stdexcept>
#include "SoloAlignEncode.h"
using namespace soloAlignDetail;
namespace {
void varint(string &s,uint64 v) {
    do {uint8 b=v&127; v>>=7; s.push_back(char(b|(v?128:0)));} while(v);
}
}
void soloAlignDetail::varint32(string &s,uint64 v) {
    if(v>numeric_limits<uint32>::max()) throw overflow_error("32-bit column overflow");
    varint(s,v);
}
namespace {
struct CigarKey {
    const char *ops;
    size_t size;
    bool operator==(const CigarKey &other) const {
        return size==other.size && memcmp(ops,other.ops,size)==0;
    }
};
struct CigarHash {
    size_t operator()(const CigarKey &key) const {
        uint64 hash=0xcbf29ce484222325ULL;
        for(size_t i=0;i<key.size;++i) {hash^=uint8(key.ops[i]); hash*=0x100000001b3ULL;}
        return static_cast<size_t>(hash);
    }
};
CigarKey cigarKey(const char *p) {return {p+12,4*size_t(uint8(p[9]))};}
string cigarText(const CigarKey &key) {
    string s;
    for(size_t i=0;i<key.size;i+=4) {
        uint32 op=get(key.ops+i,4); s+=to_string(op>>4); s+="MIDNS"[op&15];
    }
    return s;
}
}
vector<pair<uint32,uint32>> soloAlignGroupBins(const vector<uint64> &binBytes,uint64 target) {
    if(target==0 || binBytes.size()>numeric_limits<uint32>::max()) throw invalid_argument("invalid bin target/count");
    vector<pair<uint32,uint32>> groups; uint32 first=0; uint64 size=0;
    for(size_t i=0;i<binBytes.size();++i) {
        if(binBytes[i]>numeric_limits<uint64>::max()-size) throw overflow_error("bin byte count overflow");
        size+=binBytes[i];
        if(size>=target) {groups.push_back({first,static_cast<uint32>(i)}); first=i+1; size=0;}
    }
    if(first<binBytes.size()) {
        if(!groups.empty() && (size==0 || size<target/4)) groups.back().second=binBytes.size()-1;
        else if(size) groups.push_back({first,static_cast<uint32>(binBytes.size()-1)});
    }
    return groups;
}
void soloAlignEncodeBlock(const vector<const char*> &reads,bool multiRun,uint32 refBytes,SoloAlignBlockCols &out) {
    if(reads.empty() || (refBytes!=1 && refBytes!=2 && refBytes!=4)) throw invalid_argument("invalid block input");
    out=SoloAlignBlockCols{};
    // Keys borrow the validated packed records, which live through encoding.
    unordered_map<CigarKey,uint64,CigarHash> counts;
    for(auto r:reads) {
        const char *p=alignments(r);
        for(uint64 i=0;i<get(r+12,4);++i,p=next(p)) ++counts[cigarKey(p)];
    }
    struct CigarEntry {CigarKey key; uint64 count; string text;};
    vector<CigarEntry> dictionary;
    dictionary.reserve(counts.size());
    for(const auto &entry:counts) dictionary.push_back({entry.first,entry.second,cigarText(entry.first)});
    sort(dictionary.begin(),dictionary.end(),[](const CigarEntry &a,const CigarEntry &b) {
        return a.count!=b.count ? a.count>b.count : a.text<b.text;
    });
    for(size_t i=0;i<dictionary.size();++i) {
        counts.at(dictionary[i].key)=i;
        out.raw[12]+=dictionary[i].text+'\n';
    }
    uint32 prevCB=0;
    for(size_t b=0;b<reads.size();) {
        uint32 cb=get(reads[b],4); size_t be=b+1;
        while(be<reads.size() && get(reads[be],4)==cb) ++be;
        if(out.nCB && cb<=prevCB) throw invalid_argument("barcodes not sorted");
        varint32(out.raw[0],out.nCB ? cb-prevCB : cb);
        if(!out.nCB) out.firstCB=cb;
        out.lastCB=cb; ++out.nCB; prevCB=cb;
        uint64 nu=0; for(size_t i=b;i<be;++i) if(i==b || get(reads[i]+4,4)!=get(reads[i-1]+4,4)) ++nu;
        varint32(out.raw[1],nu); out.nUMI+=nu; uint32 prevUMI=0;
        for(size_t u=b;u<be;) {
            uint32 umi=get(reads[u]+4,4); size_t ue=u+1;
            while(ue<be && get(reads[ue]+4,4)==umi) ++ue;
            if(u!=b && umi<=prevUMI) throw invalid_argument("UMIs not sorted");
            varint32(out.raw[2],u==b ? umi : umi-prevUMI); prevUMI=umi;
            uint64 ng=0; for(size_t i=u;i<ue;++i) if(i==u || get(reads[i]+8,4)!=get(reads[i-1]+8,4)) ++ng;
            if(multiRun) varint32(out.raw[3],ng);
            else if(ng!=1 || get(reads[u]+8,4)!=0) throw invalid_argument("run in single-run block");
            out.nGroup+=ng; uint32 prevRun=0; struct Anchor {uint32 ref,start;};
            vector<Anchor> prev,cur;
            for(size_t g=u;g<ue;) {
                uint32 run=get(reads[g]+8,4); size_t ge=g+1;
                while(ge<ue && get(reads[ge]+8,4)==run) ++ge;
                if(g!=u && run<=prevRun) throw invalid_argument("runs not sorted");
                if(multiRun) varint32(out.raw[4],g==u ? run : run-prevRun-1);
                prevRun=run; varint32(out.raw[5],ge-g); out.nRead+=ge-g;
                for(size_t r=g;r<ge;++r) {
                    uint32 na=get(reads[r]+12,4); varint32(out.raw[6],na); out.nAlign+=na;
                    cur.clear(); cur.reserve(na); const char *p=alignments(reads[r]);
                    for(uint32 k=0;k<na;++k,p=next(p)) {
                        const Anchor a={static_cast<uint32>(get(p,4)),static_cast<uint32>(get(p+4,4))};
                        if(refBytes<4 && a.ref>=(static_cast<uint64>(1)<<(8*refBytes))) throw invalid_argument("reference width too small");
                        put(out.raw[7],a.ref,refBytes); put(out.raw[8],uint8(p[8]),1);
                        const Anchor *anchor=NULL;
                        if(k<prev.size() && prev[k].ref==a.ref) anchor=&prev[k];
                        else if(k && cur.back().ref==a.ref) anchor=&cur.back();
                        if(anchor) {
                            int64 delta=static_cast<int64>(a.start)-static_cast<int64>(anchor->start); uint64 v=static_cast<uint64>(delta);
                            varint(out.raw[10],(v<<1)^(static_cast<uint64>(0)-(v>>63)));
                        } else put(out.raw[9],a.start,4);
                        varint32(out.raw[11],counts.at(cigarKey(p)));
                        const uint64 nMM=get(p+10,2);
                        varint32(out.raw[13],nMM); out.nMM+=nMM;
                        const char *mm=p+12+4*uint8(p[9]);
                        int64 pos=-1;
                        for(uint64 m=0;m<nMM;++m,mm+=3) {
                            const int64 nextPos=get(mm,2);
                            varint32(out.raw[14],nextPos-pos-1); put(out.raw[15],uint8(mm[2]),1); pos=nextPos;
                        }
                        cur.push_back(a);
                    }
                    prev.swap(cur);
                }
                g=ge;
            }
            u=ue;
        }
        b=be;
    }
    for(size_t c=0;c<16;++c) out.rawSize[c]=out.raw[c].size();
}
