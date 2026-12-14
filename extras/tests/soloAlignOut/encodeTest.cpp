#include <stdexcept>
#include "SoloAlignFile.h"

static void require(bool ok, const string &what) {
    if (!ok) throw runtime_error(what);
}
static SoloAlignAln alignment(uint32 ref, uint32 start, uint8 strand=0) {
    SoloAlignAln a; a.ref=ref; a.start=start; a.strand=strand;
    a.cigar={5U<<4|4, 10U<<4, 2U<<4|1, 3U<<4|2, 1000U<<4|3, 20U<<4};
    return a;
}
static string bases(uint32 n) {
    string s(4,'A'); for (int i=3;i>=0;--i) {s[i]="ACGT"[n&3]; n>>=2;} return s;
}
struct Read {uint32 cb,umi,run; vector<SoloAlignAln> aln;};
static string line(const Read &r) {
    ostringstream s; s<<r.cb<<'\t'<<bases(r.umi)<<'\t'<<r.run<<'\t'<<r.aln.size()<<'\t';
    for (size_t i=0;i<r.aln.size();++i) {
        const auto &a=r.aln[i]; if(i) s<<'|';
        s<<a.ref<<','<<a.start<<','<<unsigned(a.strand)<<',';
        for(auto op:a.cigar) s<<(op>>4)<<"MIDNS"[op&15];
        s<<','; if(a.mm.empty()) s<<'-';
        for(size_t j=0;j<a.mm.size();++j) {if(j) s<<';'; s<<a.mm[j].first<<':'<<unsigned(a.mm[j].second);}
    } return s.str();
}
int main(int argc,char **argv) {try {
    require(argc==4,"usage: encodeTest case out expected");
    string name=argv[1];
    if(name=="varint32") {
        string bytes;
        soloAlignDetail::varint32(bytes,0);
        soloAlignDetail::varint32(bytes,0xffffffffULL);
        require(bytes==string("\0\xff\xff\xff\xff\x0f",6),"32-bit varint boundaries");
        for(uint64 value:{0x100000000ULL,numeric_limits<uint64>::max()}) {
            bool rejected=false;
            try {soloAlignDetail::varint32(bytes,value);}
            catch(const overflow_error &) {rejected=true;}
            require(rejected && bytes.size()==6,"32-bit varint overflow");
        }
        return 0;
    }
    if(name=="groupBins") {
        typedef pair<uint32,uint32> P;
        require(soloAlignGroupBins({},100).empty(),"empty bins");
        require(soloAlignGroupBins({0,0,0},100).empty(),"zero bins");
        require(soloAlignGroupBins({0,99,0},100)==vector<P>{{0,2}},"one bin");
        require(soloAlignGroupBins({10,80,10,80,30,25},100)==vector<P>{{0,2},{3,4},{5,5}},"skewed bins");
        require(soloAlignGroupBins({150,0,100,0},100)==vector<P>{{0,0},{1,3}},"large bin and zero tail");
        require(soloAlignGroupBins({100,20},100)==vector<P>{{0,1}},"merge remainder");
        require(soloAlignGroupBins({100,25},100)==vector<P>{{0,0},{1,1}},"quarter boundary");
        return 0;
    }
    if(name=="tempfull") {
        SoloAlignTempFile t; uint64 offset=0;
        bool ok=t.open("/dev/full"); if(ok) ok=t.append("x",1,offset); bool closed=t.close();
        require(!ok || !closed,"temp /dev/full not reported");
        SoloAlignFileWriter w; ok=w.open("/dev/full","{}"); closed=w.close();
        require(!ok || !closed,"final /dev/full not reported");
        require(t.open(string(argv[2])+".tmp"),"temp open");
        require(t.append("abc",3,offset)&&offset==0,"temp append"); string s;
        require(t.readAt(0,3,s)&&s=="abc","temp read");
        require(t.append("def",3,offset)&&offset==3,"append after read");
        require(t.readAt(0,6,s)&&s=="abcdef","temp reread");
        require(!t.readAt(5,2,s),"short read accepted"); t.close();
        remove((string(argv[2])+".tmp").c_str()); return 0;
    }
    vector<Read> reads;
    auto a=alignment(0,100); a.mm={{5,1},{6,2},{7,3},{8,4},{9,8}};
    if(name=="abandon") reads={{0,1,0,{a}}};
    else if(name=="basic") {
        reads={{0,1,0,{a}}, {0,1,0,{a}}, {0,2,0,{alignment(0,50),alignment(2,300)}},
               {0,2,0,{alignment(0,60),alignment(0,80),alignment(3,90)}},
               {2,3,0,{alignment(1,400,1)}}, {2,4,0,{alignment(1,500)}}};
        // Exercise CIGAR frequency ranking/ties, numeric BAM-op ordering, list
        // prefixes, and strand/mismatch tie breakers in the record comparator.
        auto shortCigar=alignment(1,600); shortCigar.cigar={2U<<4};
        auto longCigar=shortCigar; longCigar.cigar={10U<<4};
        auto rare=shortCigar; rare.cigar={20U<<4};
        reads.push_back({2,5,0,{rare}});
        auto reverse=longCigar; reverse.strand=1;
        auto mismatch=longCigar; mismatch.mm={{0,1}};
        reads.push_back({2,5,0,{longCigar}});
        reads.push_back({2,5,0,{shortCigar}});
        reads.push_back({2,5,0,{longCigar,reverse}});
        reads.push_back({2,5,0,{mismatch}});
        reads.push_back({2,5,0,{reverse}});
    } else if(name=="negDelta") {
        reads={{0,1,0,{alignment(0,100),alignment(0,4000000000U)}},
               {0,1,0,{alignment(0,101),alignment(0,200)}}};
    } else if(name=="multi") {
        reads={{0,1,0,{a}}, {0,1,2,{alignment(0,50)}}, {0,2,1,{a}}, {0,2,2,{a}}};
    } else if(name=="refBytes2") reads={{0,1,0,{alignment(299,100)}}};
    else if(name=="nAlign50") {
        Read r={0,1,0,{}}; for(int i=49;i>=0;--i) r.aln.push_back(alignment(i%3,100+i)); reads.push_back(r);
    } else require(name=="empty","unknown case");
    uint32 refs=name=="refBytes2"?300:4, width=refs>256?2:1;
    ostringstream h; h<<"{\"format\":\"STARsolo grouped alignments\",\"formatVersion\":1,\"genome\":{\"references\":[";
    for(uint32 i=0;i<refs;++i) {if(i) h<<','; h<<"[\"chr"<<i<<"\",4294967295]";}
    h<<"]},\"solo\":{\"umiLen\":4},\"runs\":[{\"id\":null}";
    if(name=="multi") h<<",{\"id\":\"B\"},{\"id\":\"C\"}";
    h<<"],\"totals\":{\"readsInput\":"<<reads.size()<<"},\"encoding\":{\"refBytes\":"<<width<<"}}";
    vector<string> packed; ofstream expected(argv[3]); require(bool(expected),"expected open");
    for(auto &r:reads) {
        string p; soloAlignRecordPack(p,r.cb,r.umi,r.run,0,{},r.aln);
        require(soloAlignRecordSize(p.data(),p.size())==p.size(),"record size");
        for(size_t n=0;n<p.size();++n) require(soloAlignRecordSize(p.data(),n)==0,"truncated record");
        packed.push_back(p); expected<<line(r)<<'\n'; cout<<line(r)<<'\n';
    }
    expected.close(); require(!expected.fail(),"expected write");
    // Candidate records use the same bounded parser, including unaligned accesses.
    string candidate="x"; vector<SoloAlignAln> one={a};
    soloAlignRecordPack(candidate,0,1,0,2,{{0,'I'},{2,'J'}},one);
    require(soloAlignRecordSize(candidate.data()+1,candidate.size()-1)==candidate.size()-1,"candidates");
    string invalid=candidate.substr(1); invalid[17+10+8]=2;
    require(soloAlignRecordSize(invalid.data(),invalid.size())==0,"invalid strand");
    require(jsonEscape(string("\"\\\n\t\r\b\f\1",8))=="\\\"\\\\\\n\\t\\r\\b\\f\\u0001","JSON escaping");
    require(jsonEscape(string("\xff",1))=="\\u00ff","invalid UTF-8 byte");
    require(jsonEscape("\xc0\xaf\xed\xa0\x80\xf4\x90\x80\x80\xe2\x82")
            =="\\u00c0\\u00af\\u00ed\\u00a0\\u0080\\u00f4\\u0090\\u0080\\u0080\\u00e2\\u0082",
            "invalid UTF-8 sequences");
    require(jsonEscape("\xc2\xa2\xe2\x82\xac\xf0\x90\x8d\x88")=="\xc2\xa2\xe2\x82\xac\xf0\x90\x8d\x88",
            "valid UTF-8 sequences");
    vector<const char*> ptr; for(auto &p:packed) ptr.push_back(p.data());
    sort(ptr.begin(),ptr.end(),soloAlignRecordLess);
    vector<Read> sorted=reads;
    sort(sorted.begin(),sorted.end(),[](const Read &a,const Read &b) {
        if(a.cb!=b.cb) return a.cb<b.cb;
        if(a.umi!=b.umi) return a.umi<b.umi;
        if(a.run!=b.run) return a.run<b.run;
        return lexicographical_compare(a.aln.begin(),a.aln.end(),b.aln.begin(),b.aln.end(),soloAlignAlnLess);
    });
    for(size_t i=0;i<ptr.size();++i) {
        string record; soloAlignRecordPack(record,sorted[i].cb,sorted[i].umi,sorted[i].run,0,{},sorted[i].aln);
        require(record.size()==soloAlignRecordSize(ptr[i],record.size()) &&
                memcmp(record.data(),ptr[i],record.size())==0,"packed comparator order");
    }
    SoloAlignFileWriter writer; require(writer.open(argv[2],h.str()),"file open");
    ZSTD_CCtx *ctx=ZSTD_createCCtx(); require(ctx!=NULL,"zstd context");
    vector<char> scratch;
    for(size_t i=0;i<ptr.size();) {
        size_t j=i+1; while(j<ptr.size() && ptr[j][0]==ptr[i][0]) ++j;
        SoloAlignBlockCols cols; soloAlignEncodeBlock(vector<const char*>(ptr.begin()+i,ptr.begin()+j),name=="multi",width,cols);
        array<string,16> compressed;
        for(size_t c=0;c<16;++c) {
            require(soloAlignZstd(cols.raw[c],ctx,scratch,compressed[c]),"compression");
            string().swap(cols.raw[c]);
        }
        require(writer.writeBlock(cols,compressed),"block write"); i=j;
    }
    require(!ZSTD_isError(ZSTD_freeCCtx(ctx)),"free context"); if(name!="abandon") require(writer.close(),"file close");
    return 0;
} catch(const exception &e) {cerr<<e.what()<<'\n'; return 1;}}
