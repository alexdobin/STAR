#include "SoloAlignFile.h"
using namespace soloAlignDetail;

bool soloAlignZstd(const string &raw,ZSTD_CCtx *cctx,vector<char> &scratch,string &out) {
    string().swap(out); if(raw.empty()) return true;
    if(cctx==NULL) return false;
    if(ZSTD_isError(ZSTD_CCtx_reset(cctx,ZSTD_reset_session_and_parameters))) return false;
    const ZSTD_cParameter params[]={ZSTD_c_compressionLevel,ZSTD_c_windowLog,
        ZSTD_c_enableLongDistanceMatching,ZSTD_c_checksumFlag,ZSTD_c_contentSizeFlag};
    const int values[]={19,27,1,1,1};
    for(unsigned i=0;i<5;++i) if(ZSTD_isError(ZSTD_CCtx_setParameter(cctx,params[i],values[i]))) return false;
    size_t bound=ZSTD_compressBound(raw.size()); if(ZSTD_isError(bound)) return false;
    scratch.resize(bound);
    size_t n=ZSTD_compress2(cctx,scratch.data(),scratch.size(),raw.data(),raw.size());
    if(ZSTD_isError(n)) {out.clear(); return false;}
    out.assign(scratch.data(),n); return true;
}
string jsonEscape(const string &s) {
    string out; const char *hex="0123456789abcdef";
    for(size_t i=0;i<s.size();++i) {
        const unsigned char c=s[i];
        if(c>=128) {
            // Accept only shortest-form UTF-8 scalar values (no surrogates).
            const size_t n=c>=0xc2 && c<=0xdf ? 2 : c>=0xe0 && c<=0xef ? 3 : c>=0xf0 && c<=0xf4 ? 4 : 0;
            bool valid=n && n<=s.size()-i;
            for(size_t j=1;valid && j<n;++j) {
                const unsigned char d=s[i+j];
                valid=d>=0x80 && d<=0xbf;
                if(j==1) valid=valid && !(c==0xe0 && d<0xa0) && !(c==0xed && d>=0xa0)
                    && !(c==0xf0 && d<0x90) && !(c==0xf4 && d>=0x90);
            }
            if(valid) {out.append(s,i,n); i+=n-1;}
            else {out+="\\u00"; out+=hex[c>>4]; out+=hex[c&15];}
            continue;
        }
        switch(c) {
            case '"': out+="\\\""; break;
            case '\\': out+="\\\\"; break;
            case '\n': out+="\\n"; break;
            case '\t': out+="\\t"; break;
            case '\r': out+="\\r"; break;
            case '\b': out+="\\b"; break;
            case '\f': out+="\\f"; break;
            default: if(c<32) {out+="\\u00"; out+=hex[c>>4]; out+=hex[c&15];} else out+=char(c);
        }
    }
    return out;
}
SoloAlignFileWriter::~SoloAlignFileWriter() {if(file) fclose(file);}
bool SoloAlignFileWriter::write(const string &s) {
    if(!file || failed) return false;
    if(s.size()>numeric_limits<uint64>::max()-offset ||
       fwrite(s.data(),1,s.size(),file)!=s.size() || ferror(file)) {failed=true; return false;}
    offset+=s.size(); return true;
}
bool SoloAlignFileWriter::open(const string &path,const string &headerJson) {
    if(file) return false;
    failed=false; offset=0; index.clear(); file=fopen(path.c_str(),"wb");
    if(!file) {failed=true; return false;}
    string h("STARsga\0",8); put(h,1,4); put(h,0,4); put(h,headerJson.size(),8); h+=headerJson;
    return write(h);
}
bool SoloAlignFileWriter::writeBlock(const SoloAlignBlockCols &cols,const array<string,16> &compressed) {
    if(!file || failed) return false;
    if(cols.nCB==0 || cols.nRead==0 || cols.firstCB>cols.lastCB ||
       (!index.empty() && cols.firstCB<=index.back().last)) {failed=true; return false;}
    string h("SGAB",4); put(h,16,4); put(h,cols.nCB,4); put(h,cols.firstCB,4); put(h,cols.lastCB,4); put(h,0,4);
    put(h,cols.nUMI,8); put(h,cols.nGroup,8); put(h,cols.nRead,8); put(h,cols.nAlign,8); put(h,cols.nMM,8);
    for(unsigned c=0;c<16;++c) {
        if((cols.rawSize[c]==0)!=compressed[c].empty()) {failed=true; return false;}
        put(h,c,4); put(h,0,4); put(h,compressed[c].size(),8); put(h,cols.rawSize[c],8);
    }
    Entry entry={offset,0,cols.firstCB,cols.lastCB,cols.nRead};
    if(!write(h)) return false;
    for(const auto &s:compressed) if(!write(s)) return false;
    entry.size=offset-entry.offset; index.push_back(entry); return true;
}
bool SoloAlignFileWriter::close() {
    if(!file) return !failed;
    if(!failed) {
        uint64 indexOffset=offset; string s("SGAI",4); put(s,0,4); put(s,index.size(),8);
        for(const auto &e:index) {put(s,e.offset,8); put(s,e.size,8); put(s,e.first,4); put(s,e.last,4); put(s,e.reads,8);}
        put(s,indexOffset,8); s.append("STARsga\0",8); write(s);
    }
    if(fflush(file)!=0 || ferror(file)) failed=true;
    if(fclose(file)!=0) failed=true;
    file=NULL; return !failed;
}
SoloAlignTempFile::~SoloAlignTempFile() {close();}
bool SoloAlignTempFile::open(const string &path) {
    if(file) return false;
    failed=false; file=fopen(path.c_str(),"w+b");
    if(!file) failed=true;
    return !failed;
}
bool SoloAlignTempFile::append(const char *p,uint64 n,uint64 &offset) {
    if(!file || failed) return false;
    if(n>numeric_limits<size_t>::max() || (n && !p) || fseeko(file,0,SEEK_END)!=0) {failed=true; return false;}
    off_t pos=ftello(file); if(pos<0) {failed=true; return false;} offset=pos;
    if((n && fwrite(p,1,size_t(n),file)!=n) || fflush(file)!=0 || ferror(file)) {failed=true; return false;}
    return true;
}
bool SoloAlignTempFile::readAt(uint64 offset,uint64 n,string &out) {
    out.clear(); if(!file || failed) return false;
    if(offset>static_cast<uint64>(numeric_limits<off_t>::max()) || n>out.max_size() ||
       fflush(file)!=0 || ferror(file) || fseeko(file,off_t(offset),SEEK_SET)!=0) {failed=true; return false;}
    out.resize(size_t(n));
    if((n && fread(&out[0],1,size_t(n),file)!=n) || ferror(file)) {out.clear(); failed=true; return false;}
    return true;
}
bool SoloAlignTempFile::close() {
    if(!file) return !failed;
    if(fflush(file)!=0 || ferror(file)) failed=true;
    if(fclose(file)!=0) failed=true;
    file=NULL; return !failed;
}
