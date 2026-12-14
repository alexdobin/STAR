#ifndef SOLO_ALIGN_FILE_H
#define SOLO_ALIGN_FILE_H
#include <cstdio>
#include <zstd.h>
#include "SoloAlignEncode.h"
bool soloAlignZstd(const string &raw, ZSTD_CCtx *cctx, vector<char> &scratch, string &out);
string jsonEscape(const string &s);
class SoloAlignFileWriter {
public:
    SoloAlignFileWriter(): file(NULL), failed(false), offset(0) {}
    ~SoloAlignFileWriter();
    bool open(const string &path, const string &headerJson);
    bool writeBlock(const SoloAlignBlockCols &cols, const array<string,16> &compressed);
    bool close();
private:
    SoloAlignFileWriter(const SoloAlignFileWriter &)=delete;
    SoloAlignFileWriter &operator=(const SoloAlignFileWriter &)=delete;
    struct Entry {uint64 offset,size; uint32 first,last; uint64 reads;};
    FILE *file; bool failed; uint64 offset; vector<Entry> index;
    bool write(const string &s);
};
class SoloAlignTempFile {
public:
    SoloAlignTempFile(): file(NULL), failed(false) {}
    ~SoloAlignTempFile();
    bool open(const string &path);
    bool append(const char *p, uint64 n, uint64 &offset);
    bool readAt(uint64 offset, uint64 n, string &out);
    bool close();
private:
    SoloAlignTempFile(const SoloAlignTempFile &)=delete;
    SoloAlignTempFile &operator=(const SoloAlignTempFile &)=delete;
    FILE *file; bool failed;
};
#endif
