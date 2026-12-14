#ifndef SOLO_ALIGN_OUT_H
#define SOLO_ALIGN_OUT_H
#include "SoloAlignFile.h"
#include <memory>
#include <sstream>

class Parameters;
class ReadAlignChunk;
class SoloReadBarcode;

const uint32 soloAlignBinsN = 256;
const uint64 soloAlignBlockTargetBytes = 1ULL << 30;
const uint64 soloAlignMemBudget = 8ULL << 30;
const uint64 soloAlignChunkBytes = 65536;

class SoloAlignOutChunk {
public:
    SoloAlignOutChunk(Parameters &P, int iChunk);
    void addRecord(uint32 bin, const string &rec);
    void flush();
    vector<uint64> binBytes;
    struct Chunk {uint32 bin; uint64 offset, size;};
    vector<Chunk> chunks;
    SoloAlignTempFile file;
    string fileName;
    string recordBuffer; // Reused by this mapping thread for packing reads.
private:
    Parameters &P;
    vector<string> buffers;
    void append(uint32 bin, const string &data);
};

class SoloAlignOut {
public:
    SoloAlignOut(Parameters &Pin, ReadAlignChunk **chunks, SoloReadBarcode &barcodes)
        : P(Pin), RAchunk(chunks), readBarSum(barcodes), started(0), errorCode(0) {}
    // prepare/finish run on the main thread; write runs between them on a joined worker.
    void prepare();
    void write() noexcept;
    void finish();
private:
    Parameters &P;
    ReadAlignChunk **RAchunk;
    SoloReadBarcode &readBarSum;
    vector<unique_ptr<SoloAlignOutChunk>> ownedChunks;
    unique_ptr<SoloAlignOutChunk> resolved;
    vector<SoloAlignOutChunk*> files;
    double started;
    int errorCode;
    string errorMessage;
    ostringstream log;
};
#endif
