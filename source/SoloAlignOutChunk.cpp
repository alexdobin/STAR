#include "SoloAlignOut.h"
#include "ErrorWarning.h"
#include <cerrno>
#include <sys/stat.h>

SoloAlignOutChunk::SoloAlignOutChunk(Parameters &Pin, int iChunk)
    : binBytes(soloAlignBinsN+1, 0), P(Pin), buffers(soloAlignBinsN+1)
{
    const string dir=P.outFileTmp+"soloAlignOut";
    fileName=dir+"/thread_"+to_string(iChunk);
    if ((mkdir(dir.c_str(), P.runDirPerm)!=0 && errno!=EEXIST) || !file.open(fileName))
        exitWithError("EXITING because of FATAL ERROR: cannot create saved-alignment temp file "
                      +fileName, cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
}

void SoloAlignOutChunk::append(uint32 bin, const string &data)
{
    uint64 offset;
    if (!file.append(data.data(), data.size(), offset))
        exitWithError("EXITING because of FATAL ERROR: cannot write saved-alignment temp file "
                      +fileName, cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
    chunks.push_back({bin, offset, data.size()});
}

void SoloAlignOutChunk::addRecord(uint32 bin, const string &rec)
{
    if (bin>soloAlignBinsN)
        exitWithError("BUG: saved-alignment bin out of range", cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    string &buf=buffers[bin];
    if (!buf.empty() && rec.size()>soloAlignChunkBytes-buf.size()) {
        append(bin, buf);
        buf.clear();
    }
    if (rec.size()>soloAlignChunkBytes) {
        append(bin, rec);
    } else {
        if (buf.capacity()<soloAlignChunkBytes) buf.reserve(soloAlignChunkBytes);
        buf.append(rec);
    }
    binBytes[bin]+=rec.size();
}

void SoloAlignOutChunk::flush()
{
    for (uint32 bin=0; bin<=soloAlignBinsN; ++bin) {
        if (!buffers[bin].empty()) append(bin, buffers[bin]);
        string().swap(buffers[bin]);
    }
}
