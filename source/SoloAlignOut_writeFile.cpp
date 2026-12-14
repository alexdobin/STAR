#include "SoloAlignOut.h"
#include "ReadAlignChunk.h"
#include "SoloCBresolve.h"
#include "ErrorWarning.h"
#include "GlobalVariables.h"
#include <omp.h>
#include <chrono>
#include <stdexcept>
#include <unistd.h>
#if defined(__GLIBCXX__) && defined(_OPENMP)
#include <parallel/algorithm>
#endif

namespace {
struct SoloAlignOutError {
    int code;
    string message;
};

double steadySeconds()
{// one clock for prepare() on the main thread and write() on the worker (omp_get_wtime is per-thread)
    return std::chrono::duration<double>(std::chrono::steady_clock::now().time_since_epoch()).count();
}

string stringJson(const string &value)
{
    return "\""+jsonEscape(value)+"\"";
}

string stringsJson(const vector<string> &values)
{
    string out="[";
    for (size_t i=0; i<values.size(); ++i) {
        if (i) out+=',';
        out+=stringJson(values[i]);
    }
    return out+"]";
}

string headerJson(Parameters &P, ReadAlignChunk **RAchunk, SoloReadBarcode &bar, uint32 refBytes)
{
    const ParametersSolo &s=P.pSolo;
    const Genome &gen=RAchunk[0]->RA->genOut;
    string parameters, gtf;
    bool haveGtf=false;
    ifstream input((P.pGe.gDir+"/genomeParameters.txt").c_str());
    if (!input.is_open())
        throw SoloAlignOutError{EXIT_CODE_INPUT_FILES, "EXITING because of FATAL ERROR: cannot open saved-alignment genome parameters: "
                               +P.pGe.gDir+"/genomeParameters.txt"};
    char buffer[8192];
    while (input.read(buffer, sizeof(buffer)) || input.gcount()) parameters.append(buffer, input.gcount());
    if (input.bad() || !input.eof())
        throw SoloAlignOutError{EXIT_CODE_INPUT_FILES, "EXITING because of FATAL ERROR: cannot read saved-alignment genome parameters: "
                               +P.pGe.gDir+"/genomeParameters.txt"};
    istringstream lines(parameters);
    string line;
    while (getline(lines, line)) {
        istringstream fields(line);
        string key;
        if (fields >> key && key=="sjdbGTFfile") {
            getline(fields >> ws, gtf);
            haveGtf=true;
        }
    }
    uint64 hash=0xcbf29ce484222325ULL;
    for (uint64 i=0; i<s.cbWLsize; ++i) {
        for (unsigned char c:s.cbWLstr[i]) {hash^=c; hash*=0x100000001b3ULL;}
        hash^='\n'; hash*=0x100000001b3ULL;
    }
    ostringstream hexHash;
    hexHash << hex << setfill('0') << setw(16) << hash;
    ostringstream h;
    h << "{\"format\":\"STARsolo grouped alignments\",\"formatVersion\":1,\"STAR\":{\"version\":"
      << stringJson(STAR_VERSION) << ",\"build\":{";
    bool buildField=false;
#ifdef COMPILATION_TIME_PLACE
    h << "\"compilationTimePlace\":" << stringJson(COMPILATION_TIME_PLACE);
    buildField=true;
#endif
#ifdef GIT_BRANCH_COMMIT_DIFF
    if (buildField) h << ',';
    h << "\"gitBranchCommitDiff\":" << stringJson(GIT_BRANCH_COMMIT_DIFF);
    buildField=true;
#endif
    (void)buildField;
    h << "},\"commandLine\":" << stringJson(P.commandLine)
      << ",\"commandLineFull\":" << stringJson(P.commandLineFull)
      << "},\"genome\":{\"dir\":" << stringJson(P.pGe.gDir)
      << ",\"versionGenome\":" << stringJson(P.versionGenome)
      << ",\"parameters\":" << stringJson(parameters) << ",\"references\":[";
    for (uint64 i=0; i<gen.nChrReal; ++i) {
        if (i) h << ',';
        h << '[' << stringJson(gen.chrName[i]) << ',' << gen.chrLength[i] << ']';
    }
    h << "]},\"annotation\":{\"gtf\":" << (haveGtf ? stringJson(gtf) : "null")
      << "},\"whitelist\":{\"files\":" << stringsJson(s.soloCBwhitelist)
      << ",\"size\":" << s.cbWLsize << ",\"fnv1a64\":" << stringJson(hexHash.str())
      << "},\"solo\":{\"type\":" << stringJson(s.typeStr)
      << ",\"cbLen\":" << s.cbL << ",\"umiLen\":" << s.umiL
      << ",\"cbMatchWLtype\":" << stringJson(s.CBmatchWL.type)
      << ",\"strand\":" << stringJson(s.strandStr)
      << ",\"umiDedup\":" << stringsJson(s.umiDedup.typesIn)
      << ",\"umiFiltering\":" << stringsJson(s.umiFiltering.type)
      << ",\"multiMappers\":" << stringsJson(s.multiMap.typesIn)
      << ",\"features\":" << stringsJson(s.featureIn)
      << ",\"clipAdapterType\":" << stringsJson(P.pClip.adapterType)
      << ",\"outFilterMultimapNmax\":" << P.outFilterMultimapNmax << "},\"runs\":[";
    for (uint32 i=0; i<P.readFilesN; ++i) {
        if (i) h << ',';
        h << "{\"index\":" << i << ",\"id\":"
          << (P.outSAMattrRG.empty() ? "null" : stringJson(P.outSAMattrRG.at(i))) << ",\"files\":[";
        for (size_t m=0; m<P.readFilesNames.size(); ++m) {
            if (m) h << ',';
            h << stringJson(P.readFilesNames[m].at(i));
        }
        h << "]}";
    }
    h << "],\"totals\":{\"readsInput\":" << g_statsAll.readN
      << ",\"mappedUnique\":" << g_statsAll.mappedReadsU
      << ",\"mappedMultiple\":" << g_statsAll.mappedReadsM
      << ",\"unmappedTooManyLoci\":" << g_statsAll.unmappedMulti
      << ",\"unmappedMismatches\":" << g_statsAll.unmappedMismatch
      << ",\"unmappedShort\":" << g_statsAll.unmappedShort
      << ",\"unmappedOther\":" << g_statsAll.unmappedOther << ",\"barcodes\":{";
    for (size_t i=0; i<bar.stats.names.size(); ++i) {
        if (i) h << ',';
        h << stringJson(bar.stats.names[i]) << ':' << bar.stats.V[i];
    }
    uint64 q30CB=0, totalCB=0, q30RNA=0, totalRNA=0;
    for (uint32 q=0; q<256; ++q) {
        totalCB+=bar.qualHist[q];
        if (q>=P.readQualityScoreBase+30) q30CB+=bar.qualHist[q];
        for (int t=0; t<P.runThreadN; ++t) {
            for (uint32 m=0; m<P.readNmates; ++m) {
                uint64 count=RAchunk[t]->RA->qualHist[m][q];
                totalRNA+=count;
                if (q>=P.readQualityScoreBase+30) q30RNA+=count;
            }
        }
    }
    h << "},\"q30CBUMI\":[" << q30CB << ',' << totalCB << "],\"q30RNA\":[" << q30RNA << ',' << totalRNA
      << "]},\"encoding\":{\"refBytes\":" << refBytes
      << ",\"zstdLevel\":19,\"zstdWindowLogMax\":27,\"zstdLDM\":true}}";
    return h.str();
}
}

void SoloAlignOut::prepare()
{
    started=steadySeconds();
    const auto ioCheck=[&](bool ok, const string &path) {
        if (!ok) exitWithError("EXITING because of FATAL ERROR: saved-alignment I/O failed: "+path,
                              cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
    };
    const auto valid=[&](bool ok, const string &path) {
        if (!ok) exitWithError("EXITING because of FATAL ERROR: corrupt saved-alignment temp data: "+path,
                              cerr, P.inOut->logMain, EXIT_CODE_INCONSISTENT_DATA, P);
    };
    try {
        using soloAlignDetail::get;
        ownedChunks.resize(P.runThreadN);
        for (int t=0; t<P.runThreadN; ++t) {
            ownedChunks[t].reset(RAchunk[t]->RA->soloAlignOut);
            RAchunk[t]->RA->soloAlignOut=NULL;
        }
        for (const auto &chunk:ownedChunks) {
            chunk->flush();
            files.push_back(chunk.get());
        }
        // The extra file uses the same buffered chunk layout as the mapping files.
        resolved.reset(new SoloAlignOutChunk(P, P.runThreadN));
        string data, rec;
        vector<uint32> indices;
        vector<char> qualities;
        for (auto file:files) {
            for (const auto &chunk:file->chunks) {
                if (chunk.bin!=soloAlignBinsN) continue;
                ioCheck(file->file.readAt(chunk.offset, chunk.size, data), file->fileName);
                for (uint64 pos=0; pos<data.size();) {
                    const char *p=data.data()+pos;
                    uint64 size=soloAlignRecordSize(p, data.size()-pos);
                    valid(size!=0, file->fileName);
                    const uint32 match=uint8(p[16]);
                    valid(match>=2, file->fileName);
                    indices.resize(match); qualities.resize(match);
                    for (uint32 c=0; c<match; ++c) {
                        indices[c]=get(p+17+5*c,4); qualities[c]=p[21+5*c];
                        valid(indices[c]<P.pSolo.cbWLsize, file->fileName);
                    }
                    const int64 cb=soloResolveCB(P.pSolo, readBarSum.cbReadCountExact, match, indices.data(), qualities.data());
                    if (cb>=0) {
                        // Preserve the packed alignment list, removing only the candidate array.
                        rec.clear();
                        soloAlignDetail::put(rec, cb, 4);
                        rec.append(p+4,12); rec.push_back(0);
                        rec.append(p+17+5*match, size-17-5*match);
                        resolved->addRecord(static_cast<uint64>(cb)*soloAlignBinsN/P.pSolo.cbWLsize, rec);
                    }
                    pos+=size;
                }
            }
        }
        resolved->flush();
        files.push_back(resolved.get());
    } catch (const exception &e) {
        exitWithError(string("BUG: cannot write saved alignments: ")+e.what(), cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    } catch (...) {
        exitWithError("BUG: cannot write saved alignments: unknown exception", cerr, P.inOut->logMain, EXIT_CODE_BUG, P);
    }
}

void SoloAlignOut::write() noexcept
{
    try {
        const string &output=P.pSolo.alignOut.fileName;
        const string temporary=output+".tmp";
        const auto ioCheck=[](bool ok, const string &path) {
            if (!ok) throw SoloAlignOutError{EXIT_CODE_FILE_WRITE,
                "EXITING because of FATAL ERROR: saved-alignment I/O failed: "+path};
        };
        const auto valid=[](bool ok, const string &path) {
            if (!ok) throw SoloAlignOutError{EXIT_CODE_INCONSISTENT_DATA,
                "EXITING because of FATAL ERROR: corrupt saved-alignment temp data: "+path};
        };
        using soloAlignDetail::get;
        const Genome &gen=RAchunk[0]->RA->genOut;
        const uint32 refBytes=gen.nChrReal<=256 ? 1 : (gen.nChrReal<=65536 ? 2 : 4);
        string data;
        vector<uint64> binBytes(soloAlignBinsN, 0);
        uint64 tempBytes=0;
        for (auto file:files) {
            for (uint32 b=0; b<soloAlignBinsN; ++b) binBytes[b]+=file->binBytes[b];
            for (uint64 bytes:file->binBytes) tempBytes+=bytes;
        }
        struct IndexedChunk {SoloAlignOutChunk *file; const SoloAlignOutChunk::Chunk *chunk;};
        vector<vector<IndexedChunk>> chunksByBin(soloAlignBinsN);
        for (auto file:files)
            for (const auto &chunk:file->chunks)
                if (chunk.bin<soloAlignBinsN) chunksByBin[chunk.bin].push_back({file,&chunk});
        const auto groups=soloAlignGroupBins(binBytes, soloAlignBlockTargetBytes);
        vector<uint64> groupBytes(groups.size(), 0);
        for (size_t g=0; g<groups.size(); ++g) {
            for (uint32 b=groups[g].first; b<=groups[g].second; ++b) groupBytes[g]+=binBytes[b];
            if (groupBytes[g]>soloAlignMemBudget)
                log << "WARNING: saved-alignment group " << g << " has " << groupBytes[g]
                    << " packed bytes, exceeding the " << soloAlignMemBudget << " byte memory budget" << endl;
        }
        SoloAlignFileWriter writer;
        ioCheck(writer.open(temporary, headerJson(P, RAchunk, readBarSum, refBytes)), temporary);
        uint64 nRead=0, nAlign=0, nBlock=0, largest=0;
        array<uint64,16> compressedBytes{};
        for (size_t first=0; first<groups.size();) {
            size_t end=first+1;
            uint64 batchBytes=groupBytes[first];
            while (end<groups.size() && batchBytes<=soloAlignMemBudget
                   && groupBytes[end]<=soloAlignMemBudget-batchBytes) batchBytes+=groupBytes[end++];
            vector<SoloAlignBlockCols> blocks(end-first);
            vector<array<string,16>> compressed(end-first);
            vector<uint8> nonempty(end-first, 0);
            // Load sequentially: SoloAlignTempFile has a seekable FILE shared by groups.
            vector<string> loaded(end-first);
            for (size_t g=first; g<end; ++g) {
                string &records=loaded[g-first];
                records.reserve(groupBytes[g]);
                for (uint32 bin=groups[g].first; bin<=groups[g].second; ++bin) {
                    for (const auto &entry:chunksByBin[bin]) {
                        auto file=entry.file;
                        const auto &chunk=*entry.chunk;
                        ioCheck(file->file.readAt(chunk.offset, chunk.size, data), file->fileName);
                        for (uint64 pos=0; pos<data.size();) {
                            const char *p=data.data()+pos;
                            const uint64 size=soloAlignRecordSize(p, data.size()-pos);
                            valid(size!=0, file->fileName);
                            const uint32 cb=get(p,4);
                            valid(cb<P.pSolo.cbWLsize && uint8(p[16])<=1
                                  && static_cast<uint64>(cb)*soloAlignBinsN/P.pSolo.cbWLsize==chunk.bin
                                  && get(p+8,4)<P.readFilesN, file->fileName);
                            const char *a=soloAlignDetail::alignments(p);
                            for (uint64 i=0; i<get(p+12,4); ++i, a=soloAlignDetail::next(a))
                                valid(get(a,4)<gen.nChrReal, file->fileName);
                            if (soloResolveCB(P.pSolo, readBarSum.cbReadCountExact, uint8(p[16]), &cb, NULL)>=0)
                                records.append(p, size);
                            pos+=size;
                        }
                    }
                }
                largest=max(largest, static_cast<uint64>(records.size()));
            }
            // Error reporting must not allocate or throw inside an OpenMP catch.
            vector<int> errors(P.runThreadN, 0);
            const auto encode=[&](size_t b, bool parallelSort) {
                string &records=loaded[b];
                vector<const char*> reads;
                for (uint64 pos=0; pos<records.size();) {
                    const char *p=records.data()+pos;
                    reads.push_back(p);
                    pos+=soloAlignRecordSize(p, records.size()-pos);
                }
                if (!reads.empty()) {
#if defined(__GLIBCXX__) && defined(_OPENMP)
                    if (parallelSort) __gnu_parallel::sort(reads.begin(), reads.end(), soloAlignRecordLess);
                    else
#else
                    (void)parallelSort;
#endif
                        std::sort(reads.begin(), reads.end(), soloAlignRecordLess);
                    soloAlignEncodeBlock(reads, P.readFilesN>1, refBytes, blocks[b]);
                    nonempty[b]=1;
                }
                string().swap(records);
            };
            if (loaded.size()==1) {
                omp_set_num_threads(P.runThreadN);
                encode(0, true);
            } else {
                const int nThreads=min(static_cast<int>(loaded.size()), P.runThreadN);
                #pragma omp parallel for num_threads(nThreads) schedule(dynamic)
                for (int64 b=0; b<static_cast<int64>(loaded.size()); ++b) {
                    const int t=omp_get_thread_num();
                    if (errors[t]) continue;
                    try {encode(b, false);}
                    catch (const overflow_error &) {errors[t]=1;}
                    catch (const bad_alloc &) {errors[t]=2;}
                    catch (...) {errors[t]=3;}
                }
                for (int error:errors) {
                    if (error) throw runtime_error(error==1 ? "32-bit column overflow" :
                                                   error==2 ? "sort/encode allocation failed" : "sort/encode failed");
                }
            }
            vector<ZSTD_CCtx*> contexts(P.runThreadN, NULL);
            for (auto &ctx:contexts) {ctx=ZSTD_createCCtx(); ioCheck(ctx!=NULL, output);}
            vector<vector<char>> scratch(P.runThreadN);
            #pragma omp parallel for num_threads(P.runThreadN) schedule(dynamic)
            for (int64 task=0; task<static_cast<int64>(blocks.size()*16); ++task) {
                const int t=omp_get_thread_num();
                const size_t b=task/16, c=task%16;
                if (!nonempty[b] || errors[t]!=0) continue;
                try {
                    if (!soloAlignZstd(blocks[b].raw[c], contexts[t], scratch[t], compressed[b][c]))
                        errors[t]=1;
                    string().swap(blocks[b].raw[c]);
                } catch (const bad_alloc &) {errors[t]=2;}
                catch (...) {errors[t]=3;}
            }
            for (auto ctx:contexts) ZSTD_freeCCtx(ctx);
            for (int error:errors)
                ioCheck(error==0, temporary+" (compression error "+to_string(error)+")");
            for (size_t b=0; b<blocks.size(); ++b) {
                if (!nonempty[b]) continue;
                ioCheck(writer.writeBlock(blocks[b], compressed[b]), output);
                nRead+=blocks[b].nRead; nAlign+=blocks[b].nAlign; ++nBlock;
                for (size_t c=0; c<16; ++c) {
                    compressedBytes[c]+=compressed[b][c].size();
                    string().swap(compressed[b][c]);
                }
            }
            first=end;
        }
        ioCheck(writer.close(), temporary);
        // finish() publishes the file (rename) only after a clean cleanup and Solo counting.
        for (auto file:files) {
            ioCheck(file->file.close(), file->fileName);
            if (P.outTmpKeep=="None") ioCheck(remove(file->fileName.c_str())==0, file->fileName);
        }
        if (P.outTmpKeep=="None")
            ioCheck(rmdir((P.outFileTmp+"soloAlignOut").c_str())==0, P.outFileTmp+"soloAlignOut");
        files.clear();
        ownedChunks.clear();
        resolved.reset();
        log << "Saved alignments: reads " << nRead << ", alignments " << nAlign
            << ", blocks " << nBlock << ", largest block bytes " << largest
            << ", temp bytes " << tempBytes << '\n';
        for (size_t c=0; c<16; ++c)
            log << "Saved alignments: column " << c << " compressed bytes " << compressedBytes[c] << '\n';
        log << "Saved alignments: time seconds " << steadySeconds()-started << endl;
    } catch (const SoloAlignOutError &e) {
        // Preserve failure even if allocating the diagnostic fails; nothing may escape this thread.
        errorCode=e.code;
        try {errorMessage=e.message;} catch (...) {}
    } catch (const exception &e) {
        errorCode=EXIT_CODE_BUG;
        try {errorMessage=string("BUG: cannot write saved alignments: ")+e.what();} catch (...) {}
    } catch (...) {
        errorCode=EXIT_CODE_BUG;
        try {errorMessage="BUG: cannot write saved alignments: unknown exception";} catch (...) {}
    }
}

void SoloAlignOut::finish()
{
    P.inOut->logMain << log.str() << flush;
    if (errorCode)
        exitWithError(errorMessage, cerr, P.inOut->logMain, errorCode, P);
    const string &output=P.pSolo.alignOut.fileName;
    const string temporary=output+".tmp";
    if (rename(temporary.c_str(), output.c_str())!=0)
        exitWithError("EXITING because of FATAL ERROR: saved-alignment I/O failed: "+temporary+" -> "+output,
                      cerr, P.inOut->logMain, EXIT_CODE_FILE_WRITE, P);
}
