#include "Solo.h"
#include "SoloAlignOut.h"
#include "TimeFunctions.h"
#include "streamFuns.h"
#include "ErrorWarning.h"
#include <thread>
#include <atomic>
#include <mutex>
#include <exception>

Solo::Solo(ReadAlignChunk **RAchunkIn, Parameters &Pin, Transcriptome &inTrans)
                       :  RAchunk(RAchunkIn), P(Pin), Trans(inTrans), pSolo(P.pSolo)
{
    if ( pSolo.type == 0 )
        return;
    
    readBarSum = new SoloReadBarcode(P);
    
    if ( pSolo.type == pSolo.SoloTypes::CB_samTagOut )
        return;

    soloFeat = new SoloFeature*[pSolo.nFeatures];
    for (uint32 ii=0; ii<pSolo.nFeatures; ii++)
        soloFeat[ii] = new SoloFeature(P, RAchunk, Trans, pSolo.features[ii], readBarSum, soloFeat);
};

///////////////////////////////////////////////////////////////////////////////////// post-mapping processing only
//overloaded: only soloCellFiltering
Solo::Solo(Parameters &Pin, Transcriptome &inTrans)
          :  P(Pin), Trans(inTrans), pSolo(P.pSolo)
{
    if ( P.runMode != "soloCellFiltering" )
        return; //passing through, return back to executing STAR
        
    time_t timeCurrent;

    time( &timeCurrent);
    *P.inOut->logStdOut << timeMonthDayTime(timeCurrent) << " ..... starting SoloCellFiltering" <<endl;
    
    soloFeat = new SoloFeature*[1];
    
    soloFeat[0] = new SoloFeature(P, NULL, Trans, -1, NULL, soloFeat);
    soloFeat[0]->loadRawMatrix();
    soloFeat[0]->cellFiltering();
    
    time( &timeCurrent);
    *P.inOut->logStdOut << timeMonthDayTime(timeCurrent) << " ..... finished successfully\n" <<flush;
    P.inOut->logMain  << "ALL DONE!\n" << flush;
    exit(0);
};


////////////////////////////////////////////////////////////////////////////////////
void Solo::processAndOutput()
{
    if (pSolo.type==0 )
        return;
    
    {//collect barcode statistics    
        if (pSolo.cbWLyes) {//now we can define WL and counts
            for (int ii=0; ii<P.runThreadN; ii++) {
                readBarSum->addCounts(*RAchunk[ii]->RA->soloRead->readBar);
                readBarSum->addStats(*RAchunk[ii]->RA->soloRead->readBar);
                delete RAchunk[ii]->RA->soloRead->readBar; //not needed anymore
            };
        };

        ofstream *statsStream = &ofstrOpen(P.outFileNamePrefix+pSolo.outFileNames[0]+"Barcodes.stats",ERROR_OUT, P);
        readBarSum->statsOut(*statsStream);
        statsStream->close();

        //pseudocounts
        if (pSolo.CBmatchWL.mm1_multi_pc) {
            for (uint32 ii=0; ii<pSolo.cbWLsize; ii++) {
                readBarSum->cbReadCountExact[ii]++;//add one to exact counts
            };
        };
    };
    
    if (pSolo.type==pSolo.SoloTypes::CB_samTagOut)
        return;

    unique_ptr<SoloAlignOut> alignOut;
    std::thread alignOutThread;
    if (pSolo.alignOut.yes) {
        // Grouped output requires CB_UMI_Simple with a whitelist: counting only reads readBarSum.
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... started writing saved alignments (in parallel with Solo counting)" << endl;
        P.inOut->logMain << timeMonthDayTime() << " ..... started writing saved alignments (in parallel with Solo counting)" << endl;
        alignOut=unique_ptr<SoloAlignOut>(new SoloAlignOut(P, RAchunk, *readBarSum));
        alignOut->prepare();
        alignOutThread=std::thread(&SoloAlignOut::write, alignOut.get());
    }

    try {//process all features
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... started Solo counting\n" <<flush;
        P.inOut->logMain    << timeMonthDayTime() << " ..... started Solo counting\n" <<flush;

        if (pSolo.featuresThreadN>1 && featuresParallelYes()) {
            countFeaturesParallel();
        } else {
            for (uint32 ii=0; ii<pSolo.nFeatures; ii++) {
                soloFeat[ii]->processRecords();
                //if (!pSolo.readInfoYes[soloFeat[ii]->featureType]) {
                //    delete soloFeat[ii];
                //};
            };
        };

        *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished Solo counting\n" <<flush;
        P.inOut->logMain    << timeMonthDayTime() << " ..... finished Solo counting\n" <<flush;
    } catch (...) {
        if (alignOutThread.joinable()) alignOutThread.join();
        throw;
    }
    if (alignOutThread.joinable()) {
        alignOutThread.join();
        alignOut->finish();
        *P.inOut->logStdOut << timeMonthDayTime() << " ..... finished writing saved alignments" << endl;
        P.inOut->logMain << timeMonthDayTime() << " ..... finished writing saved alignments" << endl;
    }
};

bool Solo::featuresParallelYes()
{//the features are counted at the same time only in the tested configuration; otherwise one after another
    string reason;
    uint32 nPar=0; //number of features that can be counted at the same time
    if (pSolo.type != pSolo.SoloTypes::CB_UMI_Simple) {
        reason="this requires --soloType CB_UMI_Simple";
    } else if (!pSolo.cbWLyes) {
        reason="this requires a cell barcode whitelist";
    } else if (std::adjacent_find(pSolo.features.begin(), pSolo.features.end())!=pSolo.features.end()) {
        reason="each feature must be requested only once";
    } else if (pSolo.featureYes[SoloFeatureTypes::Velocyto] && !pSolo.featureYes[SoloFeatureTypes::Gene]) {
        reason="Velocyto requires Gene";
    } else {
        for (uint32 ii=0; ii<pSolo.nFeatures && reason.empty(); ii++) {
            switch (pSolo.features[ii]) {
                case SoloFeatureTypes::Gene:
                case SoloFeatureTypes::GeneFull:
                case SoloFeatureTypes::GeneFull_ExonOverIntron:
                case SoloFeatureTypes::GeneFull_Ex50pAS:
                    ++nPar;
                    break;
                case SoloFeatureTypes::Velocyto:
                    break;
                default:
                    reason="this allows only --soloFeatures Gene GeneFull GeneFull_ExonOverIntron GeneFull_Ex50pAS Velocyto, not " + SoloFeatureTypes::Names[pSolo.features[ii]];
            };
        };
        if (reason.empty() && nPar<2)
            reason="fewer than 2 features can be counted at the same time";
    };
    if (!reason.empty())
        P.inOut->logMain << "--soloFeaturesThreadN " << pSolo.featuresThreadN << ": the features are counted one after another: " << reason << endl;
    return reason.empty();
};

void Solo::countFeaturesParallel()
{//phase 1: all features except Velocyto, counted at the same time by up to --soloFeaturesThreadN threads; phase 2: Velocyto, which reads Gene's readInfo and filtered cells
    vector<uint32> featPar; //features counted at the same time, in feature order
    int32 iVelo=-1;
    for (uint32 ii=0; ii<pSolo.nFeatures; ii++) {
        if (pSolo.features[ii]==SoloFeatureTypes::Velocyto) {
            iVelo=(int32)ii;
        } else {
            featPar.push_back(ii);
        };
    };
    uint32 nThreads=min((uint32)pSolo.featuresThreadN, (uint32)featPar.size());
    P.inOut->logMain << timeMonthDayTime() << " ... Solo: counting " << featPar.size() << " features at the same time with " << nThreads << " threads" << endl;

    std::atomic<uint32> nextFeat(0);
    std::atomic<bool> featStop(false);
    std::mutex logMutex;
    vector<std::exception_ptr> featError(pSolo.nFeatures);
    for (auto ii : featPar)
        soloFeat[ii]->logOut=&soloFeat[ii]->logBuffer;

    auto countFeatures=[&]() {//each thread takes the next feature until none is left
        g_exitWithErrorThrows=true;
        for (uint32 jj=nextFeat++; jj<featPar.size() && !featStop; jj=nextFeat++) {
            SoloFeature &soFe=*soloFeat[featPar[jj]];
            try {
                soFe.processRecords();
                soFe.logBuffer << timeMonthDayTime() << " ... Finished Solo post-map for " << SoloFeatureTypes::Names[soFe.featureType] << endl;
            } catch (...) {
                featError[featPar[jj]]=std::current_exception();
                featStop=true;
            };
            try {
                std::lock_guard<std::mutex> logLock(logMutex);
                P.inOut->logMain << soFe.logBuffer.str() << flush; //one block per feature, written when it ends
                soFe.logBuffer.str("");
            } catch (...) {
                if (!featError[featPar[jj]])
                    featError[featPar[jj]]=std::current_exception();
                featStop=true;
            };
        };
        g_exitWithErrorThrows=false;
    };

    vector<std::thread> threads;
    try {
        for (uint32 it=1; it<nThreads; it++)
            threads.emplace_back(countFeatures);
    } catch (...) {//a thread did not start: the threads that started, and this one, count all features
    };
    countFeatures(); //this thread counts features too
    for (auto &th : threads)
        th.join();

    for (auto ii : featPar)
        soloFeat[ii]->logOut=&P.inOut->logMain;
    for (auto &err : featError) {//the first error in feature order, reported on this thread
        if (!err)
            continue;
        try {
            std::rethrow_exception(err);
        } catch (const ExitWithErrorException &fatal) {
            exitWithError(fatal.message, std::cerr, P.inOut->logMain, fatal.errorInt, P);
        };//other exceptions propagate to the caller, as before
    };

    if (iVelo>=0) {//phase 2 on this thread, logging directly
        soloFeat[iVelo]->freeMapsThreadYes=true;
        try {
            soloFeat[iVelo]->processRecords();
        } catch (...) {
            if (soloFeat[iVelo]->freeMapsThread.joinable())
                soloFeat[iVelo]->freeMapsThread.join();
            throw;
        };
        P.inOut->logMain << timeMonthDayTime() << " ... Finished Solo post-map for " << SoloFeatureTypes::Names[SoloFeatureTypes::Velocyto] << endl;
    };
};
