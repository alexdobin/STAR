#ifndef CODE_ErrorWarning
#define CODE_ErrorWarning

#include "IncludeDefine.h"
#include "Parameters.h"

extern thread_local bool g_exitWithErrorThrows; //true on threads that report fatal errors by throwing ExitWithErrorException instead of exiting
struct ExitWithErrorException {//fatal error of a thread with g_exitWithErrorThrows; the thread that catches it calls exitWithError
    string message;
    int errorInt;
};

void exitWithError(string messageOut, ostream &streamOut1, ostream &streamOut2, int errorInt, Parameters &P);
void warningMessage(string messageOut, ostream &streamOut1, ostream &streamOut2, Parameters &P);
#endif
