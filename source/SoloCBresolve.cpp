#include <cmath>
#include "SoloCBresolve.h"

int64 soloResolveCB(const ParametersSolo &pSolo, const vector<uint32> &cbReadCountTotal,
                    int32 cbMatch, const uint32 *cbInd, const char *cbQual)
{
    if (cbMatch<=1) {//single match
        uint32 cb=cbInd[0];
        if ( pSolo.CBmatchWL.oneExact && cbMatch==1 && cbReadCountTotal[cb]==0 ) //single 1MM match, no exact matches to this CB
            return -1;
        return (int64) cb;
    };

    //multiple matches: choose the candidate with the highest posterior probability
    #ifdef MATCH_CellRanger
    double ptot=0.0, pmax=0.0, pin;
    #else
    float ptot=0.0, pmax=0.0, pin;
    #endif

    int64 cb=-1;
    for (uint32 ii=0; ii<(uint32)cbMatch; ii++) {
        uint32 cbin=cbInd[ii];
        char  qin=cbQual[ii];
        if (cbReadCountTotal[cbin]>0) {//otherwise this cbin does not work
            qin -= pSolo.QSbase;
            qin = qin < pSolo.QSmax ? qin : pSolo.QSmax;
            pin=cbReadCountTotal[cbin]*std::pow(10.0,-qin/10.0);
            ptot+=pin;
            if (pin>pmax) {
                cb=cbin;
                pmax=pin;
            };
        };
    };

    if (ptot>0.0 && pmax>=pSolo.cbMinP*ptot)
        return cb;

    return -1;
};
