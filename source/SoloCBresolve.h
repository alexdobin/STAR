#ifndef H_SoloCBresolve
#define H_SoloCBresolve

#include "IncludeDefine.h"
#include "ParametersSolo.h"

// Solo's rule that turns a read's whitelist matches into one corrected cell barcode.
// Used by SoloReadFeature::inputRecords and by the saved-alignment writer (--soloOutAlign).
//   cbMatch: 0 = exact match, 1 = one match with 1 mismatch, >=2 = number of 1-mismatch (or N-base) candidates
//   cbInd:   candidate whitelist indices, max(cbMatch,1) of them
//   cbQual:  the candidates' quality characters, used only when cbMatch>=2
//   cbReadCountTotal: exact-match read counts per whitelist barcode (with pseudocounts if requested)
// Returns the whitelist index, or -1 if Solo rejects the read. Whitelist case only (pSolo.cbWLyes).
int64 soloResolveCB(const ParametersSolo &pSolo, const vector<uint32> &cbReadCountTotal,
                    int32 cbMatch, const uint32 *cbInd, const char *cbQual);

#endif
