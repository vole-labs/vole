#ifndef VOLE_TEST_BASE_SVOLE_CHOICE_H__
#define VOLE_TEST_BASE_SVOLE_CHOICE_H__
// Base sVOLE for the test drivers and benches, chosen per run: the environment
// variable VOLE_BASE_SVOLE=lhl instantiates the VOLE objects with
// BaseSvoleLhlFp (vole/base_svole_lhl.h), anything else with the default
// BaseSvoleFp. The library itself takes the choice per object (the BaseSvole
// template parameter of VoleTriple, CVoleFp, ...).
#include "vole/base_svole.h"
#include "vole/base_svole_lhl.h"
#include <cstdlib>
#include <cstdio>
#include <cstring>

inline bool base_svole_lhl() {
  const char *e = std::getenv("VOLE_BASE_SVOLE");
  bool lhl = e != nullptr && std::strcmp(e, "lhl") == 0;
  static bool said = false;
  if (!said) { std::fprintf(stderr, "[base sVOLE: %s]\n", lhl ? "BaseSvoleLhlFp" : "BaseSvoleFp"); said = true; }
  return lhl;
}

// f.template operator()<B>() with B the chosen base sVOLE. The leftover-hash
// variant needs a field, so asking for it over Z_{2^k} aborts.
template <typename FP, typename F>
void with_base_svole(F &&f) {
  if (base_svole_lhl()) {
    if constexpr (field_traits<FP>::is_ring)
      emp::error("VOLE_BASE_SVOLE=lhl: no leftover-hash base sVOLE over Z_{2^k}");
    else
      f.template operator()<BaseSvoleLhlFp>();
  } else {
    f.template operator()<BaseSvoleFp>();
  }
}
#endif  // VOLE_TEST_BASE_SVOLE_CHOICE_H__
