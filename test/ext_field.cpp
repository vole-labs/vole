// Local (no network) checks of the extension fields E = F[Y]/(g) used by the
// leftover-hash base sVOLE (vole/base_svole_lhl.h):
//  1) degree L = ceil(2 rho / log|F|) + 1 (rho = 40) per field;
//  2) ring identities on random elements (commutative, associative,
//     distributive, scale = multiplication by an element of F);
//  3) Y^L reduces to the modulus: Y^(L-1) * Y = c1 Y + c0;
//  4) GF(2^128): g = Y^2 + Y + c is irreducible iff Tr(c) = 1, so the trace
//     of c is computed here; the prime-field constants are non-residues /
//     non-cubes (Euler's criterion, see the header) and random products of
//     nonzero elements are checked to be nonzero.
//
// usage: test_ext_field
#include "emp-tool/emp-tool.h"
#include "vole/base_svole_lhl.h"

using namespace emp;

static int failures = 0;
#define CHECK(cond, msg)                                                   \
  do {                                                                     \
    if (!(cond)) { printf("  FAIL: %s\n", msg); ++failures; }              \
    else         { printf("  ok  : %s\n", msg); }                          \
  } while (0)

template <typename F>
static void run(const char *name, int want_L) {
  using E = ExtElt<F>;
  constexpr int L = E::L;
  printf("[%s] L = %d\n", name, L);
  CHECK(L == want_L, "extension degree");
  PRG prg;
  bool ring = true, scale = true, nz = true;
  E zero;
  for (int t = 0; t < 2000; ++t) {
    E a, b, c;
    a.rand(prg); b.rand(prg); c.rand(prg);
    if (a * b != b * a) ring = false;
    if ((a * b) * c != a * (b * c)) ring = false;
    if (a * (b + c) != a * b + a * c) ring = false;
    F s; s.rand(prg);
    E se; se.c[0] = s;
    if (a.scale(s) != a * se) scale = false;
    if (a != zero && b != zero && a * b == zero) nz = false;
  }
  E top = E::unit(L - 1) * E::unit(1), mod;
  mod.c[0] = lhl_ext<F>::c0();
  if (L > 1) mod.c[1] = mod.c[1] + lhl_ext<F>::c1();
  CHECK(ring, "commutative, associative, distributive");
  CHECK(scale, "scale(s) == multiplication by s in F");
  CHECK(top == mod, "Y^L == c1 Y + c0");
  CHECK(nz, "no zero divisors among random products");
}

int main() {
  run<FP61>("fp61", 3);
  run<FP107>("fp107", 2);
  run<FP128>("p128", 2);
  run<FP192>("p192", 2);
  run<FP25519>("p25519", 2);
  run<FPP256>("p256", 2);
  run<FP2x128>("f2k", 2);
  run<F2kKey>("f2", 2);

  // Tr(c) = sum_{i < 128} c^(2^i) must be 1 for Y^2 + Y + c to be irreducible.
  FP2x128 c = lhl_ext<FP2x128>::c0(), t = c, tr = c;
  for (int i = 1; i < 128; ++i) { t = t * t; tr = tr + t; }
  CHECK(tr == FP2x128((uint64_t)1), "GF(2^128): Tr(c) = 1, so Y^2 + Y + c is irreducible");

  if (failures) { printf("%d check(s) FAILED\n", failures); return 1; }
  printf("all extension-field checks passed\n");
  return 0;
}
