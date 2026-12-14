#ifndef BASE_SVOLE_LHL_H__
#define BASE_SVOLE_LHL_H__

// Base sVOLE without selective-failure leakage on Delta (Wolverine,
// ePrint 2020/925, Fig. 5 "full protocol"; Appendix B.2). Drop-in alternative
// to BaseSvoleFp (base_svole.h): same constructors and compute_send64 /
// compute_recv64. Chosen per object through the BaseSvole template parameter
// of VoleTriple, CVoleFp and the classes built on them, e.g.
//   VoleTriple<NetIO, FP61, FP61x2, BaseSvoleLhlFp> vt(...);
// (default BaseSvoleFp).
//
// BaseSvoleFp runs one COPE and one random-linear-combination check. A
// malicious receiver can make that check pass or fail depending on a guess
// "Delta in S" (selective failure), so Delta leaks log(|F|/|S|) bits when the
// check passes. This class removes the leak:
//
//   1. Sub-protocol over E = F[Y]/(g), [E:F] = L (lhl_ext<F>). ALICE samples
//      Delta_0..Delta_{L-1} in F, i.e. a key D = sum_j Delta_j Y^j in E. Since
//      the receiver's inputs x lie in F, COPE over E is L COPE instances (one
//      per component, each its own base OTs) fed the same x; the outputs are
//      W_i = V_i + D * x_i in E.
//   2. Check over E: chi_i in E independent uniform (PRG from a seed ALICE
//      sends after every COPE correction has arrived), L uniform masks
//      a_h in F; BOB sends X = sum chi_i x_i + sum a_h Y^h and
//      Z = sum chi_i W_i + sum W_{size+h} Y^h; ALICE checks Z = Y + D * X.
//      One X for all L components is what forces the same x into every COPE
//      instance. At most a guess on D leaks (selective failure).
//   3. Leftover hash lemma: after the check ALICE samples alpha_j in F and
//      sets Gamma = sum alpha_j Delta_j, keys s_i = sum alpha_j V_i[j]; BOB
//      sets t_i = sum alpha_j W_i[j] = s_i + Gamma x_i. h_alpha(D) = <alpha, D>
//      is a universal hash F^L -> F, so Gamma is 2^-rho-close to uniform given
//      the receiver's view, whatever it guessed: a guess that passes with
//      probability 2^-c leaves H_inf(D) >= L log|F| - c, so
//      Pr[pass] * SD <= 2^-c * 2^-((L log|F| - c - log|F|) / 2)
//                    <= 2^-((L - 1) log|F|) / 2 <= 2^-rho
//      for L = ceil(2 rho / log|F|) + 1 (rho = 40). alpha must be fixed after
//      the check (otherwise the guess could target Gamma itself), so it is
//      sent only after (X, Z) has been verified.
//   4. Chosen Delta: the callers fix Delta (BaseSvoleFp(party, io, Delta); the
//      n-party protocols reuse one Delta across peers). ALICE sends
//      d = Delta - Gamma with alpha and BOB outputs t_i + d x_i = s_i + Delta x_i.
//      d is Delta masked by the near-uniform Gamma, so it reveals nothing about
//      Delta, and independent runs give independent masks; a malicious ALICE
//      choosing d only chooses its own Delta, which it may do anyway.
//
// Fields only: over Z_{2^k} the inner product is not a universal hash (zero
// divisors), so the ring keeps BaseSvoleFp (lhl_ext<Z2k64> is undefined).
//
// Receiver values: compute_recv64(share, x, size) uses x[0..size) and, unlike
// BaseSvoleFp, ignores x[size]: the L check masks are drawn here from a fresh
// PRG, so they are uniform field elements even when the caller's values are
// bits (f2) or reproducible from a programming seed (cvole).

#include "emp-tool/emp-tool.h"
#include "vole/cope.h"
#include "vole/fields/field_config.h"
#include <cstring>
#include <type_traits>
#include <vector>

// ---------------------------------------------------------------------------
// Extension E = F[Y]/(Y^L - c1 Y - c0) per field. L = ceil(2 rho / log|F|) + 1
// with rho = 40 (log|F| taken as PR_bit_len - 1). The moduli are irreducible:
//   L = 2 over a prime field: Y^2 - c, c a quadratic non-residue;
//   L = 3 over F_{2^61-1}: Y^3 - c, c a non-cube (p = 1 mod 3);
//   GF(2^128): Y^2 + Y + c (= Y^2 - Y - c in char 2), irreducible iff
//              Tr(c) = 1; c = X^127 (test_ext_field checks the trace).
// Each prime-field c is the smallest c >= 2 with c^((p-1)/L) != 1 mod p
// (Euler's criterion), checked with Python big integers.
// ---------------------------------------------------------------------------
constexpr int kLhlRho = 40;
template <typename F> constexpr int lhl_ell() {
  constexpr int b = (int)F::PR_bit_len - 1;
  return (2 * kLhlRho + b - 1) / b + 1;
}

template <typename F> struct lhl_ext;  // undefined: rings / unknown types do not compile

#define VOLE_LHL_PRIME_EXT(T, L, C)                                           \
  template <> struct lhl_ext<T> {                                             \
    static constexpr int ell = L;                                             \
    static constexpr bool has_c1 = false;                                     \
    static T c0() { return T((uint64_t)C); }                                  \
    static T c1() { return T((uint64_t)0); }                                  \
  };
VOLE_LHL_PRIME_EXT(FP61, 3, 5)       // 5 is not a cube mod 2^61 - 1
VOLE_LHL_PRIME_EXT(FP107, 2, 3)
VOLE_LHL_PRIME_EXT(FP128, 2, 5)
VOLE_LHL_PRIME_EXT(FP192, 2, 11)
VOLE_LHL_PRIME_EXT(FP25519, 2, 2)
VOLE_LHL_PRIME_EXT(FPP256, 2, 3)
#undef VOLE_LHL_PRIME_EXT

template <typename T> struct lhl_ext_gf2k {
  static constexpr int ell = 2;
  static constexpr bool has_c1 = true;
  static T c0() { return T(((FP2x128::u128)1) << 127, false); }  // Tr(X^127) = 1
  static T c1() { return T((uint64_t)1); }
};
template <> struct lhl_ext<FP2x128> : lhl_ext_gf2k<FP2x128> {};
template <> struct lhl_ext<F2kKey> : lhl_ext_gf2k<F2kKey> {};

// Element of E: coefficients c[0..L) of 1, Y, ..., Y^(L-1).
template <typename F>
struct ExtElt {
  static constexpr int L = lhl_ext<F>::ell;
  F c[L];

  ExtElt() { for (auto &e : c) e.setZero(); }
  static ExtElt unit(int h) {  // Y^h
    ExtElt r;
    r.c[h] = F((uint64_t)1);
    return r;
  }
  template <typename PRNG> void rand(PRNG &prg) { for (auto &e : c) e.rand(prg); }

  ExtElt operator+(const ExtElt &b) const {
    ExtElt r;
    for (int j = 0; j < L; ++j) r.c[j] = c[j] + b.c[j];
    return r;
  }
  ExtElt scale(const F &s) const {  // by an element of the base field
    ExtElt r;
    for (int j = 0; j < L; ++j) r.c[j] = c[j] * s;
    return r;
  }
  ExtElt operator*(const ExtElt &b) const {
    F p[2 * L - 1];
    for (auto &e : p) e.setZero();
    for (int i = 0; i < L; ++i)
      for (int j = 0; j < L; ++j) p[i + j] = p[i + j] + c[i] * b.c[j];
    // Y^L = c1 Y + c0, applied from the top degree down.
    const F c0 = lhl_ext<F>::c0();
    for (int k = 2 * L - 2; k >= L; --k) {
      p[k - L] = p[k - L] + p[k] * c0;
      if constexpr (lhl_ext<F>::has_c1) p[k - L + 1] = p[k - L + 1] + p[k] * lhl_ext<F>::c1();
    }
    ExtElt r;
    for (int j = 0; j < L; ++j) r.c[j] = p[j];
    return r;
  }
  bool operator==(const ExtElt &b) const {
    for (int j = 0; j < L; ++j)
      if (!(c[j] == b.c[j])) return false;
    return true;
  }
  bool operator!=(const ExtElt &b) const { return !(*this == b); }
};

// ---------------------------------------------------------------------------
template <typename IO, typename FP>
class BaseSvoleLhlFp {
  static_assert(!field_traits<FP>::is_ring,
                "BaseSvoleLhlFp needs a field: the leftover-hash step does not apply over Z_{2^k}");
  static_assert(lhl_ext<FP>::ell == lhl_ell<FP>(), "extension degree must match rho = 40");
  static_assert(FP::PR_num_pack == 1, "packed fields are not supported");

public:
  static constexpr int L = lhl_ext<FP>::ell;
  using E = ExtElt<FP>;

  int party;
  IO *io;
  CopeFp<IO, FP> *cope[L];
  FP Delta;
  PRG prg;

  // Test hooks (test_base_svole): deviations by the receiver.
  int test_cheat = 0;
  static constexpr int kCheatSplitX = 1;       // feeds x_0 + 1 to the second COPE instance
  static constexpr int kCheatZ = 2;            // sends Z + 1
  static constexpr int kCheatNonCanonical = 3; // sends a non-canonical X (prime fields)

  // SENDER (holds Delta)
  BaseSvoleLhlFp(int party, IO *io, FP Delta) : party(party), io(io), Delta(Delta) {
    for (int j = 0; j < L; ++j) {
      Dj[j].rand(prg);
      cope[j] = new CopeFp<IO, FP>(party, io);
      cope[j]->initialize(Dj[j], FP::slot_stride_bits);
    }
  }

  // RECEIVER
  BaseSvoleLhlFp(int party, IO *io) : party(party), io(io) {
    for (int j = 0; j < L; ++j) {
      cope[j] = new CopeFp<IO, FP>(party, io);
      cope[j]->initialize(FP::slot_stride_bits);
    }
  }

  ~BaseSvoleLhlFp() { for (auto *c : cope) delete c; }

  // sender: share[i] = key with MAC = key + Delta * x
  void compute_send64(FP *share, std::size_t size) {
    const std::size_t n = size + L;
    std::vector<FP> v(L * n);
    for (int j = 0; j < L; ++j) cope[j]->extend64(v.data() + j * n, n, FP::slot_stride_bits, 1);
    sender_check(v.data(), size, n);

    // Leftover hash: alpha fixed only now, after the check.
    FP msg[L + 1];
    FP Gamma;
    Gamma.setZero();
    for (int j = 0; j < L; ++j) {
      msg[j].rand(prg);
      Gamma = Gamma + msg[j] * Dj[j];
    }
    msg[L] = Delta - Gamma;  // d: shifts the uniform Gamma to the caller's Delta
    io->send_data(msg, sizeof(msg));
    io->flush();

    for (std::size_t i = 0; i < size; ++i) {
      FP s = msg[0] * v[i];
      for (int j = 1; j < L; ++j) s = s + msg[j] * v[j * n + i];
      share[i] = s;
    }
  }

  // recver: share[i] = (MAC, x[i]); x[size] is not used (see the header)
  template <typename FPS>
  void compute_recv64(FPS *share, FP *x, std::size_t size) {
    const std::size_t n = size + L;
    std::vector<FP> xx(n);
    for (std::size_t i = 0; i < size; ++i) xx[i] = x[i];
    for (int h = 0; h < L; ++h) xx[size + h].rand(prg);

    std::vector<FP> w(L * n);
    for (int j = 0; j < L; ++j) {
      if (j == 1 && test_cheat == kCheatSplitX) {
        std::vector<FP> bad(xx);
        bad[0] = bad[0] + FP((uint64_t)1);
        cope[j]->extend64(w.data() + j * n, bad.data(), n, FP::slot_stride_bits, 1);
      } else {
        cope[j]->extend64(w.data() + j * n, xx.data(), n, FP::slot_stride_bits, 1);
      }
    }
    recver_check(w.data(), xx.data(), size, n);

    FP msg[L + 1];
    io->recv_data(msg, sizeof(msg));
    require_canonical(msg, L + 1, "base sVOLE (LHL): non-canonical alpha / shift from the sender");
    for (std::size_t i = 0; i < size; ++i) {
      FP t = msg[L] * x[i];
      for (int j = 0; j < L; ++j) t = t + msg[j] * w[j * n + i];
      share[i].setLowHigh(t, x[i]);
    }
  }

  // recver, values drawn here (uniform field elements)
  template <typename FPS>
  void compute_recv64(FPS *share, std::size_t size) {
    std::vector<FP> x(size + 1);
    for (auto &e : x) e.rand(prg);
    compute_recv64(share, x.data(), size);
  }

private:
  FP Dj[L];

  void sender_check(const FP *v, std::size_t size, std::size_t n) {
    block seed;
    prg.random_block(&seed, 1);
    io->send_block(&seed, 1);
    io->flush();
    PRG cprg(&seed);

    E y;
    for (std::size_t i = 0; i < size; ++i) {
      E chi, Vi;
      chi.rand(cprg);
      for (int j = 0; j < L; ++j) Vi.c[j] = v[j * n + i];
      y = y + chi * Vi;
    }
    for (int h = 0; h < L; ++h) {
      E Bh;
      for (int j = 0; j < L; ++j) Bh.c[j] = v[j * n + size + h];
      y = y + Bh * E::unit(h);
    }

    FP xz[2 * L];
    io->recv_data(xz, sizeof(xz));
    require_canonical(xz, 2 * L, "base sVOLE (LHL) check: non-canonical reply from the receiver");
    E X, Z, D;
    for (int j = 0; j < L; ++j) {
      X.c[j] = xz[j];
      Z.c[j] = xz[L + j];
      D.c[j] = Dj[j];
    }
    if (Z != y + D * X) error("base sVOLE (LHL) check fails");
  }

  void recver_check(const FP *w, const FP *xx, std::size_t size, std::size_t n) {
    block seed;
    io->recv_block(&seed, 1);
    PRG cprg(&seed);

    E X, Z;
    for (std::size_t i = 0; i < size; ++i) {
      E chi, Wi;
      chi.rand(cprg);
      for (int j = 0; j < L; ++j) Wi.c[j] = w[j * n + i];
      X = X + chi.scale(xx[i]);
      Z = Z + chi * Wi;
    }
    for (int h = 0; h < L; ++h) {
      E Ch;
      for (int j = 0; j < L; ++j) Ch.c[j] = w[j * n + size + h];
      X.c[h] = X.c[h] + xx[size + h];
      Z = Z + Ch * E::unit(h);
    }
    if (test_cheat == kCheatZ) Z.c[0] = Z.c[0] + FP((uint64_t)1);

    FP xz[2 * L];
    for (int j = 0; j < L; ++j) {
      xz[j] = X.c[j];
      xz[L + j] = Z.c[j];
    }
    if (test_cheat == kCheatNonCanonical) {
      if constexpr (std::is_integral_v<decltype(xz[0].val)>)
        xz[0].val += (decltype(xz[0].val))FP::PR;
      else
        std::memset(&xz[0].val, 0xff, sizeof(xz[0].val));
    }
    io->send_data(xz, sizeof(xz));
    io->flush();
  }
};

#endif  // BASE_SVOLE_LHL_H__
