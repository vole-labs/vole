// Two-party check of the base sVOLE implementations: BaseSvoleFp
// (base_svole.h) and the leftover-hash BaseSvoleLhlFp (base_svole_lhl.h),
// side by side for every field.
//
//   honest    both classes, both receiver overloads (caller's values and
//             values drawn inside), a chosen Delta: every output satisfies
//             MAC = key + x * Delta for that Delta  -> both print "round passed"
//   splitx    LHL, BOB feeds a different x_0 to the second COPE instance
//             -> ALICE: "base sVOLE (LHL) check fails"
//   z         LHL, BOB sends Z + 1             -> ALICE: "base sVOLE (LHL) check fails"
//   noncanon  LHL, BOB sends a non-canonical X (prime fields)
//             -> ALICE: "non-canonical reply"
//
// The f2 instance uses F2kKey (GF(2^128) keys, Delta with LSB 1) with values
// in {0, 1}, as VoleTriple does for Ferret's correlated OT.
//
// usage: test_base_svole <party> <port> <mode> [field]
//        field in {fp61, fp107, p128, p192, p25519, p256, f2k, f2}
#include "emp-tool/emp-tool.h"
#include "vole/base_svole.h"
#include "vole/base_svole_lhl.h"
#include "test.h"
#include <string>
#include <vector>

using namespace emp;

int party, port;

template <typename FP>
struct TestPair {  // (MAC, value), the only FPS member the base sVOLE uses
  FP mac, val;
  void setLowHigh(const FP &lo, const FP &hi) { mac = lo; val = hi; }
};

// ALICE sends Delta and the keys; BOB checks MAC = key + x * Delta.
template <typename FP>
static bool verify(NetIO *io, FP Delta, const std::vector<FP> &key, const std::vector<TestPair<FP>> &share) {
  std::size_t n = party == ALICE ? key.size() : share.size();
  if (party == ALICE) {
    io->send_data(&Delta, sizeof(FP));
    io->send_data(key.data(), n * sizeof(FP));
    io->flush();
    return true;
  }
  std::vector<FP> k(n);
  io->recv_data(&Delta, sizeof(FP));
  io->recv_data(k.data(), n * sizeof(FP));
  for (std::size_t i = 0; i < n; ++i) {
    FP rhs = k[i] + share[i].val * Delta;
    if (!(share[i].mac == rhs)) return false;
  }
  return true;
}

template <typename Svole, typename FP>
static void round(NetIO *io, FP Delta, std::size_t n, bool bits, bool own_values, int cheat, const char *what) {
  if (party == ALICE) {
    Svole sv(party, io, Delta);
    std::vector<FP> key(n);
    sv.compute_send64(key.data(), n);
    verify<FP>(io, Delta, key, {});
  } else {
    Svole sv(party, io);
    if constexpr (requires { sv.test_cheat; }) sv.test_cheat = cheat;
    std::vector<TestPair<FP>> share(n);
    if (own_values) {
      sv.template compute_recv64<TestPair<FP>>(share.data(), n);
    } else {
      PRG prg;
      std::vector<FP> x(n + 1);
      for (std::size_t i = 0; i < n; ++i) {
        if (bits) { uint8_t r; prg.random_data_unaligned(&r, 1); x[i] = FP((uint64_t)(r & 1)); }
        else x[i].rand(prg);
      }
      x[n].rand(prg);
      sv.template compute_recv64<TestPair<FP>>(share.data(), x.data(), n);
    }
    if (!verify<FP>(io, Delta, {}, share)) error((std::string(what) + ": MAC != key + x * Delta").c_str());
  }
  printf("  ok  : %s (n = %zu)\n", what, n);
  fflush(stdout);
}

template <typename FP>
static void run(NetIO *io, const std::string &mode, const char *tag, bool bits) {
  using Lhl = BaseSvoleLhlFp<NetIO, FP>;
  PRG prg;
  FP Delta;
  Delta.rand(prg);
  restrict_delta(Delta);
  printf("[%s] L = %d\n", tag, Lhl::L);
  if (mode == "honest") {
    round<BaseSvoleFp<NetIO, FP>, FP>(io, Delta, 1000, bits, false, 0, "BaseSvoleFp, caller's values");
    round<Lhl, FP>(io, Delta, 1000, bits, false, 0, "BaseSvoleLhlFp, caller's values");
    round<Lhl, FP>(io, Delta, 1, bits, false, 0, "BaseSvoleLhlFp, one output");
    if (!bits) round<Lhl, FP>(io, Delta, 1000, bits, true, 0, "BaseSvoleLhlFp, values drawn inside");
  } else {
    int cheat = mode == "splitx" ? Lhl::kCheatSplitX : mode == "z" ? Lhl::kCheatZ : Lhl::kCheatNonCanonical;
    round<Lhl, FP>(io, Delta, 1000, bits, false, cheat, "BaseSvoleLhlFp, cheating receiver");
  }
  printf("[%s] round passed\n", tag);
  fflush(stdout);
}

int main(int argc, char **argv) {
  parse_party_and_port(argv, &party, &port);
  std::string mode = argc > 3 ? argv[3] : "honest";
  std::string field = argc > 4 ? argv[4] : "fp61";
  if (mode != "honest" && mode != "splitx" && mode != "z" && mode != "noncanon")
    error("unknown mode: honest | splitx | z | noncanon");
  NetIO *io = new NetIO(party == ALICE ? nullptr : "127.0.0.1", port, true);
  if (field == "fp61") run<FP61>(io, mode, "fp61", false);
  else if (field == "fp107") run<FP107>(io, mode, "fp107", false);
  else if (field == "p128") run<FP128>(io, mode, "p128", false);
  else if (field == "p192") run<FP192>(io, mode, "p192", false);
  else if (field == "p25519") run<FP25519>(io, mode, "p25519", false);
  else if (field == "p256") run<FPP256>(io, mode, "p256", false);
  else if (field == "f2k") run<FP2x128>(io, mode, "f2k", false);
  else if (field == "f2") run<F2kKey>(io, mode, "f2", true);
  else error("unknown field: fp61 | fp107 | p128 | p192 | p25519 | p256 | f2k | f2");
  delete io;
  return 0;
}
