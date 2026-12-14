// Per-object base sVOLE choice: one process holds VOLE objects built on both
// base sVOLEs at once, on the same connection, one after the other and then
// interleaved:
//   VoleTriple<NetIO, FP61,  FP61x2,  BaseSvoleFp>     (default)
//   VoleTriple<NetIO, FP61,  FP61x2,  BaseSvoleLhlFp>
//   VoleTriple<NetIO, FP128, FP128x2, BaseSvoleLhlFp>
//   VoleTriple<NetIO, Z2k64, Z2k64x2>                  (ring: default only)
// Each object runs setup and one extend; check_triple verifies
// MAC = key + value * Delta for the bootstrap and the extend output.
//
// usage: test_vole_mixed <party> <port>
#include "emp-tool/emp-tool.h"
#include "vole/vole-fp.h"
#include "vole/fields/field_config.h"
#include "test.h"

using namespace emp;

const static int threads = 1;
int party, port;

template <typename FP, typename FPS, template <typename, typename> class B>
struct Run {
  VoleTriple<NetIO, FP, FPS, B> vt;
  FP Delta;
  Run(NetIO **ios) : vt(party, threads, ios, ferret_b9) {}

  void setup(NetIO **ios, const char *tag) {
    PRG prg;
    if (party == ALICE) {
      Delta.rand(prg);
      restrict_delta(Delta);
      vt.template setup<FP>(Delta);
      vt.check_triple(Delta, vt.pre_yz_send, vt.param.n_pre, ios[0]);
    } else {
      block s;
      prg.random_block(&s, 1);
      vt.setup_prog(s);
      vt.template setup<FP>();
      vt.check_triple(vt.pre_yz_recv, vt.param.n_pre, ios[0]);
    }
    printf("[%s] setup ok\n", tag);
  }

  void extend(NetIO **ios, const char *tag) {
    if (party == ALICE) {
      std::vector<FP> buf(vt.param.n);
      vt.extend_send(buf.data());
      vt.check_triple(Delta, buf.data(), vt.ot_limit, ios[0]);
    } else {
      std::vector<FPS> buf(vt.param.n);
      vt.extend_recv(buf.data());
      vt.check_triple(buf.data(), vt.ot_limit, ios[0]);
    }
    printf("[%s] extend ok\n", tag);
    fflush(stdout);
  }
};

int main(int argc, char **argv) {
  parse_party_and_port(argv, &party, &port);
  NetIO *ios[threads] = {new NetIO(party == ALICE ? nullptr : "127.0.0.1", port, true)};

  Run<FP61, FP61x2, BaseSvoleFp> a(ios);
  Run<FP61, FP61x2, BaseSvoleLhlFp> b(ios);
  Run<FP128, FP128x2, BaseSvoleLhlFp> c(ios);
  Run<Z2k64, Z2k64x2, BaseSvoleFp> d(ios);
  a.setup(ios, "fp61 / BaseSvoleFp");
  b.setup(ios, "fp61 / BaseSvoleLhlFp");
  c.setup(ios, "p128 / BaseSvoleLhlFp");
  d.setup(ios, "z2k / BaseSvoleFp");
  b.extend(ios, "fp61 / BaseSvoleLhlFp");
  a.extend(ios, "fp61 / BaseSvoleFp");
  d.extend(ios, "z2k / BaseSvoleFp");
  c.extend(ios, "p128 / BaseSvoleLhlFp");

  delete ios[0];
  printf("mixed base sVOLE objects: all checks passed\n");
  return 0;
}
