// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "Group.h"
#include "Permutation.h"
#include "PolyNorm_Covering.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
void ComputeCovering(std::string const &FileEXT, std::string const &OutFormat,
                     std::string const &method, std::ostream &os_out) {
  using Tint = typename underlying_z_ring<T>::ring_type;
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  using TintGroup = mpz_class;
  using Tgroup = permutalib::Group<Telt, TintGroup>;
  MyMatrix<T> EXT = ReadMatrixFile<T>(FileEXT);
  PolyNormData<T, Tint, Tgroup> data =
      PolyNorm_BuildData<T, Tint, Tgroup>(EXT, std::cerr);
  if (method == "brute_force") {
    // The enumeration of all the candidate systems, only for small cases: it
    // gives the covering radius and a last covered point.
    std::pair<T, MyVector<T>> brute =
        PolyNorm_CoveringBruteForce(data, std::cerr);
    MyVector<T> p_input = brute.second + data.center;
    if (OutFormat == "text") {
      os_out << "Covering radius mu=" << brute.first << "\n";
      os_out << "Last covered point p=" << StringVector(p_input) << "\n";
      return;
    }
    if (OutFormat == "GAP") {
      os_out << "return rec(mu:=" << brute.first << ", p:=";
      WriteVectorGAP(os_out, p_input);
      os_out << ");\n";
      return;
    }
    std::cerr << "Failed to find a matching entry for OutFormat=" << OutFormat
              << "\n";
    throw TerminalException{1};
  }
  if (method != "branch_and_bound") {
    std::cerr << "Failed to find a matching entry for method=" << method
              << ", allowed: branch_and_bound and brute_force\n";
    throw TerminalException{1};
  }
  PolyNormCovering<T, Tint> res =
      ComputePolyNormCovering<T, Tint, Tgroup>(data, std::cerr);
  // The last covered point in the coordinates of the input.
  MyVector<T> p_input = res.p + data.center;
  if (OutFormat == "text") {
    os_out << "Dimension n=" << data.n << " with " << EXT.rows()
           << " vertices and " << data.Lmat.rows() << " facets\n";
    os_out << "Symmetry group order |{A in GL_n(Z) : PA = P}|="
           << data.GRP.size() << "\n";
    os_out << "Upper bound mu0=" << res.mu0 << "\n";
    os_out << "Search: " << res.n_node << " nodes, " << res.n_lp
           << " linear programs, " << res.n_skip_canonical
           << " nodes skipped by symmetry\n";
    os_out << "Covering radius mu=" << res.mu << "\n";
    os_out << "Last covered point p=" << StringVector(p_input) << "\n";
    os_out << "Lattice points on the boundary of p - mu P, with the facet "
           << "of P they touch (" << res.ListTight.size() << "):\n";
    for (auto &ePair : res.ListTight) {
      os_out << "  z=" << StringVector(ePair.z) << " facet " << ePair.i
             << "\n";
    }
    return;
  }
  if (OutFormat == "GAP") {
    os_out << "return rec(mu:=" << res.mu << ", GRPorder:=" << data.GRP.size()
           << ", p:=";
    WriteVectorGAP(os_out, p_input);
    os_out << ", ListTight:=[";
    bool IsFirst = true;
    for (auto &ePair : res.ListTight) {
      if (!IsFirst) {
        os_out << ",";
      }
      IsFirst = false;
      os_out << "rec(z:=";
      WriteVectorGAP(os_out, ePair.z);
      os_out << ", facet:=" << (ePair.i + 1) << ")";
    }
    os_out << "]);\n";
    return;
  }
  std::cerr << "Failed to find a matching entry for OutFormat=" << OutFormat
            << "\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string FileEXT;
    std::string OutFormat = "text";
    std::string OutFile = "stderr";
    std::string method = "branch_and_bound";
    // The dispatch writing its output to os.
    auto make_dispatch = [&](std::ostream &os) -> ArithmeticDispatch {
      ArithmeticDispatch dispatch;
      add_rational_arithmetics_by_library(dispatch, [&]<typename T>() -> void {
        ComputeCovering<T>(FileEXT, OutFormat, method, os);
      });
      return dispatch;
    };
    if (argc != 3 && argc != 5 && argc != 6) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "POLYNORM_Covering [arith] [FileEXT] [OutFormat] [OutFile] "
                   "[method]\n";
      std::cerr << "    or\n";
      std::cerr << "POLYNORM_Covering [arith] [FileEXT] [OutFormat] [OutFile]\n";
      std::cerr << "    or\n";
      std::cerr << "POLYNORM_Covering [arith] [FileEXT]\n";
      std::cerr << "\n";
      std::cerr << "arith values:\n";
      make_dispatch(std::cerr).print_descriptions(std::cerr);
      std::cerr << "FileEXT   : the vertices of the polytope, one per row\n";
      std::cerr << "            in homogeneous coordinates (1, v)\n";
      std::cerr << "OutFormat : text (default) or GAP\n";
      std::cerr << "OutFile   : the output file, or stderr / stdout\n";
      std::cerr << "method    : branch_and_bound (default), or brute_force,\n";
      std::cerr << "            the enumeration of all the candidate\n";
      std::cerr << "            systems, for small cases only\n";
      std::cerr << "\n";
      std::cerr << "Computes the smallest mu such that the translates\n";
      std::cerr << "mu P + z, z in Z^n, cover R^n, with a last covered point\n";
      std::cerr << "and the lattice points pinning its empty translate\n";
      return -1;
    }
    std::string arith = argv[1];
    FileEXT = argv[2];
    if (argc >= 5) {
      OutFormat = argv[3];
      OutFile = argv[4];
    }
    if (argc == 6) {
      method = argv[5];
    }
    auto prt = [&](std::ostream &os_out) -> void {
      make_dispatch(os_out).run(arith);
    };
    FILE_PrintStderrStdoutFile(OutFile, prt);
    std::cerr << "Normal termination of POLYNORM_Covering\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in POLYNORM_Covering\n";
    exit(e.eVal);
  }
  runtime(time);
}
