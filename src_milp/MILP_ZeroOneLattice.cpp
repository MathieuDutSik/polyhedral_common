// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "zero_one_lattice.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T, typename Tint>
void process_zero_one_lattice(std::string const &FileMatrix,
                              std::string const &FileRHS,
                              std::string const &choice,
                              std::string const &FileOut) {
  MyMatrix<T> A = ReadMatrixFile<T>(FileMatrix);
  MyVector<T> b = ReadVectorFile<T>(FileRHS);
  if (A.rows() != b.size()) {
    std::cerr << "The matrix has " << A.rows() << " rows but the right hand "
              << "side has " << b.size() << " entries\n";
    throw TerminalException{1};
  }
  std::cerr << "n_row=" << A.rows() << " n_col=" << A.cols() << "\n";
  ZeroOneLattice<T, Tint> lattice = BuildZeroOneLattice<T, Tint>(A, b, std::cerr);
  std::cerr << "dim=" << lattice.dim << " bound=" << lattice.bound << "\n";
  ZeroOneLatticeEstimate est = EstimateEnumerationCost(lattice);
  std::cerr << "gs_min=" << est.gs_min << " gs_max=" << est.gs_max
            << " log10_det=" << est.log10_det << "\n";
  std::cerr << "log10_max_node=" << est.log10_max_node
            << " at level " << est.level << " of " << lattice.dim << "\n";
  std::cerr << "log10_max_node_flat=" << est.log10_max_node_flat
            << " at level " << est.level_flat << "\n";
  if (choice == "profile") {
    auto f_print = [&](std::ostream &os) -> void {
      os << "return rec(dim:=" << lattice.dim << ", gs_min:=" << est.gs_min
         << ", gs_max:=" << est.gs_max
         << ", log10_max_node:=" << est.log10_max_node
         << ", log10_max_node_flat:=" << est.log10_max_node_flat << ");\n";
    };
    FILE_PrintStderrStdoutFile(FileOut, f_print);
    return;
  }
  if (choice == "solve") {
    ZeroOneEnumOptions opt;
    std::pair<ZeroOneEnumResult, std::vector<Face>> pair =
        SolveZeroOneByLattice<T, Tint>(lattice, opt, std::cerr);
    ZeroOneEnumResult const &res = pair.first;
    std::cerr << "n_node=" << res.n_node << " n_solution=" << pair.second.size()
              << " prune_hoelder=" << res.n_prune_hoelder
              << " prune_only_zeros=" << res.n_prune_only_zeros << "\n";
    if (!res.resolved)
      std::cerr << "The enumeration is UNRESOLVED, the node budget was "
                << "exhausted\n";
    int n_col = A.cols();
    auto f_print = [&](std::ostream &os) -> void {
      for (auto &sol : pair.second) {
        for (int j = 0; j < n_col; j++)
          os << static_cast<int>(sol[j]);
        os << "\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileOut, f_print);
    return;
  }
  if (choice == "enumerate") {
    std::vector<Face> ListSol =
        EnumerateZeroOneByLattice<T, Tint>(lattice, std::cerr);
    std::cerr << "n_solution=" << ListSol.size() << "\n";
    int n_col = A.cols();
    auto f_print = [&](std::ostream &os) -> void {
      for (auto &sol : ListSol) {
        for (int j = 0; j < n_col; j++)
          os << static_cast<int>(sol[j]);
        os << "\n";
      }
    };
    FILE_PrintStderrStdoutFile(FileOut, f_print);
    return;
  }
  std::cerr << "Failed to find a matching choice=" << choice << "\n";
  std::cerr << "Allowed values are profile and enumerate\n";
  throw TerminalException{1};
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 5) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "MILP_ZeroOneLattice [FileMatrix] [FileRHS] [choice] "
                   "[FileOut]\n";
      std::cerr << "\n";
      std::cerr << "It builds the lattice ker([A | -b]) with the form\n";
      std::cerr << "  Q(z,s) = ||2z - s 1||^2 + s^2\n";
      std::cerr << "for which the 0/1 solutions of A x = b are the vectors "
                   "of norm\n";
      std::cerr << "n+1 with s = +-1, and either reports what enumerating it "
                   "would\n";
      std::cerr << "cost, or enumerates.\n";
      std::cerr << "\n";
      std::cerr << "FileMatrix : the matrix A, in the format of "
                   "ReadMatrixFile\n";
      std::cerr << "FileRHS    : the vector b, in the format of "
                   "ReadVectorFile\n";
      std::cerr << "choice     : profile, enumerate or solve\n";
      std::cerr << "             profile stops after the reduction and "
                   "reports the\n";
      std::cerr << "             Gram-Schmidt profile and the estimated "
                   "number of\n";
      std::cerr << "             nodes of the widest level of the search "
                   "tree, both\n";
      std::cerr << "             for the basis at hand and for a perfectly "
                   "flat one,\n";
      std::cerr << "             which no reduction can beat\n";
      std::cerr << "             enumerate runs the plain enumeration of the "
                   "ball,\n";
      std::cerr << "             which is only worth trying when the profile "
                   "says so\n";
      std::cerr << "             solve runs the pruned enumeration, which "
                   "carries the\n";
      std::cerr << "             conditions on the coordinates and not only "
                   "the norm\n";
      std::cerr << "FileOut    : the output file, or stdout or stderr\n";
      std::cerr << "\n";
      std::cerr << "with optionally arithmetic=NAME anywhere on the command "
                   "line,\n";
      std::cerr << "arithmetic (default "
                << default_rational_integer_arithmetic_by_library()
                << "), possible values:\n";
      print_rational_integer_arithmetics_by_library<false>(std::cerr);
      return -1;
    }
    std::string FileMatrix = argv[1];
    std::string FileRHS = argv[2];
    std::string choice = argv[3];
    std::string FileOut = argv[4];
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process_zero_one_lattice<T, Tint>(FileMatrix, FileRHS, choice,
                                            FileOut);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of MILP_ZeroOneLattice\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in MILP_ZeroOneLattice\n";
    exit(e.eVal);
  }
  runtime(time);
}
