// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "NumberTheory.h"
#ifdef ENABLE_FLINT_SUPPORT
#include "NumberTheoryFlint.h"
#endif
#include "Iminimum.h"
#include "Permutation.h"
#include "Group.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

/*
  Runs the certification BOUND(L, i, T) of Iminimum.h for a target T
  given by the user, and reports whether it succeeds, together with
  the number of failure tuples and of exceptional directions.
  ---
  In exact arithmetic BOUND(L, i, T) succeeds if and only if
  T > mu_{i+1}(L)^2: below or at that value there is an (i+1)
  dimensional U with mu(pi_{U^perp}(L))^2 >= T, and every i
  dimensional direction V in U has a value strictly above it, so
  that infinitely many directions exceed T and cannot be listed as
  exceptions. This program is the tool for testing that statement.
 */

template <typename Tgroup, typename T, typename Tint>
void compute_i_minimum_bound(int const &i, std::string const &FileGram,
                             std::string const &strTarget,
                             std::ostream &os_out) {
  std::ostream &os = std::cerr;
  MyMatrix<T> GramMat = ReadMatrixFile<T>(FileGram);
  T target = ParseScalar<T>(strTarget);
  int n = GramMat.rows();
  if (i < 1 || i >= n) {
    std::cerr << "We should have 1 <= i <= n-1 with n = " << n
              << " but i = " << i << "\n";
    throw TerminalException{1};
  }
  size_t max_trap = 1000000;
  IminimumBound<T, Tint, Tgroup> bnd(GramMat, i, max_trap, os);
  MyMatrix<Tint> S_top = IdentityMat<Tint>(n);
  IminimumBoundResult<Tint> res = bnd.bound_rec(S_top, target, nullptr);
  std::string status = "success";
  if (bnd.aborted) {
    status = "aborted";
  } else if (res.fails.size() > 0) {
    status = "failure";
  }
  os_out << "i=" << i << " target=" << target << " status=" << status
         << " n_fail=" << res.fails.size()
         << " n_exception=" << bnd.exceptions.size()
         << " n_trap=" << bnd.n_trap
         << " n_early=" << bnd.n_early_success << "\n";
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    if (argc != 5) {
      std::cerr << "Number of argument is = " << argc << "\n";
      std::cerr << "This program is used as\n";
      std::cerr << "LATT_IminimumBound [arith] [i] [FileGram] [target]\n";
      std::cerr << "\n";
      std::cerr << "arith: gmp";
#ifdef ENABLE_FLINT_SUPPORT
      std::cerr << ", flint";
#endif
      std::cerr << "\n";
      std::cerr << "i: The dimension of the direction spaces\n";
      std::cerr << "FileGram: The Gram matrix on input\n";
      std::cerr << "target: The value T of BOUND(L, i, T)\n";
      return -1;
    }
    std::string arith = argv[1];
    int i = ParseScalar<int>(argv[2]);
    std::string FileGram = argv[3];
    std::string strTarget = argv[4];
    using Tidx = uint32_t;
    using Telt = permutalib::SingleSidedPerm<Tidx>;
    using Tint_grp = mpz_class;
    using Tgroup = permutalib::Group<Telt, Tint_grp>;
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library(
        dispatch, [&]<typename T, typename Tint>() -> void {
          compute_i_minimum_bound<Tgroup, T, Tint>(i, FileGram, strTarget,
                                                   std::cout);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of LATT_IminimumBound\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LATT_IminimumBound\n";
    exit(e.eVal);
  }
  runtime(time);
}
