// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "Group.h"
#include "NumberTheory.h"
#include "NumberTheoryBoostCppInt.h"
#include "NumberTheoryBoostGmpInt.h"
#include "Permutation.h"
#include "edgewalk.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

static void PrintUsage() {
  std::cerr << "Program is used as\n";
  std::cerr << "LORENTZ_ComputeStabilizer_Vertex [G] [Vertex]\n";
  std::cerr << "or\n";
  std::cerr << "LORENTZ_ComputeStabilizer_Vertex [G] [Vertex] [outfile]\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line\n";
  std::cerr << "arithmetic (default "
            << default_rational_integer_arithmetic_by_library()
            << "), possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

template <typename T, typename Tint>
void process(std::string const &FileLorMat, std::string const &FileVertex,
             std::optional<std::string> const &opt_out) {
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  using Tgroup = permutalib::Group<Telt, mpz_class>;
  //
  MyMatrix<T> G = ReadMatrixFile<T>(FileLorMat);
  //
  std::ifstream is2(FileVertex);
  MyVector<T> gen = ReadVector<T>(is2);
  T norm = gen.dot(G * gen);
  std::cerr << "norm=" << norm << "\n";
  MyMatrix<Tint> MatRoot = ReadMatrix<Tint>(is2);
  std::cerr << "|MatRoot| = " << MatRoot.rows() << " / " << MatRoot.cols()
            << " rnk=" << RankMat(MatRoot) << "\n";
  FundDomainVertex<T, Tint> vert{RemoveFractionVector(gen), MatRoot};
  std::cerr << "We have vert\n";
  MyMatrix<Tint> MatRootRed = ColumnReduction(MatRoot);
  std::cerr << "We have MatRootRed\n";
  Tgroup GRP = LinPolytope_Automorphism<Tint, Tgroup>(MatRootRed, std::cerr);
  std::cerr << "|GRP|=" << GRP.size() << "\n";
  //
  std::string OptionNorms = "all";
  std::vector<T> l_norms =
      get_initial_list_norms<T, Tint>(G, OptionNorms, std::cerr);
  std::cerr << "We have l_norms\n";
  SublattInfos<T> si = ComputeSublatticeInfos<T, Tint>(G, l_norms, std::cerr);
  std::cerr << "We have si\n";

  CuspidalBank<T, Tint> cusp_bank;
  using TintGroup = typename Tgroup::Tint;
  TheHeuristic<TintGroup> HeuristicIdealStabEquiv =
      GetHeuristicIdealStabEquiv<TintGroup>();
  std::cerr << "We have HeuristicIdealStabEquiv\n";
  FundDomainVertex_FullInfo<T, Tint, Tgroup> vertFull =
      gen_fund_domain_fund_info<T, Tint, Tgroup>(
          cusp_bank, si, vert, HeuristicIdealStabEquiv, std::cerr);
  std::cerr << "We have vertFull\n";
  //
  std::cerr << "Before LORENTZ_GetStabilizerGenerator\n";
  std::vector<MyMatrix<T>> l_mat =
      LORENTZ_GetStabilizerGenerator(G, vertFull, std::cerr);
  std::cerr << "After LORENTZ_GetStabilizerGenerator\n";
  if (!opt_out) {
    for (size_t i_mat = 0; i_mat < l_mat.size(); i_mat++) {
      std::cerr << "i_mat=" << i_mat << "\n";
      WriteMatrix(std::cerr, l_mat[i_mat]);
    }
  } else {
    std::ofstream os(*opt_out);
    os << "return [";
    for (size_t i_mat = 0; i_mat < l_mat.size(); i_mat++) {
      if (i_mat > 0)
        os << ",\n";
      os << StringMatrixGAP(l_mat[i_mat]);
    }
    os << "];\n";
  }
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3 && argc != 4) {
      PrintUsage();
      throw TerminalException{1};
    }
    std::string FileLorMat = argv[1];
    std::string FileVertex = argv[2];
    std::optional<std::string> opt_out;
    if (argc == 4) {
      opt_out = std::string(argv[3]);
    }
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(FileLorMat, FileVertex, opt_out);
        });
    dispatch.run(arith);
    std::cerr << "Normal termination of LORENTZ_ComputeStabilizer_Vertex\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in LORENTZ_ComputeStabilizer_Vertex\n";
    exit(e.eVal);
  }
  runtime(time);
}
