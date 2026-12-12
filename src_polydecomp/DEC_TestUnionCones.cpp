// Copyright (C) 2022 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Decompositions.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

template <typename T>
std::vector<ConeSimpDesc<T>> ReadFamilyCones(std::string const &FileI) {
  std::ifstream is(FileI);
  size_t n_domain;
  is >> n_domain;
  std::vector<ConeSimpDesc<T>> l_cones;
  for (size_t i = 0; i < n_domain; i++) {
    std::cerr << "i=" << i << " / " << n_domain << "\n";
    MyMatrix<T> EXT = ReadMatrix<T>(is);
    std::cerr << "We have read EXT, |EXT|=" << EXT.rows() << "/" << EXT.cols()
              << "\n";
    MyMatrix<T> FAC = ReadMatrix<T>(is);
    std::cerr << "We have read FAC, |FAC|=" << FAC.rows() << "/" << FAC.cols()
              << "\n";
    ConeSimpDesc<T> eCone{EXT, FAC};
    l_cones.push_back(eCone);
  }
  return l_cones;
}

template <typename T>
void process(std::string const &FileI, std::string const &FileO,
             bool TestPairwiseIntersection, bool BreakConnectedComponents) {
  //
  // Reading the polyhedral cones.
  //
  using Tcone = std::vector<ConeSimpDesc<T>>;
  Tcone l_cones = ReadFamilyCones<T>(FileI);
  //
  // Splitting by connected components
  //
  std::vector<Tcone> ll_cones;
  if (BreakConnectedComponents) {
    std::vector<std::vector<size_t>> eListList =
        ConnectedComponentsPolyhedral(l_cones);
    for (auto &eList : eListList) {
      Tcone sing_cone;
      for (auto &idx : eList) {
        sing_cone.push_back(l_cones[idx]);
      }
      ll_cones.push_back(sing_cone);
    }
  } else {
    ll_cones.push_back(l_cones);
  }
  std::cerr << "Working with |ll_cones|=" << ll_cones.size() << "\n";
  //
  // Processing data
  //
  std::vector<ConeSimpDesc<T>> l_big_cone;
  for (auto &u_cone : ll_cones) {
    std::cerr << "|u_cone|=" << u_cone.size() << "\n";
    std::optional<ConeSimpDesc<T>> opt =
        TestPolyhedralPartition(TestPairwiseIntersection, u_cone, std::cerr);
    if (!opt) {
      std::cerr << "Failed to find the full polyhedral cone\n";
      throw TerminalException{1};
    }
    ConeSimpDesc<T> cone = *opt;
    std::cerr << "|EXT|=" << cone.EXT.rows() << " |FAC|=" << cone.FAC.rows()
              << "\n";
    l_big_cone.push_back(cone);
  }
  //
  auto do_print = [&](std::ostream &os) -> void {
    os << l_big_cone.size() << "\n";
    for (auto &cone : l_big_cone) {
      WriteMatrix(os, cone.EXT);
      WriteMatrix(os, cone.FAC);
    }
  };
  //
  FILE_PrintStderrStdoutFile(FileO, do_print);
}

int main(int argc, char *argv[]) {
  maybe_install_gmp_pool();
  HumanTime time1;
  try {
    FullNamelist eFull = NAMELIST_TestUnionCones();
    if (argc != 2) {
      std::cerr << "DEC_TestUnionCones [FileNML]\n";
      eFull.NAMELIST_WriteNamelistFile(std::cerr, true);
      return -1;
    }
    std::string FileNML = argv[1];
    NAMELIST_ReadNamelistFile(FileNML, eFull);
    SingleBlock const &BlockPROC = eFull.get_block("PROC");
    //
    std::string FileI = BlockPROC.get_string("FileI");
    std::string FileO = BlockPROC.get_string("FileO");
    bool TestPairwiseIntersection =
        BlockPROC.get_bool("TestPairwiseIntersection");
    bool BreakConnectedComponents =
        BlockPROC.get_bool("BreakConnectedComponents");
    std::string arith = BlockPROC.get_string("arithmetic");
    ArithmeticDispatch dispatch;
    add_rational_arithmetics_by_library(dispatch, [&]<typename T>() -> void {
      process<T>(FileI, FileO, TestPairwiseIntersection,
                 BreakConnectedComponents);
    });
    dispatch.run(arith);
    std::cerr << "Normal termination of DEC_TestUnionCones\n";
  } catch (TerminalException const &e) {
    std::cerr << "Error in DEC_TestUnionCones\n";
    exit(e.eVal);
  }
  runtime(time1);
}
