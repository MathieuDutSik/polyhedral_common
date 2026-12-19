// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_PERFECT_PERFECT_TSPACE_NAMELIST_H_
#define SRC_PERFECT_PERFECT_TSPACE_NAMELIST_H_

// The namelists of the programs using perfect_tspace.h. They are kept out of
// perfect_tspace.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "perfect_tspace.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

FullNamelist NAMELIST_GetStandard_ENUMERATE_PERFECT_TSPACE() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(doc_OutFormat_FamilyObjects());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library();
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  // Merging all data
  return FullNamelist(ListBlock);
}

FullNamelist NAMELIST_GetStandard_ENUMERATE_PERFECT_COMPLEX_TSPACE() {
  std::map<std::string, SingleBlock> ListBlock;
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  // DATA
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, bool> ListBoolValues;
    ListStringValues["arithmetic"] =
        default_rational_integer_arithmetic_by_library();
    ListStringValues["FileDualDescription"] = "unset";
    ListStringValues["CacheFile"] = "none";
    ListBoolValues["ComputeComplex"] = true;
    ListBoolValues["OnlyWellRounded"] = true;
    ListBoolValues["ComputeBoundary"] = false;
    ListBoolValues["ComputePartialContractingHomotopy"] = false;
    ListBoolValues["ReducingStabilizerSize"] = false;
    SingleBlock BlockDATA;
    BlockDATA.setListStringValues(ListStringValues);
    BlockDATA.setListBoolValues(ListBoolValues);
    ListBlock["DATA"] = BlockDATA;
  }
  // QUERIES
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, int> ListIntValues;
    std::map<std::string, bool> ListBoolValues;
    ListStringValues["FileStabilizerQueries"] = "null";
    ListStringValues["FileEquivalenceQueries"] = "null";
    ListStringValues["FileCells"] = "null";
    ListStringValues["FileGroupGenerators"] = "null";
    ListStringValues["FileGroupGeneratorRelation"] = "null";
    ListStringValues["FileListNumberOrbit"] = "null";
    ListStringValues["FileDimensions"] = "null";
    ListStringValues["FileIsFace"] = "null";
    ListStringValues["FileIsWellRounded"] = "null";
    ListStringValues["FileFaceSearch"] = "null";
    ListStringValues["FileCellLowerBoundary"] = "null";
    ListStringValues["FileCellUpperBoundary"] = "null";
    ListStringValues["FileListUpperBoundary"] = "null";
    ListStringValues["FileListLowerBoundary"] = "null";
    ListStringValues["FileChainPartialContractingHomotopy"] = "null";
    ListStringValues["FileChainBoundary"] = "null";
    ListStringValues["FileChainSimplification"] = "null";
    ListIntValues["IndexUpperBoundary"] = 0;
    ListIntValues["IndexLowerBoundary"] = 0;
    ListIntValues["IndexCell"] = 0;
    // The faces of small rank of the perfect domains, computed from the
    // bottom (perfect_low_dim.h). They only need the perfect forms, so they
    // can be used with ComputeComplex = F. The rank of a face is the rank of
    // its rays in the T-space: the faces of rank at most LowRankMax are
    // computed.
    ListIntValues["LowRankMax"] = 0;
    // For every perfect domain, the number of orbits and the number of faces
    // of every rank from 1 to LowRankMax.
    ListStringValues["FileLowRankConeFaceOrbits"] = "null";
    // The well rounded faces of rank LowRankMin to LowRankMax are reduced up
    // to the action of the group: the number of orbits of every rank, and
    // the representatives (their rank and their vectors, one per pair +-v).
    ListIntValues["LowRankMin"] = 1;
    ListStringValues["FileLowRankNumberCells"] = "null";
    ListStringValues["FileLowRankCells"] = "null";
    // The number of orbits of orientable well rounded cells of every rank
    // (the ones whose stabilizer preserves the orientation). With it, the
    // representatives of FileLowRankCells also have their orientability and
    // the generators of their stabilizer.
    ListStringValues["FileLowRankNumberOrientableCells"] = "null";
    // The boundary of the cells of rank LowRankMin + 1 to LowRankMax, in the
    // format of FileListLowerBoundary (the sign, the cell jOrb of the rank
    // below and the matrix M of every facet). d d = 0 is checked.
    ListStringValues["FileLowRankBoundary"] = "null";
    SingleBlock BlockQUERIES;
    BlockQUERIES.setListStringValues(ListStringValues);
    BlockQUERIES.setListIntValues(ListIntValues);
    ListBlock["QUERIES"] = BlockQUERIES;
  }
  // HECKE
  {
    std::map<std::string, std::string> ListStringValues;
    std::map<std::string, int> ListIntValues;
    std::map<std::string, bool> ListBoolValues;
    // The rational matrix x of the double coset Gamma x Gamma
    ListStringValues["FileHeckeMatrix"] = "null";
    // The action of x on the cell complex (step A), GAP readable
    ListStringValues["FileHeckeChainMap"] = "null";
    // The cache of step A: if the file holds the chain map of the same x
    // on the same complex, step A is not computed, otherwise it is
    // computed (by HeckeMethod) and written there. It does not depend on
    // the subgroup, so the runs for several subgroups share it.
    ListStringValues["FileHeckeChainMapCache"] = "none";
    // The Hecke matrices on the homology of the quotient by the finite
    // index subgroup (step B), GAP readable
    ListStringValues["FileHeckeHomology"] = "null";
    // The finite index subgroup: Full, Principal, Gamma0, Gamma1, and
    // their intersections with SL_n: SL, PrincipalSL, Gamma0SL, Gamma1SL
    ListStringValues["SubgroupType"] = "Full";
    // The construction of the chain map: "Dual" (induction from the
    // perfect cones in the well rounded complex), "Vertex" (induction
    // from the vertices in the full complex, needed for the homology of
    // the full complex) or "Sharbly" (reduction of the modular symbols,
    // the top two degrees only)
    ListStringValues["HeckeMethod"] = "Dual";
    // For the Sharbly method: the number of levels below the symbol level
    // that are computed (1: the top two degrees, 2: also the next one, by
    // filling the image of the boundary, ...)
    ListIntValues["HeckeSharblyDepth"] = 1;
    ListIntValues["SubgroupLevel"] = 1;
    // For a Hermitian T-space: the level ideal of O_K by generators
    // "a,b" or "a1,b1;a2,b2" (for a + b omega), replacing SubgroupLevel
    // (the ideal SubgroupLevel O_K); "none" if not used.
    ListStringValues["SubgroupLevelIdeal"] = "none";
    // If nonzero, a prime p < 2^31 and the homology and the Hecke matrices
    // are computed modulo p by sparse linear algebra (for the large
    // subgroups); the Hecke matrices are then given by their residues.
    ListIntValues["HeckeHomologyPrime"] = 0;
    // Whether the homology is that of the well rounded complex (the
    // cohomology of the subgroup) or of the full complex with the cells
    // at infinity
    ListBoolValues["OnlyWellRoundedHomology"] = true;
    // Whether the dimension of the homology is also given at the levels
    // where the chain map is not computed (the levels below the symbol
    // level minus one for the sharbly method), without the Hecke matrix
    ListBoolValues["HeckeHomologyAllLevels"] = false;
    // Whether the boundary map of the Satake compactification is computed
    // on the homology modulo p: the classes whose boundary on the cells at
    // infinity is a boundary there (it needs OnlyWellRounded = F in DATA).
    // Gives dim_ker_boundary and the Hecke matrix on that kernel.
    ListBoolValues["HeckeBoundaryMap"] = false;
    SingleBlock BlockHECKE;
    BlockHECKE.setListStringValues(ListStringValues);
    BlockHECKE.setListIntValues(ListIntValues);
    BlockHECKE.setListBoolValues(ListBoolValues);
    ListBlock["HECKE"] = BlockHECKE;
  }
  // Merging all data
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_PERFECT_PERFECT_TSPACE_NAMELIST_H_
// clang-format on
