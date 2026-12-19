// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_LATTICEDELAUNAY_NAMELIST_H_
#define SRC_DELAUNAY_LATTICEDELAUNAY_NAMELIST_H_

// The namelists of the programs using LatticeDelaunay.h. They are kept out of
// LatticeDelaunay.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "LatticeDelaunay.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

// The DATA keys read by get_data_lattice, common to the namelists of
// LATT_MPI_ComputeDelaunay and LATT_SerialComputeDelaunay.
void Insert_DelaunayLattice_DATA_doc(
    std::map<std::string, std::string> &ListStringValues_doc) {
  ListStringValues_doc["arithmetic"] =
      doc_rational_integer_arithmetics_by_library();
  ListStringValues_doc["GRAMfile"] =
      "The file containing the Gram matrix of the lattice";
  ListStringValues_doc["SVRfile"] = "Default: unset\n\
A file containing a set of vectors that the isometries have to preserve:\n\
the Delaunay polytopes are classified up to the subgroup of the automorphism\n\
group of the lattice preserving that set.\n\
If unset then the whole automorphism group is used";
  ListStringValues_doc["choice_initial"] = "Default: direct\n\
The method for finding the initial Delaunay polytope. Possible values:\n\
direct: the first Delaunay polytope found\n\
simple_iter: from it, up to 10 moves to the adjacent Delaunay polytope with\n\
  the fewest vertices, stopping at one with at most 2n vertices\n\
sampling: the same moves, with the facets found by sampling, as long as\n\
  the number of vertices decreases\n\
An initial polytope with fewer vertices makes the computation cheaper";
  ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
}

FullNamelist NAMELIST_GetStandard_COMPUTE_DELAUNAY() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] =
      SINGLEBLOCK_Get_System(doc_OutFormat_FamilyDelaunay_Mpi());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    Insert_DelaunayLattice_DATA_doc(ListStringValues_doc);
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // Merging all data
  return FullNamelist(ListBlock);
}

// The namelist for the serial Delaunay computation. On top of the enumeration
// it caches the tesselation (DATA/CacheFile) and exposes a QUERIES block with
// additional computations done on the tesselation (the model is
// PERF_SerialPerfectComputation.cpp). New per-tesselation computations get one
// more entry in the QUERIES block.
FullNamelist NAMELIST_GetStandard_SERIAL_COMPUTE_DELAUNAY() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] =
      SINGLEBLOCK_Get_System(doc_OutFormat_DelaunayTesselation());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    Insert_DelaunayLattice_DATA_doc(ListStringValues_doc);
    ListStringValues_doc["CacheFile"] = doc_CacheFile();
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // QUERIES
  {
    std::map<std::string, std::string> ListStringValues_doc;
    std::map<std::string, std::string> ListIntValues_doc;
    ListStringValues_doc["FileQuantization"] = "Default: null\n\
The file to which the quantization integral of the lattice is written in GAP.\n\
If null then it is not computed";
    ListStringValues_doc["FileIsotropy"] = "Default: null\n\
The file to which the isotropy test is written in GAP: whether GramMat times\n\
the second moment matrix of the Voronoi cell is a multiple of the identity,\n\
with the defect matrix. If null then it is not computed";
    ListStringValues_doc["FileFreeVectors"] = "Default: null\n\
The file to which the free vectors of the lattice are written in GAP.\n\
If null then they are not computed";
    ListStringValues_doc["FileRigidityDegree"] = "Default: null\n\
The file to which the rigidity degree of the lattice is written in GAP.\n\
If null then it is not computed";
    ListStringValues_doc["FileIsoDelaunayDomain"] = "Default: null\n\
The file to which the iso-Delaunay domain of the lattice is written as a\n\
boost text archive, read by LATT_AnalysisIsoDelaunay. The rigidity degree\n\
must be n(n+1)/2. If null then it is not computed";
    ListStringValues_doc["FileDeformation"] = "Default: null\n\
A file containing a symmetric matrix H. The derivatives of the quantizer\n\
constant G along Q + t H are written in GAP to FileDeformation + \".output\".\n\
If null then they are not computed";
    ListStringValues_doc["FileDeformationOrbits"] = "Default: null\n\
The file to which G''(0) along the directions v v^T is written in GAP, for\n\
the first DeformationNumberOrbit orbits of integer vectors v under Aut(Q),\n\
ordered by v^T Q^{-1} v. If null then it is not computed";
    ListIntValues_doc["DeformationNumberOrbit"] = "Default: 6\n\
The number of orbits of vectors used for FileDeformationOrbits";
    ListStringValues_doc["FileHessian"] = "Default: null\n\
The file to which the Hessian of G at Q and its signature are written in GAP.\n\
If null then it is not computed";
    ListStringValues_doc["FileHessianPlus"] = "Default: null\n\
The file to which it is written in GAP whether the Hessian of G at Q has a\n\
positive direction, the scan stopping at the first one found. It is cheaper\n\
than FileHessian. If null then it is not computed";
    ListBlock["QUERIES"].setListStringValues_doc(ListStringValues_doc);
    ListBlock["QUERIES"].setListIntValues_doc(ListIntValues_doc);
  }
  // Merging all data
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_DELAUNAY_LATTICEDELAUNAY_NAMELIST_H_
// clang-format on
