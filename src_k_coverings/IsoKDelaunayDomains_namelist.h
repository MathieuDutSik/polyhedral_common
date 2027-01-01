// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_K_COVERINGS_ISOKDELAUNAYDOMAINS_NAMELIST_H_
#define SRC_K_COVERINGS_ISOKDELAUNAYDOMAINS_NAMELIST_H_

// The namelists of the programs using IsoKDelaunayDomains.h. They are kept out of
// IsoKDelaunayDomains.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "IsoKDelaunayDomains.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

FullNamelist NAMELIST_GetStandard_COMPUTE_LATTICE_IsoKDelaunayDomains() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(doc_OutFormat_FamilyObjects());
  {
    std::map<std::string, std::string> ListIntValues_doc;
    ListIntValues_doc["max_runtime_second"] = "Default: 0\n\
If positive, the enumeration stops after that many seconds and the result\n\
is PARTIAL (a warning is printed): the domains found but not treated are\n\
listed with fail for their covering optimum and full-rank rays.\n\
If 0, the enumeration runs to completion";
    ListBlock["SYSTEM"].setListIntValues_doc(ListIntValues_doc);
  }
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    std::map<std::string, std::string> ListBoolValues_doc;
    std::map<std::string, std::string> ListIntValues_doc;
    ListIntValues_doc["k"] = "The order k of the k-coverings, at least 1.\n\
For k = 1 the domains are the iso-Delaunay domains";
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library();
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListStringValues_doc["PrefixIsoKDelaunayDomains"] = "Default: unset\n\
If set to a prefix P, each enumerated domain i is written as a boost text\n\
archive of an IsoKDelaunayDomain to the file P + i.\n\
If unset then nothing is written";
    ListStringValues_doc["FileCoveringOptimum"] = "Default: null\n\
The file to which the minimum of the k-covering density over each domain\n\
(by the determinant maximization of CoveringMaxdet.h) is written as a GAP\n\
list. If null then it is not computed";
    ListStringValues_doc["FileFullRankRays"] = "Default: null\n\
The file to which, for each domain, the extreme rays that are positive\n\
definite and the distribution of the ranks of all the rays are written as\n\
a GAP list. If null then they are not computed";
    ListStringValues_doc["FlipMethod"] = "Default: incremental\n\
The method of the flip across a wall. Possible values:\n\
incremental: the tiling of the domain is flipped\n\
recompute: the tiling of a form beyond the wall is computed from scratch,\n\
  slower, kept as a cross-check";
    ListBoolValues_doc["SlimDomains"] = "Default: T\n\
T: the domains are returned without their tiling and with their irredundant\n\
  inequalities only, saving memory; ObjectGAP and the archives of\n\
  PrefixIsoKDelaunayDomains then have no tiles\n\
F: the tiling and all the inequalities of each domain are kept for them";
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
    ListBlock["DATA"].setListBoolValues_doc(ListBoolValues_doc);
    ListBlock["DATA"].setListIntValues_doc(ListIntValues_doc);
  }
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_K_COVERINGS_ISOKDELAUNAYDOMAINS_NAMELIST_H_
// clang-format on
