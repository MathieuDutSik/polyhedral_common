// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_ISODELAUNAYDOMAINS_NAMELIST_H_
#define SRC_DELAUNAY_ISODELAUNAYDOMAINS_NAMELIST_H_

// The namelists of the programs using IsoDelaunayDomains.h. They are kept out of
// IsoDelaunayDomains.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "IsoDelaunayDomains.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

FullNamelist NAMELIST_GetStandard_COMPUTE_LATTICE_IsoDelaunayDomains() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(
      doc_OutFormat_FamilyObjects() + "\n\
With compute_full_dimensional = T, only GAP (the cells of the L-type complex)\n\
and NumberGAP (their numbers by dimension) are possible");
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    std::map<std::string, std::string> ListBoolValues_doc;
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library();
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListStringValues_doc["CommonGramMat"] = "Default: unset\n\
A file containing a Gram matrix G of the T-space. If set, only the\n\
iso-Delaunay domains whose closure contains G are enumerated (the star of G).\n\
If unset then all the iso-Delaunay domains are enumerated";
    ListStringValues_doc["PrefixIsoDelaunayDomains"] = "Default: unset\n\
If set to a prefix P, each enumerated iso-Delaunay domain i is written as a\n\
boost text archive to the file P + i, which is read by LATT_AnalysisIsoDelaunay.\n\
Used only by LATT_SerialLattice_IsoDelaunayDomain";
    ListBoolValues_doc["compute_full_dimensional"] = "Default: F\n\
Used only by LATT_SerialLattice_IsoDelaunayDomain\n\
F: the output is the iso-Delaunay domains of full dimension\n\
T: all the cells of the L-type complex are enumerated (full and lower\n\
  dimensional), keeping those whose relative interior contains positive\n\
  definite forms. OutFormat must then be GAP or NumberGAP";
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
    ListBlock["DATA"].setListBoolValues_doc(ListBoolValues_doc);
  }
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  // Merging all data
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_DELAUNAY_ISODELAUNAYDOMAINS_NAMELIST_H_
// clang-format on
