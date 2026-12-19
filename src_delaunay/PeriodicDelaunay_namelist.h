// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_DELAUNAY_PERIODICDELAUNAY_NAMELIST_H_
#define SRC_DELAUNAY_PERIODICDELAUNAY_NAMELIST_H_

// The namelists of the programs using PeriodicDelaunay.h. They are kept out of
// PeriodicDelaunay.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "PeriodicDelaunay.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

FullNamelist NAMELIST_GetStandard_COMPUTE_PERIODIC_IsoDelaunayDomains() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(doc_OutFormat_FamilyObjects());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library<false>();
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListStringValues_doc["FileCosets"] =
        doc_FileCosets() + "\n\
The pointwise stabilizer of the T-space must preserve the point set";
    ListStringValues_doc["PrefixIsoDelaunayDomains"] = "Default: unset\n\
If set to a prefix P, each enumerated iso-Delaunay domain i is written as a\n\
boost text archive to the file P + i, which is read by\n\
LATT_AnalysisIsoDelaunay (with FileCosets for the covering density).\n\
If unset then nothing is written";
    ListStringValues_doc["FileLinSpaceOut"] = "Default: unset\n\
The file to which the T-space used is written, in the format read by\n\
FileLinSpace of LATT_AnalysisIsoDelaunay and by TypeTspace = File.\n\
The domains are expressed in its coordinates.\n\
If unset then it is not written";
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // TSPACE
  ListBlock["TSPACE"] = SINGLEBLOCK_Get_Tspace_Description();
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_DELAUNAY_PERIODICDELAUNAY_NAMELIST_H_
// clang-format on
