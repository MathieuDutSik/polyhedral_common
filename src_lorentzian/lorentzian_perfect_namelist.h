// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_LORENTZIAN_LORENTZIAN_PERFECT_NAMELIST_H_
#define SRC_LORENTZIAN_LORENTZIAN_PERFECT_NAMELIST_H_

// The namelists of the programs using lorentzian_perfect.h. They are kept out of
// lorentzian_perfect.h because their documentation of the arithmetic needs
// Arithmetic_dispatch_types.h, and with it GMP, which a user of the
// library code such as the wasm build does not have.

// clang-format off
#include "lorentzian_perfect.h"
#include "Arithmetic_dispatch_types.h"
// clang-format on

FullNamelist NAMELIST_GetStandard_COMPUTE_PERFECT_LORENTZIAN() {
  std::map<std::string, SingleBlock> ListBlock;
  // SYSTEM
  ListBlock["SYSTEM"] = SINGLEBLOCK_Get_System(doc_OutFormat_FamilyObjects());
  // DATA
  {
    std::map<std::string, std::string> ListStringValues_doc;
    ListStringValues_doc["arithmetic"] =
        doc_rational_integer_arithmetics_by_library();
    ListStringValues_doc["LorMatFile"] =
        "The file containing the Lorentzian matrix L: exactly one positive\n\
eigenvalue and no zero eigenvalue";
    ListStringValues_doc["Option"] = "The vectors defining the perfect forms.\n\
Possible values:\n\
total: the integral vectors x with x L x >= 0\n\
isotropic: only the isotropic ones, x L x = 0, which needs L isotropic";
    ListStringValues_doc["FileDualDescription"] = doc_FileDualDescription();
    ListBlock["DATA"].setListStringValues_doc(ListStringValues_doc);
  }
  // Merging all data
  return FullNamelist(ListBlock);
}

// clang-format off
#endif  // SRC_LORENTZIAN_LORENTZIAN_PERFECT_NAMELIST_H_
// clang-format on
