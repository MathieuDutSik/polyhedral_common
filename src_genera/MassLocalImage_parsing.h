// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
#ifndef SRC_GENERA_MASSLOCALIMAGE_PARSING_H_
#define SRC_GENERA_MASSLOCALIMAGE_PARSING_H_

// clang-format off
#include "MassLocalImage.h"
#include "Temp_common.h"
#include <iostream>
#include <string>
// clang-format on

/*
  The parsing of the method of the local images (LocalImageMethod,
  MassLocalImage.h): generators, listing or bounds.
 */

inline LocalImageMethod ParseLocalImageMethod(std::string const &s) {
  if (s == "generators") {
    return LocalImageMethod::Generators;
  }
  if (s == "listing") {
    return LocalImageMethod::Listing;
  }
  if (s == "bounds") {
    return LocalImageMethod::Bounds;
  }
  std::cerr << "MULT_FACTOR: the local image method " << s
            << " is not generators, listing or bounds\n";
  throw TerminalException{1};
}

/*
  The option local_image=generators / listing / bounds of the command line
  programs, found anywhere among the arguments and removed from them;
  generators when absent.
 */
inline LocalImageMethod ExtractLocalImageOption(int &argc, char *argv[]) {
  LocalImageMethod res = LocalImageMethod::Generators;
  int j = 0;
  for (int i = 0; i < argc; i++) {
    std::string a = argv[i];
    if (a.rfind("local_image=", 0) == 0) {
      res = ParseLocalImageMethod(a.substr(12));
    } else {
      argv[j++] = argv[i];
    }
  }
  argc = j;
  return res;
}

// clang-format off
#endif  // SRC_GENERA_MASSLOCALIMAGE_PARSING_H_
// clang-format on
