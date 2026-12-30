// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Arithmetic_dispatch_types.h"
#include "NumberFieldOrder_parsing.h"
#include "QuadraticIsotropy.h"
#include "Isotropic.h"
#include "parsing.h"
#include <fstream>
#include <iostream>
#include <optional>
#include <sstream>
#include <string>
#include <vector>
// clang-format on

/*
  Whether quadratic spaces over number fields have an isotropic vector
  (QuadraticIsotropy.h).

    GENUS_Isotropy quadratic File
        File has one case per line ('#' starts a comment):
          NAME c_0,...,c_d m g_11 g_12 ... g_1m g_22 ... g_mm [EXPECTED]
        the field K = Q(theta), theta a root of c_0 + ... + c_d x^d
        (monic, integral, any signature), the dimension m and the upper
        triangle of the Gram matrix, each entry a_0,...,a_{d-1} the
        element a_0 + a_1 theta + ... (rationals); EXPECTED is iso or
        aniso. A line "NAME isotropic|anisotropic REASON" per case, the
        reason being the place of anisotropy (real_place:i by increasing
        real root of the polynomial, prime:NAME, not_a_square for the
        binary forms) or how the isotropy was found; then " FAIL" when it
        differs from EXPECTED. Over K = Q (degree 1) the answer is also
        compared with is_isotropic of src_isotropy, " FAIL_Q" when they
        differ. The exit status is 2 when a case fails.
 */

void PrintUsage() {
  std::cerr << "GENUS_Isotropy quadratic File\n";
  std::cerr << "  with optionally arithmetic=NAME anywhere on the command "
               "line, default "
            << default_rational_integer_arithmetic_by_library()
            << ", possible values:\n";
  print_rational_integer_arithmetics_by_library<false>(std::cerr);
}

// The element a_0,...,a_{d-1} of K.
template <typename T>
ElemE<T> ParseFieldElement(std::string const &str, NumberField<T> const &K,
                           std::string const &input) {
  std::vector<std::string> l_str = STRING_Split(str, ",");
  if (UniversalScalarConversion<int, size_t>(l_str.size()) != K.deg) {
    std::cerr << input << ": the element " << str << " needs " << K.deg
              << " coordinates\n";
    throw TerminalException{1};
  }
  ElemE<T> x(l_str.size(), T(0));
  for (size_t k = 0; k < l_str.size(); k++) {
    x[k] = ParseCheckedScalar<T>(l_str[k], input + ": a coordinate");
  }
  return x;
}

// Returns false when a case fails.
template <typename T, typename Tint>
bool ProcessQuadratic(std::string const &file) {
  std::ifstream is(file);
  if (!is) {
    std::cerr << "GENUS_Isotropy: cannot open " << file << "\n";
    throw TerminalException{1};
  }
  bool all_ok = true;
  std::string line;
  size_t i_line = 0;
  while (std::getline(is, line)) {
    i_line++;
    size_t pos = line.find('#');
    if (pos != std::string::npos) {
      line = line.substr(0, pos);
    }
    std::istringstream iss(line);
    std::vector<std::string> tok;
    std::string w;
    while (iss >> w) {
      tok.push_back(w);
    }
    if (tok.empty()) {
      continue;
    }
    std::string input = file + ":" + std::to_string(i_line);
    if (tok.size() < 3) {
      std::cerr << input << ": a case needs a name, a field and a dimension\n";
      throw TerminalException{1};
    }
    std::string const &name = tok[0];
    std::vector<std::string> l_poly = STRING_Split(tok[1], ",");
    NumberFieldOrder<T, Tint> ord =
        QuadraticOrderOfPolynomial<T, Tint>(l_poly, input, true);
    NumberField<T> const &K = ord.field;
    size_t m = UniversalScalarConversion<size_t, int>(
        ParseCheckedScalar<int>(tok[2], input + ": the dimension"));
    size_t n_entry = m * (m + 1) / 2;
    if (tok.size() != 3 + n_entry && tok.size() != 4 + n_entry) {
      std::cerr << input << ": " << n_entry << " entries of the Gram matrix "
                << "and an optional expected answer are needed\n";
      throw TerminalException{1};
    }
    FieldGram<T> G(m, K);
    size_t idx = 3;
    for (size_t i = 0; i < m; i++) {
      for (size_t j = i; j < m; j++) {
        G(i, j) = ParseFieldElement(tok[idx], K, input);
        G(j, i) = G(i, j);
        idx++;
      }
    }
    std::optional<bool> expected;
    if (tok.size() == 4 + n_entry) {
      std::string const &e = tok.back();
      if (e != "iso" && e != "aniso") {
        std::cerr << input << ": the expected answer is iso or aniso\n";
        throw TerminalException{1};
      }
      expected = (e == "iso");
    }
    QuadIsotropyResult res = QuadIsotropyOverK(ord, G);
    std::cout << name << " " << (res.isotropic ? "isotropic" : "anisotropic")
              << " " << res.reason;
    if (expected && *expected != res.isotropic) {
      std::cout << " FAIL";
      all_ok = false;
    }
    if (K.deg == 1 && res.reason != "degenerate" && m > 0) {
      MyMatrix<T> M(m, m);
      for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++) {
          M(i, j) = G(i, j)[0];
        }
      }
      if (is_isotropic(M, std::cerr) != res.isotropic) {
        std::cout << " FAIL_Q";
        all_ok = false;
      }
    }
    std::cout << "\n";
  }
  return all_ok;
}

int main(int argc, char *argv[]) {
  HumanTime time;
  try {
    std::string arith = ExtractArithmeticOption(
        argc, argv, default_rational_integer_arithmetic_by_library());
    if (argc != 3) {
      PrintUsage();
      return -1;
    }
    std::string mode = argv[1];
    std::string file = argv[2];
    bool all_ok = true;
    bool known_mode = true;
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          if (mode == "quadratic") {
            all_ok = ProcessQuadratic<T, Tint>(file);
          } else {
            known_mode = false;
          }
        });
    dispatch.run(arith);
    if (!known_mode) {
      PrintUsage();
      return -1;
    }
    std::cerr << "Normal termination of GENUS_Isotropy\n";
    runtime(time);
    return all_ok ? 0 : 2;
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_Isotropy\n";
    exit(e.eVal);
  }
}
