// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Arithmetic_dispatch_types.h"
#include "NumberFieldOrder_parsing.h"
#include "QuadraticIsotropy.h"
#include "HermitianIsotropy.h"
#include "IndefiniteLLLNumberField.h"
#include "QuadraticIsotropicVector.h"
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
  Whether quadratic or Hermitian spaces over number fields have an
  isotropic vector (QuadraticIsotropy.h, HermitianIsotropy.h).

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

    GENUS_Isotropy quadratic_vector File
        The cases of the quadratic mode (the answer being the expected one
        when given, otherwise decided), on which the indefinite LLL over
        O_K (IndefiniteLLLNumberField.h, an experiment) is run with each
        rounding (coordinates, norm_greedy, closest, balanced: closest
        with the balancing by the units of small size, and multiplier:
        balanced with the generalized exchange, pseudo: multiplier on a
        pseudo-basis): a line "NAME ANSWER" then, per rounding,
        "ROUNDING:HOW:n_swap:n_size_reduction:max_residual_norm:n_gen_swap:
        n_nontrivial_ideal",
        HOW being gs (an isotropic vector met by the Gram-Schmidt process),
        easy (read off the reduced form: a zero diagonal entry or a binary
        block of square discriminant) or none. Every vector found is checked
        (" FAIL_VECTOR" otherwise), and finding one for an anisotropic form
        is a failure. Then "restarts:found|none:RUNS": the pseudo variant
        rerun in random bases until a vector is found, at most
        ISOTROPY_LLL_RESTARTS runs.

    GENUS_Isotropy quadratic_find File
        An isotropic vector of every case (QuadraticIsotropicVector.h): the
        existence test, the Gram-Schmidt process, the indefinite LLL with
        restarts, then for n >= 4 the splitting off of a space of
        dimension n - 1 by a value of a binary subform, and for n = 3 the
        minimization at the odd primes, the Legendre steps, the LLL on the
        module obtained and the enumeration, which always ends. A line
        "NAME isotropic|anisotropic METHOD" per case, METHOD the step that
        found the vector (split[M], M the method of the smaller space);
        " FAIL" when the answer differs from EXPECTED, " FAIL_VECTOR" when
        the vector is zero or not isotropic.
    GENUS_Isotropy quadratic_find_minimized File
    GENUS_Isotropy quadratic_find_enumeration File
    GENUS_Isotropy quadratic_find_enumeration_only File
        The same without the first LLL, without any LLL, without any LLL
        and without the minimization and the Legendre steps: the tests of
        the later steps.

    GENUS_Isotropy hermitian File
        The same for the Hermitian spaces over E / K_0, the lines
          NAME c_0,...,c_d s_0,...,s_{d-1} m h_11 h_12 ... h_mm [EXPECTED]
        E = Q(theta) as above with the involution theta -> s_0 + s_1 theta
        + ... (not the identity; E any field, not only CM), the upper
        triangle of the Hermitian matrix (h_ji = conj(h_ij), the h_ii in
        K_0); the real places real_place:i are those of K_0 = Q(b) for the
        generator b of HermitianIsotropy.h. The answer is also compared
        with that of the quadratic form h(x, x) of dimension 2m over K_0,
        isotropic iff h is, " FAIL_TRACE" when they differ.
 */

/*
  The runs of the indefinite LLL in random bases of the mode
  quadratic_vector, and the seed of their generator: 8 runs show the gain
  of the restarts on the success probability of one run.
 */
constexpr size_t ISOTROPY_LLL_RESTARTS = 8;
constexpr uint64_t ISOTROPY_LLL_SEED = 1;

void PrintUsage() {
  std::cerr << "GENUS_Isotropy quadratic|quadratic_vector|quadratic_find|"
               "quadratic_find_minimized|quadratic_find_enumeration|"
               "quadratic_find_enumeration_only|hermitian File\n";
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

// A case of the file: its tokens, and the file and line for the messages.
struct IsotropyCaseLine {
  std::string input;
  std::vector<std::string> tok;
};

// The cases of the file, its nonempty lines without the comments.
std::vector<IsotropyCaseLine> ReadIsotropyCaseLines(std::string const &file) {
  std::ifstream is(file);
  if (!is) {
    std::cerr << "GENUS_Isotropy: cannot open " << file << "\n";
    throw TerminalException{1};
  }
  std::vector<IsotropyCaseLine> res;
  std::string line;
  size_t i_line = 0;
  while (std::getline(is, line)) {
    i_line++;
    size_t pos = line.find('#');
    if (pos != std::string::npos) {
      line = line.substr(0, pos);
    }
    std::istringstream iss(line);
    IsotropyCaseLine cl{file + ":" + std::to_string(i_line), {}};
    std::string w;
    while (iss >> w) {
      cl.tok.push_back(w);
    }
    if (!cl.tok.empty()) {
      res.push_back(std::move(cl));
    }
  }
  return res;
}

/*
  The Gram matrix of a case, from the token idx_dim on: the dimension m,
  the upper triangle (the lower one by conj, the identity for a quadratic
  form), then the optional expected answer. The diagonal of a Hermitian
  matrix must be fixed by conj.
 */
template <typename T> struct IsotropyCase {
  FieldGram<T> G;
  std::optional<bool> expected;
};

template <typename T>
IsotropyCase<T> ParseIsotropyCase(IsotropyCaseLine const &cl, size_t idx_dim,
                                  NumberField<T> const &K, bool hermitian) {
  std::vector<std::string> const &tok = cl.tok;
  size_t m = UniversalScalarConversion<size_t, int>(
      ParseCheckedScalar<int>(tok[idx_dim], cl.input + ": the dimension"));
  size_t n_entry = m * (m + 1) / 2;
  if (tok.size() != idx_dim + 1 + n_entry &&
      tok.size() != idx_dim + 2 + n_entry) {
    std::cerr << cl.input << ": " << n_entry << " entries of the Gram matrix "
              << "and an optional expected answer are needed\n";
    throw TerminalException{1};
  }
  IsotropyCase<T> res{FieldGram<T>(m, K), {}};
  size_t idx = idx_dim + 1;
  for (size_t i = 0; i < m; i++) {
    for (size_t j = i; j < m; j++) {
      ElemE<T> x = ParseFieldElement(tok[idx], K, cl.input);
      ElemE<T> xc = hermitian ? EApply(K.conj, x, K) : x;
      if (i == j && !EIsZero(ESub(xc, x, K), K)) {
        std::cerr << cl.input << ": the diagonal entry " << tok[idx]
                  << " is not fixed by the involution\n";
        throw TerminalException{1};
      }
      res.G(i, j) = x;
      res.G(j, i) = xc;
      idx++;
    }
  }
  if (tok.size() == idx_dim + 2 + n_entry) {
    std::string const &e = tok.back();
    if (e != "iso" && e != "aniso") {
      std::cerr << cl.input << ": the expected answer is iso or aniso\n";
      throw TerminalException{1};
    }
    res.expected = (e == "iso");
  }
  return res;
}

// Prints the answer, and whether it differs from the expected one.
bool PrintIsotropyAnswer(std::string const &name, QuadIsotropyResult const &res,
                         std::optional<bool> const &expected) {
  std::cout << name << " " << (res.isotropic ? "isotropic" : "anisotropic")
            << " " << res.reason;
  if (expected && *expected != res.isotropic) {
    std::cout << " FAIL";
    return false;
  }
  return true;
}

// Returns false when a case fails.
template <typename T, typename Tint>
bool ProcessQuadratic(std::string const &file) {
  bool all_ok = true;
  for (auto const &cl : ReadIsotropyCaseLines(file)) {
    std::vector<std::string> const &tok = cl.tok;
    if (tok.size() < 3) {
      std::cerr << cl.input << ": a case needs a name, a field and a "
                << "dimension\n";
      throw TerminalException{1};
    }
    NumberFieldOrder<T, Tint> ord = QuadraticOrderOfPolynomial<T, Tint>(
        STRING_Split(tok[1], ","), cl.input, true);
    NumberField<T> const &K = ord.field;
    IsotropyCase<T> c = ParseIsotropyCase(cl, 2, K, false);
    size_t m = c.G.n;
    QuadIsotropyResult res = QuadIsotropyOverK(ord, c.G);
    all_ok &= PrintIsotropyAnswer(tok[0], res, c.expected);
    if (K.deg == 1 && res.reason != "degenerate" && m > 0) {
      MyMatrix<T> M(m, m);
      for (size_t i = 0; i < m; i++) {
        for (size_t j = 0; j < m; j++) {
          M(i, j) = c.G(i, j)[0];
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

/*
  The quadratic form q(x) = h(x, x) over K_0 of the Hermitian G, on the
  basis e_i, w e_i (w = theta - conj(theta), E = K_0 + K_0 w): the bilinear
  form (h(x, y) + h(y, x)) / 2, of entries Tr_{E/K_0}(alpha h_ij
  conj(beta)) / 2 for alpha, beta in {1, w}.
 */
template <typename T, typename Tint>
FieldGram<T> HermitianTraceForm(NumberFieldOrder<T, Tint> const &ord,
                                HermK0Field<T> const &k0,
                                FieldGram<T> const &G) {
  NumberField<T> const &E = ord.field;
  size_t m = G.n;
  ElemE<T> w = ord.to_theta(UniversalVectorConversion<T, Tint>(
      ESub(ord.theta, EApply(ord.conj, ord.theta, ord), ord)));
  std::vector<ElemE<T>> l_alpha{EOne(E), w};
  FieldGram<T> Q(2 * m, k0.K0);
  for (size_t i = 0; i < m; i++) {
    for (size_t j = 0; j < m; j++) {
      for (size_t a = 0; a < 2; a++) {
        for (size_t b = 0; b < 2; b++) {
          ElemE<T> x = EMul(EMul(l_alpha[a], G(i, j), E),
                            EApply(E.conj, l_alpha[b], E), E);
          ElemE<T> tr = EScale(T(1) / T(2), EAdd(x, EApply(E.conj, x, E), E), E);
          Q(a * m + i, b * m + j) = k0.to_K0(ord, tr);
        }
      }
    }
  }
  return Q;
}

/*
  The mode quadratic_find: the isotropic vector of every case, by
  QuadIsotropicVectorOverK with the steps of opt.
 */
template <typename T, typename Tint>
bool ProcessQuadraticFind(std::string const &file,
                          KIsotropicVectorOptions const &opt) {
  bool all_ok = true;
  for (auto const &cl : ReadIsotropyCaseLines(file)) {
    std::vector<std::string> const &tok = cl.tok;
    if (tok.size() < 3) {
      std::cerr << cl.input << ": a case needs a name, a field and a "
                << "dimension\n";
      throw TerminalException{1};
    }
    NumberFieldOrder<T, Tint> ord = QuadraticOrderOfPolynomial<T, Tint>(
        STRING_Split(tok[1], ","), cl.input, true);
    NumberField<T> const &K = ord.field;
    IsotropyCase<T> c = ParseIsotropyCase(cl, 2, K, false);
    KIsotropicVectorResult<T> res =
        QuadIsotropicVectorOverK(ord, c.G, opt, std::cerr);
    bool found = res.isotropic.has_value();
    std::cout << tok[0] << " " << (found ? "isotropic" : "anisotropic") << " "
              << res.method;
    if (res.too_long) {
      std::cout << " TOO_LONG";
    }
    if (c.expected && *c.expected != found && !res.too_long) {
      std::cout << " FAIL";
      all_ok = false;
    }
    if (found) {
      bool nonzero = false;
      for (auto const &x : *res.isotropic) {
        nonzero |= !EIsZero(x, K);
      }
      if (!nonzero || !EIsZero(KEvaluateForm(c.G, *res.isotropic, K), K)) {
        std::cout << " FAIL_VECTOR";
        all_ok = false;
      }
    }
    std::cout << "\n";
  }
  return all_ok;
}

template <typename T, typename Tint>
bool ProcessQuadraticVector(std::string const &file) {
  bool all_ok = true;
  for (auto const &cl : ReadIsotropyCaseLines(file)) {
    std::vector<std::string> const &tok = cl.tok;
    if (tok.size() < 3) {
      std::cerr << cl.input << ": a case needs a name, a field and a "
                << "dimension\n";
      throw TerminalException{1};
    }
    NumberFieldOrder<T, Tint> ord = QuadraticOrderOfPolynomial<T, Tint>(
        STRING_Split(tok[1], ","), cl.input, true);
    NumberField<T> const &K = ord.field;
    IsotropyCase<T> c = ParseIsotropyCase(cl, 2, K, false);
    // the expected answer when given (the forms of the experiments, whose
    // diagonalization can have primes beyond the bound of
    // QuadIsotropyOverK), the vectors found being checked anyway
    QuadIsotropyResult res = c.expected
                                 ? QuadIsotropyResult{*c.expected, "expected"}
                                 : QuadIsotropyOverK(ord, c.G);
    all_ok &= PrintIsotropyAnswer(tok[0], res, c.expected);
    if (res.reason == "degenerate" || c.G.n < 2) {
      std::cout << "\n";
      continue;
    }
    struct NamedOptions {
      std::string name;
      KIndefiniteLLLOptions<T> opt;
    };
    std::vector<ElemE<T>> units = KSmallUnits(ord, std::cerr);
    std::vector<ElemE<T>> multipliers = KSmallMultipliers(ord, std::cerr);
    std::vector<NamedOptions> l_opt{
        {"coordinates", {KRounding::Coordinates, {}, {}}},
        {"norm_greedy", {KRounding::NormGreedy, {}, {}}},
        {"closest", {KRounding::Closest, {}, {}}},
        {"balanced", {KRounding::Closest, units, {}}},
        {"multiplier", {KRounding::Closest, units, multipliers, false}},
        {"pseudo", {KRounding::Closest, units, multipliers, true}}};
    auto check_vector = [&](std::vector<ElemE<T>> const &v) -> void {
      bool nonzero = false;
      for (auto const &x : v) {
        nonzero |= !EIsZero(x, K);
      }
      if (!nonzero || !EIsZero(KEvaluateForm(c.G, v, K), K) ||
          !res.isotropic) {
        std::cout << " FAIL_VECTOR";
        all_ok = false;
      }
    };
    for (NamedOptions const &nr : l_opt) {
      KIndefiniteLLLResult<T> lll = KIndefiniteLLL(ord, c.G, nr.opt);
      std::optional<std::vector<ElemE<T>>> v = KIsotropicOfLLL(ord, lll);
      std::string how = lll.isotropic ? "gs" : (v ? "easy" : "none");
      std::cout << " " << nr.name << ":" << how << ":" << lll.n_swap << ":"
                << lll.n_size_reduction << ":" << lll.max_residual_norm << ":"
                << lll.n_generalized_swap << ":" << lll.n_nontrivial_ideal;
      if (v) {
        check_vector(*v);
      }
    }
    // the pseudo variant with restarts in random bases
    KIsotropicSearch<T> search = KIndefiniteLLLRestarts(
        ord, c.G, l_opt.back().opt, ISOTROPY_LLL_RESTARTS, ISOTROPY_LLL_SEED);
    std::cout << " restarts:" << (search.isotropic ? "found" : "none") << ":"
              << search.n_run;
    if (search.isotropic) {
      check_vector(*search.isotropic);
    }
    std::cout << "\n";
  }
  return all_ok;
}

template <typename T, typename Tint>
bool ProcessHermitian(std::string const &file) {
  bool all_ok = true;
  for (auto const &cl : ReadIsotropyCaseLines(file)) {
    std::vector<std::string> const &tok = cl.tok;
    if (tok.size() < 4) {
      std::cerr << cl.input << ": a case needs a name, a field, an "
                << "involution and a dimension\n";
      throw TerminalException{1};
    }
    NumberFieldOrder<T, Tint> ord = HermitianOrderOfPolynomial<T, Tint>(
        STRING_Split(tok[1], ","), STRING_Split(tok[2], ","), cl.input);
    IsotropyCase<T> c = ParseIsotropyCase(cl, 3, ord.field, true);
    QuadIsotropyResult res = HermIsotropyOverE(ord, c.G);
    all_ok &= PrintIsotropyAnswer(tok[0], res, c.expected);
    HermK0Field<T> k0 = HermK0FieldOf(ord);
    NumberFieldOrder<T, Tint> ord0 =
        NumberFieldOrderOfField<T, Tint>(k0.K0, true, std::cerr);
    QuadIsotropyResult res_tr =
        QuadIsotropyOverK(ord0, HermitianTraceForm(ord, k0, c.G));
    if (res_tr.isotropic != res.isotropic) {
      std::cout << " FAIL_TRACE";
      all_ok = false;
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
          } else if (mode == "quadratic_vector") {
            all_ok = ProcessQuadraticVector<T, Tint>(file);
          } else if (mode == "quadratic_find") {
            all_ok = ProcessQuadraticFind<T, Tint>(file, {});
          } else if (mode == "quadratic_find_minimized") {
            KIsotropicVectorOptions opt;
            opt.use_lll = false;
            all_ok = ProcessQuadraticFind<T, Tint>(file, opt);
          } else if (mode == "quadratic_find_enumeration") {
            KIsotropicVectorOptions opt;
            opt.use_lll = false;
            opt.use_minimized_lll = false;
            all_ok = ProcessQuadraticFind<T, Tint>(file, opt);
          } else if (mode == "quadratic_find_enumeration_only") {
            KIsotropicVectorOptions opt;
            opt.use_lll = false;
            opt.use_minimization = false;
            opt.use_legendre = false;
            opt.use_minimized_lll = false;
            all_ok = ProcessQuadraticFind<T, Tint>(file, opt);
          } else if (mode == "hermitian") {
            all_ok = ProcessHermitian<T, Tint>(file);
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
