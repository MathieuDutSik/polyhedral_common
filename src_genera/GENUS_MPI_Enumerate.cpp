// Copyright (C) 2026 Mathieu Dutour Sikiric <mathieu.dutour@gmail.com>
// clang-format off
#include "NumberTheory.h"
#include "Group.h"
#include "Permutation.h"
#include "GenusEnumerationMPI.h"
#include "Arithmetic_dispatch_types.h"
#include <string>
#include <vector>
// clang-format on

/*
  GENUS_MPI_Enumerate: the enumeration of GENUS_Enumerate over MPI (see
  GenusEnumerationMPI.h), with the same namelist, its arithmetic included
  (gmp by default). Every process reads the namelist and computes the same
  input; rank 0 writes the result. An odd genus is enumerated through the
  genus of its even sublattices, each node then turning its even classes
  into odd ones.
 */

template <typename T, typename Tint>
void process(boost::mpi::communicator &comm, FullNamelist const &eFull,
             std::ostream &os) {
  using Tidx = uint32_t;
  using Telt = permutalib::SingleSidedPerm<Tidx>;
  using Tgroup = permutalib::Group<Telt, mpz_class>;
  using Tmass = typename GenusEnumerationResult<T, Tint, Tgroup>::Tmass;
  int i_rank = comm.rank();
  GenusEnumerationInput<T, Tint, Tgroup> input =
      ReadGenusEnumerationInput<T, Tint, Tgroup>(eFull, os);
  WriteGenusEnumerationInput(os, input);
  if (!GenusMPISupportsSpec(input.spec)) {
    if (i_rank == 0) {
      std::cerr << "GENUS_MPI_Enumerate: the recognition must be canonical or "
                   "invariant and the strategy out_prime or iterate\n";
    }
    throw TerminalException{1};
  }
  if (i_rank == 0) {
    std::cerr << "GENUS_MPI_Enumerate: " << comm.size() << " processes\n";
  }
  // an odd genus: the genus of the even sublattices, of its own mass
  GenusEvenSublatticeData<T, Tmass> data_enum{input.ListSeed, input.TotalMass};
  if (!input.even) {
    data_enum = GenusEvenSublatticeSeeds<T, Tint, Tmass>(input.ListSeed);
  }
  GenusEnumerationResult<T, Tint, Tgroup> local =
      GenusEnumerationMPI<T, Tint, Tgroup>(
          comm, data_enum.ListSeed, data_enum.TotalMass, input.prime,
          input.spec, input.max_runtime_second, os);
  // the odd classes below replace the field complete of the even ones
  bool complete = local.complete;
  if (!input.even) {
    // the odd classes over the even classes of this node
    local = GenusOddClassesOfEven<T, Tint, Tgroup>(
        input.ListSeed[0], input.TotalMass, local, input.spec.methods, os);
  }
  GenusEnumerationResult<T, Tint, Tgroup> result =
      GenusMPIGather<T, Tint, Tgroup>(comm, local, complete);
  if (i_rank == 0) {
    result.target_mass = input.TotalMass;
    result.complete = complete && result.accumulated_mass == input.TotalMass;
    Tint prime_out = (input.spec.strategy == NeighborStrategy::OutPrime)
                         ? input.prime
                         : Tint(0);
    auto f = [&](std::ostream &os_out) -> void {
      WriteGenusEnumerationResult(os_out, result, input.OutFormat,
                                  prime_out);
    };
    FILE_PrintStderrStdoutFile(input.OutFile, f);
  }
}

int main(int argc, char *argv[]) {
  boost::mpi::environment env(argc, argv);
  boost::mpi::communicator comm;
  maybe_install_gmp_pool();
  HumanTime time;
  int i_rank = comm.rank();
  // Only rank 0 reports; the other ranks write nothing.
  std::ostream null_stream(nullptr);
  std::ostream &os = (i_rank == 0) ? std::cerr : null_stream;
  try {
    FullNamelist eFull = NAMELIST_GetStandard_GENUS_ENUMERATE();
    if (argc != 2) {
      if (i_rank == 0) {
        std::cerr << "This program is used as\n";
        std::cerr << "mpirun -np [N] GENUS_MPI_Enumerate [file.nml]\n";
        std::cerr << "with file.nml the namelist of GENUS_Enumerate\n";
        eFull.NAMELIST_WriteNamelistFile(std::cerr, true);
      }
      return -1;
    }
    NAMELIST_ReadNamelistFile(argv[1], eFull);
    if (!eFull.get_block("METHOD").get_bool("use_mass")) {
      if (i_rank == 0) {
        std::cerr << "GENUS_MPI_Enumerate: use_mass = F is for debugging, it "
                     "is only possible in GENUS_Enumerate\n";
      }
      throw TerminalException{1};
    }
    std::string arith = GetNamelistStringEntry(eFull, "DATA", "arithmetic");
    ArithmeticDispatch dispatch;
    add_rational_integer_arithmetics_by_library<false>(
        dispatch, [&]<typename T, typename Tint>() -> void {
          process<T, Tint>(comm, eFull, os);
        });
    dispatch.run(arith);
    if (i_rank == 0) {
      std::cerr << "Normal termination of GENUS_MPI_Enumerate\n";
    }
  } catch (TerminalException const &e) {
    std::cerr << "Error in GENUS_MPI_Enumerate on rank " << i_rank << "\n";
    comm.abort(e.eVal);
  }
  if (i_rank == 0) {
    runtime(time);
  }
}
