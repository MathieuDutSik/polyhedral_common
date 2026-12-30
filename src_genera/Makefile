PROGRAM		= GENUS_Isotropy GENUS_Enumerate GENUS_LocalDensity GENUS_IsometryMass GENUS_ComponentMass GENUS_MaximalOrder GENUS_EnumerateIsometry GENUS_GlueIsometry GENUS_HermitianPieces GENUS_SpinorGenera GENUS_GetGenusFromLattice GENUS_GenusSymbols GENUS_HermitianEnumerate GENUS_HermitianGenusOfLattice GENUS_IndefiniteRepresentatives GENUS_HermitianGenera GENUS_HermitianIndefinite GENUS_QuadraticIndefinite GENUS_QuadraticEnumerate GENUS_ThetaSeries GENUS_DiscriminantForm Bench_InvariantCost

OBJECTS		= $(PROGRAM:%=%.o)

#CC		= icpc -std=c++20 -Wall -g -O2
#CC		= clang++ -Weverything -std=c++20
#CC		= clang++ -g -Weverything -fsanitize=thread -fsanitize=undefined -fsanitize=bool -fsanitize=bounds -fsanitize=bounds -fsanitize=return -fsanitize=null -std=c++20
#CC		= clang++ -O2 -Weverything -std=c++20 -DDEBUG
#CC              = /usr/share/clang/scan-build-3.8/libexec/c++-analyzer -std=c++20 -O2
#CC              = /home/mathieu/opt/gcc-6.3.0/bin/g++ -std=c++20 -O3
#CC		= g++ -std=c++20 -Wall -Wextra -g -O2 -ftemplate-backtrace-limit=0 -fsanitize=float-divide-by-zero -fsignaling-nans -fsanitize=thread -fsanitize=undefined -fsanitize=bool -fsanitize=bounds
CC		= g++ -std=c++20 -Wall -Wextra -O3

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_number_param -I../src_matrix -I../src_graph -I../src_comb -I../src_group -I../src_poly -I../permutalib/src -I../src_lorentzian -I../src_isotropy -I../src_dualdesc -I../src_short -I../src_enum_schemes -I../src_latt -I.
CFLAGS 		= -I$(GMP_INCDIR) -I$(LIBBLISS_INCDIR) -I$(BOOST_INCDIR) -isystem $(EIGEN_PATH) $(NAUTY_INCLUDE)
CHASHMAP        = -I../basic_common_cpp/sparse-map/include/tsl/ -I../basic_common_cpp/robin-map/include/tsl/ -I../basic_common_cpp/hopscotch-map/include/tsl/
#CDEFS           = -DDEBUG_CANONIC -DTIMINGS
#CDEFS           = -DCHECK_SHVEC
CDEFS           = -DGMP_POOL
#CDEFS           =
CTOTAL          = $(CLOCAL) $(CFLAGS) $(CHASHMAP) $(CDEFS)

# No $(BOOST_LINK) here: it holds Boost.MPI (and so Open MPI, hwloc, pmix,
# libevent), which only the MPI programs below use, and the macOS linker keeps
# every library it is given, whose loading then cost 14 ms of the 25 ms that
# any of these programs took to start (measured on GENUS_Enumerate). Boost is
# used by the other programs through headers only.
LIBS		= -lm $(GMP_CXX_LINK) -pthread $(LIBBLISS_LINK) $(NAUTY_LINK)

# MPFR, with the mpfrc++ wrapper of basic_common_cpp/ExternalLib, for the
# L-values of MassQuadraticHeckeL.h.
MPFR_INCDIR	?= $(GMP_INCDIR)
MPFR_LINK	?= -lmpfr
CTOTAL		+= -I$(MPFR_INCDIR) -I../basic_common_cpp/ExternalLib/mpfrc++-3.7.2
LIBS		+= $(MPFR_LINK)

# Optional flint arithmetic: build with `make ENABLE_FLINT_SUPPORT=1`.
# FLINT_INCDIR / FLINT_LINK can be set in the environment; the defaults
# assume flint is installed next to gmp.
ifeq ($(ENABLE_FLINT_SUPPORT),1)
FLINT_INCDIR	?= $(GMP_INCDIR)
FLINT_LINK	?= -lflint
CTOTAL		+= -DENABLE_FLINT_SUPPORT -I$(FLINT_INCDIR)
LIBS		+= $(FLINT_LINK)
endif

# The GMP arithmetics (arithmetic=gmp) are left out of the programs with
# `make DISABLE_GMP_ARITHMETIC=1`, for a build with flint: each arithmetic is
# a full copy of the computation, and the compilation of the largest
# programs with both does not fit in 4 GB. GMP stays linked.
ifeq ($(DISABLE_GMP_ARITHMETIC),1)
CTOTAL		+= -DDISABLE_GMP_ARITHMETIC
endif

# Optional boost multiprecision arithmetics (the gmp_boost / multi_boost
# entries, and the mpq_rational / cpp_rational / mpz_int / cpp_int ones where
# the arithmetics are named by type). They duplicate what gmp already does and
# exist as a consistency check, so they are not compiled by default: build with
# `make ENABLE_BOOST_TYPES=1` to get them. Boost.Multiprecision is header only,
# so this only adds a define.
ifeq ($(ENABLE_BOOST_TYPES),1)
CTOTAL		+= -DENABLE_BOOST_TYPES
endif

%.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CTOTAL) $(CDEPS) $(NOLINKFLAG) $<

all:	$(PROGRAM)

$(PROGRAM): %: %.o
		@echo
		@echo link $@
		$(CC) $(DEBUGFLAG) $@.o $(LIBS) -o $@

# The MPI programs, not in PROGRAM: they need Boost.MPI and an MPI library,
# which the other programs do not. Build with `make GENUS_MPI_Enumerate`.
MPI_PROGRAM	= GENUS_MPI_Enumerate GENUS_MPI_AlgebraicModularForms
MPI_CFLAGS	= $(shell pkg-config --cflags ompi)
MPI_LIBS	= $(shell pkg-config --libs ompi) $(MPI_LINK_CPP)

$(MPI_PROGRAM:%=%.o): %.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CTOTAL) $(MPI_CFLAGS) $(CDEPS) $(NOLINKFLAG) $<

$(MPI_PROGRAM): %: %.o
	@echo
	@echo link $@
	$(CC) $(DEBUGFLAG) $@.o $(LIBS) $(BOOST_LINK) $(MPI_LIBS) -o $@

clean:;
	rm -f *.o
	rm -f *.d
	rm -f $(PROGRAM) $(MPI_PROGRAM)

# The header dependencies, written by the compiler as it compiles (-MMD),
# so that a change to a header rebuilds the objects that include it.
-include $(OBJECTS:.o=.d) $(MPI_PROGRAM:%=%.d)
