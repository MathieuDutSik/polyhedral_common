PROGRAM		= GRP_ListMat_Vdiag_EXT_Automorphism GRP_ListMat_Vdiag_EXT_Isomorphism LATT_near GRP_ListMat_Vdiag_EXT_Invariant LATT_IndefiniteReduction POLY_dual_description_group POLY_cdd_LinearProgramming LATT_Automorphism LATT_Isomorphism LATT_canonicalize POLY_redundancyGroup SHORT_TestRealizability CP_TestCompletePositivity CP_TestCopositivity
#PROGRAM		= LATT_Automorphism
#PROGRAM		= LATT_Isomorphism
#PROGRAM		= POLY_sampling_facets

OBJECTS		= $(PROGRAM:%=%.o)

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_matrix -I../src_comb -I../src_graph -I../src_group -I../src_latt -I../src_poly -I../src_isotropy -I../src_lorentzian -I../permutalib/src -I../src_short -I../src_copos -I../src_perfect -I../src_dualdesc -I.
#CFLAGS 		= -I$(GMP_INCDIR) -I$(BOOST_INCDIR) -isystem $(EIGEN_PATH) $(NAUTY_INCLUDE) -DOSCAR_USE_BOOST_GMP_BINDINGS -DDISABLE_MPQ_CLASS
CFLAGS 		= -I$(GMP_INCDIR) -I$(BOOST_INCDIR) -isystem $(EIGEN_PATH) $(NAUTY_INCLUDE) -DDISABLE_FP_CLASS
CHASHMAP	= -I../basic_common_cpp/sparse-map/include/tsl/ -I../basic_common_cpp/robin-map/include/tsl/ -I../basic_common_cpp/hopscotch-map/include/tsl/

#CDEFS           = -DDEBUG -DSANITY_CHECK -DTIMINGS
CDEFS           = -DGMP_POOL $(CHOICE_COMPILATION)

CTOTAL          = -std=c++20 $(CLOCAL) $(CFLAGS) $(CHASHMAP) $(CDEFS)

LIBS		= -lm $(GMP_CXX_LINK) -pthread $(BOOST_LINK) $(NAUTY_LINK)

# Optional flint arithmetic: build with `make ENABLE_FLINT_SUPPORT=1`.
# FLINT_INCDIR / FLINT_LINK can be set in the environment; the defaults
# assume flint is installed next to gmp. The sources here are symlinks into
# the other directories, so they already carry their flint branches.
ifeq ($(ENABLE_FLINT_SUPPORT),1)
FLINT_INCDIR	?= $(GMP_INCDIR)
FLINT_LINK	?= -lflint
CTOTAL		+= -DENABLE_FLINT_SUPPORT -I$(FLINT_INCDIR)
LIBS		+= $(FLINT_LINK)
endif

# The GMP arithmetics (gmp, mpq_class, mpz_class) are left out of the
# programs with `make DISABLE_GMP_ARITHMETIC=1`, for a build with flint: each
# arithmetic is a full copy of the computation. GMP stays linked.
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
	$(CXX) $(OUTPUTFLAG) $@ $(CTOTAL) $(CDEPS) $(NOLINKFLAG) $<

all:	$(PROGRAM)

$(PROGRAM): 	$(OBJECTS)
		@echo
		@echo link $@
		$(CXX) $(DEBUGFLAG) $@.o $(LIBS) -o $@

clean:;
	rm -f *.o
	rm -f *.d
	rm -f $(PROGRAM)

# The header dependencies, written by the compiler as it compiles (-MMD),
# so that a change to a header rebuilds the objects that include it.
-include $(OBJECTS:.o=.d)
