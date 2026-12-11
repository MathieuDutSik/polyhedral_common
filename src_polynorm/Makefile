PROGRAM		= POLYNORM_Packing POLYNORM_Covering \
		  POLYNORM_OptimalLattice POLYNORM_LatticeCertify \
		  POLYNORM_BetkeHenk POLYNORM_MaxKissing \
		  POLYNORM_MinimalCoveringPolytope POLYNORM_IsMinimalCovering \
		  POLYNORM_CoveringPath POLYNORM_PackingContacts

OBJECTS		= $(PROGRAM:%=%.o)

CC		= g++ -std=c++20 -Wall -Wextra -O3

NOLINKFLAG 	= -c
CDEPS           = -MMD -MP
OUTPUTFLAG 	= -o

CLOCAL          = -I../src_basic -I../src_number -I../src_matrix -I../src_graph -I../src_comb -I../src_group -I../src_poly -I../permutalib/src -I../src_lorentzian -I../src_dualdesc -I../src_isotropy -I../src_short -I../src_enum_schemes -I../src_latt -I.
CFLAGS 		= -I$(GMP_INCDIR) -I$(LIBBLISS_INCDIR) -I$(BOOST_INCDIR) -isystem $(EIGEN_PATH) $(NAUTY_INCLUDE)
CHASHMAP        = -I../basic_common_cpp/sparse-map/include/tsl/ -I../basic_common_cpp/robin-map/include/tsl/ -I../basic_common_cpp/hopscotch-map/include/tsl/

#CDEFS           = -DDEBUG_POLYNORM_COVERING -DSANITY_CHECK_POLYNORM_COVERING -DTIMINGS_POLYNORM_COVERING
CDEFS           = -DGMP_POOL $(CHOICE_COMPILATION)

CTOTAL          = $(CLOCAL) $(CFLAGS) $(CHASHMAP) $(CDEFS)

LIBS		= -lm $(GMP_CXX_LINK) -pthread $(LIBBLISS_LINK) $(BOOST_LINK) $(NAUTY_LINK)

# Optional flint arithmetic: build with `make ENABLE_FLINT_SUPPORT=1`.
# FLINT_INCDIR / FLINT_LINK can be set in the environment; the defaults
# assume flint is installed next to gmp.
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

%.o: %.cpp
	@echo
	@echo compile $<
	$(CC) $(OUTPUTFLAG) $@ $(CTOTAL) $(CDEPS) $(NOLINKFLAG) $<

all:	$(PROGRAM)

$(PROGRAM): 	$(OBJECTS)
		@echo
		@echo link $@
		$(CC) $@.o $(LIBS) -o $@

clean:;
	rm -f *.o
	rm -f *.d
	rm -f $(PROGRAM)

# The programs are thin drivers over the headers, so a header edit must
# force a rebuild.
$(OBJECTS): PolyNorm_Basic.h PolyNorm_Packing.h PolyNorm_Covering.h \
	    PolyNorm_LatticeOpt.h PolyNorm_Packing2D.h PolyNorm_BetkeHenk.h \
	    PolyNorm_PackingContacts.h PolyNorm_Kissing.h \
	    PolyNorm_MinimalCovering.h PolyNorm_CoveringPath.h

# The header dependencies, written by the compiler as it compiles (-MMD),
# so that a change to a header rebuilds the objects that include it.
-include $(OBJECTS:.o=.d)
