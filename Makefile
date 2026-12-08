# Location of the RELIC library
LIBS_DIR=/usr/local/soft/relic-0.7.0

# Used Libraries
LIBS_NAME=relic_s gmp rt

# Optimisation flags
OPTFLAGS += -Ofast -march=native

# Comment/Uncomment compilation variants
# -DVESPO_SUB_TIMINGS			# detailed timings
# -DCLOCKTYPE=CLOCK_REALTIME		# using the parallel version
# -DVESPO_RELIC_LIMIT_MAX_ALLOC		# limiting RELIC allocation
# -DVESPO_NOTSECURE			# only not benchmarking setup
# -DVESPO_PWRTABLVL			# precomp. lvl. encipher
# -DVESPO_CHECKERS			# Debug: adding checkers
# -DDEBUG				# Debug: general logs
TIMFLAGS = -DVESPO_SUB_TIMINGS
PARFLAGS = -DCLOCKTYPE=CLOCK_REALTIME -fopenmp
LIMFLAGS = -DVESPO_RELIC_LIMIT_MAX_ALLOC=4096
#SECFLAGS = -DVESPO_NOTSECURE=100
SECFLAGS = -DVESPO_PWRTABLVL=5
CHKFLAGS += -DVESPO_CHECKERS
DBGFLAGS += -DDEBUG

# Get all compilation variants
VARFLAGS  = ${PARFLAGS} ${SECFLAGS} ${TIMFLAGS}
VARFLAGS += ${LIMFLAGS} # ${CHKFLAGS} ${DBGFLAGS}

# Benchmaring executable
#EXE=ciphered_poly_evals_bench
EXE=vespo_bench
SRC=${EXE:%=%.cpp}
DEP=vespo_library.h vespo_library.inl

all: ${EXE}


# Generic compilation
LOADINGLIBS=${LIBS_NAME:%=-l%}
INCLUDES=${LIBS_DIR:%=-I%/include}
LIBFLAGS=${LIBS_DIR:%=-L%/lib}

CXXFLAGS += ${OPTFLAGS} ${VARFLAGS} ${INCLUDES}
LDFLAGS += ${LIBFLAGS}
LOADLIBES += ${LOADINGLIBS}

# Prevents the stack to be executable
LDFLAGS += -z noexecstack

${EXE}: ${SRC} ${DEP}
	$(LINK.cpp) $< $(LOADLIBES) $(LDLIBS) -o $@
