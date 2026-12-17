MOSFHET_DIR = ./src/mosfhet
include $(MOSFHET_DIR)/Makefile.def
INCLUDE_DIRS += ./include/
KEY=BINARY
PARAM=SET_2_3

SRC = sparse_amortized_bootstrap.c
SRC_SELF = $(addprefix ./src/, $(SRC))

# Optional integer-NTT backend for the output ring (see NTT_BACKEND.md).
# Nothing below changes the default build.
#   make -B BACKEND=NTT   output ring over Z_Q, Q = 2^62 - 2^16 + 1
#   SEED=n                deterministic randomness (FFT and NTT builds alike)
#   NOISE=1               MEASURE_NOISE report
#   TIMING=1              CMUX micro-benchmark FFT vs NTT and stage times (with BACKEND=NTT)
#   HASH=1                SHAKE256 of the accumulator array at every checkpoint (with BACKEND=NTT)
#   DUMP=dir              HASH=1 plus binary dumps of the first bootstrap (with BACKEND=NTT)
NTT_SRC = $(addprefix ./src/, zq.c zq_rlwe.c zq_sab.c)
NTT_FLAGS =
ifeq ($(BACKEND),NTT)
SRC_SELF += $(NTT_SRC) ./src/sab_ntt.c
NTT_FLAGS += -DBACKEND_NTT
endif
ifdef SEED
NTT_FLAGS += -DFIXED_SEED=$(SEED)ULL
endif
ifdef NOISE
NTT_FLAGS += -DMEASURE_NOISE
endif
ifdef TIMING
NTT_FLAGS += -DSAB_TIMING
endif
ifdef HASH
NTT_FLAGS += -DNTT_HASH
endif
ifdef DUMP
NTT_FLAGS += -DNTT_HASH '-DNTT_DUMP_DIR="$(DUMP)"'
endif

all: main

main: $(SRC_MOSFHET) $(SRC_SELF) main.c
	$(CC) -g -o main $^ $(OPT_FLAGS) $(LIBS) -D$(KEY) -D$(PARAM) $(NTT_FLAGS)

# Unit tests of the Z_Q layer (NTT vs schoolbook, gadget, external product, ...)
ntt_test: test/ntt_tests.c $(NTT_SRC) $(MOSFHET_DIR)/src/sha3/fips202.c
	$(CC) -O2 -g -Wall -Wextra -march=native -I./include -o $@ $^ -lm

# Re-runs the blind rotation of the first bootstrap from a DUMP directory and checks the files
ntt_replay: tools/ntt_replay.c $(NTT_SRC) $(MOSFHET_DIR)/src/sha3/fips202.c
	$(CC) -O2 -g -Wall -Wextra -march=native -I./include -o $@ $^ -lm
