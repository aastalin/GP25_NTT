# Modified 2026: optional integer NTT backend (BACKEND=NTT) and test options; see NTT_BACKEND.md.
MOSFHET_DIR = ./src/mosfhet
include $(MOSFHET_DIR)/Makefile.def
INCLUDE_DIRS += ./include/
KEY=BINARY
PARAM=SET_2_3

SRC = sparse_amortized_bootstrap.c
SRC_SELF = $(addprefix ./src/, $(SRC))

# Optional integer-NTT backend for the output ring (see NTT_BACKEND.md).
# Nothing below changes the default build. Give the options on the make command
# line (the empty defaults keep variables of the same name in the environment
# out), and use make -B when changing them:
#   make -B BACKEND=NTT   output ring over Z_Q, Q = 2^62 - 2^16 + 1
#   SEED=n                deterministic randomness, tests only (FFT and NTT builds alike)
#   NOISE=1               MEASURE_NOISE report
#   TIMING=1              CMUX micro-benchmark FFT vs NTT and stage times (BACKEND=NTT only)
#   HASH=1                SHAKE256 of the accumulator array at every checkpoint (BACKEND=NTT only)
#   DUMP=dir              HASH=1 plus binary dumps of the first bootstrap (BACKEND=NTT only)
# NOISE, TIMING and HASH are off when empty or 0.
BACKEND =
SEED =
NOISE =
TIMING =
HASH =
DUMP =
ntt_on = $(filter-out 0,$(strip $(1)))
NTT_SRC = $(addprefix ./src/, zq.c zq_rlwe.c zq_sab.c)
NTT_FLAGS =
ifneq ($(filter-out NTT,$(BACKEND)),)
$(error BACKEND=$(BACKEND): the only alternative backend is BACKEND=NTT)
endif
ifeq ($(strip $(BACKEND)),NTT)
SRC_SELF += $(NTT_SRC) ./src/sab_ntt.c
NTT_FLAGS += -DBACKEND_NTT
else ifneq ($(call ntt_on,$(TIMING))$(call ntt_on,$(HASH))$(strip $(DUMP)),)
$(error TIMING, HASH and DUMP need BACKEND=NTT)
endif
ifneq ($(strip $(SEED)),)
NTT_FLAGS += -DFIXED_SEED=$(strip $(SEED))ULL
$(info SEED=$(strip $(SEED)): deterministic randomness, for tests only)
endif
ifneq ($(call ntt_on,$(NOISE)),)
NTT_FLAGS += -DMEASURE_NOISE
endif
ifneq ($(call ntt_on,$(TIMING)),)
NTT_FLAGS += -DSAB_TIMING
endif
ifneq ($(call ntt_on,$(HASH)),)
NTT_FLAGS += -DNTT_HASH
endif
ifneq ($(strip $(DUMP)),)
NTT_FLAGS += -DNTT_HASH '-DNTT_DUMP_DIR="$(strip $(DUMP))"'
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
