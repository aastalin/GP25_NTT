/*
 * zq.h -- arithmetic in Z_Q and the negacyclic NTT over Z_Q[X]/(X^N + 1).
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * This is the only interface that knows how an element of Z_Q is stored.
 * The arithmetic above it (zq_rlwe.c, zq_sab.c) only calls the functions
 * declared here; the only other assumption it makes is that the zero element
 * is the all-zero word (memset). The single-prime assumptions elsewhere
 * (ZQ_MAX_LOG_N, zq_q_u64, the unit tests, the Python reference, dumped words)
 * are listed in NTT_BACKEND.md section 8.
 *
 * Current implementation (src/zq.c): one 62-bit prime
 *
 *     Q = 2^62 - 2^16 + 1 = 0x3fffffffffff0001,   Q - 1 = 2^16 * 3 * 47 * 178481 * 2796203
 *
 * stored as one uint64_t, always canonical (0 <= x < Q) on entry and on exit
 * of every function.
 *
 * Swapping in a 2 x 31-bit RNS backend means re-implementing exactly these
 * functions (a zq_t would then carry the two residues packed in one uint64_t,
 * low half mod q0 and high half mod q1), so every buffer keeps its size and
 * layout. The places that need the integer value of an element (gadget
 * decomposition and the 2^64 <-> Q modulus switches) are the functions
 * zq_scale_round_pow2(), zq_to_torus64(), zq_from_torus64(), zq_to_centered()
 * and zq_to_u64(), so CRT reconstruction would live only there.
 *
 * NTT definition (this is what the NTT-domain keys in the dumps contain):
 *     psi   = primitive 2N-th root of unity, psi = w^(2^16 / (2N)) where
 *             w = 7^((Q-1)/2^16) and 7 is the smallest quadratic non-residue mod Q
 *             (N = 2048: psi = 3710688476054411196)
 *     NTT(a)[k] = a(psi^(2*brv(k) + 1)) mod Q,  k = 0..N-1,
 *             brv = bit reversal on log2(N) bits.
 *     INTT is the exact inverse (it includes the factor N^-1).
 */
#pragma once
#include <stdint.h>
#include <stddef.h>

#ifdef __cplusplus
extern "C" {
#endif

typedef uint64_t zq_t;

#define ZQ_MAX_LOG_N 15  /* single-prime backend: 2N must divide Q - 1 = 2^16 * odd */

/* --- modulus information ------------------------------------------------ */
const char * zq_backend_name(void);
uint32_t zq_bits(void);           /* bit length of Q (62); the gadget needs ell*Bg_bit <= zq_bits() */
double   zq_q_as_double(void);    /* Q as a double (noise scaling only) */
uint64_t zq_q_u64(void);          /* Q for the single-prime backend (documentation / dumps) */

/* --- scalar arithmetic (inputs and outputs canonical) --------------------- */
zq_t zq_add(zq_t a, zq_t b);
zq_t zq_sub(zq_t a, zq_t b);
zq_t zq_neg(zq_t a);
zq_t zq_mul(zq_t a, zq_t b);
zq_t zq_pow(zq_t a, uint64_t e);
zq_t zq_from_int64(int64_t x);        /* x mod Q */
int64_t zq_to_centered(zq_t a);       /* representative in (-Q/2, Q/2] */
uint64_t zq_to_u64(zq_t a);           /* representative in [0, Q) (printing, manifests) */

/* Modulus switches between the 2^64 torus of MOSFHET and Z_Q, exactly:
 *   zq_from_torus64(t) = floor((t * Q + 2^63) / 2^64), and Q maps to 0
 *   zq_to_torus64(x)   = floor((x * 2^64 + (Q - 1)/2) / Q)      (< 2^64)
 * i.e. rounding to the nearest integer. zq_to_torus64 never meets a tie (Q is
 * odd). zq_from_torus64 meets exactly one, t = 2^63 (t*Q/2^64 = Q/2), which the
 * formula rounds up to (Q + 1)/2: other implementations must use the formula
 * as written, not just "round to nearest". */
zq_t     zq_from_torus64(uint64_t t);
uint64_t zq_to_torus64(zq_t x);

/* round(x * 2^s / Q) for 1 <= s <= 62. The result lies in [0, 2^s].
 * Used by the approximate gadget decomposition. */
uint64_t zq_scale_round_pow2(zq_t x, uint32_t s);

/* round(Q / 2^k) for 1 <= k <= 62 (round half up): the approximate gadget entry. */
zq_t zq_round_q_over_pow2(uint32_t k);

/* Uniform sampling: feed 64 fresh random bits; returns 1 and writes *out
 * if they are accepted (rejection sampling), 0 if the caller must retry. */
int zq_try_uniform(uint64_t random_bits, zq_t * out);

/* --- negacyclic NTT, N a power of two, 2 <= N <= 2^ZQ_MAX_LOG_N -----------
 * The twiddle tables are built on the first call for each N and that is not
 * thread-safe: make one call per N before using the NTT from several threads
 * (the reference itself is single-threaded; zq_ctx scratch is per thread). */
void zq_ntt_forward(zq_t * p, uint32_t N);  /* in place: coefficients -> NTT domain */
void zq_ntt_inverse(zq_t * p, uint32_t N);  /* in place: NTT domain -> coefficients */
zq_t zq_ntt_psi(uint32_t N);                /* the 2N-th root of unity used above */

#ifdef __cplusplus
}
#endif
