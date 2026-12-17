/*
 * zq_rlwe.h -- RLWE / RGSW operations over Z_Q[X]/(X^N + 1), k = 1.
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Plain-array reference for the GP25 output ring. All buffers are flat
 * arrays of zq_t (one uint64 word per coefficient), row-major:
 *
 *   rlwe   [2][N]         a, then b.  phase = b - a*s
 *   lwe    [N+1]          a[0..N-1], then b.  phase = b - <a, s>
 *   rgsw   [2*ell][2][N]  NTT domain. Row i < ell encrypts 0 with m*g_i added
 *                         to a; row ell+i encrypts 0 with m*g_i added to b
 *                         (same row order as MOSFHET's TRGSW for k = 1).
 *   kskey  [ell][2][N]    NTT domain. Row j encrypts s_from * g_j under s, where
 *                         s_from is the key switched from (s(X^(2N-1)) for NCMUX).
 *
 * Gadget (approximate, Q is not a power of two):
 *   B = 2^bg_bit, g_i = round(Q / B^(i+1)), i = 0..ell-1, bg_bit >= 2, ell*bg_bit <= 62.
 *   decomposition of x in Z_Q:
 *     y = round(x * B^ell / Q) mod B^ell                  (zq_scale_round_pow2)
 *     z = (y + sum_i (B/2) * B^i) mod B^ell
 *     d_i = ((z >> ((ell-1-i)*bg_bit)) & (B-1)) - B/2       in [-B/2, B/2)
 *   so that sum_i d_i * g_i = x + err (mod Q),
 *   |err| <= Q / (2 B^ell) + ell * B / 4.
 */
#pragma once
#include <stdint.h>
#include <stdbool.h>
#include <stddef.h>
#include "zq.h"

#ifdef __cplusplus
extern "C" {
#endif

#define ZQ_MAX_ELL 3

typedef struct {
  uint32_t ell, bg_bit;
  zq_t g[ZQ_MAX_ELL];        /* g_i = round(Q / B^(i+1)) */
} zq_gadget;

void zq_gadget_init(zq_gadget * g, uint32_t ell, uint32_t bg_bit);
/* digits d[0..ell-1], each in [-B/2, B/2) */
void zq_gadget_decompose(int64_t * d, zq_t x, const zq_gadget * g);
/* out[i][c] = d_i(in[c]) mapped into Z_Q, for i < ell, c < N.  out: [ell][N] */
void zq_poly_decompose(zq_t * out, const zq_t * in, uint32_t N, const zq_gadget * g);

/* ---- randomness (SHAKE256 stream; keys use their own stream) ------------- */
typedef struct {
  uint64_t state[25];
  uint8_t buf[136];
  uint32_t pos;
} zq_rng;

void     zq_rng_init(zq_rng * r, const uint8_t * seed, size_t len);
uint64_t zq_rng_u64(zq_rng * r);
zq_t     zq_rng_uniform(zq_rng * r);           /* uniform in Z_Q */
double   zq_rng_normal(zq_rng * r);            /* N(0, 1), Box-Muller */
/* round(Q * x), x ~ N(0, sigma^2): sigma is relative to the modulus,
 * the same convention as MOSFHET's torus sigma */
zq_t     zq_rng_noise(zq_rng * r, double sigma);

/* ---- scratch shared by the operations below ------------------------------ */
typedef struct {
  uint32_t N;
  zq_gadget gad;      /* external product (RGSW) gadget */
  zq_gadget gad_ks;   /* key switching gadget */
  zq_t * dig;         /* [2*ZQ_MAX_ELL][N] decomposed digits (then NTT) */
  zq_t * acc;         /* [2][N] NTT-domain accumulator */
  zq_t * t0, * t1, * t2;   /* [2][N] temporaries */
} zq_ctx;

void zq_ctx_init(zq_ctx * c, uint32_t N, const zq_gadget * gad, const zq_gadget * gad_ks);
void zq_ctx_free(zq_ctx * c);

/* ---- polynomial helpers (coefficient domain, length N) ------------------- */
void zq_poly_add(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);
void zq_poly_sub(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);
void zq_poly_neg(zq_t * out, const zq_t * a, uint32_t N);
/* out = in * X^e (negacyclic), e taken mod 2N; out != in */
void zq_poly_mul_xai(zq_t * out, const zq_t * in, uint64_t e, uint32_t N);
/* out = in * (X^e - 1); out != in */
void zq_poly_mul_xai_minus_1(zq_t * out, const zq_t * in, uint64_t e, uint32_t N);
/* out(X) = in(X^gen), gen odd; out != in (MOSFHET polynomial_permute) */
void zq_poly_permute(zq_t * out, const zq_t * in, uint64_t gen, uint32_t N);
/* out = a * b (negacyclic) through the NTT; any aliasing allowed */
void zq_poly_mul(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);
/* NTT domain: out += a .* b */
void zq_ntt_mul_addto(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);

/* ---- RLWE (coefficient domain [2][N]) ------------------------------------- */
void zq_rlwe_add(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);
void zq_rlwe_sub(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N);
void zq_rlwe_mul_xai(zq_t * out, const zq_t * in, uint64_t e, uint32_t N);
void zq_rlwe_mul_xai_minus_1(zq_t * out, const zq_t * in, uint64_t e, uint32_t N);
/* out = in (.) C, C an RGSW in the NTT domain. out may alias in. */
void zq_rlwe_extprod(zq_t * out, const zq_t * in, const zq_t * C, zq_ctx * c);
/* out = in1 + C (.) (in2 - in1). out may alias in1 or in2. */
void zq_rlwe_cmux(zq_t * out, const zq_t * in1, const zq_t * in2, const zq_t * C, zq_ctx * c);
/* out = KeySwitch(in(X^gen)) back to s. K: kskey for s(X^gen) -> s. out may alias in. */
void zq_rlwe_automorphism(zq_t * out, const zq_t * in, uint64_t gen, const zq_t * K, zq_ctx * c);
/* out = CMUX(in1, Aut_{2N-1}(in2), C). out may alias in1 or in2. */
void zq_rlwe_ncmux(zq_t * out, const zq_t * in1, const zq_t * in2, const zq_t * C,
                   const zq_t * K, zq_ctx * c);
/* lwe [N+1] = SampleExtract(rlwe, idx) (MOSFHET trlwe_extract_tlwe) */
void zq_rlwe_extract(zq_t * lwe, const zq_t * rlwe, uint32_t idx, uint32_t N);
/* out[N] = b - a*s, s given in the NTT domain */
void zq_rlwe_phase(zq_t * out, const zq_t * rlwe, const zq_t * s_ntt, zq_ctx * c);
/* phase of an LWE of dimension N with secret s (coefficient domain) */
zq_t zq_lwe_phase(const zq_t * lwe, const zq_t * s, uint32_t N);

/* ---- encryption -------------------------------------------------------- */
/* out [2][N] (coefficients): a uniform, b = a*s + e + msg (msg may be NULL).
 * Randomness order: N uniform a coefficients, then N noise samples. */
void zq_rlwe_encrypt(zq_t * out, const zq_t * msg, const zq_t * s_ntt, double sigma,
                     zq_rng * rng, zq_ctx * c);
/* RGSW of m * X^e in the NTT domain, rows encrypted in order 0..2ell-1
 * (mirrors MOSFHET trgsw_monomial_sample: e with bit N set flips the sign). */
void zq_rgsw_encrypt_monomial_ntt(zq_t * out, int64_t m, uint64_t e, const zq_t * s_ntt,
                                  double sigma, zq_rng * rng, zq_ctx * c);
/* key-switching key s_in -> s (NTT domain), rows j = 0..ell_ks-1 of c->gad_ks */
void zq_kskey_encrypt_ntt(zq_t * out, const zq_t * s_in, const zq_t * s_ntt, double sigma,
                          zq_rng * rng, zq_ctx * c);

#ifdef __cplusplus
}
#endif
