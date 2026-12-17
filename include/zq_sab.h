/*
 * zq_sab.h -- GP25 sparse amortized blind rotation over Z_Q (output ring).
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Replaces, on the output ring only, the GP25 functions setup_tv_xb,
 * RGSW_monomial_mul (CMUX / NCMUX), sub_a (binary and ternary) and the
 * sample extraction. Inputs come from the 2^64 world as rotation amounts
 * (rot_b, rot_a in Z_2N) and a test vector already switched to Z_Q.
 *
 * Memory: the accumulator array is ONE contiguous block
 *     acc[in_N][2][N]   (acc + j*2N = a_j, acc + j*2N + N = b_j),
 * and RGSW_monomial_mul ping-pongs with a second block of the same shape.
 *
 * Keys (all NTT domain, contiguous):
 *     brk  [h+1][r_prec][2*ell][2][N]   brk[t][i] = RGSW(bit i of the t-th gap)
 *     sign [h][2*ell][2][N]              ternary only: RGSW(s_t == -1)
 *     aut  [ell_ks][2][N]                key switch s(X^(2N-1)) -> s(X)
 */
#pragma once
#include <stdint.h>
#include <stdbool.h>
#include "zq_rlwe.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
  uint32_t N, in_N, r_prec, h;
  bool ternary;
  zq_gadget gad;      /* RGSW gadget (ell, Bg_bit of the parameter set) */
  zq_gadget gad_ks;   /* automorphism key-switching gadget */
  zq_t * brk;
  zq_t * sign;        /* NULL unless ternary */
  zq_t * aut;
} zq_sab_keys;

size_t zq_sab_rgsw_words(const zq_sab_keys * k);   /* 2*ell*2*N */
size_t zq_sab_aut_words(const zq_sab_keys * k);    /* ell_ks*2*N */
zq_t * zq_sab_brk(const zq_sab_keys * k, uint32_t t, uint32_t bit);
zq_t * zq_sab_sign(const zq_sab_keys * k, uint32_t t);
void zq_sab_keys_alloc(zq_sab_keys * k);           /* allocates brk / sign / aut */
void zq_sab_keys_free(zq_sab_keys * k);

/* checkpoint callback: called with the block that holds the current accumulator */
enum {
  ZQ_SAB_CP_TV = 0,     /* after setup_tv_xb                                   */
  ZQ_SAB_CP_LAYER = 1,  /* after CMUX layer `layer` of monomial multiplication t */
  ZQ_SAB_CP_MONO = 2,   /* after monomial multiplication t (back in acc)       */
  ZQ_SAB_CP_SUBA = 3    /* after sub_a t                                        */
};
typedef void (*zq_sab_hook)(void * user, int kind, uint32_t t, uint32_t layer, const zq_t * acc);

typedef struct {
  const zq_sab_keys * keys;
  zq_t * acc;          /* [in_N][2][N] */
  zq_t * acc2;         /* [in_N][2][N] */
  zq_t * tmp;          /* [2][N] */
  zq_ctx ctx;
  zq_sab_hook hook;
  void * hook_user;
  /* statistics (seconds / counts), accumulated over calls */
  double t_setup, t_mono, t_suba, t_extract;
  uint64_t n_cmux, n_ncmux, n_suba_extprod;
} zq_sab;

void zq_sab_init(zq_sab * st, const zq_sab_keys * keys);
void zq_sab_free(zq_sab * st);
zq_t * zq_sab_acc_rlwe(const zq_sab * st, uint32_t j);

/* rotation amounts computed from the 2^64 input RLWE, exactly as GP25:
 *   rot_b[i] = torus2int(b[i] + 2^(63 - b_prec), log2(2N))   (setup_tv_xb)
 *   rot_a[i] = torus2int(a[i], log2(2N))                     (mod_switch_a, non-odd) */
void zq_sab_rot_b(uint64_t * rot, const uint64_t * b, uint32_t in_N, uint32_t N, uint32_t b_prec);
void zq_sab_rot_a(uint64_t * rot, const uint64_t * a, uint32_t in_N, uint32_t N);

/* acc[i] = tv * X^rot_b[i]; tv: [2][N] in Z_Q */
void zq_sab_setup_tv_xb(zq_sab * st, const zq_t * tv, const uint64_t * rot_b);
/* acc <- acc * X^(gap_t) using brk[t][0..r_prec-1] (GP25 RGSW_monomial_mul) */
void zq_sab_monomial_mul(zq_sab * st, uint32_t t);
/* GP25 sub_a for binary / ternary secrets, key index t */
void zq_sab_sub_a(zq_sab * st, const uint64_t * rot_a, uint32_t t);
/* GP25 sparse_mul: for t < h { monomial_mul(t); sub_a(t) }; monomial_mul(h) */
void zq_sab_sparse_mul(zq_sab * st, const uint64_t * rot_a);
/* lwe[in_N][N+1]: sample extraction of coefficient 0 of every accumulator */
void zq_sab_extract(zq_sab * st, zq_t * lwe);

#ifdef __cplusplus
}
#endif
