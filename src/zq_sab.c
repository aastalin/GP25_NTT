/*
 * zq_sab.c -- GP25 sparse amortized blind rotation over Z_Q (output ring).
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Line-by-line counterpart of the output-ring part of
 * src/sparse_amortized_bootstrap.c (setup_tv_xb, CMUX, NCMUX,
 * RGSW_monomial_mul, sub_a, sparse_mul, extraction), on contiguous Z_Q
 * buffers. Sequential on purpose: it is the bit-exact reference.
 */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "zq_sab.h"

static double zq_now(void){
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void * zq_sab_alloc(size_t bytes){
  void * p = NULL;
  if (posix_memalign(&p, 64, bytes ? bytes : 64)){ perror("zq_sab: posix_memalign"); abort(); }
  return p;
}

static uint32_t log2_u32(uint32_t x){
  uint32_t l = 0;
  while (l < 31 && (1u << l) < x) l++;
  return l;
}

/* MOSFHET torus2int: round(x * 2^log_scale / 2^64) mod 2^log_scale */
static uint64_t torus2int64(uint64_t x, uint32_t log_scale){
  return (x + (1ULL << (63 - log_scale))) >> (64 - log_scale);
}

/* ------------------------------------------------------------------------ */
/* keys                                                                      */
/* ------------------------------------------------------------------------ */

size_t zq_sab_rgsw_words(const zq_sab_keys * k){ return (size_t) 2 * k->gad.ell * 2 * k->N; }
size_t zq_sab_aut_words(const zq_sab_keys * k){ return (size_t) k->gad_ks.ell * 2 * k->N; }

zq_t * zq_sab_brk(const zq_sab_keys * k, uint32_t t, uint32_t bit){
  assert(t <= k->h && bit < k->r_prec);
  return k->brk + ((size_t) t * k->r_prec + bit) * zq_sab_rgsw_words(k);
}

zq_t * zq_sab_sign(const zq_sab_keys * k, uint32_t t){
  assert(k->ternary && t < k->h);
  return k->sign + (size_t) t * zq_sab_rgsw_words(k);
}

void zq_sab_keys_alloc(zq_sab_keys * k){
  k->brk = (zq_t *) zq_sab_alloc(sizeof(zq_t) * (size_t) (k->h + 1) * k->r_prec * zq_sab_rgsw_words(k));
  k->sign = k->ternary ? (zq_t *) zq_sab_alloc(sizeof(zq_t) * (size_t) k->h * zq_sab_rgsw_words(k)) : NULL;
  k->aut = (zq_t *) zq_sab_alloc(sizeof(zq_t) * zq_sab_aut_words(k));
}

void zq_sab_keys_free(zq_sab_keys * k){
  free(k->brk); free(k->sign); free(k->aut);
  k->brk = k->sign = k->aut = NULL;
}

/* ------------------------------------------------------------------------ */
/* state                                                                     */
/* ------------------------------------------------------------------------ */

void zq_sab_init(zq_sab * st, const zq_sab_keys * keys){
  memset(st, 0, sizeof(*st));
  st->keys = keys;
  const size_t words = (size_t) keys->in_N * 2 * keys->N;
  st->acc  = (zq_t *) zq_sab_alloc(sizeof(zq_t) * words);
  st->acc2 = (zq_t *) zq_sab_alloc(sizeof(zq_t) * words);
  st->tmp  = (zq_t *) zq_sab_alloc(sizeof(zq_t) * 2 * keys->N);
  memset(st->acc, 0, sizeof(zq_t) * words);
  memset(st->acc2, 0, sizeof(zq_t) * words);
  zq_ctx_init(&st->ctx, keys->N, &keys->gad, &keys->gad_ks);
}

void zq_sab_free(zq_sab * st){
  free(st->acc); free(st->acc2); free(st->tmp);
  zq_ctx_free(&st->ctx);
  memset(st, 0, sizeof(*st));
}

zq_t * zq_sab_acc_rlwe(const zq_sab * st, uint32_t j){
  return st->acc + (size_t) j * 2 * st->keys->N;
}

static void fire(zq_sab * st, int kind, uint32_t t, uint32_t layer, const zq_t * acc){
  if (st->hook) st->hook(st->hook_user, kind, t, layer, acc);
}

/* ------------------------------------------------------------------------ */
/* rotations from the 2^64 input                                             */
/* ------------------------------------------------------------------------ */

void zq_sab_rot_b(uint64_t * rot, const uint64_t * b, uint32_t in_N, uint32_t N, uint32_t b_prec){
  const uint32_t log_N2 = log2_u32(2 * N);
  const uint64_t prec_offset = 1ULL << (64 - b_prec - 1);
  for (uint32_t i = 0; i < in_N; i++) rot[i] = torus2int64(b[i] + prec_offset, log_N2);
}

void zq_sab_rot_a(uint64_t * rot, const uint64_t * a, uint32_t in_N, uint32_t N){
  const uint32_t log_N2 = log2_u32(2 * N);
  for (uint32_t i = 0; i < in_N; i++) rot[i] = torus2int64(a[i], log_N2);
}

/* ------------------------------------------------------------------------ */
/* blind rotation                                                            */
/* ------------------------------------------------------------------------ */

/* GP25 setup_tv_xb: acc[i] = tv * X^b_i */
void zq_sab_setup_tv_xb(zq_sab * st, const zq_t * tv, const uint64_t * rot_b){
  const double t0 = zq_now();
  const zq_sab_keys * k = st->keys;
  for (uint32_t i = 0; i < k->in_N; i++) zq_rlwe_mul_xai(zq_sab_acc_rlwe(st, i), tv, rot_b[i], k->N);
  st->t_setup += zq_now() - t0;
  fire(st, ZQ_SAB_CP_TV, 0, 0, st->acc);
}

/* GP25 RGSW_monomial_mul: p0 <- p0 * X^e, e given bit by bit in brk[t][.] */
void zq_sab_monomial_mul(zq_sab * st, uint32_t t){
  double t0 = zq_now();                 /* hooks are excluded from the timing */
  const zq_sab_keys * k = st->keys;
  const uint32_t N = k->N, in_N = k->in_N, r_prec = k->r_prec;
  const size_t stride = (size_t) 2 * N;
  zq_t * p[2] = {st->acc, st->acc2};
  for (uint32_t i = 0; i < r_prec; i++){
    const uint64_t power = 1ULL << i;
    const uint32_t out = (i + 1) & 1, in = out ^ 1;
    const zq_t * sel = zq_sab_brk(k, t, i);
    assert(power <= in_N);
    for (uint64_t j = 0; j < power; j++){
      zq_rlwe_ncmux(p[out] + j * stride, p[in] + j * stride, p[in] + (in_N - power + j) * stride,
                    sel, k->aut, &st->ctx);
    }
    for (uint64_t j = 0; j < in_N - power; j++){
      zq_rlwe_cmux(p[out] + (j + power) * stride, p[in] + (j + power) * stride, p[in] + j * stride,
                   sel, &st->ctx);
    }
    st->n_ncmux += power;
    st->n_cmux += in_N - power;
    st->t_mono += zq_now() - t0;
    fire(st, ZQ_SAB_CP_LAYER, t, i, p[out]);
    t0 = zq_now();
  }
  if (p[r_prec & 1] != st->acc) memcpy(st->acc, p[r_prec & 1], sizeof(zq_t) * in_N * stride);
  st->t_mono += zq_now() - t0;
  fire(st, ZQ_SAB_CP_MONO, t, r_prec, st->acc);
}

/* GP25 sub_a: p[i] <- p[i] * X^(a_i) (binary) or X^(a_i * s_t) with s_t = +-1 (ternary) */
void zq_sab_sub_a(zq_sab * st, const uint64_t * rot_a, uint32_t t){
  const double t0 = zq_now();
  const zq_sab_keys * k = st->keys;
  const uint32_t N = k->N;
  for (uint32_t i = 0; i < k->in_N; i++){
    zq_t * p = zq_sab_acc_rlwe(st, i);
    zq_rlwe_mul_xai(st->tmp, p, rot_a[i], N);          /* p * X^a */
    memcpy(p, st->tmp, sizeof(zq_t) * 2 * N);
    if (k->ternary){
      /* p + RGSW(s_t == -1) (.) (p * (X^(-2a) - 1)) */
      zq_rlwe_mul_xai_minus_1(st->tmp, p, (uint64_t) 0 - 2 * rot_a[i], N);
      zq_rlwe_extprod(st->tmp, st->tmp, zq_sab_sign(k, t), &st->ctx);
      zq_rlwe_add(p, p, st->tmp, N);
      st->n_suba_extprod++;
    }
  }
  st->t_suba += zq_now() - t0;
  fire(st, ZQ_SAB_CP_SUBA, t, 0, st->acc);
}

/* GP25 sparse_mul */
void zq_sab_sparse_mul(zq_sab * st, const uint64_t * rot_a){
  const zq_sab_keys * k = st->keys;
  for (uint32_t t = 0; t < k->h; t++){
    zq_sab_monomial_mul(st, t);
    zq_sab_sub_a(st, rot_a, t);
  }
  zq_sab_monomial_mul(st, k->h);
}

void zq_sab_extract(zq_sab * st, zq_t * lwe){
  const double t0 = zq_now();
  const zq_sab_keys * k = st->keys;
  for (uint32_t i = 0; i < k->in_N; i++)
    zq_rlwe_extract(lwe + (size_t) i * (k->N + 1), zq_sab_acc_rlwe(st, i), 0, k->N);
  st->t_extract += zq_now() - t0;
}
