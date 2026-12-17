/*
 * zq.c -- single-prime implementation of zq.h, Q = 2^62 - 2^16 + 1.
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Written for clarity, not speed: products are reduced with a plain 128-bit
 * '%' and the NTT is the textbook iterative Cooley-Tukey / Gentleman-Sande
 * pair with precomputed powers of psi in bit-reversed order. Every value
 * leaving this file is canonical (0 <= x < Q), so results can be compared
 * word by word with any other implementation of the same definitions
 * (GPU kernels, the Python reference in scripts/ntt_ref.py).
 */
#include <assert.h>
#include <stdio.h>
#include <stdlib.h>
#include "zq.h"

#define ZQ_Q   0x3fffffffffff0001ULL           /* 2^62 - 2^16 + 1 */
#define ZQ_QNR 7ULL                            /* smallest quadratic non-residue mod Q */
#define ZQ_TWO_ADICITY 16                      /* 2^16 || Q - 1 */

typedef unsigned __int128 u128;

const char * zq_backend_name(void){ return "single prime Q = 2^62 - 2^16 + 1"; }
uint32_t zq_bits(void){ return 62; }
double   zq_q_as_double(void){ return (double) ZQ_Q; }
uint64_t zq_q_u64(void){ return ZQ_Q; }

/* ------------------------------------------------------------------------ */
/* scalar arithmetic                                                         */
/* ------------------------------------------------------------------------ */

zq_t zq_add(zq_t a, zq_t b){
  const uint64_t c = a + b;            /* < 2Q < 2^63: no overflow */
  return c >= ZQ_Q ? c - ZQ_Q : c;
}

zq_t zq_sub(zq_t a, zq_t b){
  return a >= b ? a - b : a + (ZQ_Q - b);
}

zq_t zq_neg(zq_t a){
  return a ? ZQ_Q - a : 0;
}

zq_t zq_mul(zq_t a, zq_t b){
  return (zq_t) (((u128) a * b) % ZQ_Q);
}

zq_t zq_pow(zq_t a, uint64_t e){
  zq_t r = 1;
  while (e){
    if (e & 1) r = zq_mul(r, a);
    a = zq_mul(a, a);
    e >>= 1;
  }
  return r;
}

zq_t zq_from_int64(int64_t x){
  const int64_t r = x % (int64_t) ZQ_Q;
  return (zq_t) (r < 0 ? r + (int64_t) ZQ_Q : r);
}

uint64_t zq_to_u64(zq_t a){ return a; }

int64_t zq_to_centered(zq_t a){
  return a > ZQ_Q / 2 ? (int64_t) a - (int64_t) ZQ_Q : (int64_t) a;
}

/* round(t * Q / 2^64): t*Q < 2^126, so the 128-bit sum cannot overflow. */
zq_t zq_from_torus64(uint64_t t){
  const uint64_t v = (uint64_t) ((((u128) t * ZQ_Q) + ((u128) 1 << 63)) >> 64);
  return v == ZQ_Q ? 0 : v;           /* v <= Q; Q itself wraps to 0 */
}

/* round(x * 2^64 / Q) = floor((x * 2^64 + (Q-1)/2) / Q) (Q odd: no ties).
 * For x <= Q-1 the result is <= 2^64 - 1, so it fits without wrapping. */
uint64_t zq_to_torus64(zq_t x){
  const u128 n = ((u128) x << 64) + (ZQ_Q - 1) / 2;
  return (uint64_t) (n / ZQ_Q);
}

uint64_t zq_scale_round_pow2(zq_t x, uint32_t s){
  assert(s >= 1 && s <= 62);
  const u128 n = ((u128) x << s) + (ZQ_Q - 1) / 2;   /* < 2^124 + 2^61 */
  return (uint64_t) (n / ZQ_Q);                      /* in [0, 2^s] */
}

zq_t zq_round_q_over_pow2(uint32_t k){
  assert(k >= 1 && k <= 62);
  return (ZQ_Q + (1ULL << (k - 1))) >> k;            /* Q < 2^62: no overflow */
}

int zq_try_uniform(uint64_t random_bits, zq_t * out){
  const uint64_t r = random_bits >> 2;               /* 62 uniform bits */
  if (r >= ZQ_Q) return 0;                           /* probability ~2^-46 */
  *out = r;
  return 1;
}

/* ------------------------------------------------------------------------ */
/* negacyclic NTT                                                            */
/* ------------------------------------------------------------------------ */

typedef struct {
  uint32_t N, logN;
  zq_t psi, n_inv;
  zq_t * fwd;   /* fwd[k] = psi^brv(k)    (k = 1..N-1 used) */
  zq_t * inv;   /* inv[k] = psi^-brv(k)   (k = 1..N-1 used) */
} ntt_table;

static ntt_table * ntt_tables[ZQ_MAX_LOG_N + 1];

static uint32_t bit_reverse(uint32_t x, uint32_t bits){
  uint32_t r = 0;
  for (uint32_t i = 0; i < bits; i++){
    r = (r << 1) | (x & 1);
    x >>= 1;
  }
  return r;
}

static uint32_t log2_exact(uint32_t N){
  if (N < 2 || (N & (N - 1)) || N > (1u << ZQ_MAX_LOG_N)){
    fprintf(stderr, "zq: unsupported NTT size N=%u\n", N);
    abort();
  }
  uint32_t l = 0;
  while ((1u << l) < N) l++;
  return l;
}

zq_t zq_ntt_psi(uint32_t N){
  const uint32_t logN = log2_exact(N);
  /* w has order exactly 2^16: 7 is a non-residue, so w^(2^15) = 7^((Q-1)/2) = -1 */
  const zq_t w = zq_pow(ZQ_QNR, (ZQ_Q - 1) >> ZQ_TWO_ADICITY);
  const zq_t psi = zq_pow(w, 1ULL << (ZQ_TWO_ADICITY - logN - 1));
  assert(zq_pow(psi, N) == ZQ_Q - 1);  /* psi^N = -1: order exactly 2N */
  return psi;
}

/* Built on first use for each N. Not thread-safe (see zq.h). */
static const ntt_table * get_table(uint32_t N){
  const uint32_t logN = log2_exact(N);
  if (ntt_tables[logN]) return ntt_tables[logN];
  ntt_table * T = (ntt_table *) malloc(sizeof(*T));
  zq_t * pw  = (zq_t *) malloc(sizeof(zq_t) * N);
  zq_t * ipw = (zq_t *) malloc(sizeof(zq_t) * N);
  if (!T || !pw || !ipw){ perror("zq: malloc"); abort(); }
  T->N = N;
  T->logN = logN;
  T->psi = zq_ntt_psi(N);
  const zq_t psi_inv = zq_pow(T->psi, 2 * (uint64_t) N - 1);
  T->n_inv = zq_pow(N, ZQ_Q - 2);
  pw[0] = ipw[0] = 1;
  for (uint32_t i = 1; i < N; i++){
    pw[i]  = zq_mul(pw[i - 1], T->psi);
    ipw[i] = zq_mul(ipw[i - 1], psi_inv);
  }
  T->fwd = (zq_t *) malloc(sizeof(zq_t) * N);
  T->inv = (zq_t *) malloc(sizeof(zq_t) * N);
  if (!T->fwd || !T->inv){ perror("zq: malloc"); abort(); }
  for (uint32_t k = 0; k < N; k++){
    T->fwd[k] = pw[bit_reverse(k, logN)];
    T->inv[k] = ipw[bit_reverse(k, logN)];
  }
  free(pw);
  free(ipw);
  ntt_tables[logN] = T;
  return T;
}

/* Cooley-Tukey butterflies, natural-order input, bit-reversed-order output:
 * after the call p[k] = a(psi^(2*brv(k)+1)). Stage with half-size len uses
 * twiddle fwd[N/(2*len) + m] for its m-th block. */
void zq_ntt_forward(zq_t * p, uint32_t N){
  const ntt_table * T = get_table(N);
  uint32_t k = 1;
  for (uint32_t len = N >> 1; len >= 1; len >>= 1){
    for (uint32_t start = 0; start < N; start += 2 * len){
      const zq_t w = T->fwd[k++];
      for (uint32_t j = start; j < start + len; j++){
        const zq_t t = zq_mul(w, p[j + len]);
        p[j + len] = zq_sub(p[j], t);
        p[j] = zq_add(p[j], t);
      }
    }
  }
}

/* Gentleman-Sande butterflies undoing zq_ntt_forward stage by stage, then
 * multiplication by N^-1. */
void zq_ntt_inverse(zq_t * p, uint32_t N){
  const ntt_table * T = get_table(N);
  for (uint32_t len = 1; len < N; len <<= 1){
    const uint32_t base = N / (2 * len);
    for (uint32_t start = 0, m = 0; start < N; start += 2 * len, m++){
      const zq_t w = T->inv[base + m];
      for (uint32_t j = start; j < start + len; j++){
        const zq_t u = p[j], v = p[j + len];
        p[j] = zq_add(u, v);
        p[j + len] = zq_mul(zq_sub(u, v), w);
      }
    }
  }
  for (uint32_t j = 0; j < N; j++) p[j] = zq_mul(p[j], T->n_inv);
}
