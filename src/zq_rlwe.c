/*
 * zq_rlwe.c -- RLWE / RGSW operations over Z_Q[X]/(X^N + 1), k = 1.
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Reference code: each routine mirrors the corresponding MOSFHET routine
 * (named in the comments) with the 2^64 torus replaced by Z_Q and the
 * floating-point FFT replaced by the exact NTT of zq.c.
 */
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "zq_rlwe.h"
#include "mosfhet/src/sha3/fips202.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

static void * zq_alloc(size_t bytes){
  void * p = NULL;
  if (posix_memalign(&p, 64, bytes ? bytes : 64)){ perror("zq: posix_memalign"); abort(); }
  return p;
}

/* ------------------------------------------------------------------------ */
/* gadget                                                                    */
/* ------------------------------------------------------------------------ */

void zq_gadget_init(zq_gadget * g, uint32_t ell, uint32_t bg_bit){
  if (ell < 1 || ell > ZQ_MAX_ELL || bg_bit < 2 || (uint64_t) ell * bg_bit > zq_bits()){
    fprintf(stderr, "zq: unsupported gadget ell=%u Bg_bit=%u (need 1<=ell<=%d, Bg_bit>=2, ell*Bg_bit<=%u)\n",
            ell, bg_bit, ZQ_MAX_ELL, zq_bits());
    abort();
  }
  memset(g, 0, sizeof(*g));
  g->ell = ell;
  g->bg_bit = bg_bit;
  for (uint32_t i = 0; i < ell; i++) g->g[i] = zq_round_q_over_pow2((i + 1) * bg_bit);
}

void zq_gadget_decompose(int64_t * d, zq_t x, const zq_gadget * g){
  const uint32_t ell = g->ell, bg = g->bg_bit, s = ell * bg;
  const uint64_t B = 1ULL << bg, half_B = B >> 1, mask_s = (1ULL << s) - 1;   /* s <= 62 */
  uint64_t offset = 0;                       /* sum_i (B/2) * B^i */
  for (uint32_t i = 0; i < ell; i++) offset += half_B << (i * bg);
  const uint64_t y = zq_scale_round_pow2(x, s);          /* round(x B^ell / Q), in [0, 2^s] */
  const uint64_t z = (y + offset) & mask_s;
  for (uint32_t i = 0; i < ell; i++){
    const uint32_t shift = (ell - 1 - i) * bg;
    d[i] = (int64_t) ((z >> shift) & (B - 1)) - (int64_t) half_B;
  }
}

void zq_poly_decompose(zq_t * out, const zq_t * in, uint32_t N, const zq_gadget * g){
  int64_t d[ZQ_MAX_ELL];
  for (uint32_t c = 0; c < N; c++){
    zq_gadget_decompose(d, in[c], g);
    for (uint32_t i = 0; i < g->ell; i++) out[i * N + c] = zq_from_int64(d[i]);
  }
}

/* ------------------------------------------------------------------------ */
/* randomness                                                                */
/* ------------------------------------------------------------------------ */

void zq_rng_init(zq_rng * r, const uint8_t * seed, size_t len){
  memset(r, 0, sizeof(*r));
  shake256_absorb(r->state, seed, (unsigned int) len);
  r->pos = sizeof(r->buf);                  /* empty: refill on first use */
}

uint64_t zq_rng_u64(zq_rng * r){
  if (r->pos + 8 > sizeof(r->buf)){
    shake256_squeezeblocks(r->buf, 1, r->state);
    r->pos = 0;
  }
  uint64_t v = 0;
  for (int i = 7; i >= 0; i--) v = (v << 8) | r->buf[r->pos + i];   /* little endian */
  r->pos += 8;
  return v;
}

zq_t zq_rng_uniform(zq_rng * r){
  zq_t x;
  while (!zq_try_uniform(zq_rng_u64(r), &x));
  return x;
}

double zq_rng_normal(zq_rng * r){
  /* u = (53 random bits + 1/2) * 2^-53, the sum rounded to a double: u in (0, 1], never 0 */
  const double u1 = ((double) (zq_rng_u64(r) >> 11) + 0.5) * 0x1p-53;
  const double u2 = ((double) (zq_rng_u64(r) >> 11) + 0.5) * 0x1p-53;
  return sqrt(-2. * log(u1)) * cos(2. * M_PI * u2);
}

zq_t zq_rng_noise(zq_rng * r, double sigma){
  const double e = zq_rng_normal(r) * sigma * zq_q_as_double();
  return zq_from_int64((int64_t) llround(e));
}

/* ------------------------------------------------------------------------ */
/* context                                                                   */
/* ------------------------------------------------------------------------ */

void zq_ctx_init(zq_ctx * c, uint32_t N, const zq_gadget * gad, const zq_gadget * gad_ks){
  memset(c, 0, sizeof(*c));
  c->N = N;
  c->gad = *gad;
  c->gad_ks = *gad_ks;
  c->dig = (zq_t *) zq_alloc(sizeof(zq_t) * 2 * ZQ_MAX_ELL * N);
  c->acc = (zq_t *) zq_alloc(sizeof(zq_t) * 2 * N);
  c->t0  = (zq_t *) zq_alloc(sizeof(zq_t) * 2 * N);
  c->t1  = (zq_t *) zq_alloc(sizeof(zq_t) * 2 * N);
  c->t2  = (zq_t *) zq_alloc(sizeof(zq_t) * 2 * N);
}

void zq_ctx_free(zq_ctx * c){
  free(c->dig); free(c->acc); free(c->t0); free(c->t1); free(c->t2);
  memset(c, 0, sizeof(*c));
}

/* ------------------------------------------------------------------------ */
/* polynomials                                                               */
/* ------------------------------------------------------------------------ */

void zq_poly_add(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  for (uint32_t i = 0; i < N; i++) out[i] = zq_add(a[i], b[i]);
}

void zq_poly_sub(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  for (uint32_t i = 0; i < N; i++) out[i] = zq_sub(a[i], b[i]);
}

void zq_poly_neg(zq_t * out, const zq_t * a, uint32_t N){
  for (uint32_t i = 0; i < N; i++) out[i] = zq_neg(a[i]);
}

/* MOSFHET torus_polynomial_mul_by_xai */
void zq_poly_mul_xai(zq_t * out, const zq_t * in, uint64_t e, uint32_t N){
  assert(out != in);
  const uint64_t a = e & (2 * (uint64_t) N - 1);
  if (a == 0){
    memcpy(out, in, sizeof(zq_t) * N);
  }else if (a < N){
    for (uint64_t i = 0; i < a; i++) out[i] = zq_neg(in[i - a + N]);
    for (uint64_t i = a; i < N; i++) out[i] = in[i - a];
  }else{
    for (uint64_t i = 0; i < a - N; i++) out[i] = in[i - a + 2 * N];
    for (uint64_t i = a - N; i < N; i++) out[i] = zq_neg(in[i - a + N]);
  }
}

/* MOSFHET torus_polynomial_mul_by_xai_minus_1 */
void zq_poly_mul_xai_minus_1(zq_t * out, const zq_t * in, uint64_t e, uint32_t N){
  assert(out != in);
  zq_poly_mul_xai(out, in, e, N);
  zq_poly_sub(out, out, in, N);
}

/* MOSFHET polynomial_permute: X^i -> X^(i*gen) */
void zq_poly_permute(zq_t * out, const zq_t * in, uint64_t gen, uint32_t N){
  assert(out != in);
  const uint64_t mask = N - 1;
  for (uint64_t i = 0; i < N; i++){
    const uint64_t idx = i * gen;
    out[idx & mask] = (idx & N) ? zq_neg(in[i]) : in[i];
  }
}

void zq_ntt_mul_addto(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  for (uint32_t i = 0; i < N; i++) out[i] = zq_add(out[i], zq_mul(a[i], b[i]));
}

void zq_poly_mul(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  zq_t * fa = (zq_t *) zq_alloc(sizeof(zq_t) * N);
  zq_t * fb = (zq_t *) zq_alloc(sizeof(zq_t) * N);
  memcpy(fa, a, sizeof(zq_t) * N);
  memcpy(fb, b, sizeof(zq_t) * N);
  zq_ntt_forward(fa, N);
  zq_ntt_forward(fb, N);
  for (uint32_t i = 0; i < N; i++) fa[i] = zq_mul(fa[i], fb[i]);
  zq_ntt_inverse(fa, N);
  memcpy(out, fa, sizeof(zq_t) * N);
  free(fa);
  free(fb);
}

/* ------------------------------------------------------------------------ */
/* RLWE                                                                      */
/* ------------------------------------------------------------------------ */

void zq_rlwe_add(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  zq_poly_add(out, a, b, 2 * N);
}

void zq_rlwe_sub(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  zq_poly_sub(out, a, b, 2 * N);
}

void zq_rlwe_mul_xai(zq_t * out, const zq_t * in, uint64_t e, uint32_t N){
  zq_poly_mul_xai(out, in, e, N);
  zq_poly_mul_xai(out + N, in + N, e, N);
}

void zq_rlwe_mul_xai_minus_1(zq_t * out, const zq_t * in, uint64_t e, uint32_t N){
  zq_poly_mul_xai_minus_1(out, in, e, N);
  zq_poly_mul_xai_minus_1(out + N, in + N, e, N);
}

/* MOSFHET trgsw_mul_trlwe_DFT (k = 1):
 *   out = sum_{i<ell} D_i(a) * C[i] + sum_{i<ell} D_i(b) * C[ell + i]
 * computed as INTT( sum_r NTT(digit_r) .* C[r] ). */
void zq_rlwe_extprod(zq_t * out, const zq_t * in, const zq_t * C, zq_ctx * c){
  const uint32_t N = c->N, ell = c->gad.ell, rows = 2 * ell;
  zq_poly_decompose(c->dig, in, N, &c->gad);                 /* rows 0..ell-1  <- a */
  zq_poly_decompose(c->dig + ell * N, in + N, N, &c->gad);   /* rows ell..2ell-1 <- b */
  for (uint32_t r = 0; r < rows; r++) zq_ntt_forward(c->dig + r * N, N);
  memset(c->acc, 0, sizeof(zq_t) * 2 * N);
  for (uint32_t r = 0; r < rows; r++){
    const zq_t * row = C + (size_t) r * 2 * N;
    zq_ntt_mul_addto(c->acc, c->dig + r * N, row, N);           /* a */
    zq_ntt_mul_addto(c->acc + N, c->dig + r * N, row + N, N);   /* b */
  }
  zq_ntt_inverse(c->acc, N);
  zq_ntt_inverse(c->acc + N, N);
  memcpy(out, c->acc, sizeof(zq_t) * 2 * N);
}

/* GP25 CMUX: out = S (.) (in2 - in1) + in1 */
void zq_rlwe_cmux(zq_t * out, const zq_t * in1, const zq_t * in2, const zq_t * C, zq_ctx * c){
  const uint32_t N = c->N;
  zq_rlwe_sub(c->t0, in2, in1, N);
  zq_rlwe_extprod(c->t0, c->t0, C, c);
  zq_rlwe_add(out, c->t0, in1, N);
}

/* MOSFHET trlwe_eval_automorphism + trlwe_keyswitch:
 *   (a', b') = (a(X^gen), b(X^gen));  out = (0, b') - sum_j D_j(a') * K[j] */
void zq_rlwe_automorphism(zq_t * out, const zq_t * in, uint64_t gen, const zq_t * K, zq_ctx * c){
  const uint32_t N = c->N, ell = c->gad_ks.ell;
  zq_poly_permute(c->t1, in, gen, N);
  zq_poly_permute(c->t1 + N, in + N, gen, N);
  zq_poly_decompose(c->dig, c->t1, N, &c->gad_ks);
  for (uint32_t j = 0; j < ell; j++) zq_ntt_forward(c->dig + j * N, N);
  memset(c->acc, 0, sizeof(zq_t) * 2 * N);
  for (uint32_t j = 0; j < ell; j++){
    const zq_t * row = K + (size_t) j * 2 * N;
    zq_ntt_mul_addto(c->acc, c->dig + j * N, row, N);
    zq_ntt_mul_addto(c->acc + N, c->dig + j * N, row + N, N);
  }
  zq_ntt_inverse(c->acc, N);
  zq_ntt_inverse(c->acc + N, N);
  zq_poly_neg(out, c->acc, N);                      /* a = -sum D_j * K_j.a */
  zq_poly_sub(out + N, c->t1 + N, c->acc + N, N);   /* b = b' - sum D_j * K_j.b */
}

/* GP25 NCMUX: CMUX(in1, Aut_{2N-1}(in2), S) */
void zq_rlwe_ncmux(zq_t * out, const zq_t * in1, const zq_t * in2, const zq_t * C,
                   const zq_t * K, zq_ctx * c){
  const uint32_t N = c->N;
  zq_rlwe_automorphism(c->t2, in2, 2 * (uint64_t) N - 1, K, c);
  zq_rlwe_cmux(out, in1, c->t2, C, c);
}

/* MOSFHET trlwe_extract_tlwe (k = 1) */
void zq_rlwe_extract(zq_t * lwe, const zq_t * rlwe, uint32_t idx, uint32_t N){
  const zq_t * a = rlwe, * b = rlwe + N;
  for (uint32_t j = 0; j <= idx; j++) lwe[j] = a[idx - j];
  for (uint32_t j = idx + 1; j < N; j++) lwe[j] = zq_neg(a[N + idx - j]);
  lwe[N] = b[idx];
}

void zq_rlwe_phase(zq_t * out, const zq_t * rlwe, const zq_t * s_ntt, zq_ctx * c){
  const uint32_t N = c->N;
  memcpy(c->t1, rlwe, sizeof(zq_t) * N);
  zq_ntt_forward(c->t1, N);
  for (uint32_t i = 0; i < N; i++) c->t1[i] = zq_mul(c->t1[i], s_ntt[i]);
  zq_ntt_inverse(c->t1, N);
  zq_poly_sub(out, rlwe + N, c->t1, N);
}

zq_t zq_lwe_phase(const zq_t * lwe, const zq_t * s, uint32_t N){
  zq_t acc = lwe[N];
  for (uint32_t i = 0; i < N; i++) acc = zq_sub(acc, zq_mul(lwe[i], s[i]));
  return acc;
}

/* ------------------------------------------------------------------------ */
/* encryption                                                                */
/* ------------------------------------------------------------------------ */

void zq_rlwe_encrypt(zq_t * out, const zq_t * msg, const zq_t * s_ntt, double sigma,
                     zq_rng * rng, zq_ctx * c){
  const uint32_t N = c->N;
  zq_t * a = out, * b = out + N;
  for (uint32_t i = 0; i < N; i++) a[i] = zq_rng_uniform(rng);
  memcpy(c->t1, a, sizeof(zq_t) * N);
  zq_ntt_forward(c->t1, N);
  for (uint32_t i = 0; i < N; i++) c->t1[i] = zq_mul(c->t1[i], s_ntt[i]);
  zq_ntt_inverse(c->t1, N);                          /* a*s */
  for (uint32_t i = 0; i < N; i++){
    zq_t v = zq_add(c->t1[i], zq_rng_noise(rng, sigma));
    if (msg) v = zq_add(v, msg[i]);
    b[i] = v;
  }
}

void zq_rgsw_encrypt_monomial_ntt(zq_t * out, int64_t m, uint64_t e, const zq_t * s_ntt,
                                  double sigma, zq_rng * rng, zq_ctx * c){
  const uint32_t N = c->N, ell = c->gad.ell, rows = 2 * ell;
  if (e & N) m = -m;
  e &= N - 1;
  for (uint32_t r = 0; r < rows; r++) zq_rlwe_encrypt(out + (size_t) r * 2 * N, NULL, s_ntt, sigma, rng, c);
  const zq_t mq = zq_from_int64(m);
  for (uint32_t i = 0; i < ell; i++){
    const zq_t gm = zq_mul(mq, c->gad.g[i]);
    zq_t * row_a = out + (size_t) i * 2 * N;              /* m g_i on a */
    zq_t * row_b = out + (size_t) (ell + i) * 2 * N + N;  /* m g_i on b */
    row_a[e] = zq_add(row_a[e], gm);
    row_b[e] = zq_add(row_b[e], gm);
  }
  for (uint32_t r = 0; r < 2 * rows; r++) zq_ntt_forward(out + (size_t) r * N, N);
}

void zq_kskey_encrypt_ntt(zq_t * out, const zq_t * s_in, const zq_t * s_ntt, double sigma,
                          zq_rng * rng, zq_ctx * c){
  const uint32_t N = c->N, ell = c->gad_ks.ell;
  zq_t * msg = c->t0;
  for (uint32_t j = 0; j < ell; j++){
    for (uint32_t i = 0; i < N; i++) msg[i] = zq_mul(s_in[i], c->gad_ks.g[j]);
    zq_t * row = out + (size_t) j * 2 * N;
    zq_rlwe_encrypt(row, msg, s_ntt, sigma, rng, c);
    zq_ntt_forward(row, N);
    zq_ntt_forward(row + N, N);
  }
}
