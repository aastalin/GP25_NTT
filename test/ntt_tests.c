/*
 * ntt_tests.c -- unit tests of the Z_Q layer (src/zq.c, src/zq_rlwe.c).
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 *   make ntt_test && ./ntt_test [pairs]        (default: 1000 pairs)
 *
 *  1. scalar arithmetic and modulus switches, checked through defining properties
 *  2. NTT: definition NTT(a)[k] = a(psi^(2 brv(k) + 1)), inverse, and `pairs`
 *     random products against schoolbook negacyclic multiplication
 *  3. gadget decomposition, ell = 1, 2, 3: digit range, error bound, error variance
 *  4. external product, ell = 1, 2, 3: bit-exact against a schoolbook external
 *     product, and the decrypted error against the predicted variance
 *  5. CMUX, NCMUX, automorphism key switch, sample extraction, GP25 sub_a identity
 *
 * Exit status 0 only if every check passes.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "zq.h"
#include "zq_rlwe.h"

#define Q 0x3fffffffffff0001ULL
typedef unsigned __int128 u128;
typedef __int128 i128;

static int g_fail = 0;
static void check(int ok, const char * what){
  printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
  if (!ok) g_fail++;
}

static double now(void){
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static zq_t * alloc_zq(size_t n){
  zq_t * p = (zq_t *) aligned_alloc(64, ((sizeof(zq_t) * n + 63) / 64) * 64);
  if (!p){ perror("alloc"); exit(2); }
  memset(p, 0, sizeof(zq_t) * n);
  return p;
}

/* independent of zq.c: plain integers, lazy 128-bit accumulation */
static uint64_t ref_mod(u128 x){ return (uint64_t) (x % Q); }

static void schoolbook(zq_t * out, const zq_t * a, const zq_t * b, uint32_t N){
  u128 * pos = (u128 *) calloc(N, sizeof(u128));
  u128 * neg = (u128 *) calloc(N, sizeof(u128));
  for (uint32_t i = 0; i < N; i++){
    for (uint32_t j = 0; j < N; j++){
      const u128 p = (u128) a[i] * b[j];                 /* < 2^124 */
      if (i + j < N) pos[i + j] += p; else neg[i + j - N] += p;
    }
    if (i % 15 == 14 || i == N - 1){                     /* 15 * 2^124 + 2^62 < 2^128 */
      for (uint32_t k = 0; k < N; k++){ pos[k] %= Q; neg[k] %= Q; }
    }
  }
  for (uint32_t k = 0; k < N; k++) out[k] = (uint64_t) ((pos[k] + Q - neg[k]) % Q);
  free(pos);
  free(neg);
}

static uint32_t brv(uint32_t x, uint32_t bits){
  uint32_t r = 0;
  for (uint32_t i = 0; i < bits; i++){ r = (r << 1) | (x & 1); x >>= 1; }
  return r;
}

static uint64_t ref_pow(uint64_t a, uint64_t e){
  uint64_t r = 1;
  while (e){ if (e & 1) r = ref_mod((u128) r * a); a = ref_mod((u128) a * a); e >>= 1; }
  return r;
}

static zq_rng g_rng;
static uint64_t rnd64(void){ return zq_rng_u64(&g_rng); }
static zq_t rnd_zq(void){ return zq_rng_uniform(&g_rng); }

static int64_t centered(zq_t x){ return x > Q / 2 ? (int64_t) x - (int64_t) Q : (int64_t) x; }

/* ------------------------------------------------------------------------ */
static void test_scalar(void){
  printf("1. scalar arithmetic and modulus switches\n");
  const uint64_t edge[] = {0, 1, 2, Q - 1, Q - 2, (Q - 1) / 2, (Q + 1) / 2, 1ULL << 32, (1ULL << 61),
                           0xffffULL, 0x10000ULL, Q - 0x10000ULL};
  const int n_edge = sizeof(edge) / sizeof(edge[0]);
  int ok = 1;
  for (int r = 0; r < 2000000; r++){
    const uint64_t a = r < n_edge * n_edge ? edge[r / n_edge] : rnd_zq();
    const uint64_t b = r < n_edge * n_edge ? edge[r % n_edge] : rnd_zq();
    ok &= zq_add(a, b) == ref_mod((u128) a + b);
    ok &= zq_sub(a, b) == ref_mod((u128) a + Q - b);
    ok &= zq_neg(a) == ref_mod((u128) Q - a);
    ok &= zq_mul(a, b) == ref_mod((u128) a * b);
    ok &= zq_add(a, b) < Q && zq_sub(a, b) < Q && zq_mul(a, b) < Q;
  }
  check(ok, "add / sub / neg / mul against 128-bit reference (2M pairs incl. edge values)");

  ok = 1;
  const int64_t ints[] = {0, 1, -1, 2, -2, (int64_t) (Q - 1), -(int64_t) (Q - 1), (int64_t) Q, -(int64_t) Q,
                          INT64_MAX, INT64_MIN, INT64_MIN + 1};
  for (int i = 0; i < (int) (sizeof(ints) / sizeof(ints[0])); i++){
    const i128 v = ints[i];
    const i128 m = ((v % (i128) Q) + Q) % Q;
    ok &= zq_from_int64(ints[i]) == (uint64_t) m;
    ok &= zq_to_centered(zq_from_int64(ints[i])) == (int64_t) (m > Q / 2 ? m - Q : m);
  }
  for (int r = 0; r < 100000; r++){
    const int64_t v = (int64_t) rnd64();
    ok &= zq_from_int64(v) == (uint64_t) (((v % (i128) Q) + Q) % Q);
    const zq_t x = rnd_zq();
    ok &= zq_from_int64(zq_to_centered(x)) == x;
  }
  check(ok, "zq_from_int64 / zq_to_centered");

  /* nearest-integer properties of the switches, checked with exact integers */
  ok = 1;
  const uint64_t tedge[] = {0, 1, (1ULL << 63) - 1, 1ULL << 63, (1ULL << 63) + 1, ~0ULL, ~0ULL - 1, 3, 4};
  for (int r = 0; r < 1000000; r++){
    const uint64_t t = r < 9 ? tedge[r] : rnd64();
    const uint64_t v = zq_from_torus64(t);
    ok &= v < Q;
    /* |t*Q - v'*2^64| <= 2^63 for v' = v or v + Q (wrap of round(t Q / 2^64) = Q to 0) */
    const i128 lhs = (i128) ((u128) t * Q);
    const i128 d0 = lhs - (i128) ((u128) v << 64), d1 = lhs - (i128) ((u128) (v + Q) << 64);
    const i128 h = (i128) 1 << 63;
    ok &= (d0 <= h && d0 >= -h) || (d1 <= h && d1 >= -h);
    const uint64_t x = r < 9 ? (r < 2 ? (uint64_t) r : Q - (uint64_t) r) : rnd_zq();
    const uint64_t w = zq_to_torus64(x);
    /* |x * 2^64 - w * Q| <= Q/2 */
    const i128 e = (i128) ((u128) x << 64) - (i128) ((u128) w * Q);
    ok &= e <= (i128) (Q / 2) && e >= -(i128) (Q / 2);
  }
  check(ok, "zq_from_torus64 = round(t Q / 2^64) mod Q, zq_to_torus64 = round(x 2^64 / Q)");

  ok = 1;
  for (uint32_t k = 1; k <= 62; k++){
    const uint64_t g = zq_round_q_over_pow2(k);
    const i128 e = (i128) Q - ((i128) g << k);
    ok &= e <= ((i128) 1 << (k - 1)) && e > -((i128) 1 << (k - 1)) - 1;
  }
  for (int r = 0; r < 300000; r++){
    const uint32_t s = 1 + (uint32_t) (rnd64() % 62);
    const uint64_t x = r < 4 ? (r < 2 ? (uint64_t) r : Q - (uint64_t) (r - 1)) : rnd_zq();
    const uint64_t y = zq_scale_round_pow2(x, s);
    const i128 e = ((i128) x << s) - (i128) ((u128) y * Q);
    ok &= e <= (i128) (Q / 2) && e >= -(i128) (Q / 2) && y <= (1ULL << s);
  }
  check(ok, "zq_round_q_over_pow2 and zq_scale_round_pow2 are nearest integers");

  /* sampling */
  zq_t x;
  ok = !zq_try_uniform(~0ULL, &x) && zq_try_uniform(0, &x) && x == 0 && zq_try_uniform((Q - 1) << 2, &x) && x == Q - 1
       && !zq_try_uniform(Q << 2, &x);
  check(ok, "zq_try_uniform accepts exactly [0, Q)");
  double s1 = 0, s2 = 0;
  const int ns = 200000;
  for (int i = 0; i < ns; i++){ const double e = (double) centered(zq_rng_noise(&g_rng, 0x1p-50)); s1 += e; s2 += e * e; }
  const double sd = sqrt(s2 / ns - (s1 / ns) * (s1 / ns)), want = 0x1p-50 * (double) Q;
  printf("     noise sampler: sigma = %.2f (expected %.2f = 2^-50 * Q), mean %.3f\n", sd, want, s1 / ns);
  check(fabs(sd / want - 1) < 0.01 && fabs(s1 / ns) < 4 * want / sqrt(ns), "zq_rng_noise: sigma relative to Q");
}

/* ------------------------------------------------------------------------ */
static void random_poly(zq_t * p, uint32_t N, int kind){
  for (uint32_t i = 0; i < N; i++){
    switch (kind){
      case 0: p[i] = rnd_zq(); break;                                 /* uniform */
      case 1: p[i] = Q - 1; break;                                    /* all -1 (largest values) */
      case 2: p[i] = zq_from_int64((int64_t) (rnd64() % 3) - 1); break;  /* ternary */
      case 3: p[i] = (rnd64() & 7) ? 0 : rnd_zq(); break;             /* sparse */
      default: p[i] = rnd64() % 3 == 0 ? Q - 1 - (rnd64() & 0xff) : rnd64() & 0xff; break;  /* near 0 and Q */
    }
  }
}

static void test_ntt(int pairs){
  printf("2. negacyclic NTT over Z_Q\n");
  /* definition: NTT(a)[k] = a(psi^(2 brv(k) + 1)), psi of order 2N */
  const uint32_t Ns[] = {2, 4, 16, 2048};
  int ok = 1;
  for (int t = 0; t < 4; t++){
    const uint32_t N = Ns[t], logN = (uint32_t) log2(N);
    const uint64_t psi = zq_ntt_psi(N);
    ok &= ref_pow(psi, N) == Q - 1 && ref_pow(psi, 2 * N) == 1;
    zq_t * a = alloc_zq(N), * f = alloc_zq(N);
    random_poly(a, N, 0);
    memcpy(f, a, sizeof(zq_t) * N);
    zq_ntt_forward(f, N);
    for (uint32_t k = 0; k < N; k++){
      const uint64_t x = ref_pow(psi, 2 * (uint64_t) brv(k, logN) + 1);
      uint64_t v = 0;
      for (int64_t i = N - 1; i >= 0; i--) v = ref_mod((u128) v * x + a[i]);   /* Horner */
      ok &= f[k] == v;
    }
    zq_ntt_inverse(f, N);
    ok &= memcmp(f, a, sizeof(zq_t) * N) == 0;
    free(a); free(f);
  }
  printf("     psi(N=2048) = %lu\n", (unsigned long) zq_ntt_psi(2048));
  check(ok, "NTT(a)[k] = a(psi^(2 brv(k)+1)) for N = 2, 4, 16, 2048; INTT(NTT(a)) = a");

  /* products against schoolbook */
  const uint32_t N = 2048;
  zq_t * a = alloc_zq(N), * b = alloc_zq(N), * c1 = alloc_zq(N), * c2 = alloc_zq(N);
  int bad = 0;
  const double t0 = now();
  for (int r = 0; r < pairs; r++){
    random_poly(a, N, r < 5 ? r : 0);
    random_poly(b, N, r < 5 ? (r + 1) % 5 : 0);
    if (r == 5){ memset(a, 0, sizeof(zq_t) * N); memset(b, 0, sizeof(zq_t) * N); a[N - 1] = 1; b[N - 1] = Q - 1; }
    schoolbook(c1, a, b, N);
    zq_poly_mul(c2, a, b, N);
    if (memcmp(c1, c2, sizeof(zq_t) * N)) bad++;
  }
  char msg[200];
  snprintf(msg, sizeof(msg), "N = 2048: %d random pairs, NTT product == schoolbook product (%d differ, %.1f s)",
           pairs, bad, now() - t0);
  check(bad == 0, msg);
  free(a); free(b); free(c1); free(c2);

  /* other sizes */
  const uint32_t sizes[] = {2, 8, 1024, 4096, 8192};
  const int reps[] = {200, 200, 20, 5, 2};
  bad = 0;
  for (int s = 0; s < 5; s++){
    const uint32_t n = sizes[s];
    zq_t * x = alloc_zq(n), * y = alloc_zq(n), * z1 = alloc_zq(n), * z2 = alloc_zq(n);
    for (int r = 0; r < reps[s]; r++){
      random_poly(x, n, r % 5);
      random_poly(y, n, 0);
      schoolbook(z1, x, y, n);
      zq_poly_mul(z2, x, y, n);
      if (memcmp(z1, z2, sizeof(zq_t) * n)) bad++;
    }
    free(x); free(y); free(z1); free(z2);
  }
  check(bad == 0, "N = 2, 8, 1024, 4096, 8192: NTT product == schoolbook product");
}

/* ------------------------------------------------------------------------ */
typedef struct { uint32_t ell, bg; } gcfg;
static const gcfg GADGETS[] = {{1, 23}, {1, 22}, {2, 23}, {2, 16}, {2, 31}, {3, 20}, {3, 16}};
#define N_GADGETS ((int) (sizeof(GADGETS) / sizeof(GADGETS[0])))

/* predicted variance of the decomposition error eps = x - sum d_i g_i:
 * rounding to the grid Q/2^s, (Q/2^s)^2/12, plus sum_i d_i (g_i - Q/B^(i+1)) */
static long double eps_variance(const zq_gadget * g){
  const uint32_t s = g->ell * g->bg_bit;
  const long double B = ldexpl(1, g->bg_bit), Ed2 = (B * B + 2) / 12;
  long double v = powl(ldexpl((long double) Q, -(int) s), 2) / 12;
  for (uint32_t i = 0; i < g->ell; i++){
    const long double delta = (long double) g->g[i] - ldexpl((long double) Q, -(int) ((i + 1) * g->bg_bit));
    v += delta * delta * Ed2;
  }
  return v;
}

static void test_gadget(void){
  printf("3. approximate gadget decomposition\n");
  for (int c = 0; c < N_GADGETS; c++){
    zq_gadget g;
    zq_gadget_init(&g, GADGETS[c].ell, GADGETS[c].bg);
    const uint32_t s = g.ell * g.bg_bit;
    const int64_t half_B = 1LL << (g.bg_bit - 1);
    /* bound: |eps| <= Q / 2^(s+1) + sum_i |d_i| |delta_i| <= Q/2^(s+1) + ell B / 4 */
    const long double bound = ldexpl((long double) Q, -(int) s - 1) + g.ell * (long double) half_B / 2 + 1;
    int ok = 1;
    long double s2 = 0, worst = 0;
    const int n = 400000;
    for (int r = 0; r < n; r++){
      const zq_t x = r < 6 ? (zq_t[]){0, 1, Q - 1, Q / 2, Q / 2 + 1, g.g[0]}[r] : rnd_zq();
      int64_t d[ZQ_MAX_ELL];
      zq_gadget_decompose(d, x, &g);
      zq_t acc = 0;
      for (uint32_t i = 0; i < g.ell; i++){
        ok &= d[i] >= -half_B && d[i] < half_B;
        acc = zq_add(acc, zq_mul(zq_from_int64(d[i]), g.g[i]));
      }
      const long double e = (long double) centered(zq_sub(x, acc));
      ok &= fabsl(e) <= bound;
      if (fabsl(e) > worst) worst = fabsl(e);
      if (r >= 6) s2 += e * e;
    }
    const long double var = s2 / (n - 6), pred = eps_variance(&g);
    char msg[256];
    snprintf(msg, sizeof(msg), "ell=%u Bg=2^%-2u g=(%lu%s): digits in [-B/2,B/2), |eps| <= %.3Lg (max %.3Lg), "
             "var(eps)/predicted = %.3Lf", g.ell, g.bg_bit, (unsigned long) g.g[0], g.ell > 1 ? ",..." : "",
             bound, worst, var / pred);
    check(ok && fabsl(var / pred - 1) < 0.05, msg);
  }
}

/* ------------------------------------------------------------------------ */
/* secret key: ternary, h non-zero coefficients (the GP25 output key shape) */
static void ternary_key(zq_t * s, uint32_t N, uint32_t h){
  memset(s, 0, sizeof(zq_t) * N);
  uint32_t * idx = (uint32_t *) malloc(sizeof(uint32_t) * N);
  for (uint32_t i = 0; i < N; i++) idx[i] = i;
  for (uint32_t i = 0; i < h; i++){
    const uint32_t j = i + (uint32_t) (rnd64() % (N - i));
    const uint32_t t = idx[i]; idx[i] = idx[j]; idx[j] = t;
    s[idx[i]] = (rnd64() & 1) ? 1 : Q - 1;
  }
  free(idx);
}

typedef struct {
  uint32_t N, h;
  zq_t * s, * s_ntt;
  zq_ctx ctx;
} env_t;

static void env_init(env_t * e, uint32_t N, uint32_t h, const zq_gadget * g, const zq_gadget * gks){
  e->N = N; e->h = h;
  e->s = alloc_zq(N); e->s_ntt = alloc_zq(N);
  ternary_key(e->s, N, h);
  memcpy(e->s_ntt, e->s, sizeof(zq_t) * N);
  zq_ntt_forward(e->s_ntt, N);
  zq_ctx_init(&e->ctx, N, g, gks);
}

static void env_free(env_t * e){ free(e->s); free(e->s_ntt); zq_ctx_free(&e->ctx); }

/* error of a ciphertext against an expected phase; returns sum of squares, tracks max */
static long double err_stats(const zq_t * c, const zq_t * expected, env_t * e, long double * maxabs){
  zq_t * ph = alloc_zq(e->N);
  zq_rlwe_phase(ph, c, e->s_ntt, &e->ctx);
  long double s2 = 0;
  for (uint32_t i = 0; i < e->N; i++){
    const long double d = (long double) centered(zq_sub(ph[i], expected[i]));
    s2 += d * d;
    if (fabsl(d) > *maxabs) *maxabs = fabsl(d);
  }
  free(ph);
  return s2;
}

/* external product computed with schoolbook products in the coefficient domain */
static void extprod_schoolbook(zq_t * out, const zq_t * in, const zq_t * C_ntt, env_t * e){
  const uint32_t N = e->N, ell = e->ctx.gad.ell;
  zq_t * dig = alloc_zq((size_t) 2 * ell * N), * row = alloc_zq(2 * (size_t) N), * prod = alloc_zq(N);
  zq_poly_decompose(dig, in, N, &e->ctx.gad);
  zq_poly_decompose(dig + (size_t) ell * N, in + N, N, &e->ctx.gad);
  memset(out, 0, sizeof(zq_t) * 2 * N);
  for (uint32_t r = 0; r < 2 * ell; r++){
    memcpy(row, C_ntt + (size_t) r * 2 * N, sizeof(zq_t) * 2 * N);
    zq_ntt_inverse(row, N);
    zq_ntt_inverse(row + N, N);
    for (int part = 0; part < 2; part++){
      schoolbook(prod, dig + (size_t) r * N, row + (size_t) part * N, N);
      zq_poly_add(out + (size_t) part * N, out + (size_t) part * N, prod, N);
    }
  }
  free(dig); free(row); free(prod);
}

static void mul_monomial_ref(zq_t * out, const zq_t * in, uint64_t e, uint32_t N){
  /* schoolbook with X^e, independent of zq_poly_mul_xai */
  zq_t * m = alloc_zq(N);
  e %= 2 * (uint64_t) N;
  if (e < N) m[e] = 1; else m[e - N] = Q - 1;
  schoolbook(out, in, m, N);
  free(m);
}

static void test_extprod(void){
  printf("4. external product (RGSW x RLWE), N = 2048, ternary key h = 512, sigma = 2^-50\n");
  const uint32_t N = 2048, h = 512;
  const double sigma = 0x1p-50, sigma_q = sigma * (double) Q;
  const gcfg cfgs[] = {{1, 23}, {2, 23}, {2, 16}, {3, 20}, {3, 16}};
  for (int c = 0; c < 5; c++){
    zq_gadget g;
    zq_gadget_init(&g, cfgs[c].ell, cfgs[c].bg);
    env_t e;
    env_init(&e, N, h, &g, &g);
    zq_t * C = alloc_zq((size_t) 4 * g.ell * N), * in = alloc_zq(2 * N), * out = alloc_zq(2 * N),
         * ref = alloc_zq(2 * N), * msg = alloc_zq(N), * expect = alloc_zq(N);
    /* bit-exact against the schoolbook external product */
    zq_rgsw_encrypt_monomial_ntt(C, 1, rnd64() % (2 * N), e.s_ntt, sigma, &g_rng, &e.ctx);
    for (uint32_t i = 0; i < N; i++) msg[i] = rnd_zq();
    zq_rlwe_encrypt(in, msg, e.s_ntt, sigma, &g_rng, &e.ctx);
    zq_rlwe_extprod(out, in, C, &e.ctx);
    extprod_schoolbook(ref, in, C, &e);
    char m[256];
    snprintf(m, sizeof(m), "ell=%u Bg=2^%u: NTT external product == schoolbook external product (bit-exact)", g.ell, g.bg_bit);
    check(memcmp(out, ref, sizeof(zq_t) * 2 * N) == 0, m);

    /* noise: mu in {0, 1, X^e}, message uniform, fresh input of noise sigma */
    const long double Ed2 = (ldexpl(1, 2 * g.bg_bit) + 2) / 12;
    const long double key_term = 2.0L * g.ell * N * Ed2 * sigma_q * sigma_q;
    const long double dec_term = (1.0L + h) * eps_variance(&g) + (long double) sigma_q * sigma_q;
    for (int mu = 0; mu < 3; mu++){
      const int trials = 24;
      long double s2 = 0, mx = 0;
      for (int t = 0; t < trials; t++){
        const uint64_t ex = mu == 2 ? rnd64() % (2 * N) : 0;
        zq_rgsw_encrypt_monomial_ntt(C, mu ? 1 : 0, ex, e.s_ntt, sigma, &g_rng, &e.ctx);
        for (uint32_t i = 0; i < N; i++) msg[i] = rnd_zq();
        zq_rlwe_encrypt(in, msg, e.s_ntt, 0, &g_rng, &e.ctx);       /* noiseless input ... */
        zq_rlwe_encrypt(ref, NULL, e.s_ntt, sigma, &g_rng, &e.ctx);  /* ... plus an encryption of 0 */
        zq_rlwe_add(in, in, ref, N);                                 /* input noise sigma_q * sqrt(1) */
        zq_rlwe_extprod(out, in, C, &e.ctx);
        if (mu == 0) memset(expect, 0, sizeof(zq_t) * N);
        else mul_monomial_ref(expect, msg, ex, N);
        s2 += err_stats(out, expect, &e, &mx);
      }
      const long double var = s2 / ((long double) trials * N);
      const long double pred = key_term + (mu ? dec_term : 0);
      const long double ratio = var / pred;
      snprintf(m, sizeof(m), "ell=%u Bg=2^%-2u mu=%-3s: error sigma 2^%.3Lf, predicted 2^%.3Lf (var ratio %.3Lf), "
               "max |e| = %.2Lf sigma", g.ell, g.bg_bit, mu == 0 ? "0" : mu == 1 ? "1" : "X^e",
               log2l(sqrtl(var)), log2l(sqrtl(pred)), ratio, mx / sqrtl(pred));
      check(ratio > 0.9L && ratio < 1.1L && mx < 6.5L * sqrtl(pred), m);
    }
    free(C); free(in); free(out); free(ref); free(msg); free(expect);
    env_free(&e);
  }
}

/* ------------------------------------------------------------------------ */
static void test_cmux_and_friends(void){
  printf("5. CMUX, NCMUX, automorphism, extraction, sub_a (ell=1, Bg=2^23, as GP25)\n");
  const uint32_t N = 2048, h = 512;
  const double sigma = 0x1p-50;
  zq_gadget g;
  zq_gadget_init(&g, 1, 23);
  env_t e;
  env_init(&e, N, h, &g, &g);
  zq_t * C0 = alloc_zq(4 * N), * C1 = alloc_zq(4 * N), * K = alloc_zq(2 * N), * saut = alloc_zq(N);
  zq_t * c1 = alloc_zq(2 * N), * c2 = alloc_zq(2 * N), * out = alloc_zq(2 * N), * m1 = alloc_zq(N), * m2 = alloc_zq(N),
       * exp_ = alloc_zq(N), * tmp = alloc_zq(2 * N), * lwe = alloc_zq(N + 1), * ph = alloc_zq(N);
  zq_rgsw_encrypt_monomial_ntt(C0, 0, 0, e.s_ntt, sigma, &g_rng, &e.ctx);
  zq_rgsw_encrypt_monomial_ntt(C1, 1, 0, e.s_ntt, sigma, &g_rng, &e.ctx);
  zq_poly_permute(saut, e.s, 2 * N - 1, N);
  zq_kskey_encrypt_ntt(K, saut, e.s_ntt, sigma, &g_rng, &e.ctx);
  /* messages: multiples of round(Q/16), the shape of a test vector */
  const zq_t step = zq_round_q_over_pow2(4);
  for (uint32_t i = 0; i < N; i++){ m1[i] = zq_mul(step, rnd64() & 15); m2[i] = zq_mul(step, rnd64() & 15); }
  zq_rlwe_encrypt(c1, m1, e.s_ntt, sigma, &g_rng, &e.ctx);
  zq_rlwe_encrypt(c2, m2, e.s_ntt, sigma, &g_rng, &e.ctx);
  const long double tol = ldexpl(1, 46);    /* noise here is ~2^42; messages are 2^58 apart */
  long double mx;

  mx = 0; zq_rlwe_cmux(out, c1, c2, C0, &e.ctx); err_stats(out, m1, &e, &mx);
  check(mx < tol, "CMUX(c1, c2, RGSW(0)) decrypts to m1");
  mx = 0; zq_rlwe_cmux(out, c1, c2, C1, &e.ctx); err_stats(out, m2, &e, &mx);
  check(mx < tol, "CMUX(c1, c2, RGSW(1)) decrypts to m2");
  memcpy(out, c1, sizeof(zq_t) * 2 * N);
  zq_rlwe_cmux(out, out, c2, C1, &e.ctx); mx = 0; err_stats(out, m2, &e, &mx);
  check(mx < tol, "CMUX with out aliasing in1");

  zq_poly_permute(exp_, m2, 2 * N - 1, N);          /* m2(X^-1) */
  mx = 0; zq_rlwe_automorphism(out, c2, 2 * N - 1, K, &e.ctx); err_stats(out, exp_, &e, &mx);
  check(mx < tol, "automorphism X -> X^(2N-1) with key switch decrypts to m2(X^-1)");
  {
    /* automorphism noise against prediction: key term + decomposition of a' times s */
    long double s2 = 0, m = 0;
    const int trials = 16;
    for (int t = 0; t < trials; t++){
      zq_rlwe_encrypt(tmp, NULL, e.s_ntt, 0, &g_rng, &e.ctx);     /* noiseless: only the switch adds noise */
      zq_rlwe_automorphism(out, tmp, 2 * N - 1, K, &e.ctx);
      memset(exp_, 0, sizeof(zq_t) * N);
      s2 += err_stats(out, exp_, &e, &m);
    }
    const long double sq = sigma * (long double) Q;
    const long double pred = (long double) N * ((ldexpl(1, 46) + 2) / 12) * sq * sq + (long double) h * eps_variance(&g);
    const long double ratio = s2 / ((long double) trials * N) / pred;
    char msg[200];
    snprintf(msg, sizeof(msg), "automorphism key switch noise: var ratio to prediction %.3Lf", ratio);
    check(ratio > 0.9L && ratio < 1.1L, msg);
  }
  mx = 0; zq_rlwe_ncmux(out, c1, c2, C0, K, &e.ctx); err_stats(out, m1, &e, &mx);
  check(mx < tol, "NCMUX(c1, c2, RGSW(0)) decrypts to m1");
  zq_poly_permute(exp_, m2, 2 * N - 1, N);
  mx = 0; zq_rlwe_ncmux(out, c1, c2, C1, K, &e.ctx); err_stats(out, exp_, &e, &mx);
  check(mx < tol, "NCMUX(c1, c2, RGSW(1)) decrypts to m2(X^-1)");

  /* extraction: exact identity phase_LWE(extract(c, idx)) == phase_RLWE(c)[idx] */
  int ok = 1;
  zq_rlwe_phase(ph, c1, e.s_ntt, &e.ctx);
  for (uint32_t idx = 0; idx < N; idx += (idx < 4 ? 1 : 97)){
    zq_rlwe_extract(lwe, c1, idx, N);
    ok &= zq_lwe_phase(lwe, e.s, N) == ph[idx];
  }
  check(ok, "sample extraction: LWE phase == RLWE phase coefficient (exact, several indices)");

  /* monomials and permutation against schoolbook */
  ok = 1;
  for (int t = 0; t < 12; t++){
    const uint64_t ex = t < 4 ? (uint64_t[]){0, 1, N, 2 * N - 1}[t] : rnd64();
    zq_poly_mul_xai(tmp, m1, ex, N);
    mul_monomial_ref(exp_, m1, ex, N);
    ok &= memcmp(tmp, exp_, sizeof(zq_t) * N) == 0;
    zq_poly_mul_xai_minus_1(tmp, m1, ex, N);
    zq_poly_sub(exp_, exp_, m1, N);
    ok &= memcmp(tmp, exp_, sizeof(zq_t) * N) == 0;
  }
  check(ok, "mul by X^e and X^e - 1 == schoolbook (e = 0, 1, N, 2N-1, random 64-bit)");
  ok = 1;
  for (int t = 0; t < 4; t++){
    const uint64_t gen = t == 0 ? 2 * N - 1 : ((rnd64() % N) * 2 + 1);
    zq_poly_permute(tmp, m1, gen, N);
    memset(exp_, 0, sizeof(zq_t) * N);
    for (uint32_t i = 0; i < N; i++){                       /* sum m_i X^(i gen) mod X^N + 1 */
      const uint64_t k = ((uint64_t) i * gen) % (2 * N);
      exp_[k % N] = zq_add(exp_[k % N], k < N ? m1[i] : zq_neg(m1[i]));
    }
    ok &= memcmp(tmp, exp_, sizeof(zq_t) * N) == 0;
  }
  check(ok, "permutation X -> X^gen (odd gen)");

  /* GP25 ternary sub_a: p X^a + RGSW(s == -1) (.) (p X^a (X^-2a - 1)) = p X^(a s) */
  ok = 1;
  for (int t = 0; t < 4; t++){
    const int neg = t & 1;
    const uint64_t a = rnd64() % (2 * N);
    zq_t * S = neg ? C1 : C0;
    zq_rlwe_mul_xai(out, c1, a, N);
    zq_rlwe_mul_xai_minus_1(tmp, out, (uint64_t) 0 - 2 * a, N);
    zq_rlwe_extprod(tmp, tmp, S, &e.ctx);
    zq_rlwe_add(out, out, tmp, N);
    mul_monomial_ref(exp_, m1, neg ? 2 * N - a : a, N);
    mx = 0; err_stats(out, exp_, &e, &mx);
    ok &= mx < tol;
  }
  check(ok, "sub_a (ternary): result decrypts to m X^(a s), s = +1 and -1");

  free(C0); free(C1); free(K); free(saut); free(c1); free(c2); free(out); free(m1); free(m2);
  free(exp_); free(tmp); free(lwe); free(ph);
  env_free(&e);
}

int main(int argc, char ** argv){
  const int pairs = argc > 1 ? atoi(argv[1]) : 1000;
  zq_rng_init(&g_rng, (const uint8_t *) "gp25-ntt unit tests", 19);
  printf("Z_Q backend: %s, Q = %lu (%u bits)\n", zq_backend_name(), (unsigned long) zq_q_u64(), zq_bits());
  if (zq_q_u64() != Q){ printf("unexpected Q\n"); return 1; }
  const double t0 = now();
  test_scalar();
  test_ntt(pairs);
  test_gadget();
  test_extprod();
  test_cmux_and_friends();
  printf("%s: %d failure(s), %.1f s\n", g_fail ? "FAILED" : "ALL PASSED", g_fail, now() - t0);
  return g_fail ? 1 : 0;
}
