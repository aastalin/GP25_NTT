/*
 * sab_ntt.c -- GP25 sparse amortized bootstrapping with the output ring in Z_Q.
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 * Compiled only with `make BACKEND=NTT` (see NTT_BACKEND.md). Compared with
 * the FFT build (src/sparse_amortized_bootstrap.c):
 *
 *   input RLWE over 2^64, packing key switch, HW-reducing key switch:  unchanged
 *   setup_tv_xb, RGSW_monomial_mul (CMUX / NCMUX), sub_a, extraction:   Z_Q + NTT
 *
 * One bootstrap (ntt_sab_rlwe_bootstrap):
 *
 *   tv over 2^64            --zq_from_torus64-->  tv over Z_Q
 *   in.b, in.a over 2^64    --GP25 rounding-->    rot_b, rot_a in Z_2N
 *   acc[i] = tv * X^rot_b[i]                      Z_Q, one block [in_N][2][N]
 *   for t < h: RGSW_monomial_mul(t), sub_a(t);  then RGSW_monomial_mul(h)
 *   lwe[i] = SampleExtract(acc[i], 0)             Z_Q
 *   lwe[i]                  --zq_to_torus64-->    LWE over 2^64
 *   original full packing key switch, then original HW-reducing key switch
 *
 * The NTT build still creates every key of the FFT build, so that with the
 * same SEED both builds draw the same MOSFHET random stream (same input keys,
 * same ciphertexts, same LUT). The Z_Q keys come from a separate SHAKE256
 * stream and are re-encryptions under the same output secret key.
 *
 * Optional instrumentation (all off unless requested on the make line):
 *   MEASURE_NOISE  (NOISE=1)   the noise report of the FFT path: the same lines, plus one
 *                              for the extracted LWE in Z_Q before the switch to 2^64
 *   NTT_HASH       (HASH=1)    SHAKE256 of the accumulator array after setup_tv_xb, every
 *                              CMUX layer and every sub_a, then of the LWE and output arrays
 *   NTT_DUMP_DIR   (DUMP=dir)  NTT_HASH plus binary dumps of the first bootstrap
 *   SAB_TIMING     (TIMING=1)  CMUX micro-benchmark FFT vs NTT and stage times
 */
#include <errno.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/stat.h>
#include <time.h>
#include <sab.h>
#include "zq.h"
#include "zq_rlwe.h"
#include "zq_sab.h"
#include "mosfhet/src/sha3/fips202.h"

#ifdef MEASURE_NOISE
extern TLWE_Key __gbl_extracted_key;
extern TRLWE_Key __gbl_rlwe_key_in;
extern TRLWE_Key __gbl_rlwe_key_packing;
#define DECRYPTION_FUNCTION(X) tlwe_phase(X, __gbl_extracted_key)
#include <noise_util.h>
#endif

#if defined(NTT_DUMP_DIR) && !defined(NTT_HASH)
#define NTT_HASH
#endif

#define NTT_KEYGEN_DOMAIN "GP25-NTT Z_Q key generation"

#ifdef ARBITRARY
#error "BACKEND=NTT supports binary and ternary input keys (KEY=BINARY or KEY=TERNARY), not KEY=ARBITRARY"
#endif

struct _NTT_SAB {
  zq_sab_keys keys;        /* NTT-domain keys, contiguous (zq_sab.h) */
  zq_sab st;               /* accumulators [in_N][2][N] + ping-pong block */
  zq_ctx ctx;              /* scratch for key generation and measurements */
  uint32_t N, in_N, h, r_prec, b_prec;
  double sigma;            /* relative noise of the Z_Q keys (MOSFHET sigma of the output key) */
  zq_t * s_out;            /* [N]    output secret key (coefficients, Z_Q) */
  zq_t * s_out_ntt;        /* [N]    NTT(s_out) */
  zq_t * tv;               /* [2][N] test vector in Z_Q */
  uint64_t * rot_b;        /* [in_N] */
  uint64_t * rot_a;        /* [in_N] */
  zq_t * lwe;              /* [in_N][N+1] extracted LWE samples in Z_Q */
  zq_t * ph;               /* [N]    phase scratch */
  uint64_t * ph64;         /* [N]    phase scratch, 2^64 */
  uint64_t calls;          /* bootstrap calls so far (any entry point) */
  uint64_t n_boot;         /* full bootstraps (packing and HW KS timers) */
  uint64_t n_extract;      /* calls of ntt_extract_to_torus (extraction and switch timers) */
  double t_keygen, t_in, t_modswitch, t_packing, t_hwks;   /* seconds */
  char seed_desc[160];
  char seed_value[24];     /* manifest: the SEED value, or "random" */
  uint64_t * gaps;         /* [h+1] gaps of the input key (NTT_BACKEND.md section 5) */
  uint8_t * signs;         /* [h]   1 if the coefficient is -1 (ternary keys) */
  uint8_t chain[32];       /* running hash of the checkpoints of the current call */
  FILE * hash_fp;
};

static double ntt_now(void){
  struct timespec ts;
  clock_gettime(CLOCK_MONOTONIC, &ts);
  return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static void * ntt_alloc(size_t bytes){
  void * p = NULL;
  if (posix_memalign(&p, 64, bytes ? bytes : 64)){ perror("sab_ntt: posix_memalign"); exit(EXIT_FAILURE); }
  return p;
}

static void ntt_fail(const char * msg){
  fprintf(stderr, "BACKEND=NTT: %s\n", msg);
  exit(EXIT_FAILURE);
}

/* ------------------------------------------------------------------------ */
/* hashes and dumps                                                          */
/* ------------------------------------------------------------------------ */

#ifdef NTT_HASH
static void ntt_hex(char * out, const uint8_t * d, size_t n){
  static const char * hx = "0123456789abcdef";
  for (size_t i = 0; i < n; i++){ out[2 * i] = hx[d[i] >> 4]; out[2 * i + 1] = hx[d[i] & 15]; }
  out[2 * n] = 0;
}

/* SHAKE256 (32-byte output) over the little-endian words, one line per checkpoint */
static void ntt_hash(struct _NTT_SAB * z, const char * kind, int64_t t, int64_t layer,
                     const uint64_t * words, size_t n_words){
  uint8_t d[32], buf[64];
  char hex[65];
  shake256(d, 32, (const uint8_t *) words, (unsigned long long) n_words * 8);
  memcpy(buf, z->chain, 32);
  memcpy(buf + 32, d, 32);
  shake256(z->chain, 32, buf, 64);
  ntt_hex(hex, d, 32);
  printf("[hash] call=%lu kind=%s t=%ld layer=%ld words=%zu shake256=%s\n",
         (unsigned long) z->calls, kind, (long) t, (long) layer, n_words, hex);
  if (z->hash_fp){
    fprintf(z->hash_fp, "call=%lu kind=%s t=%ld layer=%ld words=%zu shake256=%s\n",
            (unsigned long) z->calls, kind, (long) t, (long) layer, n_words, hex);
    fflush(z->hash_fp);
  }
}

static void ntt_hash_chain_reset(struct _NTT_SAB * z){ memset(z->chain, 0, sizeof(z->chain)); }

static void ntt_hash_chain_print(struct _NTT_SAB * z){
  char hex[65];
  ntt_hex(hex, z->chain, 32);
  printf("[hash] call=%lu kind=chain shake256=%s\n", (unsigned long) z->calls, hex);
  if (z->hash_fp){
    fprintf(z->hash_fp, "call=%lu kind=chain shake256=%s\n", (unsigned long) z->calls, hex);
    fflush(z->hash_fp);
  }
  fflush(stdout);
}
#endif

#ifdef NTT_DUMP_DIR
static void ntt_dump(const char * name, const void * data, size_t bytes){
  char path[4096];
  snprintf(path, sizeof(path), "%s/%s", NTT_DUMP_DIR, name);
  FILE * f = fopen(path, "wb");
  if (!f){ perror(path); exit(EXIT_FAILURE); }
  if (bytes && fwrite(data, 1, bytes, f) != bytes){ perror(path); exit(EXIT_FAILURE); }
  fclose(f);
}

/* 2^64 polynomials of MOSFHET objects, written as [2][n] (a, then b) */
static void ntt_dump_trlwe(const char * name, TRLWE c){
  const size_t n = c->b->N;
  uint64_t * buf = (uint64_t *) ntt_alloc(sizeof(uint64_t) * 2 * n);
  memcpy(buf, c->a[0]->coeffs, sizeof(uint64_t) * n);
  memcpy(buf + n, c->b->coeffs, sizeof(uint64_t) * n);
  ntt_dump(name, buf, sizeof(uint64_t) * 2 * n);
  free(buf);
}

static void ntt_write_manifest(struct _NTT_SAB * z){
  char path[4096];
  snprintf(path, sizeof(path), "%s/manifest.txt", NTT_DUMP_DIR);
  FILE * f = fopen(path, "w");
  if (!f){ perror(path); exit(EXIT_FAILURE); }
  const zq_sab_keys * k = &z->keys;
  fprintf(f, "# GP25 NTT backend: reference data of the first bootstrap call (see NTT_BACKEND.md)\n");
  fprintf(f, "# one 'name = value' per line; lines starting with '#' are comments\n");
  fprintf(f, "backend = %s\n", zq_backend_name());
  fprintf(f, "Q = %lu\n", (unsigned long) zq_q_u64());
  fprintf(f, "N = %u\nin_N = %u\nh = %u\nr_prec = %u\nb_prec = %u\nternary = %d\n",
          z->N, z->in_N, z->h, z->r_prec, z->b_prec, (int) k->ternary);
  fprintf(f, "gadget_ell = %u\ngadget_Bg_bit = %u\n", k->gad.ell, k->gad.bg_bit);
  for (uint32_t i = 0; i < k->gad.ell; i++) fprintf(f, "gadget_g%u = %lu\n", i, (unsigned long) zq_to_u64(k->gad.g[i]));
  fprintf(f, "# gadget of the key switch inside NCMUX (automorphism X -> X^(2N-1), GP25 aut_minus1);\n"
             "# not the HW-reducing key switch, which stays on 2^64\n");
  fprintf(f, "aut_ks_ell = %u\naut_ks_Bg_bit = %u\n", k->gad_ks.ell, k->gad_ks.bg_bit);
  for (uint32_t i = 0; i < k->gad_ks.ell; i++) fprintf(f, "aut_ks_g%u = %lu\n", i, (unsigned long) zq_to_u64(k->gad_ks.g[i]));
  fprintf(f, "automorphism_gen = %u\n", 2 * z->N - 1);
  fprintf(f, "ntt_psi = %lu\n", (unsigned long) zq_to_u64(zq_ntt_psi(z->N)));
  fprintf(f, "# NTT(a)[k] = a(psi^(2*brv(k)+1)) mod Q, k = 0..N-1, brv = bit reversal on log2(N) bits\n");
  fprintf(f, "sigma = %a\n", z->sigma);
  fprintf(f, "# key noise = llround(z * sigma * double(Q)) mod Q, z = sqrt(-2 ln u1) cos(2 pi u2) (section 5)\n");
  fprintf(f, "seed = %s\n", z->seed_value);
  fprintf(f, "# Z_Q key stream: SHAKE256(\"%s\" || le64(seed)), %zu bytes, no NUL\n",
          NTT_KEYGEN_DOMAIN, sizeof(NTT_KEYGEN_DOMAIN) - 1 + 8);
  fprintf(f, "gaps =");
  for (uint32_t t = 0; t <= z->h; t++) fprintf(f, " %lu", (unsigned long) z->gaps[t]);
  fprintf(f, "\n# c_0 > ... > c_(h-1) non-zero coefficients of sk_in: gap_0 = in_N - c_0, gap_t = c_(t-1) - c_t, gap_h = c_(h-1)\n");
  if (k->ternary){
    fprintf(f, "signs =");
    for (uint32_t t = 0; t < z->h; t++) fprintf(f, " %u", (unsigned) z->signs[t]);
    fprintf(f, "\n# signs[t] = 1 if sk_in[c_t] == -1\n");
  }
  fprintf(f, "# key order in the stream: key_aut rows; for t = 0 .. h-1: key_brk[t][0 .. r_prec-1], then key_sign[t]\n"
             "# if ternary; then key_brk[h][0 .. r_prec-1]\n");
  fprintf(f, "# files: raw little-endian 64-bit words; Z_Q values canonical in [0, Q)\n");
  fprintf(f, "# hashes.txt: 'call=C kind=K t=T layer=L words=W shake256=HEX' per checkpoint (SHAKE256, 32 bytes,\n"
             "# over the raw words of the array; t, layer = 0 where they do not apply), then per call\n"
             "# 'call=C kind=chain shake256=HEX' with c_0 = 32 zero bytes, c_(k+1) = SHAKE256-256(c_k || d_k)\n"
             "# over the 32-byte digests d_k of the call's checkpoints in file order (section 6)\n");
  fprintf(f, "#   sk_in.bin        int64  [in_N]                   input secret key (2^64 side), coefficients\n");
  fprintf(f, "#   sk_out_zq.bin    uint64 [N]                      output secret key in Z_Q, coefficients\n");
  fprintf(f, "#   key_brk.bin      uint64 [h+1][r_prec][2*ell][2][N]  NTT domain, key_brk[t][b] = RGSW(bit b of gap_t)\n");
  if (k->ternary)
    fprintf(f, "#   key_sign.bin     uint64 [h][2*ell][2][N]         NTT domain, key_sign[t] = RGSW(signs[t])\n");
  fprintf(f, "#   key_aut.bin      uint64 [aut_ks_ell][2][N]       NTT domain, row j = RLWE_s(s(X^(2N-1)) * aut_ks_g_j)\n");
  fprintf(f, "#   input_rlwe.bin   uint64 [2][in_N]                bootstrap input over 2^64 (a, then b)\n");
  fprintf(f, "#   tv_torus64.bin   uint64 [2][N]                   test vector over 2^64 (a, then b)\n");
  fprintf(f, "#   tv_zq.bin        uint64 [2][N]                   test vector in Z_Q, zq_from_torus64 of each word\n");
  fprintf(f, "#   rot_b.bin        uint64 [in_N]                   ((b_i + 2^(63-b_prec) + 2^(63-L)) mod 2^64) >> (64-L), L = log2(2N)\n");
  fprintf(f, "#   rot_a.bin        uint64 [in_N]                   ((a_i + 2^(63-L)) mod 2^64) >> (64-L)\n");
  fprintf(f, "#   acc_tv.bin       uint64 [in_N][2][N]             accumulators after setup_tv_xb\n");
  fprintf(f, "#   acc_t0_l0.bin    uint64 [in_N][2][N]             after CMUX layer 0 of monomial_mul(0)\n");
  fprintf(f, "#   acc_t0_mono.bin  uint64 [in_N][2][N]             after monomial_mul(0) (all r_prec layers)\n");
  fprintf(f, "#   acc_t0_suba.bin  uint64 [in_N][2][N]             after sub_a(0)\n");
  fprintf(f, "#   acc_final.bin    uint64 [in_N][2][N]             after the blind rotation\n");
  fprintf(f, "#   lwe_zq.bin       uint64 [in_N][N+1]              SampleExtract(acc[i], 0) in Z_Q\n");
  fprintf(f, "#   lwe_t64.bin      uint64 [in_N][N+1]              lwe_zq switched to 2^64 by zq_to_torus64\n");
  fprintf(f, "#   out_rlwe.bin     uint64 [2][in_N]                bootstrap output over 2^64 (after packing + HW KS)\n");
  fprintf(f, "#   hashes.txt       text                            every call; call 0 follows from these files, call 1 up to\n"
             "#                                                    lwe_t64 from out_rlwe.bin (its input); out_rlwe and chain lines\n"
             "#                                                    need the 2^64 key switches (keys not dumped)\n");
  fclose(f);
}
#endif

/* ------------------------------------------------------------------------ */
/* checkpoints of the blind rotation                                         */
/* ------------------------------------------------------------------------ */

static void ntt_checkpoint(void * user, int kind, uint32_t t, uint32_t layer, const zq_t * acc){
  struct _NTT_SAB * z = (struct _NTT_SAB *) user;
  const size_t words = (size_t) z->in_N * 2 * z->N;
  (void) words; (void) t; (void) layer; (void) acc;
#ifdef MEASURE_NOISE
  /* FFT path: sparse_mul prints the accumulator noise after RGSW_monomial_mul t, t < h */
  if (kind == ZQ_SAB_CP_MONO && t < z->h){
    for (uint32_t j = 0; j < z->in_N; j++){
      zq_rlwe_phase(z->ph, acc + (size_t) j * 2 * z->N, z->s_out_ntt, &z->ctx);
      for (uint32_t c = 0; c < z->N; c++) z->ph64[c] = zq_to_torus64(z->ph[c]);
      ARRAY_LOG_BY_PREC(z->ph64, z->b_prec, z->N);
    }
    printf("Sparse mul -- h: %ld - ", (long) t);
    print_reset_noise();
  }
#endif
#ifdef NTT_HASH
  if (kind == ZQ_SAB_CP_TV) ntt_hash(z, "acc_tv", 0, 0, acc, words);
  else if (kind == ZQ_SAB_CP_LAYER) ntt_hash(z, "acc_layer", t, layer, acc, words);
  else if (kind == ZQ_SAB_CP_SUBA) ntt_hash(z, "acc_sub_a", t, 0, acc, words);
#endif
#ifdef NTT_DUMP_DIR
  if (z->calls == 0 && t == 0){
    if (kind == ZQ_SAB_CP_TV) ntt_dump("acc_tv.bin", acc, sizeof(zq_t) * words);
    if (kind == ZQ_SAB_CP_LAYER && layer == 0) ntt_dump("acc_t0_l0.bin", acc, sizeof(zq_t) * words);
    if (kind == ZQ_SAB_CP_MONO) ntt_dump("acc_t0_mono.bin", acc, sizeof(zq_t) * words);
    if (kind == ZQ_SAB_CP_SUBA) ntt_dump("acc_t0_suba.bin", acc, sizeof(zq_t) * words);
  }
#endif
}

/* ------------------------------------------------------------------------ */
/* key generation                                                            */
/* ------------------------------------------------------------------------ */

struct _NTT_SAB * ntt_sab_new(SAB_Key sab, TRLWE_Key input_key, TRGSW_Key output_key){
  if (sab->in_k != 1 || sab->out_k != 1) ntt_fail("only k = 1 is supported");
  if (sab->gaussian_secret || sab->include_zeros) ntt_fail("only binary and ternary input keys are supported");
  const double t_start = ntt_now();
  struct _NTT_SAB * z = (struct _NTT_SAB *) calloc(1, sizeof(*z));
  if (!z) ntt_fail("out of memory");
  const uint32_t N = (uint32_t) sab->out_N, in_N = (uint32_t) sab->in_N;
  z->N = N;
  z->in_N = in_N;
  z->h = (uint32_t) sab->h;
  z->r_prec = (uint32_t) sab->r_prec;
  z->b_prec = (uint32_t) sab->b_prec;

  zq_sab_keys * k = &z->keys;
  k->N = N;
  k->in_N = in_N;
  k->r_prec = z->r_prec;
  k->h = z->h;
  k->ternary = sab->ternary_secret;
  zq_gadget_init(&k->gad, output_key->l, output_key->Bg_bit);
  /* GP25 builds aut_minus1 with t = l and base = Bg_bit (trlwe_new_automorphism_KS_keyset_2) */
  zq_gadget_init(&k->gad_ks, output_key->l, output_key->Bg_bit);
  zq_sab_keys_alloc(k);
  zq_ctx_init(&z->ctx, N, &k->gad, &k->gad_ks);

  /* the same output secret key, coefficients as integers in Z_Q */
  const TRLWE_Key sk = output_key->trlwe_key;
  const double sigma = sk->sigma;           /* relative, as in MOSFHET (2^-50 here) */
  z->sigma = sigma;
  z->s_out = (zq_t *) ntt_alloc(sizeof(zq_t) * N);
  z->s_out_ntt = (zq_t *) ntt_alloc(sizeof(zq_t) * N);
  for (uint32_t i = 0; i < N; i++) z->s_out[i] = zq_from_int64((int64_t) sk->s[0]->coeffs[i]);
  memcpy(z->s_out_ntt, z->s_out, sizeof(zq_t) * N);
  zq_ntt_forward(z->s_out_ntt, N);

  /* separate random stream for the Z_Q keys */
  zq_rng rng;
#ifdef FIXED_SEED
  {
    const uint64_t seed = (uint64_t) (FIXED_SEED);
    uint8_t buf[sizeof(NTT_KEYGEN_DOMAIN) - 1 + 8];
    memcpy(buf, NTT_KEYGEN_DOMAIN, sizeof(NTT_KEYGEN_DOMAIN) - 1);
    for (int b = 0; b < 8; b++) buf[sizeof(NTT_KEYGEN_DOMAIN) - 1 + b] = (uint8_t) (seed >> (8 * b));
    zq_rng_init(&rng, buf, sizeof(buf));
    snprintf(z->seed_desc, sizeof(z->seed_desc),
             "FIXED_SEED=%lu, Z_Q keys from SHAKE256(\"%s\" || le64(seed))", (unsigned long) seed, NTT_KEYGEN_DOMAIN);
    snprintf(z->seed_value, sizeof(z->seed_value), "%lu", (unsigned long) seed);
  }
#else
  {
    uint64_t seed[4];
    generate_rnd_seed(seed);
    zq_rng_init(&rng, (const uint8_t *) seed, sizeof(seed));
    snprintf(z->seed_desc, sizeof(z->seed_desc), "random (generate_rnd_seed), Z_Q keys from SHAKE256(seed)");
    snprintf(z->seed_value, sizeof(z->seed_value), "random");
  }
#endif

  /* 1. key switching key s(X^(2N-1)) -> s, for NCMUX (GP25 aut_minus1) */
  zq_t * s_aut = (zq_t *) ntt_alloc(sizeof(zq_t) * N);
  zq_poly_permute(s_aut, z->s_out, 2 * (uint64_t) N - 1, N);
  zq_kskey_encrypt_ntt(k->aut, s_aut, z->s_out_ntt, sigma, &rng, &z->ctx);
  free(s_aut);

  /* 2. sparse representation of the input key, same walk as new_sparse_amortized_bootstrapping */
  const uint64_t r_max = 1ULL << z->r_prec;
  uint64_t previous = in_N, cnt_h = 0;
  z->gaps = (uint64_t *) ntt_alloc(sizeof(uint64_t) * (z->h + 1));
  z->signs = (uint8_t *) ntt_alloc(z->h + 1);
  for (uint64_t j = 0; j < in_N; j++){
    const int64_t coeff = (int64_t) input_key->s[0]->coeffs[in_N - j - 1];
    if (coeff == 0) continue;
    const uint64_t current = in_N - j - 1;
    const uint64_t r_diff = previous - current;
    if (r_diff >= r_max) ntt_fail("gap between non-zero key coefficients does not fit in r_prec bits");
    if (cnt_h >= z->h) ntt_fail("input key has more than h non-zero coefficients");
    z->gaps[cnt_h] = r_diff;
    z->signs[cnt_h] = (uint8_t) (coeff == -1);
    for (uint32_t b = 0; b < z->r_prec; b++)
      zq_rgsw_encrypt_monomial_ntt(zq_sab_brk(k, (uint32_t) cnt_h, b), (int64_t) ((r_diff >> b) & 1), 0,
                                   z->s_out_ntt, sigma, &rng, &z->ctx);
    if (k->ternary)
      zq_rgsw_encrypt_monomial_ntt(zq_sab_sign(k, (uint32_t) cnt_h), coeff == -1, 0,
                                   z->s_out_ntt, sigma, &rng, &z->ctx);
    previous = current;
    cnt_h++;
  }
  if (cnt_h != z->h) ntt_fail("input key does not have exactly h non-zero coefficients");
  if (previous >= r_max) ntt_fail("last gap does not fit in r_prec bits");
  z->gaps[z->h] = previous;
  for (uint32_t b = 0; b < z->r_prec; b++)
    zq_rgsw_encrypt_monomial_ntt(zq_sab_brk(k, z->h, b), (int64_t) ((previous >> b) & 1), 0,
                                 z->s_out_ntt, sigma, &rng, &z->ctx);
  memset(&rng, 0, sizeof(rng));

  /* 3. state: accumulators and buffers, all contiguous */
  zq_sab_init(&z->st, k);
  z->st.hook = ntt_checkpoint;
  z->st.hook_user = z;
  z->tv = (zq_t *) ntt_alloc(sizeof(zq_t) * 2 * N);
  z->rot_b = (uint64_t *) ntt_alloc(sizeof(uint64_t) * in_N);
  z->rot_a = (uint64_t *) ntt_alloc(sizeof(uint64_t) * in_N);
  z->lwe = (zq_t *) ntt_alloc(sizeof(zq_t) * (size_t) in_N * (N + 1));
  z->ph = (zq_t *) ntt_alloc(sizeof(zq_t) * N);
  z->ph64 = (uint64_t *) ntt_alloc(sizeof(uint64_t) * N);
  z->t_keygen = ntt_now() - t_start;

  const double key_mb = 8.0 * ((double) (z->h + 1) * z->r_prec * zq_sab_rgsw_words(k)
                        + (k->ternary ? (double) z->h * zq_sab_rgsw_words(k) : 0.)
                        + (double) zq_sab_aut_words(k)) / (1 << 20);
  printf("Backend: NTT over Z_Q (%s), output ring N=%u, psi=%lu\n", zq_backend_name(), N,
         (unsigned long) zq_to_u64(zq_ntt_psi(N)));
  printf("NTT keys: %u x %u RGSW%s + automorphism KS (ell=%u, Bg=2^%u, g0=%lu), %.1f MB, %.2f s\n",
         z->h + 1, z->r_prec, k->ternary ? " + sign RGSW" : "", k->gad.ell, k->gad.bg_bit,
         (unsigned long) zq_to_u64(k->gad.g[0]), key_mb, z->t_keygen);
  printf("NTT accumulators: one block of %u x 2 x %u words (%.1f MB) + ping-pong block\n",
         in_N, N, 8.0 * in_N * 2 * N / (1 << 20));

#ifdef NTT_DUMP_DIR
  if (mkdir(NTT_DUMP_DIR, 0755) != 0 && errno != EEXIST){ perror(NTT_DUMP_DIR); exit(EXIT_FAILURE); }
  {
    char path[4096];
    snprintf(path, sizeof(path), "%s/hashes.txt", NTT_DUMP_DIR);
    z->hash_fp = fopen(path, "w");
    if (!z->hash_fp){ perror(path); exit(EXIT_FAILURE); }
  }
  ntt_write_manifest(z);
  ntt_dump("sk_in.bin", input_key->s[0]->coeffs, sizeof(uint64_t) * in_N);
  ntt_dump("sk_out_zq.bin", z->s_out, sizeof(zq_t) * N);
  ntt_dump("key_brk.bin", k->brk, sizeof(zq_t) * (size_t) (z->h + 1) * z->r_prec * zq_sab_rgsw_words(k));
  if (k->ternary) ntt_dump("key_sign.bin", k->sign, sizeof(zq_t) * (size_t) z->h * zq_sab_rgsw_words(k));
  ntt_dump("key_aut.bin", k->aut, sizeof(zq_t) * zq_sab_aut_words(k));
  printf("NTT dumps: %s\n", NTT_DUMP_DIR);
#endif
  fflush(stdout);
  return z;
}

/* ------------------------------------------------------------------------ */
/* bootstrapping                                                             */
/* ------------------------------------------------------------------------ */

/* tv -> Z_Q, rotations, setup_tv_xb, sparse_mul (GP25 sab_rlwe_bootstrap_wo_extract) */
static void ntt_blind_rotate(struct _NTT_SAB * z, TRLWE in, TRLWE tv, SAB_Key sab){
  const uint32_t N = z->N, in_N = z->in_N;
  if (in->k != 1 || (uint32_t) in->b->N != in_N || tv->k != 1 || (uint32_t) tv->b->N != N)
    ntt_fail("unexpected ciphertext dimensions");
#ifdef NTT_HASH
  ntt_hash_chain_reset(z);
#endif
#ifdef NTT_DUMP_DIR
  if (z->calls == 0){
    ntt_dump_trlwe("input_rlwe.bin", in);
    ntt_dump_trlwe("tv_torus64.bin", tv);
  }
#endif
  const double t0 = ntt_now();
  for (uint32_t i = 0; i < N; i++){
    z->tv[i] = zq_from_torus64(tv->a[0]->coeffs[i]);
    z->tv[N + i] = zq_from_torus64(tv->b->coeffs[i]);
  }
  zq_sab_rot_b(z->rot_b, in->b->coeffs, in_N, N, (uint32_t) sab->b_prec);
  zq_sab_rot_a(z->rot_a, in->a[0]->coeffs, in_N, N);
  z->t_in += ntt_now() - t0;
#ifdef NTT_DUMP_DIR
  if (z->calls == 0){
    ntt_dump("tv_zq.bin", z->tv, sizeof(zq_t) * 2 * N);
    ntt_dump("rot_b.bin", z->rot_b, sizeof(uint64_t) * in_N);
    ntt_dump("rot_a.bin", z->rot_a, sizeof(uint64_t) * in_N);
  }
#endif
  zq_sab_setup_tv_xb(&z->st, z->tv, z->rot_b);
  zq_sab_sparse_mul(&z->st, z->rot_a);
#ifdef NTT_HASH
  ntt_hash(z, "acc_final", 0, 0, z->st.acc, (size_t) in_N * 2 * N);
#endif
#ifdef NTT_DUMP_DIR
  if (z->calls == 0) ntt_dump("acc_final.bin", z->st.acc, sizeof(zq_t) * (size_t) in_N * 2 * N);
#endif
}

/* sample extraction in Z_Q, then the LWE samples go back to 2^64 */
static void ntt_extract_to_torus(struct _NTT_SAB * z, TLWE * out){
  const uint32_t N = z->N, in_N = z->in_N;
  zq_sab_extract(&z->st, z->lwe);
  const double t0 = ntt_now();
  for (uint32_t i = 0; i < in_N; i++){
    const zq_t * l = z->lwe + (size_t) i * (N + 1);
    if ((uint32_t) out[i]->n != N) ntt_fail("unexpected LWE dimension");
    for (uint32_t j = 0; j < N; j++) out[i]->a[j] = zq_to_torus64(l[j]);
    out[i]->b = zq_to_torus64(l[N]);
  }
  z->t_modswitch += ntt_now() - t0;
  z->n_extract++;
#if defined(NTT_HASH) || defined(NTT_DUMP_DIR)
  {
    uint64_t * buf = (uint64_t *) ntt_alloc(sizeof(uint64_t) * (size_t) in_N * (N + 1));
    for (uint32_t i = 0; i < in_N; i++){
      memcpy(buf + (size_t) i * (N + 1), out[i]->a, sizeof(uint64_t) * N);
      buf[(size_t) i * (N + 1) + N] = out[i]->b;
    }
    ntt_hash(z, "lwe_zq", 0, 0, z->lwe, (size_t) in_N * (N + 1));
    ntt_hash(z, "lwe_t64", 0, 0, buf, (size_t) in_N * (N + 1));
#ifdef NTT_DUMP_DIR
    if (z->calls == 0){
      ntt_dump("lwe_zq.bin", z->lwe, sizeof(zq_t) * (size_t) in_N * (N + 1));
      ntt_dump("lwe_t64.bin", buf, sizeof(uint64_t) * (size_t) in_N * (N + 1));
    }
#endif
    free(buf);
  }
#endif
}

void ntt_sab_rlwe_bootstrap_wo_extract(TRLWE * out, TRLWE in, TRLWE tv, SAB_Key sab){
  struct _NTT_SAB * z = sab->ntt;
  const uint32_t N = z->N;
  ntt_blind_rotate(z, in, tv, sab);
  /* this API returns TRLWE samples over 2^64: switch each accumulator back */
  for (uint32_t i = 0; i < z->in_N; i++){
    const zq_t * c = zq_sab_acc_rlwe(&z->st, i);
    for (uint32_t j = 0; j < N; j++){
      out[i]->a[0]->coeffs[j] = zq_to_torus64(c[j]);
      out[i]->b->coeffs[j] = zq_to_torus64(c[N + j]);
    }
  }
#ifdef NTT_HASH
  ntt_hash_chain_print(z);
#endif
  z->calls++;
}

void ntt_sab_rlwe_to_lwe_bootstrap(TLWE * out, TRLWE in, TRLWE tv, SAB_Key sab){
  struct _NTT_SAB * z = sab->ntt;
  ntt_blind_rotate(z, in, tv, sab);
  ntt_extract_to_torus(z, out);
#ifdef NTT_HASH
  ntt_hash_chain_print(z);
#endif
  z->calls++;
}

void ntt_sab_rlwe_bootstrap(TRLWE out, TRLWE in, TRLWE tv, SAB_Key sab){
  struct _NTT_SAB * z = sab->ntt;
  #ifdef MEASURE_NOISE
  TorusPolynomial __debug_poly = polynomial_new_torus_polynomial(in->b->N);
  trlwe_phase(__debug_poly, in, __gbl_rlwe_key_in);
  ARRAY_LOG_BY_PREC(__debug_poly->coeffs, sab->b_prec, __debug_poly->N);
  printf("Bootstrapping input -- ");
  print_reset_noise();
  #endif
  ntt_blind_rotate(z, in, tv, sab);
  #ifdef MEASURE_NOISE
  reset_noise();
  #endif
  ntt_extract_to_torus(z, sab->tmp->extracted_poly);
  #ifdef MEASURE_NOISE
  for (size_t i = 0; i < sab->in_N; i++){
    DECRYPT_LOG_BY_PREC(sab->tmp->extracted_poly[i], sab->b_prec);
  }
  printf("After bootstrapping (LWE noise) -- ");
  print_reset_noise();
  /* extra line of the NTT build: the same samples before the switch Q -> 2^64 */
  for (uint32_t i = 0; i < z->in_N; i++){
    const zq_t * l = z->lwe + (size_t) i * (z->N + 1);
    __log_noise_prec(zq_to_torus64(zq_lwe_phase(l, z->s_out, z->N)), sab->b_prec);
  }
  printf("  (NTT) extracted LWE in Z_Q, before the switch to 2^64 -- ");
  print_reset_noise();
  #endif
  double t0 = ntt_now();
  trlwe_full_packing_keyswitch(sab->tmp->rlwe_in, sab->tmp->extracted_poly, sab->in_N, sab->packing_key);
  z->t_packing += ntt_now() - t0;
  #ifdef MEASURE_NOISE
  trlwe_phase(__debug_poly, sab->tmp->rlwe_in, __gbl_rlwe_key_packing);
  ARRAY_LOG_BY_PREC(__debug_poly->coeffs, sab->b_prec, __debug_poly->N);
  printf("After repacking -- ");
  print_reset_noise();
  #endif
  t0 = ntt_now();
  trlwe_keyswitch(out, sab->tmp->rlwe_in, sab->hw_reducing_key);
  z->t_hwks += ntt_now() - t0;
  z->n_boot++;
  #ifdef MEASURE_NOISE
  trlwe_phase(__debug_poly, out, __gbl_rlwe_key_in);
  ARRAY_LOG_BY_PREC(__debug_poly->coeffs, sab->b_prec, __debug_poly->N);
  printf("After HW KS -- ");
  print_reset_noise();
  free_polynomial(__debug_poly);
  #endif
#ifdef NTT_HASH
  {
    const size_t n = out->b->N;
    uint64_t * buf = (uint64_t *) ntt_alloc(sizeof(uint64_t) * 2 * n);
    memcpy(buf, out->a[0]->coeffs, sizeof(uint64_t) * n);
    memcpy(buf + n, out->b->coeffs, sizeof(uint64_t) * n);
    ntt_hash(z, "out_rlwe", 0, 0, buf, 2 * n);
    free(buf);
  }
  ntt_hash_chain_print(z);
#endif
#ifdef NTT_DUMP_DIR
  if (z->calls == 0) ntt_dump_trlwe("out_rlwe.bin", out);
#endif
  z->calls++;
}

/* ------------------------------------------------------------------------ */
/* timing report (make BACKEND=NTT TIMING=1)                                 */
/* ------------------------------------------------------------------------ */

#ifdef SAB_TIMING
/* defined in sparse_amortized_bootstrap.c */
void CMUX(TRLWE out, TRLWE in1, TRLWE in2, TRGSW_DFT selector, SAB_Key sab);
void setup_tv_xb(TRLWE * acc, uint64_t * b, TRLWE tv, SAB_Key sab);
void mod_switch_a(uint64_t * out, uint64_t * in, uint64_t prec, uint64_t size, bool round_to_odd);

#define BENCH_US(REPS, CODE) ({ const double __t0 = ntt_now(); \
  for (int __r = 0; __r < (REPS); __r++){ CODE; } (ntt_now() - __t0) * 1e6 / (REPS); })

void sab_timing_report(SAB_Key sab, TRLWE in, TRLWE tv){
  struct _NTT_SAB * z = sab->ntt;
  const uint32_t N = z->N, in_N = z->in_N, h = z->h, r_prec = z->r_prec;
  const double n_mux = (double) (h + 1) * r_prec * in_N;   /* (N)CMUX per bootstrap */

  /* ---- one FFT bootstrap, the original functions in the original order, timed per stage */
  double f_setup, f_rot, f_mono = 0, f_suba = 0, f_extract, f_packing, f_hwks, t0;
  uint64_t * a = (uint64_t *) ntt_alloc(sizeof(uint64_t) * in_N);
  TRLWE fft_out = trlwe_alloc_new_sample(1, in_N);
  TRLWE * p = sab->tmp->rlwe_poly1;
  t0 = ntt_now(); setup_tv_xb(p, in->b->coeffs, tv, sab); f_setup = ntt_now() - t0;
  t0 = ntt_now(); mod_switch_a(a, in->a[0]->coeffs, (uint64_t) log2(2 * sab->out_N), in_N, sab->gaussian_secret);
  f_rot = ntt_now() - t0;
  for (uint32_t t = 0; t < h; t++){
    t0 = ntt_now(); RGSW_monomial_mul(p, sab->s[0][t], sab); f_mono += ntt_now() - t0;
    t0 = ntt_now(); sub_a(p, a, t, sab); f_suba += ntt_now() - t0;
  }
  t0 = ntt_now(); RGSW_monomial_mul(p, sab->s[0][h], sab); f_mono += ntt_now() - t0;
  t0 = ntt_now();
  for (uint32_t i = 0; i < in_N; i++) trlwe_extract_tlwe(sab->tmp->extracted_poly[i], p[i], 0);
  f_extract = ntt_now() - t0;
  t0 = ntt_now();
  trlwe_full_packing_keyswitch(sab->tmp->rlwe_in, sab->tmp->extracted_poly, in_N, sab->packing_key);
  f_packing = ntt_now() - t0;
  t0 = ntt_now(); trlwe_keyswitch(fft_out, sab->tmp->rlwe_in, sab->hw_reducing_key); f_hwks = ntt_now() - t0;

  /* ---- NTT stages: mean over the bootstraps already run (one more if none) */
  if (z->n_boot == 0){
    TRLWE tmp_out = trlwe_alloc_new_sample(1, in_N);
    ntt_sab_rlwe_bootstrap(tmp_out, in, tv, sab);
    free_trlwe(tmp_out);
  }
  const double nb = (double) z->n_boot, ncalls = (double) z->calls, nx = (double) z->n_extract;
  const double n_setup = z->st.t_setup / ncalls, n_in = z->t_in / ncalls, n_mono = z->st.t_mono / ncalls,
               n_suba = z->st.t_suba / ncalls, n_extract = z->st.t_extract / nx, n_ms = z->t_modswitch / nx,
               n_packing = z->t_packing / nb, n_hwks = z->t_hwks / nb;
  const double n_mux_measured = (double) (z->st.n_cmux + z->st.n_ncmux) / ncalls;

  /* ---- micro-benchmark on live operands: FFT accumulators of the run above, Z_Q accumulators */
  const int reps = 200;
  TRLWE f1 = p[0], f2 = p[1], fo = sab->tmp->rlwe_poly2[0];
  TRGSW_DFT fsel = sab->s[0][0][0];
  const double fb_ext = BENCH_US(reps, trgsw_mul_trlwe_DFT(sab->tmp->rlwe_dft, f1, fsel);
                                       trlwe_from_DFT(sab->tmp->rlwe, sab->tmp->rlwe_dft));
  const double fb_cmux = BENCH_US(reps, CMUX(fo, f1, f2, fsel, sab));
  const double fb_ncmux = BENCH_US(reps, NCMUX(fo, f1, f2, fsel, sab));
  zq_t * q1 = zq_sab_acc_rlwe(&z->st, 0), * q2 = zq_sab_acc_rlwe(&z->st, 1);
  zq_t * qo = (zq_t *) ntt_alloc(sizeof(zq_t) * 2 * N);
  const zq_t * qsel = zq_sab_brk(&z->keys, 0, 0);
  const double nb_ntt = BENCH_US(reps, memcpy(qo, q1, sizeof(zq_t) * N); zq_ntt_forward(qo, N); zq_ntt_inverse(qo, N));
  const double nb_ext = BENCH_US(reps, zq_rlwe_extprod(qo, q1, qsel, &z->st.ctx));
  const double nb_cmux = BENCH_US(reps, zq_rlwe_cmux(qo, q1, q2, qsel, &z->st.ctx));
  const double nb_ncmux = BENCH_US(reps, zq_rlwe_ncmux(qo, q1, q2, qsel, z->keys.aut, &z->st.ctx));

  printf("\n==== SAB_TIMING (N=%u, in_N=%u, h=%u, r_prec=%u, ell=%u, Bg=2^%u, %s) ====\n",
         N, in_N, h, r_prec, z->keys.gad.ell, z->keys.gad.bg_bit, z->keys.ternary ? "ternary" : "binary");
  printf("Per operation, mean of %d calls          FFT (us)    NTT (us)   NTT/FFT\n", reps);
  printf("  external product                     %10.1f  %10.1f  %8.2f\n", fb_ext, nb_ext, nb_ext / fb_ext);
  printf("  CMUX                                 %10.1f  %10.1f  %8.2f\n", fb_cmux, nb_cmux, nb_cmux / fb_cmux);
  printf("  NCMUX (automorphism + key switch)    %10.1f  %10.1f  %8.2f\n", fb_ncmux, nb_ncmux, nb_ncmux / fb_ncmux);
  printf("  NTT forward + inverse, one poly                   %10.1f\n", nb_ntt);
  printf("Per (N)CMUX inside the bootstrap         %10.1f  %10.1f  %8.2f\n",
         f_mono / n_mux * 1e6, n_mono / n_mux_measured * 1e6, (n_mono / n_mux_measured) / (f_mono / n_mux));
  printf("Stages of one bootstrap                  FFT (ms)    NTT (ms)   NTT/FFT   (FFT: 1 run, NTT: mean of %.0f)\n", nb);
  /* the original setup_tv_xb computes rot_b itself; the NTT build does it in the input step */
  printf("  rot_b, rot_a, setup_tv_xb            %10.1f  %10.1f  %8.2f\n", (f_rot + f_setup) * 1e3,
         (n_in + n_setup) * 1e3, (n_in + n_setup) / (f_rot + f_setup));
  printf("    of which NTT: tv -> Z_Q, rot_b, rot_a %7.1f, rotation of the test vector %.1f\n",
         n_in * 1e3, n_setup * 1e3);
  printf("  RGSW_monomial_mul (%3u x %2u layers)  %10.1f  %10.1f  %8.2f\n", h + 1, r_prec, f_mono * 1e3, n_mono * 1e3, n_mono / f_mono);
  printf("  sub_a (%3u calls)                    %10.1f  %10.1f  %8.2f\n", h, f_suba * 1e3, n_suba * 1e3, n_suba / f_suba);
  printf("  sample extraction                    %10.1f  %10.1f  %8.2f\n", f_extract * 1e3, n_extract * 1e3, n_extract / f_extract);
  printf("  LWE switch Q -> 2^64                 %10s  %10.1f\n", "-", n_ms * 1e3);
  printf("  packing key switch (original)        %10.1f  %10.1f  %8.2f\n", f_packing * 1e3, n_packing * 1e3, n_packing / f_packing);
  printf("  HW-reducing key switch (original)    %10.1f  %10.1f  %8.2f\n", f_hwks * 1e3, n_hwks * 1e3, n_hwks / f_hwks);
  const double f_tot = f_setup + f_rot + f_mono + f_suba + f_extract + f_packing + f_hwks;
  const double n_tot = n_in + n_setup + n_mono + n_suba + n_extract + n_ms + n_packing + n_hwks;
  printf("  total                                %10.1f  %10.1f  %8.2f\n", f_tot * 1e3, n_tot * 1e3, n_tot / f_tot);
  printf("NTT key generation: %.2f s\n", z->t_keygen);
  fflush(stdout);
  free(qo);
  free(a);
  free_trlwe(fft_out);
}
#endif
