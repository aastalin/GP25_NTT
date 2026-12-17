/*
 * ntt_replay.c -- re-run the Z_Q blind rotation of a dump directory and check it.
 *
 * SPDX-License-Identifier: Apache-2.0
 *
 *   make ntt_replay && ./ntt_replay <dump dir> [--call1]
 *
 * The dump directory comes from `make BACKEND=NTT DUMP=<dir> ...; ./main`
 * (first bootstrap). This program uses only the dumped inputs (keys in the
 * NTT domain, tv, the input RLWE) and checks:
 *   - rot_b, rot_a and tv_zq recomputed from the 2^64 inputs,
 *   - every bootstrapping / sign key decrypts to the expected bit, and every
 *     row j of the automorphism key to s(X^(2N-1)) * aut_ks_g_j,
 *   - every checkpoint hash of call 0 in hashes.txt (acc_tv, each layer, each
 *     sub_a, acc_final, lwe_zq, lwe_t64) and the chain hash,
 *   - acc_tv.bin, acc_t0_l0.bin, acc_t0_mono.bin, acc_t0_suba.bin, acc_final.bin,
 *     lwe_zq.bin, lwe_t64.bin word by word.
 * out_rlwe.bin is only checked against its line in hashes.txt: it comes from
 * the unchanged 2^64 packing and HW-reducing key switches, whose keys are not
 * dumped, so it cannot be recomputed here.
 * --call1: out_rlwe.bin is also the input of the second bootstrap, so the
 * call-1 checkpoints from acc_tv to lwe_t64 are replayed and compared too
 * (the out_rlwe digest of call 1 is taken from hashes.txt for its chain).
 * Exit status 0 only if everything matches. This is also the template for
 * checking a GPU implementation against the reference.
 */
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "zq.h"
#include "zq_rlwe.h"
#include "zq_sab.h"
#include "../src/mosfhet/src/sha3/fips202.h"

static const char * g_dir;
static int g_fail = 0;

static void check(int ok, const char * what){
  printf("  [%s] %s\n", ok ? "PASS" : "FAIL", what);
  fflush(stdout);
  if (!ok) g_fail++;
}

static void path_of(char * out, size_t n, const char * name){ snprintf(out, n, "%s/%s", g_dir, name); }

static void * load(const char * name, size_t words, int required){
  char p[4096];
  path_of(p, sizeof(p), name);
  FILE * f = fopen(p, "rb");
  if (!f){
    if (required){ perror(p); exit(2); }
    return NULL;
  }
  uint64_t * buf = (uint64_t *) aligned_alloc(64, ((words * 8 + 63) / 64) * 64);
  if (!buf){ perror("alloc"); exit(2); }
  if (fread(buf, 8, words, f) != words || fgetc(f) != EOF){
    fprintf(stderr, "%s: unexpected size (want %zu words)\n", p, words);
    exit(2);
  }
  fclose(f);
  return buf;
}

/* compare an array with a dump file, without loading the file at once */
static int same_as_file(const char * name, const uint64_t * data, size_t words){
  char p[4096];
  path_of(p, sizeof(p), name);
  FILE * f = fopen(p, "rb");
  if (!f){ perror(p); return 0; }
  enum { CH = 1 << 16 };
  uint64_t * buf = (uint64_t *) malloc(CH * 8);
  size_t done = 0;
  int ok = 1;
  while (done < words && ok){
    const size_t n = words - done < CH ? words - done : CH;
    if (fread(buf, 8, n, f) != n){ ok = 0; break; }
    for (size_t i = 0; i < n; i++){
      if (buf[i] != data[done + i]){
        printf("     %s: first difference at word %zu: file %lu, replay %lu\n", name, done + i,
               (unsigned long) buf[i], (unsigned long) data[done + i]);
        ok = 0;
        break;
      }
    }
    done += n;
  }
  if (ok && fgetc(f) != EOF) ok = 0;
  free(buf);
  fclose(f);
  return ok;
}

/* ---- manifest ---------------------------------------------------------- */
static uint64_t manifest_u64(const char * key){
  char p[4096], line[1024];
  path_of(p, sizeof(p), "manifest.txt");
  FILE * f = fopen(p, "r");
  if (!f){ perror(p); exit(2); }
  const size_t kl = strlen(key);
  while (fgets(line, sizeof(line), f)){
    if (!strncmp(line, key, kl) && !strncmp(line + kl, " = ", 3)){
      fclose(f);
      return strtoull(line + kl + 3, NULL, 10);
    }
  }
  fclose(f);
  fprintf(stderr, "manifest.txt: missing %s\n", key);
  exit(2);
}

/* ---- hashes.txt (call 0) ------------------------------------------------- */
typedef struct { char kind[32]; long t, layer; char hex[65]; } hline;
static hline * g_h = NULL;
static int g_nh = 0, g_pos = 0;
static char g_chain_hex[65] = "";
static uint8_t g_chain[32];

static void load_hashes(long want_call){
  char p[4096], line[512];
  path_of(p, sizeof(p), "hashes.txt");
  FILE * f = fopen(p, "r");
  if (!f){ perror(p); exit(2); }
  int cap = 1024;
  free(g_h);
  g_h = (hline *) malloc(sizeof(hline) * cap);
  g_nh = g_pos = 0;
  g_chain_hex[0] = 0;
  while (fgets(line, sizeof(line), f)){
    long call = -1, t = 0, layer = 0;
    char kind[32] = "", hex[65] = "";
    if (sscanf(line, "call=%ld kind=%31s t=%ld layer=%ld words=%*s shake256=%64s", &call, kind, &t, &layer, hex) == 5){
      if (call != want_call) continue;
      if (g_nh == cap){ cap *= 2; g_h = (hline *) realloc(g_h, sizeof(hline) * cap); }
      strcpy(g_h[g_nh].kind, kind);
      g_h[g_nh].t = t;
      g_h[g_nh].layer = layer;
      strcpy(g_h[g_nh].hex, hex);
      g_nh++;
    }else if (sscanf(line, "call=%ld kind=chain shake256=%64s", &call, hex) == 2 && call == want_call){
      strcpy(g_chain_hex, hex);
    }
  }
  fclose(f);
}

static void hex32(char * out, const uint8_t * d){
  for (int i = 0; i < 32; i++) sprintf(out + 2 * i, "%02x", d[i]);
}

static void chain_add(const uint8_t * d){
  uint8_t buf[64];
  memcpy(buf, g_chain, 32);
  memcpy(buf + 32, d, 32);
  shake256(g_chain, 32, buf, 64);
}

static int g_hash_bad = 0;
static void expect_hash(const char * kind, long t, long layer, const uint64_t * data, size_t words){
  uint8_t d[32];
  char hex[65];
  shake256(d, 32, (const uint8_t *) data, (unsigned long long) words * 8);
  hex32(hex, d);
  chain_add(d);
  if (g_pos >= g_nh || strcmp(g_h[g_pos].kind, kind) || g_h[g_pos].t != t || g_h[g_pos].layer != layer ||
      strcmp(g_h[g_pos].hex, hex)){
    if (g_hash_bad++ < 5)
      printf("     hash mismatch at checkpoint %d (%s t=%ld layer=%ld): file %s, replay %s\n", g_pos, kind, t, layer,
             g_pos < g_nh ? g_h[g_pos].hex : "(none)", hex);
  }
  g_pos++;
}

/* ---- replay ---------------------------------------------------------------- */
typedef struct { size_t words; int files, l0_checked, l0_ok, tv_ok, mono_ok, suba_ok; } replay_state;

static void hook(void * user, int kind, uint32_t t, uint32_t layer, const zq_t * acc){
  replay_state * r = (replay_state *) user;
  if (kind == ZQ_SAB_CP_TV){
    expect_hash("acc_tv", 0, 0, acc, r->words);
    if (r->files) r->tv_ok = same_as_file("acc_tv.bin", acc, r->words);
  }else if (kind == ZQ_SAB_CP_LAYER){
    expect_hash("acc_layer", t, layer, acc, r->words);
    if (r->files && t == 0 && layer == 0){ r->l0_checked = 1; r->l0_ok = same_as_file("acc_t0_l0.bin", acc, r->words); }
    if (layer == 0){ printf("     monomial_mul %u ...\r", t); fflush(stdout); }
  }else if (kind == ZQ_SAB_CP_MONO){
    if (r->files && t == 0) r->mono_ok = same_as_file("acc_t0_mono.bin", acc, r->words);
  }else if (kind == ZQ_SAB_CP_SUBA){
    expect_hash("acc_sub_a", t, 0, acc, r->words);
    if (r->files && t == 0) r->suba_ok = same_as_file("acc_t0_suba.bin", acc, r->words);
  }
}

/* Replays one bootstrap call from its input (call 0: input_rlwe.bin, call 1: out_rlwe.bin)
 * and compares its checkpoint hashes; call 0 also compares the dumped arrays. */
static void replay_call(long call, const zq_sab_keys * k, const zq_t * tv, const uint64_t * rot_b,
                        const uint64_t * rot_a){
  const uint32_t N = k->N, in_N = k->in_N;
  load_hashes(call);
  memset(g_chain, 0, sizeof(g_chain));
  g_hash_bad = 0;
  zq_sab st;
  zq_sab_init(&st, k);
  replay_state rs = { .words = (size_t) in_N * 2 * N, .files = call == 0 };
  st.hook = hook;
  st.hook_user = &rs;
  zq_sab_setup_tv_xb(&st, tv, rot_b);
  zq_sab_sparse_mul(&st, rot_a);
  printf("                                   \r");
  expect_hash("acc_final", 0, 0, st.acc, rs.words);
  if (call == 0){
    check(rs.tv_ok, "acc_tv.bin (after setup_tv_xb) identical");
    check(rs.l0_checked && rs.l0_ok, "acc_t0_l0.bin (after CMUX layer 0 of monomial_mul 0) identical");
    check(rs.mono_ok, "acc_t0_mono.bin (after monomial_mul 0) identical");
    check(rs.suba_ok, "acc_t0_suba.bin (after sub_a 0) identical");
    check(same_as_file("acc_final.bin", st.acc, rs.words), "acc_final.bin (after the blind rotation) identical");
  }

  const size_t lw = (size_t) in_N * (N + 1);
  zq_t * lwe = (zq_t *) malloc(8 * lw);
  uint64_t * lwe64 = (uint64_t *) malloc(8 * lw);
  zq_sab_extract(&st, lwe);
  for (size_t i = 0; i < lw; i++) lwe64[i] = zq_to_torus64(lwe[i]);
  expect_hash("lwe_zq", 0, 0, lwe, lw);
  expect_hash("lwe_t64", 0, 0, lwe64, lw);
  if (call == 0){
    check(same_as_file("lwe_zq.bin", lwe, lw), "lwe_zq.bin (sample extraction in Z_Q) identical");
    check(same_as_file("lwe_t64.bin", lwe64, lw), "lwe_t64.bin (LWE switched to 2^64) identical");
  }

  /* The output RLWE comes from the unchanged 2^64 packing and HW-reducing key
   * switches (keys not dumped). Call 0: check out_rlwe.bin against its hash line.
   * Call 1: its output is not dumped; take the digest from hashes.txt for the chain. */
  if (call == 0){
    const int bad_before = g_hash_bad;
    uint64_t * out = (uint64_t *) load("out_rlwe.bin", 2 * (size_t) in_N, 1);
    expect_hash("out_rlwe", 0, 0, out, 2 * (size_t) in_N);
    check(g_hash_bad == bad_before, "out_rlwe.bin agrees with its hash line (not recomputed: 2^64 key switches)");
    free(out);
  }else if (g_pos < g_nh && !strcmp(g_h[g_pos].kind, "out_rlwe")){
    uint8_t d[32];
    for (int i = 0; i < 32; i++){ unsigned v; sscanf(g_h[g_pos].hex + 2 * i, "%2x", &v); d[i] = (uint8_t) v; }
    chain_add(d);
    g_pos++;
  }
  char chex[65], msg[200];
  hex32(chex, g_chain);
  snprintf(msg, sizeof(msg), "%d checkpoint hashes of call %ld identical (%d differ, %d in file)%s", g_pos, call,
           g_hash_bad, g_nh, call ? ", out_rlwe digest taken from the file" : "");
  check(g_nh > 0 && g_hash_bad == 0 && g_pos == g_nh, msg);
  snprintf(msg, sizeof(msg), "chain hash of call %ld identical", call);
  check(g_chain_hex[0] && !strcmp(chex, g_chain_hex), msg);
  free(lwe); free(lwe64);
  zq_sab_free(&st);
}

static uint64_t torus2int64(uint64_t x, uint32_t l){ return (x + (1ULL << (63 - l))) >> (64 - l); }

int main(int argc, char ** argv){
  const int call1 = argc == 3 && !strcmp(argv[2], "--call1");
  if (argc != 2 && !call1){ fprintf(stderr, "usage: %s <dump dir> [--call1]\n", argv[0]); return 2; }
  g_dir = argv[1];
  const double t_start = (double) clock() / CLOCKS_PER_SEC;
  zq_sab_keys k;
  memset(&k, 0, sizeof(k));
  k.N = (uint32_t) manifest_u64("N");
  k.in_N = (uint32_t) manifest_u64("in_N");
  k.h = (uint32_t) manifest_u64("h");
  k.r_prec = (uint32_t) manifest_u64("r_prec");
  k.ternary = manifest_u64("ternary") != 0;
  const uint32_t b_prec = (uint32_t) manifest_u64("b_prec");
  const uint32_t N = k.N, in_N = k.in_N;
  zq_gadget_init(&k.gad, (uint32_t) manifest_u64("gadget_ell"), (uint32_t) manifest_u64("gadget_Bg_bit"));
  zq_gadget_init(&k.gad_ks, (uint32_t) manifest_u64("aut_ks_ell"), (uint32_t) manifest_u64("aut_ks_Bg_bit"));
  printf("ntt_replay %s: N=%u in_N=%u h=%u r_prec=%u b_prec=%u %s ell=%u Bg=2^%u\n", g_dir, N, in_N, k.h, k.r_prec,
         b_prec, k.ternary ? "ternary" : "binary", k.gad.ell, k.gad.bg_bit);
  check(manifest_u64("Q") == zq_q_u64() && manifest_u64("ntt_psi") == zq_to_u64(zq_ntt_psi(N)) &&
        manifest_u64("gadget_g0") == zq_to_u64(k.gad.g[0]) && manifest_u64("aut_ks_g0") == zq_to_u64(k.gad_ks.g[0]),
        "manifest: Q, psi, g0 and aut_ks_g0 agree with this build");

  /* keys */
  const size_t rgsw = zq_sab_rgsw_words(&k);
  k.brk = (zq_t *) load("key_brk.bin", (size_t) (k.h + 1) * k.r_prec * rgsw, 1);
  k.sign = k.ternary ? (zq_t *) load("key_sign.bin", (size_t) k.h * rgsw, 1) : NULL;
  k.aut = (zq_t *) load("key_aut.bin", zq_sab_aut_words(&k), 1);
  zq_t * s = (zq_t *) load("sk_out_zq.bin", N, 1);
  int64_t * sk_in = (int64_t *) load("sk_in.bin", in_N, 1);

  /* decrypt every key: row ell+i must have phase m g_i + e, row i phase -m g_i s + e */
  {
    zq_ctx c;
    zq_ctx_init(&c, N, &k.gad, &k.gad_ks);
    zq_t * s_ntt = (zq_t *) malloc(8 * N), * row = (zq_t *) malloc(16 * N), * ph = (zq_t *) malloc(8 * N),
         * gs = (zq_t *) malloc(8 * N);
    memcpy(s_ntt, s, 8 * N);
    zq_ntt_forward(s_ntt, N);
    int ok = 1;
    int64_t worst = 0;
    uint64_t prev = in_N, t = 0, gaps[4096], signs[4096];
    for (int64_t j = in_N - 1; j >= 0; j--){
      if (sk_in[j] == 0) continue;
      if (t < 4096){ gaps[t] = prev - (uint64_t) j; signs[t] = sk_in[j] == -1; }
      prev = (uint64_t) j;
      t++;
    }
    ok &= t == k.h;
    if (k.h < 4096) gaps[k.h] = prev;
    const uint32_t ell = k.gad.ell;
    for (uint32_t tt = 0; tt <= k.h && ok; tt++){
      for (uint32_t b = 0; b < k.r_prec + (k.ternary && tt < k.h); b++){
        const zq_t * C = b < k.r_prec ? zq_sab_brk(&k, tt, b) : zq_sab_sign(&k, tt);
        const int64_t m = b < k.r_prec ? (int64_t) ((gaps[tt] >> b) & 1) : (int64_t) signs[tt];
        for (uint32_t r = 0; r < 2 * ell; r++){
          memcpy(row, C + (size_t) r * 2 * N, 16 * N);
          zq_ntt_inverse(row, N);
          zq_ntt_inverse(row + N, N);
          zq_rlwe_phase(ph, row, s_ntt, &c);
          const zq_t gm = zq_mul(zq_from_int64(m), k.gad.g[r % ell]);
          for (uint32_t i = 0; i < N; i++){
            /* expected phase: row < ell: -m g s; row >= ell: m g at coefficient 0 */
            const zq_t want = r < ell ? zq_neg(zq_mul(gm, s[i])) : (i == 0 ? gm : 0);
            const int64_t e = zq_to_centered(zq_sub(ph[i], want));
            if (e > worst) worst = e;
            if (-e > worst) worst = -e;
          }
        }
      }
    }
    char msg[200];
    snprintf(msg, sizeof(msg), "bootstrapping%s keys decrypt to the gaps (and signs) of sk_in, max |noise| = %ld (2^%.1f)",
             k.ternary ? " and sign" : "", (long) worst, worst > 0 ? log2((double) worst) : 0.0);
    check(ok && worst < (1L << 18), msg);

    /* automorphism key (NCMUX): row j must have phase s(X^(2N-1)) aut_ks_g_j + e */
    zq_poly_permute(gs, s, 2 * (uint64_t) N - 1, N);
    worst = 0;
    for (uint32_t j = 0; j < k.gad_ks.ell; j++){
      memcpy(row, k.aut + (size_t) j * 2 * N, 16 * N);
      zq_ntt_inverse(row, N);
      zq_ntt_inverse(row + N, N);
      zq_rlwe_phase(ph, row, s_ntt, &c);
      for (uint32_t i = 0; i < N; i++){
        const int64_t e = zq_to_centered(zq_sub(ph[i], zq_mul(gs[i], k.gad_ks.g[j])));
        if (e > worst) worst = e;
        if (-e > worst) worst = -e;
      }
    }
    snprintf(msg, sizeof(msg), "automorphism key decrypts to s(X^(2N-1)) * aut_ks_g_j, max |noise| = %ld (2^%.1f)",
             (long) worst, worst > 0 ? log2((double) worst) : 0.0);
    check(worst < (1L << 18), msg);
    free(s_ntt); free(row); free(ph); free(gs);
    zq_ctx_free(&c);
  }

  /* inputs: rotations and tv recomputed from the 2^64 side */
  uint64_t * in = (uint64_t *) load("input_rlwe.bin", 2 * (size_t) in_N, 1);
  uint64_t * tv64 = (uint64_t *) load("tv_torus64.bin", 2 * (size_t) N, 1);
  zq_t * tv = (zq_t *) load("tv_zq.bin", 2 * (size_t) N, 1);
  uint64_t * rot_b = (uint64_t *) load("rot_b.bin", in_N, 1);
  uint64_t * rot_a = (uint64_t *) load("rot_a.bin", in_N, 1);
  {
    uint64_t * rb = (uint64_t *) malloc(8 * in_N), * ra = (uint64_t *) malloc(8 * in_N);
    zq_sab_rot_b(rb, in + in_N, in_N, N, b_prec);
    zq_sab_rot_a(ra, in, in_N, N);
    uint32_t L = 0;
    while ((1u << L) < 2 * N) L++;
    int ok = !memcmp(rb, rot_b, 8 * in_N) && !memcmp(ra, rot_a, 8 * in_N);
    for (uint32_t i = 0; i < in_N; i++)
      ok &= rot_b[i] == torus2int64(in[in_N + i] + (1ULL << (63 - b_prec)), L) && rot_a[i] == torus2int64(in[i], L);
    for (uint32_t i = 0; i < 2 * N; i++) ok &= tv[i] == zq_from_torus64(tv64[i]);
    check(ok, "rot_b, rot_a and tv_zq follow from input_rlwe.bin and tv_torus64.bin");
    free(rb); free(ra);
  }

  /* the blind rotation of call 0 (and of call 1, whose input is out_rlwe.bin) */
  replay_call(0, &k, tv, rot_b, rot_a);
  if (call1){
    uint64_t * out = (uint64_t *) load("out_rlwe.bin", 2 * (size_t) in_N, 1);
    uint64_t * rb = (uint64_t *) malloc(8 * in_N), * ra = (uint64_t *) malloc(8 * in_N);
    zq_sab_rot_b(rb, out + in_N, in_N, N, b_prec);
    zq_sab_rot_a(ra, out, in_N, N);
    replay_call(1, &k, tv, rb, ra);
    free(out); free(rb); free(ra);
  }
  printf("%s (%.0f s CPU)\n", g_fail ? "REPLAY FAILED" : "REPLAY OK", (double) clock() / CLOCKS_PER_SEC - t_start);
  return g_fail ? 1 : 0;
}
