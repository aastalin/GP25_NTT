<!-- SPDX-License-Identifier: Apache-2.0 -->
# Integer NTT backend for the GP25 output ring (CPU reference)

`make BACKEND=NTT` replaces the floating-point FFT on the **output ring**
(N = `out_N`, k = 1) of GP25's sparse amortized bootstrapping by exact
arithmetic modulo the prime

    Q = 2^62 - 2^16 + 1 = 4611686018427322369 = 0x3fffffffffff0001,
    Q - 1 = 2^16 * 3 * 47 * 178481 * 2796203.

It is meant as the bit-exact reference for a later GPU implementation:
every value is an integer in [0, Q), every step below is defined exactly
(key generation too, up to the libm caveat of section 5: the dumped keys
are normative), and the program can print a hash of the whole
accumulator array after every layer and dump all inputs, keys and outputs
(sections 6 and 7). Section 11 reports the acceptance results.

What runs where:

| part of `sab_rlwe_bootstrap`                     | FFT build (default) | `BACKEND=NTT`             |
|--------------------------------------------------|---------------------|---------------------------|
| input RLWE, `mod_switch_a`, rotation amounts     | 2^64                | 2^64 (same formulas)      |
| `setup_tv_xb`                                    | 2^64                | Z_Q                       |
| `RGSW_monomial_mul` (CMUX and NCMUX)             | 2^64, FFT           | Z_Q, NTT                  |
| `sub_a` (binary and ternary)                     | 2^64, FFT           | Z_Q, NTT                  |
| sample extraction                                | 2^64                | Z_Q, then LWE Q -> 2^64   |
| packing key switch, HW-reducing key switch       | 2^64, FFT           | unchanged (2^64, FFT)     |

The default build (no `BACKEND`) is the original program: every addition is
behind a macro that is off by default. The only change that also reaches
the default build is a fix of a pre-existing crash in `main.c` (section 9).

## 1. Building and running

    make -B BACKEND=NTT PARAM=SET_2_3_2048                 # binary input key
    make -B BACKEND=NTT PARAM=SET_6_7_8192 KEY=TERNARY     # ternary input key
    ./main

| option     | macro                 | effect                                                                  |
|------------|-----------------------|-------------------------------------------------------------------------|
| `BACKEND=NTT` | `BACKEND_NTT`      | output ring in Z_Q (adds `src/zq*.c`, `src/sab_ntt.c`)                  |
| `SEED=n`   | `FIXED_SEED=n`        | deterministic randomness, FFT and NTT builds alike (testing only; make and the program both print a notice) |
| `NOISE=1`  | `MEASURE_NOISE`       | the original noise report; the NTT build prints the same lines plus one (the extracted LWE in Z_Q, before the switch to 2^64) |
| `TIMING=1` | `SAB_TIMING`          | with `BACKEND=NTT`: CMUX micro-benchmark FFT vs NTT and stage times     |
| `HASH=1`   | `NTT_HASH`            | with `BACKEND=NTT`: SHAKE256 of the accumulator array after `setup_tv_xb`, every CMUX layer and every `sub_a`, then of the LWE and output arrays (section 6) |
| `DUMP=dir` | `NTT_DUMP_DIR`        | with `BACKEND=NTT`: `HASH=1` plus binary dumps of the first bootstrap (section 7) |
| `make ntt_test`   |                | unit tests of the Z_Q layer and of the blind rotation on toy rings (`test/ntt_tests.c`) |
| `make ntt_replay` |                | re-runs the blind rotation of a dump directory and checks it (below)    |

Options are read from the make command line only: the Makefile gives them
empty defaults, so variables of the same name in the environment do not
switch anything on. `NOISE`, `TIMING` and `HASH` are off when empty or `0`.
`TIMING`, `HASH` or `DUMP` without `BACKEND=NTT`, and any `BACKEND` value
other than `NTT`, stop make with an error. Use `make -B` when switching
options (the Makefile does not track flags). `BACKEND=NTT` supports binary
and ternary input keys; `KEY=ARBITRARY` (Gaussian input key) stops the
build with an `#error`.

Checking tools:

* `./ntt_test [pairs]`: NTT products against schoolbook (`pairs` uniformly
  random pairs, default 1000, plus 6 structured ones), the NTT definition and
  psi, switches, gadget, external product (ell = 1, 2, 3), CMUX, NCMUX,
  automorphism, extraction, and the whole blind rotation of `src/zq_sab.c` on
  toy rings against the phase of its input (section 5, "Result").
* `./ntt_replay <dump dir> [--call1]`: the C reference decrypts every key of a dump
  (bootstrapping, sign and automorphism keys), recomputes `rot_b`, `rot_a`
  and `tv_zq`, re-runs the blind rotation and the extraction, and compares
  every call-0 checkpoint hash, the chain hash and the Z_Q arrays word by
  word. `out_rlwe.bin` is only checked against its hash line: it comes from
  the original 2^64 key switches, whose keys are not dumped. `--call1` also
  replays the second bootstrap, whose input is `out_rlwe.bin`, and compares
  its checkpoint hashes. This is also the template for checking a GPU
  implementation.
* `python3 -B scripts/ntt_ref.py <dump dir> [--quick | --deep]
  [--param auto|SET_2_3_2048|SET_6_7_8192|none] [--calls N]`: an independent
  Python implementation of this document (standard library and numpy),
  written without the C sources of the backend. It recomputes the manifest
  constants, `rot_b`/`rot_a`, `tv_zq`, `acc_tv`, CMUX layers 0 and 1 of
  `monomial_mul(0)` with its own exact NTT (layer 0 also with Kronecker
  products, no NTT), `sub_a(0)`, the extraction and the switch to 2^64, and
  with `--deep` every layer of `monomial_mul(0)`. It checks the checkpoint
  sequence and the chain of all N calls (default 3) and the call-1 `acc_tv`
  digest, decrypts every key, every accumulator of `acc_final.bin` (section
  5, "Result") and, for rings of at least 1024, `out_rlwe.bin`, compares
  the parameters with `main.c` and regenerates the keys from the seed word
  for word. Each output line is tagged `[recompute]`, `[self-test]` or
  `[consistency]`, and the run ends with a summary of what was and was not
  recomputed.
* `python3 scripts/ntt_noise_compare.py fft.log ntt.log`: puts the
  `NOISE=1` reports of the two builds (same `SEED`) side by side.

Comparing noise: the part that `BACKEND=NTT` replaces ends with the line
`After bootstrapping (LWE noise)`, the output sigma of the replaced code,
where the two backends are compared; the `Sparse mul -- h: t` lines measure
the accumulators inside it. `After repacking` and `After HW KS` add the
original 2^64 key switches. For the parameter sets of `main.c` the
HW-reducing key switch adds about 2^16.4 to 2^17.2 (SET_2_3_2048) or 2^6.4
to 2^7.3 (SET_6_7_8192) times the variance of the blind rotation (FFT and
NTT build, section 11), so the `After HW KS` line of
both builds is the same number up to the sampling error of the estimate
(about 0.05 bit of log2 sigma^2 with in_N = 2048 samples).

Files: `include/zq.h` + `src/zq.c` (Z_Q and NTT; the code that knows how an
element is stored), `include/zq_rlwe.h` + `src/zq_rlwe.c` (gadget, RLWE,
RGSW, key switching, extraction, SHAKE256 sampler), `include/zq_sab.h` +
`src/zq_sab.c` (the blind rotation on contiguous buffers), `src/sab_ntt.c`
(key generation, glue to GP25, noise/hash/dump/timing instrumentation),
`test/ntt_tests.c`, `tools/ntt_replay.c`, `scripts/ntt_ref.py`,
`scripts/ntt_noise_compare.py`.

## 2. Arithmetic in Z_Q

Elements are `uint64_t` words in canonical form 0 <= x < Q at the entry and
exit of every function. Addition, subtraction and multiplication are the
usual operations modulo Q (multiplication through a 128-bit product).
Signed integers enter as `x mod Q`; the secret key coefficient -1 is Q - 1.

Switches between the 2^64 torus of MOSFHET and Z_Q, exactly:

    zq_from_torus64(t) = floor((t * Q + 2^63) / 2^64), and the value Q maps to 0
    zq_to_torus64(x)   = floor((x * 2^64 + (Q - 1) / 2) / Q)        (always < 2^64)

Both round to the nearest integer. `zq_to_torus64` never meets a tie (Q is
odd). `zq_from_torus64` meets exactly one: t = 2^63, where t Q / 2^64 = Q/2;
the formula rounds it up to (Q + 1)/2. Use the formulas as written, not
just "round to nearest".

### NTT

N is a power of two with 2 <= N and 2N | 2^16 (N <= 2^15). Let
`w = 7^((Q-1)/2^16) mod Q` (7 is the smallest quadratic non-residue, so w
has order exactly 2^16) and `psi = w^(2^16 / (2N))`, a primitive 2N-th root
of unity. For N = 2048, psi = 3710688476054411196.

    NTT(a)[k] = sum_i a_i * psi^((2 brv(k) + 1) * i)  mod Q,   k = 0 .. N-1

where `brv` reverses the log2(N) bits of k: natural-order input,
bit-reversed output. With it, `INTT(NTT(a) .* NTT(b)) = a * b mod (X^N + 1, Q)`.
Any implementation of this definition gives the same words. The C code uses
the twiddles `fwd[m] = psi^brv(m)` and `inv[m] = psi^-brv(m)`:

    forward (Cooley-Tukey):   for len = N/2, N/4, ..., 1:  for block b = 0 .. N/(2 len) - 1:
                                w = fwd[N/(2 len) + b];  for j in the block (first half):
                                t = w * p[j+len];  p[j+len] = p[j] - t;  p[j] = p[j] + t
    inverse (Gentleman-Sande): for len = 1, 2, ..., N/2:  for block b = 0 .. N/(2 len) - 1:
                                w = inv[N/(2 len) + b];  for j in the block (first half):
                                u = p[j]; v = p[j+len];  p[j] = u + v;  p[j+len] = (u - v) * w
                              then every p[j] = p[j] * N^-1

(block b covers indices 2 len b .. 2 len (b + 1) - 1; its first half is
j = 2 len b .. 2 len b + len - 1.) The twiddle tables are built on the first
call for each N; that is not thread-safe (section 8).

### Gadget (approximate decomposition)

Base B = 2^Bg, length ell (1, 2 or 3), with Bg >= 2 and ell * Bg <= 62, taken
from the parameter set (`l`, `Bg_bit`). Since Q is not a power of two the
gadget is

    g_i = round(Q / B^(i+1)) = floor((Q + 2^((i+1)Bg - 1)) / 2^((i+1)Bg)),   i = 0 .. ell-1

and the digits of x in [0, Q), with s = ell * Bg, are

    y   = floor((x * 2^s + (Q - 1)/2) / Q)                   # round(x 2^s / Q), in [0, 2^s]
    z   = (y + sum_{i<ell} (B/2) * B^i) mod 2^s
    d_i = ((z >> ((ell - 1 - i) * Bg)) & (B - 1)) - B/2       # in [-B/2, B/2), i = 0 is the top digit

so that `sum_i d_i g_i = x + eps (mod Q)` with
`|eps| <= Q / 2^(s+1) + ell * B / 4` (the bound is reached). A digit enters
the NTT as `d_i mod Q`. For SET_2_3_2048 and SET_6_7_8192, ell = 1 and
Bg = 23: g_0 = 2^39.

## 3. Data layout

All buffers are flat little-endian `uint64` arrays, row-major:

| object       | shape                 | content                                                         |
|--------------|-----------------------|-----------------------------------------------------------------|
| RLWE         | `[2][N]`              | a, then b; phase = b - a * s                                    |
| LWE          | `[N+1]`               | a_0 .. a_{N-1}, then b; phase = b - sum a_j s_j                 |
| RGSW         | `[2 ell][2][N]`       | NTT domain. Row i < ell: RLWE(0) + m X^e g_i on a. Row ell+i: RLWE(0) + m X^e g_i on b |
| KS key       | `[ell_ks][2][N]`      | NTT domain. Row j: RLWE_s(s_from * g_j), s_from = the key switched from (s(X^(2N-1)) for NCMUX) |
| accumulators | `[in_N][2][N]`        | one contiguous block (`zq_sab.acc`), plus a ping-pong block of the same shape |
| bootstrapping keys | `[h+1][r_prec][2 ell][2][N]` | NTT domain, `brk[t][b]` = RGSW(bit b of gap_t)   |
| sign keys    | `[h][2 ell][2][N]`    | ternary only, NTT domain, `sign[t]` = RGSW([s_in[c_t] == -1])   |

## 4. Operations

* **External product** `C (.) c`: decompose `c.a` into digit polynomials
  D_0..D_{ell-1} and `c.b` into D_ell..D_{2ell-1}, coefficient-wise; then
  `out = sum_{r < 2 ell} INTT(NTT(D_r) .* C[r])` for both the a and b part.
* **CMUX**(in1, in2, C) = in1 + C (.) (in2 - in1).
* **Automorphism** with key switch, gen = 2N - 1: `t = (a(X^gen), b(X^gen))`,
  i.e. coefficient i moves to position p = i*gen mod 2N if p < N, and to
  p - N with its sign flipped if p >= N; then
  `out = (0, t.b) - sum_j D_j(t.a) * K[j]` with the KS gadget
  (ell_ks = `l`, Bg_ks = `Bg_bit`, as GP25's `aut_minus1`; called `aut_ks_*`
  in the manifest, not to be confused with the HW-reducing key switch).
* **NCMUX**(in1, in2, C) = CMUX(in1, Automorphism(in2), C).
* **Sample extraction** of coefficient 0: `a'_0 = a_0`, `a'_j = -a_{N-j}` (j >= 1), `b' = b_0`.

## 5. One bootstrap

Inputs: the input RLWE (`a`, `b` over 2^64, length in_N), the test vector
`tv` (RLWE over 2^64, length N) and the keys. L = log2(2N).

1. `tv_zq = zq_from_torus64(tv)` coefficient-wise (a and b).
2. `rot_b[i] = ((b_i + 2^(63 - b_prec) + 2^(63 - L)) mod 2^64) >> (64 - L)` and
   `rot_a[i] = ((a_i + 2^(63 - L)) mod 2^64) >> (64 - L)`, as GP25's
   `setup_tv_xb` and `mod_switch_a` (both additions wrap modulo 2^64).
3. `setup_tv_xb`: `acc[i] = tv_zq * X^rot_b[i]` for i < in_N.
4. `sparse_mul`: for t = 0 .. h-1: `monomial_mul(t)`, then `sub_a(t)`; finally `monomial_mul(h)`.
   * `monomial_mul(t)`: `p[0] = acc`, `p[1] = ping-pong block`. For layer
     i = 0 .. r_prec-1, with power = 2^i, out = (i+1) & 1, in = 1 - out, C = brk[t][i]:
     `p[out][j] = NCMUX(p[in][j], p[in][in_N - power + j], C)` for j < power, then
     `p[out][j + power] = CMUX(p[in][j + power], p[in][j], C)` for j < in_N - power.
     If r_prec is odd the result is copied back to `acc`.
   * `sub_a(t)`: for every i, `p = acc[i] * X^rot_a[i]`; binary keys stop
     here. Ternary keys: `p = p + sign[t] (.) (p * X^(-2 rot_a[i] mod 2N) - p)`,
     i.e. p * X^(rot_a[i] * s_t) with s_t = +1 or -1.
   * Result: each `monomial_mul(t)` shifts the array by gap_t, an entry that
     wraps around goes through tau: X -> X^(2N-1) (the NCMUX), and since the
     gaps add up to in_N every entry wraps exactly once. So `acc[j]` decrypts
     to tau(tv_zq * X^E_j), with
     `E_j = rot_b[j] - sum_t s_t * ra(j - c_t) mod 2N`, `ra(k) = rot_a[k]` for
     k >= 0 and `-rot_a[k + in_N]` for k < 0 (c_t, s_t: positions and values
     of the input key, see Keys): the rounded phase of coefficient j of the
     input. tau keeps coefficient 0, which step 5 extracts.
5. `lwe[i] = SampleExtract(acc[i], 0)` in Z_Q, then every word goes through
   `zq_to_torus64` and the LWE samples enter the original
   `trlwe_full_packing_keyswitch` and `trlwe_keyswitch` (HW-reducing).

Exponents are taken modulo 2N; `X^e` with N <= e < 2N is `-X^(e-N)`.

### Keys

The Z_Q keys encrypt the same secrets as the FFT keys: the output key s
(ternary, h = 512, read from `output_key`) and the gaps of the input key.
They use their own SHAKE256 stream, so the MOSFHET random stream of the
NTT build is exactly the one of the FFT build (same input keys, ciphertexts
and LUT for the same `SEED`).

* Gaps: let c_0 > c_1 > ... > c_(h-1) be the indices of the h non-zero
  coefficients of the input key. Then gap_0 = in_N - c_0,
  gap_t = c_(t-1) - c_t for 0 < t < h, and gap_h = c_(h-1); they sum to
  in_N and each must be < 2^r_prec. `brk[t][b]` encrypts bit b of gap_t
  (m = 0 or 1, monomial X^0) and, for ternary keys, `sign[t]` encrypts
  [s_in[c_t] == -1]. This is the walk of `new_sparse_amortized_bootstrapping`
  (`previous` starts at in_N).
* Stream: SHAKE256 of the seed, read as consecutive little-endian 64-bit
  words (17 per 136-byte block, nothing skipped). With `SEED=n` the seed is
  the 35 bytes `"GP25-NTT Z_Q key generation"` (27 bytes, no NUL) followed
  by le64(n); otherwise 32 bytes of `generate_rnd_seed`.
* Uniform element: `r = word >> 2`, accepted if `r < Q`, otherwise the next
  word is tried (probability about 2^-46 per word).
* Gaussian sample: two consecutive words w1, w2; in IEEE binary64 with
  round-to-nearest-even, `u1 = ((double) (w1 >> 11) + 0.5) * 2^-53` (the sum
  is rounded, so u1 is in (0, 1]), u2 likewise from w2,
  `z = sqrt(-2 * log(u1)) * cos(2 * pi * u2)` (the sine output is not used),
  noise = `llround(z * sigma * (double) Q) mod Q` (round half away from
  zero), with sigma the relative MOSFHET sigma of the output key (2^-50),
  i.e. about 2^12 in Z_Q, the same relative noise as the FFT keys. z uses
  the C library's `log` and `cos`; regenerating keys elsewhere is exact only
  with the same results of those functions (glibc and Python's `math`
  agree here). The dumped keys, not the seed, are the normative data.
* RLWE encryption of m under s: a = N uniform elements (coefficient
  domain), then for i = 0 .. N-1 `b_i = (a s)_i + noise_i + m_i`.
* RGSW of m X^e (rows r = 0 .. 2ell-1): each row is an encryption of 0 as
  above, then m g_i is added to coefficient e of a in row i and of b in row
  ell + i; then all 4 ell polynomials go to the NTT domain.
* KS key: row j is the encryption of s_from * g_j (ell_ks rows), then NTT.
* Order in the stream: the automorphism key (rows j = 0 .. ell_ks-1,
  encrypting s(X^(2N-1)) g_j); then for t = 0 .. h-1 the r_prec RGSW
  `brk[t][0 .. r_prec-1]`, followed by `sign[t]` when the key is ternary;
  last, `brk[h][0 .. r_prec-1]`. The manifest of a dump lists sigma, the
  seed, the gaps and the signs.

## 6. Checkpoint hashes (`HASH=1` or `DUMP=dir`)

Hash = SHAKE256 with a 32-byte output over the raw little-endian words of
the whole array. In call order the program prints one line per checkpoint:

| kind          | when                                                    | array                  |
|---------------|---------------------------------------------------------|------------------------|
| `acc_tv`      | after `setup_tv_xb`                                     | `[in_N][2][N]`         |
| `acc_layer`   | after CMUX layer `layer` of `monomial_mul(t)`, t = 0..h | the block just written |
| `acc_sub_a`   | after `sub_a(t)`, t = 0..h-1                            | `[in_N][2][N]`         |
| `acc_final`   | after the blind rotation                                | `[in_N][2][N]`         |
| `lwe_zq`      | extracted samples in Z_Q                                | `[in_N][N+1]`          |
| `lwe_t64`     | the same after the switch to 2^64                       | `[in_N][N+1]`          |
| `out_rlwe`    | bootstrap output (after packing and HW KS), a then b    | `[2][in_N]`            |
| `chain`       | end of the call                                         |                        |

Line format (stdout adds the prefix `[hash] `; `hashes.txt` has none):

    call=C kind=K t=T layer=L words=W shake256=HEX     # T, L are 0 where they do not apply
    call=C kind=chain shake256=HEX

`call` counts bootstraps since key generation. The chain of a call is
`c_0 = 0^32`, `c_(k+1) = SHAKE256-256(c_k || d_k)` over the raw 32-byte
digests d_k of all checkpoints of that call in the order above (from
`acc_tv` to `out_rlwe`, or to `lwe_t64`/`acc_final` for the entry points
without them).

`main` chains three bootstraps (calls 0, 1, 2; the dump does not record
the count): the output of call k is the input of call k+1, so
`out_rlwe.bin` (the output of call 0) is the input of call 1. From
a dump, the checkpoints of call 0 follow from `input_rlwe.bin` and those of
call 1, from `acc_tv` to `lwe_t64`, from `out_rlwe.bin`
(`./ntt_replay dir --call1` checks both). The `out_rlwe` digest of every
call, and with it every chain hash, comes from the original packing and HW
key switches (MOSFHET's floating-point FFT, keys not dumped), and the input
of call 2 is not dumped: those lines are regression values for the same
build on the same machine.

## 7. Dumps (`DUMP=dir`, first bootstrap)

`dir/manifest.txt` holds one `name = value` per line (lines starting with
`#` are comments): Q, N, in_N, h, r_prec, b_prec, ternary, the gadget
(`gadget_ell`, `gadget_Bg_bit`, `gadget_g<i>`), the automorphism key
switch gadget (`aut_ks_ell`, `aut_ks_Bg_bit`, `aut_ks_g<i>`),
`automorphism_gen`, `ntt_psi`, `sigma` (C99 hex float), `seed` (the SEED
value or `random`), `gaps` (h+1 values) and, for ternary keys, `signs`
(h values). All files are raw little-endian `uint64` (int64 for `sk_in.bin`);
in the shapes, ell = `gadget_ell` and ell_ks = `aut_ks_ell`:

    sk_in.bin [in_N]   sk_out_zq.bin [N]   key_brk.bin [h+1][r_prec][2ell][2][N]
    key_sign.bin [h][2ell][2][N] (ternary)  key_aut.bin [ell_ks][2][N]
    input_rlwe.bin [2][in_N]   tv_torus64.bin [2][N]   tv_zq.bin [2][N]
    rot_b.bin [in_N]   rot_a.bin [in_N]
    acc_tv.bin, acc_t0_l0.bin, acc_t0_mono.bin, acc_t0_suba.bin, acc_final.bin  [in_N][2][N]
    lwe_zq.bin, lwe_t64.bin [in_N][N+1]   out_rlwe.bin [2][in_N]   hashes.txt

`acc_t0_l0` is the array after CMUX layer 0 of `monomial_mul(0)`,
`acc_t0_mono` after all its layers, `acc_t0_suba` after `sub_a(0)`.
A GPU implementation can load the keys, `tv_zq`, `rot_b` and `rot_a`, run
steps 3 to 5 of section 5 up to the switch to 2^64 and compare its call-0
checkpoint hashes, from `acc_tv` to `lwe_t64`, with `hashes.txt`: the first
differing line names the step (t and layer), and the dumped arrays locate
the first differing coefficient in `acc_tv`, layer 0, the end of
`monomial_mul(0)`, `sub_a(0)`, the final accumulators and the LWE arrays.
Layer 0 does not exercise the automorphism key switch or the key rows of
the a-digits, because the a part of `acc_tv` is zero; the first checkpoint
that does is layer 1 of t = 0, which is hashed but not dumped
(`ntt_replay` holds every intermediate array and is the place to write one
out). `out_rlwe` needs the 2^64
packing and HW-reducing keys, which are not dumped: `out_rlwe.bin` is the
CPU end-to-end result (and the input of call 1), and the chain hash takes
its digest from the file. `./ntt_replay dir` does exactly this with the C
reference.

## 8. Swapping in a 2 x 31-bit RNS

The arithmetic above `zq.h` (`zq_rlwe.c`, `zq_sab.c`) uses only the
functions of `zq.h`, plus `memset` for the zero element (valid if zero is
the all-zero word, as in a packed-residue layout). An RNS backend keeps the
type (two residues packed in one `uint64_t`), re-implements the functions
of `include/zq.h` and changes `zq_bits()`. The integer value of an element is
needed only in `zq_scale_round_pow2` (gadget digits), `zq_to_torus64`,
`zq_from_torus64`, `zq_to_centered` and `zq_to_u64`, where CRT
reconstruction goes. The gadget formulas and the form of the NTT,
NTT(a)[k] = a(psi^(2 brv(k)+1)), stay; psi becomes the CRT of one primitive
2N-th root per prime (the choice of w through the non-residue 7 above is
specific to this Q).
Other single-prime assumptions to revisit then:

* `ZQ_MAX_LOG_N` (the 2-adicity of Q - 1) and `zq_q_u64()` in `zq.h`;
* dumps and hashes are over the stored words: with packed residues they
  stop being integers mod Q unless converted with `zq_to_u64` first;
* `test/ntt_tests.c` and `scripts/ntt_ref.py` compute with the single prime;
* the NTT tables are built lazily and not thread-safe: a multi-threaded
  caller must make one NTT call per N first, and use one `zq_ctx` per thread.

## 9. Change to the original code outside the NTT backend

`main.c` (`test_sab`, `test_sab_tern`): the LUT array is now 64-byte
aligned. For msg_prec >= 6 the LUT is 512 bytes or more, and
`generate_random_bytes` sends such requests to `aes_prng`, which writes
with aligned 512-bit stores ("Assumes: output is aligned", `aes_rng.c`).
The stack array is only 8-byte aligned, so SET_6_7_* crashed with SIGSEGV
in `aes_prgn_next_16` whenever the stack happened not to be 64-byte aligned
(two of three ASLR runs here, FFT build). The fix changes no computed value.

## 10. Notes

* MOSFHET keeps one FFT processor per `N >> 10`, so ring sizes below 1024
  share one, made for the first size that asks. End-to-end runs with toy
  sizes (for example in_N = 256 and N = 512) therefore compute wrong
  products in the original 2^64 code of both builds: the encryption of the
  input (its phases are essentially random, so it does not decrypt to its
  messages) and the packing/HW key switches. The blind rotation in Z_Q and
  its call-0 dump are not affected: they are a bit-exact function of the
  dumped input, whatever that decrypts to.
* Unsupported configurations (k != 1, Gaussian input keys, `include_zeros`)
  stop at key generation with a message.

## 11. Results

Machine: 4-core Intel Xeon at 2.3 GHz with AVX-512, gcc 13.3.0, glibc 2.39.
Times are single-threaded and were measured while other jobs shared the VM;
each FFT/NTT ratio comes from one process.

| acceptance item | result |
|-----------------|--------|
| 1. NTT product vs schoolbook | `./ntt_test 1000`: 1000 uniformly random pairs at N = 2048 identical to the schoolbook product (128-bit integers, no code shared with the NTT), plus 6 structured pairs and products at N = 2, 8, 1024, 4096, 8192 |
| 2. external product, ell = 1, 2, 3 | bit-exact against a schoolbook external product for (ell, Bg) = (1, 23), (2, 23), (2, 16), (3, 20), (3, 16); decrypted error variance within 1.5 % of the prediction, max error below 5 sigma (N = 2048, h = 512, sigma = 2^-50) |
| 3. bootstraps, 3 runs per set | all Pass (table below) |
| 4. noise, FFT vs NTT | output sigma of the replaced code 2^-16.71 (NTT) vs 2^-16.29 (FFT) and 2^-16.72 vs 2^-16.29; NTT lower at every line the backend computes, in every call; after the unchanged HW key switch both agree within the resolution of the estimate (tables below) |
| 5. hashes and dumps | `SEED=1` dumps of both sets; `./ntt_replay --call1` and `scripts/ntt_ref.py` pass on both |
| 6. timing | per (N)CMUX and per stage, tables below |

### Bootstraps (item 3)

Plain builds, random keys (no `SEED`), `./main` (three chained bootstraps
per run; the time is `main`'s mean per bootstrap):

| set                      | run | rejection sampling attempts | time per bootstrap | result |
|--------------------------|-----|-----------------------------|--------------------|--------|
| SET_2_3_2048             | 1   | 909                         | 154.4 s            | Pass   |
|                          | 2   | 29                          | 155.5 s            | Pass   |
|                          | 3   | 133                         | 156.2 s            | Pass   |
| SET_6_7_8192 KEY=TERNARY | 1   | 2                           | 664.0 s            | Pass   |
|                          | 2   | 4                           | 637.7 s            | Pass   |
|                          | 3   | 2                           | 659.3 s            | Pass   |

The `SEED=1` runs of items 4 and 5 passed as well. The FFT build on the
same machine: 12.4 s (SET_2_3_2048) and 46.5 s (SET_6_7_8192 ternary) per
bootstrap, Pass.

### Noise (item 4)

`MEASURE_NOISE`, `SEED=1`, same keys and inputs in both builds; log2 of the
variance on the torus (mean of the 3 calls; sigma is its square root).

| line                              | SET_2_3_2048 FFT | NTT     | NTT - FFT | SET_6_7_8192 t. FFT | NTT     | NTT - FFT |
|-----------------------------------|------------------|---------|-----------|---------------------|---------|-----------|
| `Sparse mul -- h: t` (all lines)  |                  |         | -0.78 .. -0.96 (mean -0.85) |  |  | -0.88 .. -1.22 (mean -0.94) |
| `After bootstrapping (LWE noise)` | -32.585          | -33.420 | -0.835    | -32.574             | -33.442 | -0.868    |
| `After repacking` (original code) | -32.583          | -33.407 | -0.824    | -32.556             | -33.406 | -0.850    |
| `After HW KS` (original code)     | -16.213          | -16.209 | +0.003    | -26.158             | -26.165 | -0.007    |

Output sigma of the replaced code (`After bootstrapping`): 2^-16.292 (FFT)
and 2^-16.710 (NTT) for SET_2_3_2048, 2^-16.287 and 2^-16.721 for
SET_6_7_8192. Per call the NTT value is lower in all 6 calls (by 0.82 to
0.90 bit of variance). After the HW-reducing key switch, which adds 2^16.4
to 2^17.2 (SET_2_3_2048) or 2^6.4 to 2^7.3 (SET_6_7_8192) times the
variance of the blind rotation, the two builds agree within the resolution
of the estimate (about 0.045 and 0.023 bit per call): per call +0.047,
+0.018, -0.056 and -0.023, -0.015, +0.017; the expected difference is
-0.00001 and -0.008 bit.

### Hashes (item 5)

`SEED=1`, call 0 (full values in `hashes.txt` of each dump):

| set               | acc_tv             | acc_final          | lwe_t64            | chain              |
|-------------------|--------------------|--------------------|--------------------|--------------------|
| SET_2_3_2048      | `ea519733ac1ed7de` | `01d50858a36192ba` | `97b6d439e30fc9d4` | `65905ea6f50fc3a0` |
| SET_6_7_8192 tern.| `9fe8e70147e239a9` | `08483bb60bae9b31` | `ba99735de8ca1582` | `5f9526fa6a57342a` |

The `SEED=1 NOISE=1 DUMP=dir` and `SEED=1 TIMING=1 HASH=1` builds of a set
print identical hash lines for all three calls (975 lines for SET_2_3_2048,
873 for SET_6_7_8192), and the dumps made with the code before the last
review fixes have the same `hashes.txt`.

Both `SEED=1` dumps pass the two references:

| check                                         | SET_2_3_2048                   | SET_6_7_8192 ternary           |
|-----------------------------------------------|--------------------------------|--------------------------------|
| `./ntt_replay dir --call1`                    | REPLAY OK, 16 checks, 379 s    | REPLAY OK, 16 checks, 1506 s   |
| keys: max abs noise (sigma Q = 2^12)          | 2^14.3, automorphism key 2^13.9 | 2^14.3, automorphism key 2^13.9 |
| checkpoint hashes of calls 0 and 1            | 2 x 324 identical, chains too  | 2 x 290 identical, chains too  |
| `python3 -B scripts/ntt_ref.py dir`           | 22 PASS, 1 SKIP (`--deep` only), 71 s | 22 PASS, 1 SKIP (`--deep` only), 250 s |
| `python3 -B scripts/ntt_ref.py dir --deep`    | 23 PASS, 86 s                  | 23 PASS, 310 s                 |

The key noise maxima of the two sets agree because both draw the noise of
their first 561 key rows from the same `SEED=1` stream.

### Timing (item 6)

`SEED=1 TIMING=1 HASH=1` builds; their hash lines are those of the dumps.
Per operation (microseconds; the micro-benchmarks are means of 200 calls,
"inside the bootstrap" is the `RGSW_monomial_mul` stage divided by its
number of (N)CMUX):

| operation                                    | SET_2_3_2048 FFT | NTT   | ratio | SET_6_7_8192 t. FFT | NTT   | ratio |
|----------------------------------------------|------------------|-------|-------|---------------------|-------|-------|
| CMUX (mean of 200)                           | 18.0             | 336.9 | 18.7  | 15.3                | 238.8 | 15.7  |
| NCMUX (automorphism + key switch)            | 36.3             | 520.2 | 14.3  | 27.2                | 444.6 | 16.3  |
| external product                             | 13.7             | 347.6 | 25.4  | 12.4                | 238.7 | 19.3  |
| NTT forward + inverse, one polynomial        |                  | 130.2 |       |                     | 93.3  |       |
| (N)CMUX inside the bootstrap (stage / count) | 22.7             | 283.0 | 12.5  | 20.7                | 289.4 | 14.0  |

Stages of one bootstrap (milliseconds; FFT: one bootstrap, NTT: mean of 3;
the checkpoint hooks, hashing included, are outside the timers):

| stage                                   | SET_2_3_2048 FFT | NTT      | ratio | SET_6_7_8192 t. FFT | NTT      | ratio |
|-----------------------------------------|------------------|----------|-------|---------------------|----------|-------|
| rot_b, rot_a, setup_tv_xb               | 20.4             | 7.9      | 0.39  | 81.5                | 33.9     | 0.42  |
| RGSW_monomial_mul (CMUX and NCMUX)      | 13003.7          | 162267.6 | 12.48 | 44149.8             | 616416.7 | 13.96 |
| sub_a                                   | 333.6            | 306.3    | 0.92  | 3810.1              | 58565.9  | 15.37 |
| sample extraction                       | 6.7              | 8.5      | 1.27  | 25.3                | 35.6     | 1.41  |
| LWE switch Q -> 2^64                    | -                | 17.6     |       | -                   | 77.8     |       |
| packing key switch (original)           | 70.6             | 60.7     | 0.86  | 335.2               | 331.6    | 0.99  |
| HW-reducing key switch (original)       | 0.2              | 0.2      |       | 0.7                 | 0.8      |       |
| total                                   | 13435.2          | 162668.7 | 12.11 | 48402.7             | 675462.4 | 13.96 |

SET_2_3_2048: 40 x 7 layers of 2048 (N)CMUX, 39 binary sub_a (rotations
only). SET_6_7_8192: 26 x 10 layers of 8192 (N)CMUX, 25 ternary sub_a (one
external product per accumulator). The NTT reference is 12.5 to 14 times
slower per (N)CMUX inside the bootstrap: it uses scalar 128-bit modular
arithmetic and no vectorization, on purpose. The micro-benchmarks depend on
the load of the machine: the SET_2_3_2048 run above started while other
jobs kept the other cores busy; an earlier run of the same timed code with
less load gave CMUX 14.6 / 240.2, NCMUX 25.8 / 443.4, external product
12.3 / 237.9 and NTT forward + inverse 91.9 us. The per-(N)CMUX time inside
the bootstrap is steadier (282.5 and 283.0 us for the NTT in the two runs).
