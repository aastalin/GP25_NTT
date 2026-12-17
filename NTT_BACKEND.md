# Integer NTT backend for the GP25 output ring (CPU reference)

`make BACKEND=NTT` replaces the floating-point FFT on the **output ring**
(N = `out_N`, k = 1) of GP25's sparse amortized bootstrapping by exact
arithmetic modulo the prime

    Q = 2^62 - 2^16 + 1 = 4611686018427322369 = 0x3fffffffffff0001,
    Q - 1 = 2^16 * 3 * 47 * 178481 * 2796203.

It is meant as the bit-exact reference for a later GPU implementation:
every value is an integer in [0, Q), every step below is defined exactly,
and the program can print a hash of the whole accumulator array after every
layer and dump all inputs, keys and outputs (Sections 6 and 7).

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
the default build is a fix of a pre-existing crash in `main.c` (Section 9).

## 1. Building and running

    make -B BACKEND=NTT PARAM=SET_2_3_2048                 # binary input key
    make -B BACKEND=NTT PARAM=SET_6_7_8192 KEY=TERNARY     # ternary input key
    ./main

| option     | macro                 | effect                                                                  |
|------------|-----------------------|-------------------------------------------------------------------------|
| `BACKEND=NTT` | `BACKEND_NTT`      | output ring in Z_Q (adds `src/zq*.c`, `src/sab_ntt.c`)                  |
| `SEED=n`   | `FIXED_SEED=n`        | deterministic randomness, FFT and NTT builds alike (testing only)       |
| `NOISE=1`  | `MEASURE_NOISE`       | the original noise report; the NTT build prints the same lines          |
| `TIMING=1` | `SAB_TIMING`          | with `BACKEND=NTT`: CMUX micro-benchmark FFT vs NTT and stage times     |
| `HASH=1`   | `NTT_HASH`            | with `BACKEND=NTT`: SHAKE256 of the accumulator array at every checkpoint |
| `DUMP=dir` | `NTT_DUMP_DIR`        | with `BACKEND=NTT`: `HASH=1` plus binary dumps of the first bootstrap   |
| `make ntt_test`   |                | unit tests of the Z_Q layer (`test/ntt_tests.c`)                        |
| `make ntt_replay` |                | re-runs the blind rotation of a dump directory and checks every file    |

Use `make -B` when switching options (the Makefile does not track flags).
`python3 scripts/ntt_ref.py <dump dir>` checks a dump directory with an
independent Python implementation of this document.

Files: `include/zq.h` + `src/zq.c` (Z_Q and NTT; the only code that knows how
an element is stored), `include/zq_rlwe.h` + `src/zq_rlwe.c` (gadget, RLWE,
RGSW, key switching, extraction, SHAKE256 sampler), `include/zq_sab.h` +
`src/zq_sab.c` (the blind rotation on contiguous buffers), `src/sab_ntt.c`
(key generation, glue to GP25, noise/hash/dump/timing instrumentation).

## 2. Arithmetic in Z_Q

Elements are `uint64_t` words in canonical form 0 <= x < Q at the entry and
exit of every function. Addition, subtraction and multiplication are the
usual operations modulo Q (multiplication through a 128-bit product).

Switches between the 2^64 torus of MOSFHET and Z_Q (Q is odd, so there are
no ties):

    zq_from_torus64(t) = floor((t * Q + 2^63) / 2^64), and Q maps to 0    # round(t Q / 2^64) mod Q
    zq_to_torus64(x)   = floor((x * 2^64 + (Q - 1) / 2) / Q)               # round(x 2^64 / Q), < 2^64

Signed integers enter as `x mod Q`. The secret key coefficient -1 is Q - 1.

### NTT

N is a power of two with 2N | 2^16. Let `w = 7^((Q-1)/2^16) mod Q` (7 is
the smallest quadratic non-residue, so w has order exactly 2^16) and
`psi = w^(2^16 / (2N))`, a primitive 2N-th root of unity. For N = 2048,
psi = 3710688476054411196.

    NTT(a)[k] = sum_i a_i * psi^((2 brv(k) + 1) * i)  mod Q,   k = 0 .. N-1

where `brv` reverses the log2(N) bits of k: natural-order input,
bit-reversed output. With it, `INTT(NTT(a) .* NTT(b)) = a * b mod (X^N + 1, Q)`.
The implementation is the iterative Cooley-Tukey transform with twiddles
`fwd[m] = psi^brv(m)` (stage with half-length `len`, block number `b`, uses
`fwd[N/(2 len) + b]`; butterfly `t = w * p[j+len]; p[j+len] = p[j] - t; p[j] += t`),
and the inverse is the Gentleman-Sande transform with `inv[m] = psi^-brv(m)`
(`u, v = p[j], p[j+len]; p[j] = u + v; p[j+len] = (u - v) * w`) followed by
multiplication with N^-1. Any implementation of the same definition gives the
same words, since all values are canonical.

### Gadget (approximate decomposition)

Base B = 2^Bg, length ell (1, 2 or 3; ell * Bg <= 62), taken from the
parameter set (`l`, `Bg_bit`). Since Q is not a power of two the gadget is

    g_i = round(Q / B^(i+1)) = floor((Q + 2^((i+1)Bg - 1)) / 2^((i+1)Bg)),   i = 0 .. ell-1

and the digits of x in [0, Q), with s = ell * Bg, are

    y   = floor((x * 2^s + (Q - 1)/2) / Q)                   # round(x 2^s / Q), in [0, 2^s]
    z   = (y + sum_{i<ell} (B/2) * B^i) mod 2^s
    d_i = ((z >> ((ell - 1 - i) * Bg)) & (B - 1)) - B/2       # in [-B/2, B/2), i = 0 is the top digit

so that `sum_i d_i g_i = x + eps (mod Q)` with
`|eps| <= Q / 2^(s+1) + ell * B / 4`. A digit enters the NTT as `d_i mod Q`.
For SET_2_3_2048 and SET_6_7_8192, ell = 1 and Bg = 23: g_0 = 2^39.

## 3. Data layout

All buffers are flat little-endian `uint64` arrays, row-major:

| object       | shape                 | content                                                         |
|--------------|-----------------------|-----------------------------------------------------------------|
| RLWE         | `[2][N]`              | a, then b; phase = b - a * s                                    |
| LWE          | `[N+1]`               | a_0 .. a_{N-1}, then b; phase = b - sum a_j s_j                 |
| RGSW         | `[2 ell][2][N]`       | NTT domain. Row i < ell: RLWE(0) + m X^e g_i on a. Row ell+i: RLWE(0) + m X^e g_i on b |
| KS key       | `[ell_ks][2][N]`      | NTT domain. Row j: RLWE_s(s_in * g_j)                           |
| accumulators | `[in_N][2][N]`        | one contiguous block (`zq_sab.acc`), plus a ping-pong block of the same shape |
| bootstrapping keys | `[h+1][r_prec][2 ell][2][N]` | NTT domain, `brk[t][b]` = RGSW(bit b of gap t)      |
| sign keys    | `[h][2 ell][2][N]`    | ternary only, NTT domain, RGSW([s_t == -1])                     |

## 4. Operations

* **External product** `C (.) c`: decompose `c.a` into digit polynomials
  D_0..D_{ell-1} and `c.b` into D_ell..D_{2ell-1}, coefficient-wise; then
  `out = sum_{r < 2 ell} INTT(NTT(D_r) .* C[r])` for both the a and b part.
* **CMUX**(in1, in2, C) = in1 + C (.) (in2 - in1).
* **Automorphism** with key switch, gen = 2N - 1: `t = (a(X^gen), b(X^gen))`
  (coefficient i goes to i*gen mod 2N, with a sign flip when that is >= N);
  then `out = (0, t.b) - sum_j D_j(t.a) * K[j]` with the KS gadget
  (ell_ks = `l`, Bg_ks = `Bg_bit`, as GP25's `aut_minus1`).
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

* Stream: the SHAKE256 output of the seed, read as consecutive little-endian
  64-bit words. Seed = `"GP25-NTT Z_Q key generation" || le64(SEED)` with
  `SEED=n`, otherwise 32 bytes of `generate_rnd_seed`.
* Uniform element: `r = word >> 2`, accepted if `r < Q`, otherwise the next word.
* Gaussian: `u1 = ((w1 >> 11) + 0.5) * 2^-53`, `u2 = ((w2 >> 11) + 0.5) * 2^-53`,
  `z = sqrt(-2 ln u1) * cos(2 pi u2)`; noise = `llround(z * sigma * double(Q)) mod Q`
  with sigma the relative MOSFHET sigma of the output key (2^-50), i.e.
  about 2^12 in Z_Q, the same relative noise as the FFT keys.
* RLWE encryption under s: N uniform elements for a, then for i = 0 .. N-1
  `b_i = (a s)_i + noise_i + m_i`.
* Gaps: let c_0 > c_1 > ... > c_(h-1) be the indices of the h non-zero
  coefficients of the input key. Then gap_0 = in_N - c_0,
  gap_t = c_(t-1) - c_t for 0 < t < h, and gap_h = c_(h-1); they sum to
  in_N and each must be < 2^r_prec. `brk[t][b]` encrypts bit b of gap_t
  (m = 0 or 1, monomial X^0) and, for ternary keys, `sign[t]` encrypts
  [s_in[c_t] == -1]. This is the walk of `new_sparse_amortized_bootstrapping`
  (`previous` starts at in_N).
* Order in the stream: the automorphism key (rows j = 0 .. ell_ks-1,
  encrypting s(X^(2N-1)) g_j); then for t = 0 .. h-1 the r_prec RGSW
  `brk[t][0 .. r_prec-1]` (rows 0 .. 2ell-1 each), followed by `sign[t]`
  when the key is ternary; last, `brk[h][0 .. r_prec-1]`. The manifest of a
  dump repeats sigma, the gaps and this order.

## 6. Checkpoint hashes (`HASH=1` or `DUMP=dir`)

Hash = SHAKE256 with a 32-byte output over the raw little-endian words of
the whole array. In call order the program prints one `[hash]` line per checkpoint:

| kind          | when                                                    | array                  |
|---------------|---------------------------------------------------------|------------------------|
| `acc_tv`      | after `setup_tv_xb`                                     | `[in_N][2][N]`         |
| `acc_layer`   | after CMUX layer `layer` of `monomial_mul(t)`, t = 0..h | the block just written |
| `acc_sub_a`   | after `sub_a(t)`, t = 0..h-1                            | `[in_N][2][N]`         |
| `acc_final`   | after the blind rotation                                | `[in_N][2][N]`         |
| `lwe_zq`      | extracted samples in Z_Q                                | `[in_N][N+1]`          |
| `lwe_t64`     | the same after the switch to 2^64                       | `[in_N][N+1]`          |
| `out_rlwe`    | bootstrap output (after packing and HW KS)              | `[2][in_N]`            |
| `chain`       | end of the call: `c_0 = 0^32`, `c_(k+1) = SHAKE256(c_k || digest_k)` | |

`call` counts bootstraps since key generation (`main` chains three).

## 7. Dumps (`DUMP=dir`, first bootstrap)

`dir/manifest.txt` lists the parameters and files; all files are raw
little-endian `uint64` (int64 for `sk_in.bin`):

    sk_in.bin [in_N]   sk_out_zq.bin [N]   key_brk.bin [h+1][r_prec][2ell][2][N]
    key_sign.bin [h][2ell][2][N] (ternary)  key_aut.bin [ell_ks][2][N]
    input_rlwe.bin [2][in_N]   tv_torus64.bin [2][N]   tv_zq.bin [2][N]
    rot_b.bin [in_N]   rot_a.bin [in_N]
    acc_tv.bin, acc_t0_l0.bin, acc_final.bin [in_N][2][N]
    lwe_zq.bin, lwe_t64.bin [in_N][N+1]   out_rlwe.bin [2][in_N]   hashes.txt

A GPU implementation can load the keys, `tv_zq`, `rot_b` and `rot_a`, run
Section 5 and compare its checkpoint hashes with `hashes.txt`; `acc_tv`,
`acc_t0_l0` and `acc_final` locate the first differing coefficient.
`./ntt_replay dir` does exactly this with the C reference.

## 8. Swapping in a 2 x 31-bit RNS

Only `src/zq.c` knows the representation. An RNS backend keeps the type
(two residues packed in one `uint64_t`), re-implements the functions of
`include/zq.h` and changes `zq_bits()`. The integer value of an element is
needed only in `zq_scale_round_pow2` (gadget digits), `zq_to_torus64`,
`zq_from_torus64` and `zq_to_centered`, where CRT reconstruction goes.
The gadget, the NTT definition and the hash format stay as they are (the
dumped words would then be the packed residues).

## 9. Change to the original code outside the NTT backend

`main.c` (`test_sab`, `test_sab_tern`): the LUT array is now 64-byte
aligned. For msg_prec >= 6 the LUT is 512 bytes or more, and
`generate_random_bytes` sends such requests to `aes_prng`, which writes
with aligned 512-bit stores ("Assumes: output is aligned", `aes_rng.c`).
The stack array is only 8-byte aligned, so SET_6_7_* crashed with SIGSEGV
in `aes_prgn_next_16` whenever the stack happened not to be 64-byte aligned
(two of three ASLR runs here, FFT build). The fix changes no computed value.
