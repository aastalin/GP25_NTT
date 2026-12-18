#!/usr/bin/env python3
"""Independent reference checker for the dump directories of the GP25 integer NTT backend.

SPDX-License-Identifier: Apache-2.0

Sources.  Written from NTT_BACKEND.md and the dump files, plus the ORIGINAL
GP25 / MOSFHET code for parameter values and the original 2^64 formulas:
main.c (the parameter sets of test_sab / test_sab_tern and their final
decryption test), src/sparse_amortized_bootstrap.c (setup_tv_xb, mod_switch_a,
sab_LUT_packing, get_min_prec, the gap walk of
new_sparse_amortized_bootstrapping) and src/mosfhet (torus2int, int2torus,
trlwe_phase, trlwe_extract_tlwe, tlwe_phase, gen_sparse_array).  No C source
of the NTT backend or of its tools was read, and none is run.  Python 3
standard library and numpy only.

Exactness.  Every value modulo Q is computed exactly, by one of three means:
Python integers (the O(N^2) definitions, the gadget, the key stream),
Kronecker substitution with Python big integers (negacyclic products in the
coefficient domain, no NTT), and numpy uint64 arithmetic in which every
wrap-around belongs to an exact reduction (Shoup multiplication, min-based
conditional subtraction) for a fast NTT implemented from the definition of
Section 2.  The [self-test] lines check each of them against the definitions
(and against each other) before the dump is checked; the recomputations
that use the fast NTT are cross-checked with the Kronecker path.

Usage:  python3 -B scripts/ntt_ref.py DUMP_DIR [--quick | --deep]
                [--param auto|SET_2_3_2048|SET_6_7_8192|none] [--calls N]

Modes.  default (full): every primary recomputation on every accumulator;
        independent cross-checks (Kronecker products, schoolbook) on every
        accumulator of CMUX layer 0 and on the printed samples elsewhere
        (CMUX layer 1, sub_a(0), the decryption of acc_final.bin), and
        phase spot checks with Python integers in check 19 (LWE sample i = 0
        of lwe_t64.bin) and check 20 (coefficients i = 0 and in_N - 1 of
        out_rlwe.bin); both also carry the spot check of the phase of
        input_rlwe.bin at i = 0 and in_N - 1.  CMUX
        layer 0 of monomial_mul(0) is recomputed from acc_tv.bin (check 11)
        and CMUX layer 1 from the dumped acc_t0_l0.bin (check 11b); every key
        is regenerated from the seed when the seed is known (check 22; it
        SKIPs for seed = random).
        --quick: the same checks, but the Kronecker cross-check of layer 0
        (and, for ternary keys, the independent sub_a(0) recomputation) on
        smaller samples of accumulators (printed), the key regeneration for
        t = 0 only and fewer random self-test vectors.
        --deep: full, plus all r_prec CMUX layers of monomial_mul(0)
        recomputed from acc_tv.bin (every layer digest and acc_t0_mono.bin).
        Layer 0 has zero a-parts (acc_tv = tv_zq X^rot_b, the test vector has
        a = 0): its a-digits are all 0, so it exercises only the b-digit rows
        r >= ell of key_brk[0][0], and the automorphism key switch with
        key_aut adds nothing.  Layer 1 (every mode) has non-zero a-parts and
        exercises all 2 ell rows of key_brk[0][1] and the key switch with
        key_aut, but key_aut only through the gadget digits of Aut(in2) - in1
        in the 2 NCMUX accumulators (see Limits); --deep covers all layers of
        monomial_mul(0).
--param selects the parameter set of the original main.c that the manifest
must match (default auto: in_N = 2048 binary -> SET_2_3_2048, in_N = 8192
ternary -> SET_6_7_8192, anything else is skipped with a note).
--calls N is the number of bootstrap calls hashes.txt must hold (default 3,
the reps of main.c test_sab / test_sab_tern and of the toy harness; 0 = do
not check the count).  With N > 0 the file must also be complete: a last line
without its newline that does not parse is a FAIL item of check 18 (with
--calls 0 it is set aside with a note, as the partial line of a writer that
may still be running).

Output.  One line per check: "[STATUS] [TAG] name: detail", name starting with
the check number (1 .. 22, plus 11b for CMUX layer 1, run after 11 so that the
other numbers keep their meaning), STATUS one of PASS / FAIL / SKIP, TAG one of
  [recompute]   the checker computed the value again from the dump's inputs
                (bit for bit, or by decryption against the mathematical
                result within a stated noise bound) and compared;
  [self-test]   the checker's own arithmetic against definitions and against
                the values printed in NTT_BACKEND.md;
  [consistency] manifest, files and hashes.txt lines compared with each other
                or with fixed values (spec, main.c), without recomputation.
The run ends with a coverage summary of what was recomputed bit for bit, what
only by decryption, and what was only compared by digest.  Exit status 0 if
and only if no check FAILed.

Limits (also printed in the coverage summary).  The values of monomial_mul(t)
and sub_a(t) for t >= 1 are not recomputed bit for bit: their hashes.txt lines
are checked for position, words field and chain only; the decryption of every
accumulator of acc_final.bin covers them functionally (not bit-exactly).
Without --deep, CMUX layers 2 .. r_prec-1 of monomial_mul(0) are not
recomputed either: acc_t0_mono.bin is tied to them by its digest only.  The
a-digit rows r < ell of key_brk[0][0] meet only zero digits (layer 0), so no
bit-exact recomputation uses them; check 9 checks that key by decryption and,
when the seed is known, check 22 bit for bit.  key_aut enters the recomputed
layers only through the gadget digits of Aut(in2) - in1 in the NCMUX
accumulators (2 in layer 1; with --deep, 2^i in layer i): a digit, and with
it a digest, changes only where a coefficient crosses a rounding boundary of
the digits (spacing Q / 2^(ell Bg)), so a change of key_aut that moves the
key-switch outputs by much less than Q / 2^(ell Bg) summed over the
coefficients of those accumulators is usually absorbed by the rounding and
invisible to checks 11b and 12 (check 12, with many more such accumulators,
catches smaller changes than check 11b); key_aut is pinned bit for bit only
by check 22 (seed known), and check 9 bounds its noise.  The
out_rlwe digests and the chain values of every call come from MOSFHET's 2^64
packing / HW-reducing key switches, whose keys are not dumped: out_rlwe.bin is
checked by decryption under sk_in.bin (N, in_N >= 1024 only: smaller rings
share one MOSFHET FFT processor, NTT_BACKEND.md section 10) and by
recomputing the call=1 acc_tv digest from it, the rest by self-consistency.
Calls >= 1 are only checked for structure, number (--calls) and chain, except
the call=1 acc_tv digest.
"""

import os

for _var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS",
             "NUMEXPR_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import hashlib
import math
import random
import re
import sys
import time
import traceback

import numpy as np

# --------------------------------------------------------------------------
# Constants of NTT_BACKEND.md, Section 2
# --------------------------------------------------------------------------
Q = (1 << 62) - (1 << 16) + 1
Q_SPEC_DEC = 4611686018427322369            # decimal value printed in the spec
Q_SPEC_HEX = 0x3fffffffffff0001             # hex value printed in the spec
Q_MINUS_1_FACTORS = (3, 47, 178481, 2796203)  # Q - 1 = 2^16 * product (spec)
PSI_SPEC_2048 = 3710688476054411196         # psi for N = 2048 (spec)
SEED_LABEL = b"GP25-NTT Z_Q key generation"  # key generation seed prefix (spec 5)
SIGMA_SPEC = 2.0 ** -50                     # spec 5 (Keys): relative MOSFHET sigma of the output key

U64 = np.uint64
QU = U64(Q)
Q2U = U64(2 * Q)
M62 = U64((1 << 62) - 1)
M32 = U64((1 << 32) - 1)
S32 = U64(32)
R64 = (1 << 64) % Q                         # 2^64 mod Q = 2^18 - 4
R62 = (1 << 62) % Q                         # 2^62 mod Q = 2^16 - 1
MASK64 = (1 << 64) - 1

# --------------------------------------------------------------------------
# Parameter sets of the ORIGINAL main.c.  main() runs test_sab_tern() when
# TERNARY is defined (KEY=TERNARY), test_sab() otherwise.  Values: in_N, out_N
# (= N), l and bg_bit (gadget; also the automorphism key: new_sparse_amortized_
# bootstrapping builds aut_minus1 with output_key->l, output_key->Bg_bit),
# h_in (= h), h_out (weight of the output key), msg_prec (= b_prec),
# sigma_out (relative sigma of the output key), target_r_prec.
# --------------------------------------------------------------------------
MAIN_C_SETS = {
    ("SET_2_3_2048", False): ("test_sab", dict(in_N=2048, N=2048, l=1, Bg_bit=23, h=39, h_out=512, b_prec=3,
                                               sigma_out=2.0 ** -50, target_r_prec=7)),
    ("SET_2_3_2048", True): ("test_sab_tern", dict(in_N=2048, N=2048, l=1, Bg_bit=23, h=35, h_out=512, b_prec=3,
                                                   sigma_out=2.0 ** -50, target_r_prec=7)),
    ("SET_6_7_8192", False): ("test_sab", dict(in_N=8192, N=2048, l=1, Bg_bit=23, h=27, h_out=512, b_prec=7,
                                               sigma_out=2.0 ** -50, target_r_prec=10)),
    ("SET_6_7_8192", True): ("test_sab_tern", dict(in_N=8192, N=2048, l=1, Bg_bit=23, h=25, h_out=512, b_prec=7,
                                                   sigma_out=2.0 ** -50, target_r_prec=10)),
}
AUTO_SETS = {(2048, False): "SET_2_3_2048", (8192, True): "SET_6_7_8192"}


def log2s(x):
    """'2^b' string for a non-negative magnitude."""
    return "0" if x == 0 else "2^%.2f" % math.log2(x)


def fmt_s(t):
    return "%.1f s" % t


# --------------------------------------------------------------------------
# Number theory
# --------------------------------------------------------------------------
def is_prime(n):
    """Deterministic Miller-Rabin; the first 12 prime bases are exact for n < 3.3e24."""
    if n < 2:
        return False
    bases = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
    for p in bases:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def v2(n):
    k = 0
    while n % 2 == 0:
        n //= 2
        k += 1
    return k


def bitrev(k, bits):
    r = 0
    for _ in range(bits):
        r = (r << 1) | (k & 1)
        k >>= 1
    return r


def psi_for(N):
    """psi = w^(2^16 / 2N) with w = 7^((Q-1)/2^16) mod Q (spec Section 2)."""
    w = pow(7, (Q - 1) >> 16, Q)
    return pow(w, (1 << 16) // (2 * N), Q)


# --------------------------------------------------------------------------
# Z_Q helpers on numpy uint64 arrays.  Canonical words are < Q < 2^62, so the
# sum of two is < 2^63; x - Q and x - y wrap modulo 2^64 when negative, which
# puts them above every canonical value: min() then selects the reduced one.
# --------------------------------------------------------------------------
def neg_q(x):
    return (QU - x) % QU


def add_q(x, y):
    return (x + y) % QU


def sub_q(x, y):
    return (x + QU - y) % QU


def addmod(x, y):
    """(x + y) mod Q for canonical x, y."""
    s = x + y
    return np.minimum(s, s - QU)


def submod(x, y):
    """(x - y) mod Q for canonical x, y: x - y wraps to x - y + 2^64 when x < y,
    and adding Q then wraps to x - y + Q < Q."""
    d = x - y
    return np.minimum(d, d + QU)


def negmod(x):
    r = QU - x
    return np.minimum(r, r - QU)


def centered(x):
    """Canonical Z_Q words -> signed int64 in (-Q/2, Q/2]."""
    x = np.asarray(x, dtype=U64)
    s = x.astype(np.int64)
    return np.where(x > U64(Q // 2), s - np.int64(Q), s)


def to_obj(a):
    return np.asarray(a).astype(object)


def obj_to_u64(a):
    return np.asarray(a, dtype=object).astype(U64)


def zq_from_torus64(t):
    """Spec Section 2: floor((t Q + 2^63) / 2^64), and Q maps to 0."""
    return ((int(t) * Q + (1 << 63)) >> 64) % Q


def schoolbook_negacyclic(a, b):
    """Exact a * b mod (X^N + 1, Q) by the O(N^2) definition (Python integers)."""
    n = len(a)
    bo = np.array([int(v) for v in b], dtype=object)
    c = np.zeros(n, dtype=object)
    c[:] = 0
    for i, ai in enumerate(int(v) for v in a):
        if ai == 0:
            continue
        c[i:] += ai * bo[:n - i]
        if i:
            c[:i] -= ai * bo[n - i:]
    return [int(v) % Q for v in c]


def automorphism(p, gen):
    """p(X^gen): coefficient i goes to i*gen mod 2N, negated when that is >= N (spec Section 4)."""
    n = p.shape[-1]
    idx = (np.arange(n, dtype=np.int64) * gen) % (2 * n)
    out = np.zeros_like(p)
    pos = idx < n
    out[..., idx[pos]] = p[..., pos]
    out[..., idx[~pos] - n] = negmod(p[..., ~pos])
    return out


def mono_mul(arr, e):
    """arr[b] * X^e[b] in Z_Q[X]/(X^N + 1) for arr of shape (B, ..., N), exponents mod 2N:
    coefficient k is arr[u] for u = (k - e) mod 2N < N, and -arr[u - N] otherwise."""
    n = arr.shape[-1]
    e = np.asarray(e, dtype=np.int64) % (2 * n)
    k = np.arange(n, dtype=np.int64)
    u = (k[None, :] - e[:, None]) % (2 * n)
    pos = u < n
    idx = np.where(pos, u, u - n)
    shape = (arr.shape[0],) + (1,) * (arr.ndim - 2) + (n,)
    idx = np.broadcast_to(idx.reshape(shape), arr.shape)
    g = np.take_along_axis(np.asarray(arr), idx, axis=-1)
    return np.where(np.broadcast_to(pos.reshape(shape), arr.shape), g, negmod(g))


# --------------------------------------------------------------------------
# Exact multiplication modulo Q in numpy uint64 (Shoup).  For a constant w < Q
# let w' = floor(w 2^64 / Q) < 2^64, split in 32-bit halves.  For any a < 2^64,
# q = a_hi w'_hi + floor(a_lo w'_hi / 2^32) + floor(a_hi w'_lo / 2^32) is
# floor(a w' / 2^64) minus 0, 1 or 2 (the dropped carries), and
# floor(a w' / 2^64) is floor(a w / Q) or one less; so the true value of
# a w - q Q lies in [0, 4Q), below 2^64, and the uint64 computation (which
# is exact modulo 2^64) gives it exactly.  Two min-based conditional
# subtractions (2Q, then Q) bring it to [0, Q).
# --------------------------------------------------------------------------
def shoup(w):
    w = np.ascontiguousarray(np.asarray(w, dtype=U64) % QU)
    ws = obj_to_u64((to_obj(w) << 64) // Q)
    return w, ws >> S32, ws & M32


def mulmod(a, w, w_hi, w_lo):
    """a * w mod Q (a: uint64 array, any value; (w, w_hi, w_lo) from shoup(w), broadcast)."""
    a_hi = a >> S32
    a_lo = a & M32
    q = a_hi * w_hi + ((a_lo * w_hi) >> S32) + ((a_hi * w_lo) >> S32)
    r = a * w - q * QU
    r = np.minimum(r, r - Q2U)
    return np.minimum(r, r - QU)


# --------------------------------------------------------------------------
# NTT of Section 2, implemented from the definition
#   NTT(a)[k] = sum_i a_i psi^((2 brv(k) + 1) i)
# as a cyclic DFT with omega = psi^2 of (a_i psi^i), computed by a
# decimation-in-frequency transform (natural order in, bit-reversed out).
# NttRef: Python integers in numpy object arrays.  FastNtt: the same
# transform in uint64 with the exact mulmod above.  Both exact.
# --------------------------------------------------------------------------
class NttRef:
    def __init__(self, n):
        logn = n.bit_length() - 1
        if n < 2 or (1 << logn) != n or (1 << 16) % (2 * n):
            raise ValueError("N must be a power of two with 2N | 2^16")
        self.N, self.logN = n, logn
        self.psi = psi_for(n)
        psi_inv = pow(self.psi, Q - 2, Q)
        omega = self.psi * self.psi % Q
        omega_inv = psi_inv * psi_inv % Q
        self.brv = [bitrev(k, logn) for k in range(n)]
        self.pre = np.array([pow(self.psi, i, Q) for i in range(n)], dtype=object)
        n_inv = pow(n, Q - 2, Q)
        self.post = np.array([n_inv * pow(psi_inv, i, Q) % Q for i in range(n)], dtype=object)
        self.tw_f, self.tw_i = {}, {}
        h = n // 2
        while h >= 1:
            r = pow(omega, n // (2 * h), Q)
            ri = pow(omega_inv, n // (2 * h), Q)
            tf, ti, x, y = [], [], 1, 1
            for _ in range(h):
                tf.append(x)
                ti.append(y)
                x = x * r % Q
                y = y * ri % Q
            self.tw_f[h] = np.array(tf, dtype=object)
            self.tw_i[h] = np.array(ti, dtype=object)
            h //= 2

    def forward(self, a):
        """a: (..., N) canonical words (any integer dtype) -> object array (..., N)."""
        n = self.N
        x = to_obj(a) * self.pre % Q
        lead = x.shape[:-1]
        h = n // 2
        while h >= 1:
            v = x.reshape(lead + (n // (2 * h), 2, h))
            lo, hi = v[..., 0, :], v[..., 1, :]
            out = np.empty_like(v)
            out[..., 0, :] = (lo + hi) % Q
            out[..., 1, :] = (lo - hi) * self.tw_f[h] % Q
            x = out.reshape(lead + (n,))
            h //= 2
        return x

    def inverse(self, a):
        n = self.N
        y = to_obj(a)
        lead = y.shape[:-1]
        h = 1
        while h < n:
            v = y.reshape(lead + (n // (2 * h), 2, h))
            lo = v[..., 0, :]
            hi = v[..., 1, :] * self.tw_i[h] % Q
            out = np.empty_like(v)
            out[..., 0, :] = (lo + hi) % Q
            out[..., 1, :] = (lo - hi) % Q
            y = out.reshape(lead + (n,))
            h *= 2
        return y * self.post % Q

    def forward_u64(self, a):
        return obj_to_u64(self.forward(a))

    def inverse_u64(self, a):
        return obj_to_u64(self.inverse(a))

    def direct(self, a):
        """O(N^2) evaluation of the definition (Horner at psi^(2 brv(k) + 1))."""
        coeffs = [int(v) for v in a][::-1]
        out = []
        for k in range(self.N):
            x = pow(self.psi, 2 * self.brv[k] + 1, Q)
            acc = 0
            for c in coeffs:
                acc = (acc * x + c) % Q
            out.append(acc)
        return out


class FastNtt:
    """NttRef's transform in numpy uint64 (canonical words in, canonical words out)."""

    def __init__(self, n):
        ref = NttRef(n)
        self.N = n
        self.pre = shoup(obj_to_u64(ref.pre))
        self.post = shoup(obj_to_u64(ref.post))
        self.tw_f = {h: shoup(obj_to_u64(v)) for h, v in ref.tw_f.items()}
        self.tw_i = {h: shoup(obj_to_u64(v)) for h, v in ref.tw_i.items()}

    def forward(self, a):
        n = self.N
        x = mulmod(np.asarray(a, dtype=U64), *self.pre)
        lead = x.shape[:-1]
        h = n // 2
        while h >= 1:
            v = x.reshape(lead + (n // (2 * h), 2, h))
            lo, hi = v[..., 0, :], v[..., 1, :]
            out = np.empty_like(v)
            out[..., 0, :] = addmod(lo, hi)
            out[..., 1, :] = mulmod(submod(lo, hi), *self.tw_f[h])
            x = out.reshape(lead + (n,))
            h //= 2
        return x

    def inverse(self, a):
        n = self.N
        y = np.asarray(a, dtype=U64)
        lead = y.shape[:-1]
        h = 1
        while h < n:
            v = y.reshape(lead + (n // (2 * h), 2, h))
            lo = v[..., 0, :]
            hi = mulmod(v[..., 1, :], *self.tw_i[h])
            out = np.empty_like(v)
            out[..., 0, :] = addmod(lo, hi)
            out[..., 1, :] = submod(lo, hi)
            y = out.reshape(lead + (n,))
            h *= 2
        return mulmod(y, *self.post)


def spec_ct_forward(a, n, psi):
    """The loop of the spec, Section 2, taken literally: iterative Cooley-Tukey with
    fwd[m] = psi^brv(m); stage half-length len, block b uses fwd[N/(2 len) + b];
    t = w * p[j+len]; p[j+len] = p[j] - t; p[j] += t."""
    logn = n.bit_length() - 1
    fwd = [pow(psi, bitrev(m, logn), Q) for m in range(n)]
    p = [int(v) for v in a]
    ln = n // 2
    while ln >= 1:
        for b in range(n // (2 * ln)):
            w = fwd[n // (2 * ln) + b]
            for j in range(2 * ln * b, 2 * ln * b + ln):
                t = w * p[j + ln] % Q
                p[j + ln] = (p[j] - t) % Q
                p[j] = (p[j] + t) % Q
        ln //= 2
    return p


def spec_gs_inverse(a, n, psi):
    """The Gentleman-Sande loop of the spec, Section 2, taken literally: inv[m] = psi^-brv(m),
    len = 1 .. N/2, block b uses inv[N/(2 len) + b]; u, v = p[j], p[j+len]; p[j] = u + v;
    p[j+len] = (u - v) * w; then every p[j] times N^-1."""
    logn = n.bit_length() - 1
    psi_inv = pow(psi, Q - 2, Q)
    inv = [pow(psi_inv, bitrev(m, logn), Q) for m in range(n)]
    p = [int(v) for v in a]
    ln = 1
    while ln < n:
        for b in range(n // (2 * ln)):
            w = inv[n // (2 * ln) + b]
            for j in range(2 * ln * b, 2 * ln * b + ln):
                u, v = p[j], p[j + ln]
                p[j] = (u + v) % Q
                p[j + ln] = (u - v) * w % Q
        ln *= 2
    n_inv = pow(n, Q - 2, Q)
    return [x * n_inv % Q for x in p]


# --------------------------------------------------------------------------
# Exact negacyclic products without any NTT: Kronecker substitution with
# Python big integers.  A polynomial with coefficients < 2^(8 wb) is packed
# as sum_i c_i 2^(8 wb i); the product of two packed polynomials holds the
# coefficients of the full product in disjoint 8*wb-bit slots as long as each
# slot sum is < 2^(8 wb).
# --------------------------------------------------------------------------
def kron_pack(vals, wb):
    vals = np.ascontiguousarray(vals, dtype="<u8")
    n = vals.shape[0]
    buf = np.zeros((n, wb), dtype=np.uint8)
    buf[:, :8] = vals.view(np.uint8).reshape(n, 8)
    return int.from_bytes(buf.tobytes(), "little")


def kron_unpack_mod_q(big, nslots, wb):
    """Slots (wb bytes each, 9 <= wb <= 13) of a non-negative big int, reduced mod Q."""
    if not 9 <= wb <= 13:
        raise ValueError("slot width out of range for the vectorized reduction")
    raw = np.frombuffer(big.to_bytes(nslots * wb, "little"), dtype=np.uint8).reshape(nslots, wb)
    lo = np.ascontiguousarray(raw[:, :8]).view("<u8").reshape(nslots)
    hib = np.zeros((nslots, 8), dtype=np.uint8)
    hib[:, :wb - 8] = raw[:, 8:]
    hi = hib.view("<u8").reshape(nslots)                    # < 2^40
    # value = hi 2^64 + lo;  2^64 = R64, 2^62 = R62 (mod Q); the sum stays < 2^63
    r = (lo & M62) + (lo >> U64(62)) * U64(R62) + hi * U64(R64)
    return r % QU


def kron_negacyclic(big, n, wb):
    v = kron_unpack_mod_q(big, 2 * n, wb)
    return sub_q(v[:n], v[n:])


def slot_bytes(bound):
    """Bytes per slot so that every slot value <= bound fits."""
    return (int(bound).bit_length() + 7) // 8


def j_times(p):
    """J * p mod (X^N + 1, Q), J = 1 + X + ... + X^(N-1):  (J p)_k = sum_{j<=k} p_j - sum_{j>k} p_j."""
    pl = [int(v) for v in p]
    total = sum(pl)
    pref, out = 0, []
    for v in pl:
        pref += v
        out.append((2 * pref - total) % Q)
    return np.array(out, dtype=U64)


def kron_mul_ternary(a, s_signed):
    """a * s mod (X^N + 1, Q) for a ternary s (values -1, 0, 1), via two 0/1 products."""
    n = a.shape[0]
    sp = (s_signed == 1).astype(U64)
    sm = (s_signed == -1).astype(U64)
    wb = max(9, slot_bytes(n * (Q - 1)))
    pa = kron_pack(a, wb)
    plus = kron_negacyclic(pa * kron_pack(sp, wb), n, wb)
    minus = kron_negacyclic(pa * kron_pack(sm, wb), n, wb)
    return sub_q(plus, minus)


# --------------------------------------------------------------------------
# Gadget decomposition (Section 2)
# --------------------------------------------------------------------------
def gadget(ell, bg):
    return [(Q + (1 << ((i + 1) * bg - 1))) >> ((i + 1) * bg) for i in range(ell)]


def decompose_unsigned(x, ell, bg):
    """Digits of Section 2 shifted by B/2, with Python integers: returns ell arrays d_i + B/2 in [0, B).

    y = floor((x 2^s + (Q-1)/2) / Q), z = (y + sum (B/2) B^i) mod 2^s,
    d_i = ((z >> ((ell-1-i) Bg)) & (B-1)) - B/2.
    """
    s = ell * bg
    half_q = (Q - 1) // 2
    y = np.array([((v << s) + half_q) // Q for v in np.asarray(x).tolist()], dtype=U64)
    off = sum((1 << (bg - 1)) << (i * bg) for i in range(ell))
    z = (y + U64(off)) & U64((1 << s) - 1)
    return [(z >> U64((ell - 1 - i) * bg)) & U64((1 << bg) - 1) for i in range(ell)]


def gadget_digits(x, ell, bg):
    """The digits of Section 2 as Z_Q words d_i mod Q, for canonical uint64 x of any shape.

    For s = ell Bg <= 43, y = floor(n / Q), n = x 2^s + (Q-1)/2, in uint64: with
    y0 = floor(n / 2^62) (from the two words of n) and 2^62 = Q + (2^16 - 1),
    n - y0 Q = (n mod 2^62) + y0 (2^16 - 1) lies in [0, 2Q), so y = y0 + [that >= Q].
    Larger s: Python integers."""
    s = ell * bg
    x = np.asarray(x, dtype=U64)
    if 2 <= s <= 43:
        half_q = U64((Q - 1) // 2)
        lo = x << U64(s)
        hi = x >> U64(64 - s)
        lo2 = lo + half_q
        carry = (lo2 < lo).astype(U64)
        y = ((hi + carry) << U64(2)) | (lo2 >> U64(62))
        rem = (lo2 & M62) + y * U64((1 << 16) - 1)
        y = y + (rem >= QU).astype(U64)
    else:
        y = obj_to_u64(((to_obj(x) << s) + (Q - 1) // 2) // Q)
    off = sum((1 << (bg - 1)) << (i * bg) for i in range(ell))
    z = (y + U64(off)) & U64((1 << s) - 1)
    half = U64(1 << (bg - 1))
    out = []
    for i in range(ell):
        u = (z >> U64((ell - 1 - i) * bg)) & U64((1 << bg) - 1)
        d = u - half
        out.append(np.minimum(d, d + QU))
    return out


class KronRows:
    """A list of RLWE rows (a_r, b_r) in the coefficient domain, multiplied by digit
    polynomials: returns (sum_r D_r * a_r, sum_r D_r * b_r) mod (X^N+1, Q), where the
    digits are given shifted (D_r + B/2 in [0, B)) and the shift is removed with
    the exact correction (B/2) * sum_r J * row_r."""

    def __init__(self, rows_a, rows_b, bg):
        self.n = rows_a[0].shape[0]
        self.half = 1 << (bg - 1)
        bound = len(rows_a) * self.n * ((1 << bg) - 1) * (Q - 1)
        self.wb = max(9, slot_bytes(bound))
        self.pa = [kron_pack(r, self.wb) for r in rows_a]
        self.pb = [kron_pack(r, self.wb) for r in rows_b]
        ca = np.zeros(self.n, dtype=U64)
        cb = np.zeros(self.n, dtype=U64)
        for r in rows_a:
            ca = add_q(ca, j_times(r))
        for r in rows_b:
            cb = add_q(cb, j_times(r))
        self.corr_a = np.array([self.half * int(v) % Q for v in ca], dtype=U64)
        self.corr_b = np.array([self.half * int(v) % Q for v in cb], dtype=U64)

    def apply(self, digits):
        pd = [kron_pack(d, self.wb) for d in digits]
        big_a = 0
        big_b = 0
        for d, a, b in zip(pd, self.pa, self.pb):
            big_a += d * a
            big_b += d * b
        out_a = sub_q(kron_negacyclic(big_a, self.n, self.wb), self.corr_a)
        out_b = sub_q(kron_negacyclic(big_b, self.n, self.wb), self.corr_b)
        return out_a, out_b


class KronRgsw:
    """External product C (.) c of Section 4 with Kronecker products (coefficient domain, no NTT)."""

    def __init__(self, rgsw_coeff, ell, bg):
        # rgsw_coeff: (2 ell, 2, N) coefficient domain
        self.ell, self.bg = ell, bg
        self.rows = KronRows([rgsw_coeff[r, 0] for r in range(2 * ell)],
                             [rgsw_coeff[r, 1] for r in range(2 * ell)], bg)

    def ext(self, c):
        digits = decompose_unsigned(c[0], self.ell, self.bg) + decompose_unsigned(c[1], self.ell, self.bg)
        a, b = self.rows.apply(digits)
        return np.stack([a, b])

    def cmux(self, in1, in2):
        return add_q(in1, self.ext(sub_q(in2, in1)))


class KronAut:
    """Automorphism with key switch of Section 4: t = c(X^gen); (0, t.b) - sum_j D_j(t.a) K[j]."""

    def __init__(self, ks_coeff, ell_ks, bg_ks, gen):
        self.ell, self.bg, self.gen = ell_ks, bg_ks, gen
        self.rows = KronRows([ks_coeff[j, 0] for j in range(ell_ks)],
                             [ks_coeff[j, 1] for j in range(ell_ks)], bg_ks)

    def apply(self, c):
        ta = automorphism(c[0], self.gen)
        tb = automorphism(c[1], self.gen)
        pa, pb = self.rows.apply(decompose_unsigned(ta, self.ell, self.bg))
        return np.stack([neg_q(pa), sub_q(tb, pb)])


class FastExt:
    """(sum_r D_r * row_r.a, sum_r D_r * row_r.b) with rows given in the NTT domain, as
    INTT(sum_r NTT(D_r) .* row_r) (= sum_r INTT(NTT(D_r) .* row_r): the INTT is linear)."""

    def __init__(self, fntt, rows_ntt):
        rows = np.asarray(rows_ntt, dtype=U64)
        self.f = fntt
        self.rows = [(shoup(rows[r, 0]), shoup(rows[r, 1])) for r in range(rows.shape[0])]

    def apply(self, digits):
        b, n = digits[0].shape
        dh = self.f.forward(np.stack(digits, axis=1))        # (B, R, N)
        out = np.empty((b, 2, n), dtype=U64)
        for p in (0, 1):
            acc = None
            for r, row in enumerate(self.rows):
                t = mulmod(dh[:, r, :], *row[p])
                acc = t if acc is None else addmod(acc, t)
            out[:, p, :] = acc
        return self.f.inverse(out)


class FastRgsw:
    """External product, CMUX of Section 4 on a batch (B, 2, N) of RLWE (coefficient domain)."""

    def __init__(self, fntt, rgsw_ntt, ell, bg):
        self.ell, self.bg = ell, bg
        self.x = FastExt(fntt, rgsw_ntt)

    def ext(self, c):
        return self.x.apply(gadget_digits(c[:, 0, :], self.ell, self.bg) +
                            gadget_digits(c[:, 1, :], self.ell, self.bg))

    def cmux(self, in1, in2):
        return addmod(in1, self.ext(submod(in2, in1)))


class FastAut:
    """Automorphism X -> X^gen with key switch of Section 4 on a batch (B, 2, N)."""

    def __init__(self, fntt, ks_ntt, ell_ks, bg_ks, gen):
        self.ell, self.bg, self.gen = ell_ks, bg_ks, gen
        self.x = FastExt(fntt, ks_ntt)

    def apply(self, c):
        ta = automorphism(c[:, 0, :], self.gen)
        tb = automorphism(c[:, 1, :], self.gen)
        r = self.x.apply(gadget_digits(ta, self.ell, self.bg))
        out = np.empty(c.shape, dtype=U64)
        out[:, 0, :] = negmod(r[:, 0, :])
        out[:, 1, :] = submod(tb, r[:, 1, :])
        return out


def run_layer(src, power, cmux, aut, block, hasher=None):
    """CMUX layer of monomial_mul (Section 5) with power = 2^i, from the array src (in_N, 2, N):
    out[j] = NCMUX(src[j], src[in_N - power + j], C) for j < power, and
    out[j] = CMUX(src[j], src[j - power], C) for power <= j < in_N."""
    in_n = src.shape[0]
    out = np.empty(src.shape, dtype=U64)
    for j0 in range(0, in_n, block):
        j1 = min(in_n, j0 + block)
        js = np.arange(j0, j1)
        in1 = np.asarray(src[j0:j1])
        in2 = np.asarray(src[(js - power) % in_n])
        wrap = js < power
        if wrap.any():
            in2[wrap] = aut.apply(in2[wrap])
        o = cmux.cmux(in1, in2)
        out[j0:j1] = o
        if hasher is not None:
            hasher.update(o.astype("<u8", copy=False).tobytes())
    return out


# --------------------------------------------------------------------------
# Key generation stream of Section 5 ("Keys")
# --------------------------------------------------------------------------
def llround(x):
    """C llround: round half away from zero, computed exactly from the double."""
    if x < 0:
        return -llround(-x)
    f = math.floor(x)
    return f + 1 if x - f >= 0.5 else f       # x - f is exact for |x| < 2^52


class KeyStream:
    TWO_M53 = 2.0 ** -53

    def __init__(self, seed, nwords):
        self.seed = seed
        self.words = np.frombuffer(hashlib.shake_256(seed).digest(8 * nwords), dtype="<u8")
        self.pos = 0
        self.rejected = 0

    def _need(self, n):
        if self.pos + n > self.words.shape[0]:
            total = max(2 * self.words.shape[0], self.pos + n + 4096)
            self.words = np.frombuffer(hashlib.shake_256(self.seed).digest(8 * total), dtype="<u8")

    def uniform(self, n):
        """N uniform elements: r = word >> 2, accepted if r < Q, otherwise the next word."""
        self._need(n)
        cand = self.words[self.pos:self.pos + n] >> U64(2)
        if bool(np.all(cand < QU)):
            self.pos += n
            return cand.copy()
        out = []
        while len(out) < n:
            self._need(1)
            r = int(self.words[self.pos]) >> 2
            self.pos += 1
            if r < Q:
                out.append(r)
            else:
                self.rejected += 1
        return np.array(out, dtype=U64)

    def gaussian(self, n, sigma, dq):
        """noise = llround(z * sigma * double(Q)) mod Q, z = sqrt(-2 ln u1) cos(2 pi u2),
        u = ((w >> 11) + 0.5) 2^-53, u1 from the first word, u2 from the second."""
        self._need(2 * n)
        w = self.words[self.pos:self.pos + 2 * n].tolist()
        self.pos += 2 * n
        out = []
        c, log, sqrt, cos, two_pi = self.TWO_M53, math.log, math.sqrt, math.cos, 2.0 * math.pi
        for i in range(0, 2 * n, 2):
            u1 = ((w[i] >> 11) + 0.5) * c
            u2 = ((w[i + 1] >> 11) + 0.5) * c
            z = sqrt(-2.0 * log(u1)) * cos(two_pi * u2)
            out.append(llround(z * sigma * dq) % Q)
        return np.array(out, dtype=U64)


# --------------------------------------------------------------------------
# Dump directory access: manifest (Section 7) and hashes.txt (Section 6)
# --------------------------------------------------------------------------
NAME_RE = re.compile(r"[A-Za-z_][A-Za-z0-9_]*")
HEXFLOAT_RE = re.compile(r"[-+]?0[xX](?:[0-9a-fA-F]+(?:\.[0-9a-fA-F]*)?|\.[0-9a-fA-F]+)[pP][-+]?[0-9]+")
HASH_RE = re.compile(r"call=(\d+) kind=([a-z0-9_]+) t=(\d+) layer=(\d+) words=(\d+) shake256=([0-9a-f]{64})")
CHAIN_RE = re.compile(r"call=(\d+) kind=chain shake256=([0-9a-f]{64})")
MANIFEST_REQUIRED = ("Q", "N", "in_N", "h", "r_prec", "b_prec", "ternary", "gadget_ell", "gadget_Bg_bit",
                     "aut_ks_ell", "aut_ks_Bg_bit", "automorphism_gen", "ntt_psi", "sigma", "seed", "gaps")


def parse_manifest(path):
    """'name = value' per line; lines starting with '#' are comments (blank lines ignored).
    Returns (dict, list of problems)."""
    d, problems = {}, []
    with open(path) as f:
        for no, line in enumerate(f, 1):
            s = line.rstrip("\n")
            if s.startswith("#") or not s.strip():
                continue
            if "=" not in s:
                problems.append("line %d is not 'name = value': %r" % (no, s[:60]))
                continue
            k, v = s.split("=", 1)
            k, v = k.strip(), v.strip()
            if not NAME_RE.fullmatch(k):
                problems.append("line %d: bad name %r" % (no, k[:40]))
                continue
            if k in d:
                problems.append("line %d: %s given twice" % (no, k))
            d[k] = v
    return d, problems


class HashFile:
    """hashes.txt (Section 6): 'call=C kind=K t=T layer=L words=W shake256=HEX' or
    'call=C kind=chain shake256=HEX' per line.  Every newline-terminated line must have
    exactly one of these forms.  A last line without its newline is accepted (with a
    note) if it is a complete, well-formed line; otherwise it is set aside as a
    partial line (check 18 FAILs on it when --calls N > 0 and only notes it with
    --calls 0, where a writer may still be running)."""

    def __init__(self, path):
        with open(path, "rb") as f:
            data = f.read()
        parts = data.split(b"\n")
        last = parts[-1]
        parts = parts[:-1]
        self.unterminated = None       # (line number, start) of a partial last line, set aside
        self.accepted_last = None      # line number of a complete last line that lacks its newline
        self.entries, self.malformed = [], []
        for no, raw in enumerate(parts, 1):
            e = self._parse(no, raw)
            if e is None:
                self.malformed.append((no, repr(raw[:60]) if not raw.isascii() else raw[:80].decode("ascii")))
            else:
                self.entries.append(e)
        if last != b"":
            no = len(parts) + 1
            e = self._parse(no, last)
            if e is None:
                self.unterminated = (no, last[:60])
            else:
                self.entries.append(e)
                self.accepted_last = no

    @staticmethod
    def _parse(no, raw):
        """The entry of one line, or None if the line has neither form."""
        try:
            s = raw.decode("ascii")
        except UnicodeDecodeError:
            return None
        m = HASH_RE.fullmatch(s)
        if m and m.group(2) != "chain":
            return {"line": no, "call": int(m.group(1)), "kind": m.group(2), "t": int(m.group(3)),
                    "layer": int(m.group(4)), "words": int(m.group(5)), "digest": m.group(6)}
        m = CHAIN_RE.fullmatch(s)
        if m:
            return {"line": no, "call": int(m.group(1)), "kind": "chain", "t": None, "layer": None,
                    "words": None, "digest": m.group(2)}
        return None

    def calls(self):
        """The entries grouped into blocks of consecutive lines with the same call number, in file order:
        [(call, [entries])]."""
        blocks = []
        for e in self.entries:
            if not blocks or blocks[-1][0] != e["call"]:
                blocks.append((e["call"], []))
            blocks[-1][1].append(e)
        return blocks

    def find(self, call, kind, t=0, layer=0):
        for e in self.entries:
            if e["call"] == call and e["kind"] == kind and (kind == "chain" or (e["t"] == t and e["layer"] == layer)):
                return e
        return None


class Dump:
    def __init__(self, d, mode):
        self.d = d
        self.mode = mode
        self.quick = mode == "quick"
        self.deep = mode == "deep"
        self.man, self.man_problems = parse_manifest(os.path.join(d, "manifest.txt"))
        missing = [k for k in MANIFEST_REQUIRED if k not in self.man]
        if missing:
            raise ValueError("manifest.txt lacks %s" % ", ".join(missing))
        try:
            self.hf = HashFile(os.path.join(d, "hashes.txt"))
            self.hf_error = None
        except OSError as exc:
            self.hf, self.hf_error = None, str(exc)
        m = self.man
        self.N = int(m["N"])
        self.in_N = int(m["in_N"])
        self.h = int(m["h"])
        self.r_prec = int(m["r_prec"])
        self.b_prec = int(m["b_prec"])
        self.ternary = int(m["ternary"]) != 0
        self.ell = int(m["gadget_ell"])
        self.bg = int(m["gadget_Bg_bit"])
        self.ks_ell = int(m["aut_ks_ell"])
        self.ks_bg = int(m["aut_ks_Bg_bit"])
        self.gen = 2 * self.N - 1
        self.L = (2 * self.N).bit_length() - 1
        self.block = max(1, 32768 // self.N)
        self._ntt = None
        self._fntt = None
        self._cache = {}
        self.param_name = None        # set by check_param when a main.c parameter set applies
        self.calls = 3                # --calls: number of calls hashes.txt must hold (0: not checked)
        self.calls_default = True     # --calls not given on the command line (the default 3 applies)

    # files -------------------------------------------------------------
    def path(self, name):
        return os.path.join(self.d, name)

    def arr(self, name, shape, dtype="<u8"):
        p = self.path(name)
        want = int(np.prod(shape)) * 8
        have = os.path.getsize(p)
        if have != want:
            raise ValueError("%s has %d bytes, expected %d for shape %s" % (name, have, want, shape))
        return np.memmap(p, dtype=dtype, mode="r", shape=tuple(shape))

    def acc(self, name):
        return self.arr(name, (self.in_N, 2, self.N))

    def file_digest(self, name):
        key = ("digest", name)
        if key not in self._cache:
            self._cache[key] = file_shake(self.path(name))
        return self._cache[key]

    def ntt(self):
        if self._ntt is None:
            self._ntt = NttRef(self.N)
        return self._ntt

    def fntt(self):
        if self._fntt is None:
            self._fntt = FastNtt(self.N)
        return self._fntt

    # hashes ------------------------------------------------------------
    def hash_of(self, kind, t=0, layer=0, call=0):
        if self.hf is None:
            return None
        return self.hf.find(call, kind, t, layer)

    # secrets -----------------------------------------------------------
    def sk_in(self):
        if "sk_in" not in self._cache:
            self._cache["sk_in"] = np.array(self.arr("sk_in.bin", (self.in_N,), "<i8"))
        return self._cache["sk_in"]

    def sk_out_signed(self):
        if "sk_out" not in self._cache:
            w = np.array(self.arr("sk_out_zq.bin", (self.N,)))
            s = np.zeros(self.N, dtype=np.int64)
            s[w == U64(1)] = 1
            s[w == U64(Q - 1)] = -1
            if np.count_nonzero(s) != np.count_nonzero(w):
                raise ValueError("sk_out_zq.bin has words other than 0, 1, Q-1")
            self._cache["sk_out"] = s
        return self._cache["sk_out"]

    def sk_out_q(self):
        s = self.sk_out_signed()
        return np.where(s < 0, U64(Q - 1), s.astype(U64))

    def gaps_signs(self):
        """Section 5: c_0 > ... > c_(h-1) the non-zero coefficients of sk_in."""
        if "gaps" not in self._cache:
            sk = self.sk_in()
            c = sorted((int(i) for i in np.nonzero(sk)[0]), reverse=True)
            if len(c) != self.h or self.h == 0:
                raise ValueError("sk_in has %d non-zero coefficients, manifest h = %d" % (len(c), self.h))
            gaps = [self.in_N - c[0]] + [c[t - 1] - c[t] for t in range(1, self.h)] + [c[-1]]
            signs = [int(sk[ci] == -1) for ci in c]
            self._cache["gaps"] = (c, gaps, signs)
        return self._cache["gaps"]

    def key_shapes(self):
        two_ell = 2 * self.ell
        shapes = {"key_brk.bin": (self.h + 1, self.r_prec, two_ell, 2, self.N),
                  "key_aut.bin": (self.ks_ell, 2, self.N)}
        if self.ternary:
            shapes["key_sign.bin"] = (self.h, two_ell, 2, self.N)
        return shapes

    def key_coeff(self, name, index):
        """INTT of one key object (rows x 2 polys) -> coefficient domain uint64."""
        key = (name, index)
        if key not in self._cache:
            a = self.arr(name, self.key_shapes()[name])
            obj = np.array(a[index] if index is not None else a)
            self._cache[key] = self.ntt().inverse_u64(obj)
        return self._cache[key]

    def key_ntt(self, name, index):
        a = self.arr(name, self.key_shapes()[name])
        return np.array(a[index] if index is not None else a)

    def fast_cmux(self, t, i):
        key = ("fcmux", t, i)
        if key not in self._cache:
            self._cache[key] = FastRgsw(self.fntt(), self.key_ntt("key_brk.bin", (t, i)), self.ell, self.bg)
        return self._cache[key]

    def fast_sign(self, t):
        key = ("fsign", t)
        if key not in self._cache:
            self._cache[key] = FastRgsw(self.fntt(), self.key_ntt("key_sign.bin", t), self.ell, self.bg)
        return self._cache[key]

    def fast_aut(self):
        if "faut" not in self._cache:
            self._cache["faut"] = FastAut(self.fntt(), self.key_ntt("key_aut.bin", None), self.ks_ell, self.ks_bg,
                                          self.gen)
        return self._cache["faut"]


# --------------------------------------------------------------------------
# Reporting
# --------------------------------------------------------------------------
class Report:
    TAGS = ("recompute", "self-test", "consistency")

    def __init__(self):
        self.n = {"PASS": 0, "FAIL": 0, "SKIP": 0}
        self.cov = {"exact": [], "decrypt": [], "consistency": [], "none": [], "exception": []}

    def __call__(self, status, tag, name, detail):
        if tag not in self.TAGS:
            raise ValueError(tag)
        self.n[status] += 1
        print("[%s] [%s] %s: %s" % (status, tag, name, detail), flush=True)

    def check(self, ok, tag, name, detail):
        self("PASS" if ok else "FAIL", tag, name, detail)
        return ok

    def cover(self, kind, text):
        self.cov[kind].append(text)


def file_shake(path, chunk=1 << 26):
    h = hashlib.shake_256()
    with open(path, "rb") as f:
        while True:
            b = f.read(chunk)
            if not b:
                break
            h.update(b)
    return h.hexdigest(32)


class DiffCount:
    """Number of differing words and the first differing index of two arrays compared block-wise."""

    def __init__(self):
        self.n = 0
        self.first = None

    def add(self, got, want, j0):
        d = np.asarray(got) != np.asarray(want)
        if d.any():
            self.n += int(np.count_nonzero(d))
            if self.first is None:
                idx = np.argwhere(d)[0]
                self.first = (j0 + int(idx[0]),) + tuple(int(x) for x in idx[1:])


def line_digest(line):
    return line["digest"] if line else None


def short(x):
    return x[:16] if x else None


def kron_sample(dp, count, seed, must=()):
    """A sorted sample of accumulator indices: the ones in must, then random ones."""
    in_n = dp.in_N
    rng = random.Random(seed)
    js = {j for j in must if 0 <= j < in_n}
    rest = [j for j in range(in_n) if j not in js]
    js |= set(rng.sample(rest, max(0, min(len(rest), count - len(js)))))
    return sorted(js)


# --------------------------------------------------------------------------
# Self-tests and manifest
# --------------------------------------------------------------------------
def check_constants(dp, rep):
    n = dp.N
    bad = []
    if not Q == Q_SPEC_DEC == Q_SPEC_HEX:
        bad.append("2^62 - 2^16 + 1, the decimal and the hex value of the spec disagree")
    if not is_prime(Q):
        bad.append("Q is not prime")
    k = v2(Q - 1)
    odd = (Q - 1) >> k
    if k != 16:
        bad.append("Q - 1 = 2^%d * odd" % k)
    prod = 1 << 16
    for f in Q_MINUS_1_FACTORS:
        prod *= f
        if not is_prime(f):
            bad.append("factor %d of the spec is not prime" % f)
    if prod != Q - 1:
        bad.append("the factorization of Q - 1 in the spec is wrong")
    legendre = {a: pow(a, (Q - 1) // 2, Q) for a in range(2, 8)}
    if legendre[7] != Q - 1 or any(legendre[a] != 1 for a in range(2, 7)):
        bad.append("7 is not the smallest quadratic non-residue")
    w = pow(7, (Q - 1) >> 16, Q)
    if pow(w, 1 << 15, Q) != Q - 1:
        bad.append("w has not order 2^16")
    psi = psi_for(n)
    if pow(psi, n, Q) != Q - 1 or pow(psi, 2 * n, Q) != 1:
        bad.append("psi has not order exactly 2N")
    if psi_for(2048) != PSI_SPEC_2048:
        bad.append("psi for N = 2048 differs from the value printed in the spec")
    for ell, bg in ((1, 23), (2, 23), (3, 20)):
        for i, gi in enumerate(gadget(ell, bg)):
            qq, rr = divmod(Q, 1 << ((i + 1) * bg))
            if gi != qq + (2 * rr >= (1 << ((i + 1) * bg))):
                bad.append("gadget formula: g_%d is not round(Q / B^%d) for Bg = %d" % (i, i + 1, bg))
    if gadget(1, 23)[0] != 1 << 39:
        bad.append("g_0 for ell = 1, Bg = 23 is not 2^39 as printed in the spec")
    detail = ("Q = 2^62 - 2^16 + 1 = %d (= the decimal and hex values of the spec) prime (deterministic "
              "Miller-Rabin), Q - 1 = 2^16 * %d = 2^16 * 3 * 47 * 178481 * 2796203 (factors prime); 2, 3, 5 "
              "are squares and 7 is not; w = 7^((Q-1)/2^16) has order 2^16; psi = w^(2^16/2N) = %d has order "
              "exactly 2N = %d; psi(N=2048) and g_0(ell=1, Bg=23) = 2^39 equal the values printed in the spec; "
              "floor((Q + 2^((i+1)Bg-1)) / 2^((i+1)Bg)) = round(Q / B^(i+1)) for Bg = 23, 20"
              % (Q, odd, psi, 2 * n))
    rep.check(not bad, "self-test", "1 constants", "; ".join(bad) if bad else detail)


def parse_int_list(v):
    return [int(x) for x in v.split()]


def check_manifest(dp, rep):
    """Every manifest value recomputed: from the constants of the spec and from sk_in.bin."""
    m, n = dp.man, dp.N
    bad = list(dp.man_problems)
    ok_fields = []

    def num(key):
        try:
            return int(m[key])
        except (KeyError, ValueError):
            bad.append("%s = %r is not an integer" % (key, m.get(key)))
            return None

    if num("Q") != Q:
        bad.append("Q = %s" % m["Q"])
    if n < 2 or n & (n - 1) or (1 << 16) % (2 * n):
        bad.append("N = %d: not a power of two with 2N | 2^16" % n)
    if dp.in_N < 1 or dp.in_N & (dp.in_N - 1):
        bad.append("in_N = %d is not a power of two" % dp.in_N)
    if m["ternary"] not in ("0", "1"):
        bad.append("ternary = %r (0 or 1)" % m["ternary"])
    if num("automorphism_gen") != 2 * n - 1:
        bad.append("automorphism_gen = %s, expected 2N - 1 = %d" % (m["automorphism_gen"], 2 * n - 1))
    psi = psi_for(n)
    if num("ntt_psi") != psi:
        bad.append("ntt_psi = %s, definition gives %d" % (m["ntt_psi"], psi))
    gl = {}
    for pre, ell, bg in (("gadget", dp.ell, dp.bg), ("aut_ks", dp.ks_ell, dp.ks_bg)):
        if not (1 <= ell <= 3 and bg >= 2 and ell * bg <= 62):
            bad.append("%s: ell = %d, Bg = %d outside ell in {1,2,3}, Bg >= 2, ell Bg <= 62" % (pre, ell, bg))
        g = gadget(ell, bg)
        listed = sorted(int(k[len(pre) + 2:]) for k in m if re.fullmatch(re.escape(pre) + r"_g\d+", k))
        if listed != list(range(ell)):
            bad.append("%s_g<i> given for i = %s, expected i = 0 .. %d" % (pre, listed, ell - 1))
        for i in listed:
            want = (Q + (1 << ((i + 1) * bg - 1))) >> ((i + 1) * bg)       # round(Q / 2^((i+1) Bg))
            if num("%s_g%d" % (pre, i)) != want:
                bad.append("%s_g%d = %s, round(Q / 2^%d) = %d" % (pre, i, m["%s_g%d" % (pre, i)], (i + 1) * bg, want))
            elif i < ell and want != g[i]:
                bad.append("%s_g%d: gadget() disagrees" % (pre, i))
        gl[pre] = ", ".join("g%d = %d" % (i, g[i]) for i in range(min(ell, 3)))
    if not 1 <= dp.b_prec <= dp.L:
        bad.append("b_prec = %d outside 1 .. log2(2N)" % dp.b_prec)
    seed = m["seed"]
    if seed != "random" and not (re.fullmatch(r"\d+", seed) and int(seed) < 1 << 64):
        bad.append("seed = %r is neither an integer < 2^64 nor 'random'" % seed)
    if not HEXFLOAT_RE.fullmatch(m["sigma"]):
        bad.append("sigma = %r is not a C99 hex float" % m["sigma"])
    # gaps and signs from sk_in.bin
    sk = dp.sk_in()
    vals = sorted(set(int(v) for v in np.unique(sk)))
    allowed = {-1, 0, 1} if dp.ternary else {0, 1}
    if not set(vals) <= allowed:
        bad.append("sk_in.bin values %s not in %s" % (vals, sorted(allowed)))
    c, gaps, signs = dp.gaps_signs()
    try:
        mg = parse_int_list(m["gaps"])
    except ValueError:
        mg = None
    if mg != gaps:
        bad.append("gaps = %s, sk_in.bin gives %s" % (m["gaps"], " ".join(map(str, gaps))))
    if sum(gaps) != dp.in_N or max(gaps) >= (1 << dp.r_prec) or min(gaps) < 0:
        bad.append("gaps do not sum to in_N or are not < 2^r_prec = %d" % (1 << dp.r_prec))
    if dp.ternary:
        try:
            ms = parse_int_list(m["signs"]) if "signs" in m else None
        except ValueError:
            ms = None
        if ms != signs:
            bad.append("signs = %s, sk_in.bin gives %s" % (m.get("signs"), " ".join(map(str, signs))))
    elif "signs" in m:
        bad.append("signs given for a binary key")
    ok_fields = ("Q, ntt_psi = %d, automorphism_gen = %d, gadget (ell = %d, Bg = %d: %s), aut_ks (ell = %d, Bg = %d: %s), "
                 "gaps (h + 1 = %d values from the non-zero coefficients of sk_in.bin, sum in_N, each < 2^r_prec)%s"
                 % (psi, 2 * n - 1, dp.ell, dp.bg, gl["gadget"], dp.ks_ell, dp.ks_bg, gl["aut_ks"], dp.h + 1,
                    ", signs ([sk_in[c_t] == -1], h values)" if dp.ternary else ", no signs (binary)"))
    rep.check(not bad, "recompute", "2 manifest",
              "; ".join(bad) if bad else "parsed %d 'name = value' entries; recomputed and equal: %s; sk_in.bin "
              "values in %s; seed = %s, sigma = %s" % (len(m), ok_fields, sorted(allowed), seed, m["sigma"]))
    rep.cover("exact", "manifest values (Q, ntt_psi, gadget_g<i>, aut_ks_g<i>, automorphism_gen, gaps%s)"
              % (", signs" if dp.ternary else ""))


def check_sigma(dp, rep):
    s = dp.man["sigma"]
    try:
        val = float.fromhex(s)
    except ValueError:
        val = None
    ok = val == SIGMA_SPEC and HEXFLOAT_RE.fullmatch(s) is not None
    rep.check(ok, "consistency", "3 sigma",
              "manifest sigma = %s = 2^-50, the relative MOSFHET sigma of the output key fixed by NTT_BACKEND.md "
              "section 5 (sigma_out = pow(2, -50) in main.c for SET_2_3_2048 and SET_6_7_8192)" % s if ok else
              "manifest sigma = %r (%s), the spec fixes 0x1p-50 (2^-50)" % (s, "unparsable" if val is None
                                                                             else log2s(val)))
    rep.cover("consistency", "manifest sigma = 0x1p-50 (spec section 5)")


def check_param(dp, rep, param):
    if param == "none":
        rep("SKIP", "consistency", "4 parameter set", "disabled by --param none")
        rep.cover("none", "parameter set of main.c (--param none)")
        return
    if param == "auto":
        name = AUTO_SETS.get((dp.in_N, dp.ternary))
        if name is None:
            rep("SKIP", "consistency", "4 parameter set",
                "auto: in_N = %d with a %s key is none of SET_2_3_2048 (in_N = 2048, binary) and SET_6_7_8192 "
                "(in_N = 8192, ternary); give --param to check against one" % (dp.in_N,
                                                                               "ternary" if dp.ternary else "binary"))
            rep.cover("none", "parameter set of main.c (auto: not a main.c configuration)")
            return
    else:
        name = param
    fn, p = MAIN_C_SETS[(name, dp.ternary)]
    dp.param_name = name
    m = dp.man
    bad = []
    pairs = (("in_N", dp.in_N, p["in_N"]), ("N", dp.N, p["N"]), ("gadget_ell", dp.ell, p["l"]),
             ("gadget_Bg_bit", dp.bg, p["Bg_bit"]), ("aut_ks_ell", dp.ks_ell, p["l"]),
             ("aut_ks_Bg_bit", dp.ks_bg, p["Bg_bit"]), ("h", dp.h, p["h"]), ("b_prec", dp.b_prec, p["b_prec"]))
    for key, have, want in pairs:
        if have != want:
            bad.append("%s = %d, main.c %s %s has %d" % (key, have, fn, name, want))
    try:
        sig = float.fromhex(m["sigma"])
    except ValueError:
        sig = None
    if sig != p["sigma_out"]:
        bad.append("sigma = %s, main.c sigma_out = 2^%d" % (m["sigma"], round(math.log2(p["sigma_out"]))))
    s_out = dp.sk_out_signed()
    w_out = int(np.count_nonzero(s_out))
    npos, nneg = int(np.count_nonzero(s_out == 1)), int(np.count_nonzero(s_out == -1))
    if w_out != p["h_out"]:
        bad.append("weight(sk_out_zq.bin) = %d, h_out = %d" % (w_out, p["h_out"]))
    # trlwe_new_ternary_key -> gen_sparse_array alternates +1, -1, +1, ... over the h placed coefficients
    if (npos, nneg) != ((w_out + 1) // 2, w_out // 2):
        bad.append("sk_out has %d x +1 and %d x -1; gen_sparse_array alternates (ceil/floor of h/2)" % (npos, nneg))
    sk = dp.sk_in()
    vals = set(int(v) for v in np.unique(sk))
    allowed = {-1, 0, 1} if dp.ternary else {0, 1}
    if not vals <= allowed:
        bad.append("sk_in values %s not in %s" % (sorted(vals), sorted(allowed)))
    ip, im = int(np.count_nonzero(sk == 1)), int(np.count_nonzero(sk == -1))
    want_pm = ((dp.h + 1) // 2, dp.h // 2) if dp.ternary else (dp.h, 0)
    if (ip, im) != want_pm:
        bad.append("sk_in has %d x +1 and %d x -1, gen_sparse_array gives %s" % (ip, im, want_pm))
    _, gaps, _ = dp.gaps_signs()
    min_prec = max(gaps).bit_length()           # get_min_prec: (uint64_t)(log2(r_max) + 1)
    if dp.r_prec != min_prec:
        bad.append("r_prec = %d, get_min_prec(sk_in) = %d" % (dp.r_prec, min_prec))
    if dp.r_prec > p["target_r_prec"]:
        bad.append("r_prec = %d > target_r_prec = %d" % (dp.r_prec, p["target_r_prec"]))
    detail = ("%s: main.c %s() values in_N = %d, out_N = N = %d, l = %d and bg_bit = %d (gadget and aut_ks gadget, "
              "as aut_minus1), h_in = h = %d, msg_prec = b_prec = %d, sigma_out = 2^-50 = sigma match the manifest; "
              "weight(sk_out_zq.bin) = h_out = %d (%d x +1, %d x -1 as gen_sparse_array alternates); sk_in.bin in %s "
              "(%d x +1, %d x -1); r_prec = %d = get_min_prec(sk_in) <= target_r_prec = %d"
              % (name, fn, p["in_N"], p["N"], p["l"], p["Bg_bit"], p["h"], p["b_prec"], p["h_out"], npos, nneg,
                 sorted(allowed), ip, im, dp.r_prec, p["target_r_prec"]))
    rep.check(not bad, "consistency", "4 parameter set", "; ".join(bad) if bad else detail)
    rep.cover("consistency", "manifest, key weights and r_prec vs parameter set %s of main.c %s()" % (name, fn))


def check_gadget(dp, rep):
    """Spec Section 2: sum_i d_i g_i = x + eps (mod Q), |eps| <= Q / 2^(s+1) + ell B / 4; and the
    uint64 digits used by the fast path equal the Python-integer digits."""
    rng = random.Random(11)
    nrand = 500 if dp.quick else 4000
    xs = [0, 1, 2, (Q - 1) // 2, (Q + 1) // 2, Q - 2, Q - 1] + [rng.randrange(Q) for _ in range(nrand)]
    configs = sorted({(dp.ell, dp.bg), (dp.ks_ell, dp.ks_bg), (1, 23), (2, 23), (3, 20), (1, 43), (2, 22)})
    bad, parts = [], []
    for ell, bg in configs:
        b = 1 << bg
        g = gadget(ell, bg)
        s = ell * bg
        # values next to the rounding boundaries of y = round(x 2^s / Q)
        bnd = []
        for _ in range(100):
            k = rng.randrange(1 << s)
            c = ((2 * k + 1) * Q) >> (s + 1)
            bnd += [v % Q for v in (c - 1, c, c + 1)]
        vals = xs + bnd
        x_arr = np.array(vals, dtype=U64)
        dig = decompose_unsigned(x_arr, ell, bg)
        fast = gadget_digits(x_arr, ell, bg)
        for i in range(ell):
            want = np.array([(int(v) - b // 2) % Q for v in dig[i]], dtype=U64)
            if not np.array_equal(fast[i], want):
                bad.append("ell = %d, Bg = %d: uint64 digits != Python digits" % (ell, bg))
        worst = 0
        for j, x in enumerate(vals):
            d = [int(dig[i][j]) - b // 2 for i in range(ell)]
            if any(not -b // 2 <= di < b // 2 for di in d):
                bad.append("digit out of range")
            eps = (sum(di * gi for di, gi in zip(d, g)) - x) % Q
            eps = eps - Q if eps > Q // 2 else eps
            worst = max(worst, abs(eps))
        # |eps| <= Q / 2^(s+1) + ell B / 4, compared exactly: 4 |eps| 2^(s+1) <= 4 Q + ell B 2^(s+1)
        if not 4 * worst * (1 << (s + 1)) <= 4 * Q + ell * b * (1 << (s + 1)):
            bad.append("ell = %d, Bg = %d: |eps| = %d exceeds the bound" % (ell, bg, worst))
        parts.append("ell=%d Bg=%d max|eps| %s <= bound %s" % (ell, bg, log2s(worst),
                                                               log2s(Q / 2 ** (s + 1) + ell * b / 4)))
    rep.check(not bad, "self-test", "5 gadget",
              "%d values per configuration (7 edge, %d random, 300 next to rounding boundaries); uint64 digits "
              "(s <= 43) and Python-integer digits agree; %s" % (len(xs) + 300, nrand, "; ".join(sorted(set(bad)) + parts)))


def check_ntt(dp, rep):
    t0 = time.time()
    rng = random.Random(2)
    quick, n = dp.quick, dp.N
    T = dp.ntt()
    F = dp.fntt()
    bad = []

    def rnd(k):
        return [rng.randrange(Q) for _ in range(k)]

    for ns in (2, 8, 64):
        ts = NttRef(ns)
        fs = FastNtt(ns)
        for _ in range(10):
            a, b = rnd(ns), rnd(ns)
            fa, fb = ts.forward(np.array(a, dtype=object)), ts.forward(np.array(b, dtype=object))
            if list(fa) != ts.direct(a):
                bad.append("N=%d: object NTT != definition" % ns)
            if list(fs.forward(np.array(a, dtype=U64))) != list(fa):
                bad.append("N=%d: uint64 NTT != object NTT" % ns)
            if list(ts.inverse(fa)) != a or list(fs.inverse(obj_to_u64(fa))) != a:
                bad.append("N=%d: INTT(NTT(a)) != a" % ns)
            if list(ts.inverse(fa * fb % Q)) != schoolbook_negacyclic(a, b):
                bad.append("N=%d: product != schoolbook" % ns)
    for e in (0, 1, n - 1):
        x = np.zeros(n, dtype=U64)
        x[e] = 1
        want = [pow(T.psi, (2 * T.brv[k] + 1) * e, Q) for k in range(n)]
        if list(T.forward(x)) != want or list(F.forward(x)) != want:
            bad.append("NTT(X^%d) != definition" % e)
    ndirect = 1 if quick else 3
    for _ in range(ndirect):
        a = rnd(n)
        if list(T.forward(np.array(a, dtype=object))) != T.direct(a):
            bad.append("object NTT != O(N^2) definition (N=%d)" % n)
    nlit = 0
    for ns in (16, n):
        ts = NttRef(ns)
        for _ in range(1 if ns == n else 5):
            a = rnd(ns)
            fa = spec_ct_forward(a, ns, ts.psi)
            if fa != list(ts.forward(np.array(a, dtype=object))):
                bad.append("the CT loop of the spec != definition (N=%d)" % ns)
            if spec_gs_inverse(fa, ns, ts.psi) != a:
                bad.append("the GS loop of the spec does not invert the CT loop (N=%d)" % ns)
            nlit += 1
    a_max = [Q - 1] * n
    if list(T.forward(np.array(a_max, dtype=object))) != T.direct(a_max):
        bad.append("NTT(all Q-1) != definition")
    # the uint64 NTT against the object NTT, both directions, on random and extreme vectors
    nfast = 8 if quick else 32
    batch = np.array([rnd(n) for _ in range(nfast)] + [a_max, [0] * n, [1] * n], dtype=U64)
    fb = F.forward(batch)
    if not np.array_equal(fb, T.forward_u64(batch)):
        bad.append("uint64 NTT != object NTT (N=%d)" % n)
    if not np.array_equal(F.inverse(batch), T.inverse_u64(batch)):
        bad.append("uint64 INTT != object INTT (N=%d)" % n)
    if not np.array_equal(F.inverse(fb), batch):
        bad.append("uint64 INTT(NTT(a)) != a")
    # exact mulmod against Python integers, including a >= Q (up to 2^64 - 1) and w at the ends
    av = [0, 1, Q - 1, Q, (1 << 62) - 1, (1 << 63) - 1, (1 << 64) - 1] + [rng.randrange(1 << 64) for _ in range(4000)]
    wv = [Q - 1, 1, 0, Q - 2, (Q + 1) // 2, 2, 3] + [rng.randrange(Q) for _ in range(4000)]
    got = mulmod(np.array(av, dtype=U64), *shoup(np.array(wv, dtype=U64)))
    if [int(v) for v in got] != [x * y % Q for x, y in zip(av, wv)]:
        bad.append("uint64 mulmod != Python integers")
    pairs = [(rnd(n), rnd(n)) for _ in range(1 if quick else 3)]
    pairs.append((a_max, a_max))
    xm = [0] * n
    xm[n - 1] = 1
    pairs.append((xm, xm))
    for a, b in pairs:
        fa, fb2 = T.forward(np.array(a, dtype=object)), T.forward(np.array(b, dtype=object))
        want = schoolbook_negacyclic(a, b)
        if list(T.inverse(fa * fb2 % Q)) != want:
            bad.append("INTT(NTT(a) .* NTT(b)) != schoolbook")
        ua, ub = F.forward(np.array(a, dtype=U64)), shoup(F.forward(np.array(b, dtype=U64)))
        if list(F.inverse(mulmod(ua, *ub))) != want:
            bad.append("uint64 INTT(NTT(a) .* NTT(b)) != schoolbook")
    # the external products and the automorphism key switch: Kronecker, uint64 NTT and schoolbook agree
    nk = 1 if quick else 2
    for _ in range(nk):
        for ell, bg in sorted({(dp.ell, dp.bg), (2, 23), (3, 20)}):
            key = np.array([rnd(n) for _ in range(4 * ell)], dtype=U64).reshape(2 * ell, 2, n)
            c = np.array([rnd(n), rnd(n)], dtype=U64)
            out = KronRgsw(key, ell, bg).ext(c)
            fast = FastRgsw(F, T.forward_u64(key), ell, bg).ext(c[None])[0]
            if not np.array_equal(out, fast):
                bad.append("uint64 NTT external product != Kronecker (ell=%d, Bg=%d)" % (ell, bg))
            if (ell, bg) == (dp.ell, dp.bg):
                d = decompose_unsigned(c[0], ell, bg) + decompose_unsigned(c[1], ell, bg)
                half = 1 << (bg - 1)
                want = [[0] * n, [0] * n]
                for r in range(2 * ell):
                    dr = [(int(v) - half) % Q for v in d[r]]
                    for part in (0, 1):
                        pr = schoolbook_negacyclic(dr, key[r, part])
                        want[part] = [(x + y) % Q for x, y in zip(want[part], pr)]
                if list(out[0]) != want[0] or list(out[1]) != want[1]:
                    bad.append("Kronecker external product != schoolbook")
        ks = np.array([rnd(n) for _ in range(2 * dp.ks_ell)], dtype=U64).reshape(dp.ks_ell, 2, n)
        c = np.array([rnd(n), rnd(n)], dtype=U64)
        ka = KronAut(ks, dp.ks_ell, dp.ks_bg, dp.gen).apply(c)
        fa = FastAut(F, T.forward_u64(ks), dp.ks_ell, dp.ks_bg, dp.gen).apply(c[None])[0]
        if not np.array_equal(ka, fa):
            bad.append("uint64 NTT automorphism key switch != Kronecker")
        s = np.array([rng.choice((-1, 0, 0, 1)) for _ in range(n)], dtype=np.int64)
        if list(kron_mul_ternary(c[0], s)) != schoolbook_negacyclic(c[0], [int(v) % Q for v in s]):
            bad.append("Kronecker ternary product != schoolbook")
        e = np.array([rng.randrange(2 * n) for _ in range(4)], dtype=np.int64)
        mm = mono_mul(np.array([c[0]] * 4, dtype=U64), e)
        for r in range(4):
            mono = [0] * n
            ee = int(e[r])
            mono[ee % n] = 1 if ee < n else Q - 1
            if list(mm[r]) != schoolbook_negacyclic(mono, c[0]):
                bad.append("monomial multiplication != schoolbook")
    detail = ("object NTT (DIF of a_i psi^i, bit-reversed output) = O(N^2) definition for N=2,8,64 x10 and, for "
              "N=%d, X^0, X^1, X^(N-1), all-(Q-1) and %d random vectors; the literal CT loop of the spec "
              "(fwd[N/(2len)+b]) = definition and its GS loop inverts it (%d vectors, N=16 and %d); the uint64 NTT "
              "and INTT (Shoup mulmod) = the object ones on %d vectors (random, all-(Q-1), 0, 1) and mulmod = "
              "Python integers on 4007 pairs (a up to 2^64-1); INTT(NTT(a).*NTT(b)) = schoolbook for %d pairs "
              "(object and uint64); external products (ell, Bg) in %s: uint64 NTT = Kronecker (= schoolbook for "
              "the dump's gadget), automorphism key switch uint64 NTT = Kronecker, ternary product and monomial "
              "multiplication = schoolbook, %d random cases each (%s)"
              % (n, ndirect, nlit, n, nfast + 3, len(pairs), sorted({(dp.ell, dp.bg), (2, 23), (3, 20)}), nk,
                 fmt_s(time.time() - t0)))
    rep.check(not bad, "self-test", "6 ntt", "; ".join(sorted(set(bad))) if bad else detail)


# --------------------------------------------------------------------------
# Test vector, rotation amounts and keys
# --------------------------------------------------------------------------
def recompute_tv_zq(dp):
    tv = np.array(dp.arr("tv_torus64.bin", (2, dp.N)))
    flat = tv.ravel().tolist()
    exp = np.array([zq_from_torus64(t) for t in flat], dtype=U64).reshape(2, dp.N)
    q_to_0 = sum(1 for t in flat if (t * Q + (1 << 63)) >> 64 == Q)
    return exp, q_to_0


def check_tv_zq(dp, rep):
    exp, q_to_0 = recompute_tv_zq(dp)
    got = np.array(dp.arr("tv_zq.bin", (2, dp.N)))
    diff = int(np.count_nonzero(exp != got))
    rep.check(diff == 0, "recompute", "7 tv_zq",
              "tv_zq.bin == zq_from_torus64(tv_torus64.bin) = floor((t Q + 2^63) / 2^64) mod Q for all %d words "
              "(%d hit the 'Q maps to 0' case)" % (2 * dp.N, q_to_0) if diff == 0 else
              "%d of %d words differ" % (diff, 2 * dp.N))
    rep.cover("exact", "tv_zq.bin")


def rot_b_of(b, b_prec, L):
    """rot_b of Section 5, step 2.  This is the original setup_tv_xb, written out (no separate check):
      src/sparse_amortized_bootstrap.c:346  const int N = sab->out_N, log_N2 = (int) log2(N*2);
      src/sparse_amortized_bootstrap.c:347  const uint64_t prec_offset = 1ULL << (64 - sab->b_prec - 1);
      src/sparse_amortized_bootstrap.c:349  trlwe_mul_by_xai(acc[i], tv, torus2int(b[i] + prec_offset, log_N2));
      src/mosfhet/src/misc.c:19  const uint64_t bit_size = sizeof(Torus) * 8;
      src/mosfhet/src/misc.c:20  const Torus round_offset = 1UL << (bit_size - log_scale - 1);
      src/mosfhet/src/misc.c:21  return (x + round_offset)>>(bit_size - log_scale);
    i.e. ((b + 2^(63 - b_prec)) mod 2^64 + 2^(63 - L)) mod 2^64 >> (64 - L), both additions in uint64_t."""
    return np.array([((int(v) + (1 << (63 - b_prec)) + (1 << (63 - L))) & MASK64) >> (64 - L) for v in b.tolist()],
                    dtype=U64)


def rot_a_of(a, L):
    """rot_a of Section 5, step 2.  This is the original mod_switch_a, written out (no separate check):
      src/sparse_amortized_bootstrap.c:327  mod_switch_a(a, in->a[i]->coeffs, log_N2, sab->in_N, sab->gaussian_secret);
      src/sparse_amortized_bootstrap.c:316  else out[j] = torus2int(in[j], prec);
    (round_to_odd = sab->gaussian_secret, false in both main.c tests: main.c:214 and main.c:329 pass
    gaussian = false), with torus2int of src/mosfhet/src/misc.c:17-21:
    ((a + 2^(63 - L)) mod 2^64) >> (64 - L)."""
    return np.array([((int(v) + (1 << (63 - L))) & MASK64) >> (64 - L) for v in a.tolist()], dtype=U64)


def recompute_rot(dp):
    if "rot" not in dp._cache:
        inp = np.array(dp.arr("input_rlwe.bin", (2, dp.in_N)))
        dp._cache["rot"] = (rot_b_of(inp[1], dp.b_prec, dp.L), rot_a_of(inp[0], dp.L))
    return dp._cache["rot"]


def check_rot(dp, rep):
    rb, ra = recompute_rot(dp)
    got_b = np.array(dp.arr("rot_b.bin", (dp.in_N,)))
    got_a = np.array(dp.arr("rot_a.bin", (dp.in_N,)))
    db = int(np.count_nonzero(rb != got_b))
    da = int(np.count_nonzero(ra != got_a))
    ok = db == 0 and da == 0
    rep.check(ok, "recompute", "8 rot_b/rot_a",
              "rot_b.bin and rot_a.bin equal ((b + 2^(63-b_prec) + 2^(63-L)) mod 2^64) >> (64-L) and "
              "((a + 2^(63-L)) mod 2^64) >> (64-L) of input_rlwe.bin, L = %d, b_prec = %d, for all %d coefficients"
              % (dp.L, dp.b_prec, dp.in_N) if ok else "rot_b: %d differ, rot_a: %d differ" % (db, da))
    rep.cover("exact", "rot_b.bin, rot_a.bin")


def check_keys_decrypt(dp, rep):
    t0 = time.time()
    n, T = dp.N, dp.ntt()
    s_q = dp.sk_out_q()
    S = T.forward(s_q)
    c, gaps, signs = dp.gaps_signs()
    bad = []
    g = gadget(dp.ell, dp.bg)
    gks = gadget(dp.ks_ell, dp.ks_bg)
    gs = [np.array([gi * int(v) % Q for v in s_q], dtype=U64) for gi in g]
    stats = {"max": 0, "sum": 0, "sum2": 0.0, "cnt": 0}

    def phases(a_ntt, b_ntt):
        return T.inverse_u64((to_obj(b_ntt) - to_obj(a_ntt) * S) % Q)

    def account(noise, what):
        e = centered(noise)
        mx = int(np.max(np.abs(e)))
        stats["max"] = max(stats["max"], mx)
        stats["sum"] += int(np.sum(e))
        stats["sum2"] += float(np.sum(e.astype(np.float64) ** 2))
        stats["cnt"] += e.size
        if mx >= (1 << 16):
            bad.append("%s: |noise| = %s >= 2^16" % (what, log2s(mx)))

    def rgsw_noise(ph, msg, what):
        # ph: (2 ell, N) phases; row r < ell: e - m g_r s; row ell + r: e + m g_r X^0
        for r in range(dp.ell):
            account(add_q(ph[r], gs[r] if msg else np.zeros(n, dtype=U64)), "%s row %d" % (what, r))
            e = ph[dp.ell + r].copy()
            if msg:
                e[0] = (int(e[0]) - g[r]) % Q
            account(e, "%s row %d" % (what, dp.ell + r))

    shapes = dp.key_shapes()
    for name, shp in shapes.items():
        if not bool(np.all(dp.arr(name, shp) < QU)):
            bad.append("%s has words >= Q (not canonical)" % name)
    brk = dp.arr("key_brk.bin", shapes["key_brk.bin"])
    nrgsw = 0
    for t in range(dp.h + 1):
        blk = np.array(brk[t])                                   # (r_prec, 2ell, 2, N)
        ph = phases(blk[:, :, 0, :], blk[:, :, 1, :])            # (r_prec, 2ell, N)
        for b in range(dp.r_prec):
            rgsw_noise(ph[b], (gaps[t] >> b) & 1, "key_brk[%d][%d]" % (t, b))
            nrgsw += 1
    nsign = 0
    if dp.ternary:
        blk = np.array(dp.arr("key_sign.bin", shapes["key_sign.bin"]))
        ph = phases(blk[:, :, 0, :], blk[:, :, 1, :])            # (h, 2ell, N)
        for t in range(dp.h):
            rgsw_noise(ph[t], signs[t], "key_sign[%d]" % t)
            nsign += 1
    aut = np.array(dp.arr("key_aut.bin", shapes["key_aut.bin"]))
    ph = phases(aut[:, 0, :], aut[:, 1, :])
    s_gen = automorphism(s_q, dp.gen)
    for j in range(dp.ks_ell):
        want = np.array([gks[j] * int(v) % Q for v in s_gen], dtype=U64)
        account(sub_q(ph[j], want), "key_aut row %d" % j)
    cnt = stats["cnt"]
    mean = stats["sum"] / cnt
    std = math.sqrt(max(stats["sum2"] / cnt - mean * mean, 0.0))
    sigma = float.fromhex(dp.man["sigma"])
    expect = math.log2(sigma) + math.log2(Q)
    dev = math.log2(std) - expect if std > 0 else float("inf")
    # standard error of log2(std) for n Gaussian samples: SE(s^2) / s^2 = sqrt(2/n), so SE(ln s) = 1 / sqrt(2n)
    se = 1.0 / (math.log(2.0) * math.sqrt(2.0 * cnt))
    tol = max(0.02, 5.0 * se)
    if not abs(dev) <= tol:
        bad.append("noise std 2^%.4f differs from sigma * Q = 2^%.4f (manifest sigma) by %.4f bit (n = %d samples, "
                   "standard error 1/(ln2 sqrt(2n)) = %.4f bit, limit max(0.02, 5 SE) = %.4f bit)"
                   % (math.log2(std) if std > 0 else float("-inf"), expect, dev, cnt, se, tol))
    mean_lim = 6 * std / math.sqrt(cnt)
    if not abs(mean) < mean_lim:
        bad.append("noise mean %.2f, limit 6 std / sqrt(n) = %.2f" % (mean, mean_lim))
    detail = ("%d RGSW of key_brk (bit b of gap_t, gaps from sk_in: %s), %d RGSW of key_sign "
              "([s_in[c_t] == -1]: %s), %d key_aut row(s) (s(X^%d) g_j): all decrypt under sk_out_zq.bin, all words "
              "canonical (< Q); noise over n = %d coefficients: max |e| %s (limit 2^16), std 2^%.4f vs "
              "sigma * Q = 2^%.4f (difference %.4f bit; standard error of log2(std) 1/(ln2 sqrt(2n)) = %.4f "
              "bit; limit max(0.02, 5 SE) = %.4f bit), mean %.2f (limit 6 std / sqrt(n) = %.2f) (%s)"
              % (nrgsw, gaps, nsign, signs if dp.ternary else "-", dp.ks_ell, dp.gen, cnt, log2s(stats["max"]),
                 math.log2(std) if std > 0 else float("-inf"), expect, dev, se, tol, mean, mean_lim,
                 fmt_s(time.time() - t0)))
    rep.check(not bad, "recompute", "9 keys decrypt", "; ".join(bad[:5]) + (" ..." if len(bad) > 5 else "")
              if bad else detail)
    rep.cover("decrypt", "every key: key_brk (%d RGSW), %skey_aut under sk_out_zq.bin, message and noise statistics"
              % (nrgsw, "key_sign (%d RGSW), " % nsign if dp.ternary else ""))


# --------------------------------------------------------------------------
# The blind rotation, bit for bit: acc_tv, monomial_mul(0), sub_a(0)
# --------------------------------------------------------------------------
def tv_acc_block(tvq, rot_b, i0, i1, n):
    """setup_tv_xb in Z_Q for accumulators i0 .. i1-1: tv_zq * X^rot_b[i] (Section 5, step 3)."""
    return mono_mul(np.broadcast_to(tvq, (i1 - i0, 2, n)), rot_b[i0:i1].astype(np.int64))


def check_acc_tv(dp, rep):
    t0 = time.time()
    n, in_n = dp.N, dp.in_N
    tvq, _ = recompute_tv_zq(dp)
    rot_b, _ = recompute_rot(dp)
    got = dp.acc("acc_tv.bin")
    hsh = hashlib.shake_256()
    dc = DiffCount()
    for i0 in range(0, in_n, 256):
        i1 = min(in_n, i0 + 256)
        out = tv_acc_block(tvq, rot_b, i0, i1, n)
        hsh.update(out.tobytes())
        dc.add(out, got[i0:i1], i0)
    mine = hsh.hexdigest(32)
    line = dp.hash_of("acc_tv")
    ok_h = line is not None and line["digest"] == mine and line["words"] == in_n * 2 * n
    ok = dc.n == 0 and ok_h
    detail = ("acc[i] = tv_zq * X^rot_b[i] recomputed from tv_torus64.bin and input_rlwe.bin equals acc_tv.bin "
              "(%d words); SHAKE256 of the recomputed array = hashes.txt call=0 acc_tv %s (%s)"
              % (in_n * 2 * n, mine[:16], fmt_s(time.time() - t0)))
    if not ok:
        detail = "%d words differ (first [i][part][k] = %s); recomputed hash %s, hashes.txt %s" % (
            dc.n, dc.first, mine[:16], short(line_digest(line)))
    rep.check(ok, "recompute", "10 acc_tv", detail)
    rep.cover("exact", "call 0 acc_tv (file and digest)")


def kron_layer_rows(dp, src, i, js, kc, ka):
    """Kronecker (no NTT) recomputation of layer i of monomial_mul for the accumulators js."""
    in_n, power = dp.in_N, 1 << i
    out = {}
    for j in js:
        if j < power:
            out[j] = kc.cmux(np.array(src[j]), ka.apply(np.array(src[in_n - power + j])))
        else:
            out[j] = kc.cmux(np.array(src[j]), np.array(src[j - power]))
    return out


def a_parts_nonzero(arr, in_n, blk=256):
    """Number of accumulators of arr (in_N, 2, N) whose a-part is not the zero polynomial."""
    return sum(int(np.count_nonzero(np.any(np.asarray(arr[j0:j0 + blk, 0, :]) != 0, axis=1)))
               for j0 in range(0, in_n, blk))


def layer1_runs(dp):
    """Whether check 11b recomputes CMUX layer 1 of monomial_mul(0) (it SKIPs otherwise)."""
    return dp.r_prec >= 2 and dp.in_N >= 2


def digit_step(dp):
    """Q / 2^(ell Bg): the rounding step of the CMUX gadget digits, as a '2^b' string."""
    return log2s(Q / 2.0 ** (dp.ell * dp.bg))


def check_layer0(dp, rep):
    """CMUX layer 0 of monomial_mul(0): power 1, C = key_brk[0][0]; out[0] = NCMUX(in[0], in[in_N-1]),
    out[j] = CMUX(in[j], in[j-1]) -- with the uint64 NTT on every accumulator and with Kronecker
    products (coefficient domain, no NTT) on every accumulator (quick: a sample).  The a-parts of
    acc_tv.bin are zero (the test vector has a = 0), so their gadget digits are 0: this layer
    exercises only the b-digit rows r >= ell of key_brk[0][0], and the key switch of the NCMUX adds
    nothing (key_aut is not exercised).  check_layer1 (11b) exercises key_aut and the a-digit rows of
    key_brk[0][1]; the a-digit rows of key_brk[0][0] are not used by any recomputation."""
    t0 = time.time()
    n, in_n = dp.N, dp.in_N
    src = dp.acc("acc_tv.bin")
    want = dp.acc("acc_t0_l0.bin")
    hasher = hashlib.shake_256()
    out = run_layer(src, 1, dp.fast_cmux(0, 0), dp.fast_aut(), dp.block, hasher)
    t_fast = time.time() - t0
    mine = hasher.hexdigest(32)
    dc = DiffCount()
    for j0 in range(0, in_n, 256):
        dc.add(out[j0:j0 + 256], want[j0:j0 + 256], j0)
    if dp.deep:
        dp._cache["layer0"] = out
    a_nz = a_parts_nonzero(src, in_n)
    dp._cache["acc_tv_a_nonzero"] = a_nz
    line = dp.hash_of("acc_layer", 0, 0)
    ok_h = line is not None and line["digest"] == mine
    t1 = time.time()
    kc = KronRgsw(dp.key_coeff("key_brk.bin", (0, 0)), dp.ell, dp.bg)
    ka = KronAut(dp.key_coeff("key_aut.bin", None), dp.ks_ell, dp.ks_bg, dp.gen)
    if dp.quick:
        js = kron_sample(dp, 128, 7, (0, 1, in_n - 1))
        what = "a sample of %d accumulators (j = 0, 1, %d and %d chosen by random.Random(7))" % (
            len(js), in_n - 1, len(js) - 3)
    else:
        js = list(range(in_n))
        what = "all %d accumulators" % in_n
    kd = DiffCount()
    for j0 in range(0, len(js), 64):
        part = js[j0:j0 + 64]
        ko = kron_layer_rows(dp, src, 0, part, kc, ka)
        for j in part:
            kd.add(ko[j][None], out[j][None], j)
    t_kron = time.time() - t1
    ok = dc.n == 0 and ok_h and kd.n == 0
    if a_nz == 0:
        rows = ("the a-parts of acc_tv.bin are all zero (test vector a = 0), so their gadget digits are 0: this layer "
                "exercises only the b-digit rows r >= ell = %d of key_brk[0][0], and the key switch of the NCMUX "
                "adds nothing; %s" % (dp.ell, "key_aut and the a-digit rows of key_brk[0][1] are exercised by check "
                                      "11b (layer 1); the a-digit rows of key_brk[0][0] are not used by any "
                                      "recomputation" if layer1_runs(dp) else
                                      "check 11b SKIPs (r_prec = %d, in_N = %d: no CMUX layer 1), so neither key_aut "
                                      "nor the a-digit rows of key_brk[0][0] are used by any recomputation"
                                      % (dp.r_prec, dp.in_N)))
    else:
        rows = ("the a-parts of acc_tv.bin are non-zero in %d of %d accumulators, so all rows of key_brk[0][0] and "
                "the key switch with key_aut contribute" % (a_nz, in_n))
    detail = ("all %d accumulators recomputed from acc_tv.bin with the uint64 NTT (NCMUX for j = 0: automorphism "
              "X -> X^%d with key switch (key_aut), then CMUX with key_brk[0][0]; CMUX with key_brk[0][0] for j >= 1) "
              "equal acc_t0_l0.bin, and SHAKE256 of the recomputed array = hashes.txt call=0 acc_layer t=0 layer=0 "
              "%s (%s); the Kronecker products (coefficient domain, no NTT) give the same words on %s (%s); %s"
              % (in_n, dp.gen, mine[:16], fmt_s(t_fast), what, fmt_s(t_kron), rows))
    if not ok:
        detail = ("uint64 NTT vs acc_t0_l0.bin: %d words differ (first [j][part][k] = %s); recomputed hash %s, "
                  "hashes.txt %s; Kronecker vs uint64 NTT on %s: %d words differ (first %s)"
                  % (dc.n, dc.first, mine[:16], short(line_digest(line)), what, kd.n, kd.first))
    rep.check(ok, "recompute", "11 layer t=0 layer=0", detail)
    rep.cover("exact", "call 0 acc_layer t=0 layer=0 (acc_t0_l0.bin and digest; uint64 NTT on all accumulators, "
                       "Kronecker on %s; %s)" % ("all" if not dp.quick else "%d" % len(js),
                                                 "zero a-parts: only the b-digit rows of key_brk[0][0], key_aut "
                                                 "not exercised" if a_nz == 0 else "non-zero a-parts: all rows "
                                                 "exercised, and key_aut through the gadget digits of the NCMUX "
                                                 "accumulator only"))


def check_layer1(dp, rep):
    """CMUX layer 1 of monomial_mul(0) from the dumped acc_t0_l0.bin (the output of layer 0), Section 5:
    power 2, C = key_brk[0][1]; out[j] = NCMUX(in[j], in[in_N-2+j], C) for j < 2 (automorphism with the key
    switch by key_aut), out[j] = CMUX(in[j], in[j-2], C) for 2 <= j < in_N.  The a-parts of acc_t0_l0.bin are
    not zero, so this layer exercises the key switch and the a-digit rows r < ell of the RGSW key, which
    layer 0 does not; key_aut, however, only through the gadget digits of Aut(in2) - in1 in the 2 NCMUX
    accumulators, so a change of key_aut that moves the key-switch outputs by much less than
    Q / 2^(ell Bg) summed over their 4N coefficients is usually absorbed by the rounding (module
    docstring, Limits).  There is no dump file of this
    layer: it is compared with its hashes.txt line (the digest of the whole block).  Kronecker
    cross-check on j = 0, 1 (NCMUX) and j = 2, in_N - 1 (CMUX)."""
    name = "11b layer t=0 layer=1"
    if not layer1_runs(dp):
        rep("SKIP", "recompute", name, "r_prec = %d, in_N = %d: monomial_mul(0) has no CMUX layer 1 over two or more "
            "accumulators" % (dp.r_prec, dp.in_N))
        rep.cover("none", "CMUX layer 1 of monomial_mul(0) (none: r_prec = %d)" % dp.r_prec)
        return
    t0 = time.time()
    n, in_n, power = dp.N, dp.in_N, 2
    src = dp.acc("acc_t0_l0.bin")
    hasher = hashlib.shake_256()
    out = run_layer(src, power, dp.fast_cmux(0, 1), dp.fast_aut(), dp.block, hasher)
    t_fast = time.time() - t0
    mine = hasher.hexdigest(32)
    line = dp.hash_of("acc_layer", 0, 1)
    ok_h = line is not None and line["digest"] == mine and line["words"] == in_n * 2 * n
    a_nz = a_parts_nonzero(src, in_n)
    ncmux_in = [in_n - power + j for j in range(power)]
    a_nz_ks = sum(1 for j in ncmux_in if np.any(np.asarray(src[j, 0, :]) != 0))
    t1 = time.time()
    js = sorted({j for j in (0, 1, 2, in_n - 1) if 0 <= j < in_n})
    kc = KronRgsw(dp.key_coeff("key_brk.bin", (0, 1)), dp.ell, dp.bg)
    ka = KronAut(dp.key_coeff("key_aut.bin", None), dp.ks_ell, dp.ks_bg, dp.gen)
    ko = kron_layer_rows(dp, src, 1, js, kc, ka)
    kd = DiffCount()
    for j in js:
        kd.add(ko[j][None], out[j][None], j)
    t_kron = time.time() - t1
    ok = ok_h and kd.n == 0
    if a_nz and a_nz_ks:
        exercised = ("the a-digit rows r < ell = %d of key_brk[0][1] and the key switch with key_aut are exercised, "
                     "key_aut only through the gadget digits of Aut(in2) - in1 in the %d NCMUX accumulators (a change "
                     "that moves the key-switch outputs by much less than Q / 2^(ell Bg) = %s summed over their %d "
                     "coefficients is usually absorbed by the rounding; check 22 pins key_aut bit for bit when the "
                     "seed is known)" % (dp.ell, power, digit_step(dp), power * 2 * n))
        cov = ("non-zero a-parts: all rows of key_brk[0][1] exercised, and the key switch with key_aut, but key_aut "
               "only through the gadget digits of Aut(in2) - in1 in the %d NCMUX accumulators (changes that move the "
               "key-switch outputs by much less than Q / 2^(ell Bg) = %s summed over their %d coefficients are "
               "usually absorbed by the rounding)" % (power, digit_step(dp), power * 2 * n))
    elif a_nz:
        exercised = ("the a-digit rows r < ell = %d of key_brk[0][1] are exercised, the key switch with key_aut is not "
                     "(its inputs have zero a-parts)" % dp.ell)
        cov = "the a-digit rows of key_brk[0][1] exercised, key_aut not (zero a-parts in the NCMUX inputs)"
    else:
        exercised = "neither the key switch with key_aut nor the a-digit rows of key_brk[0][1] are exercised"
        cov = "zero a-parts: key_aut and the a-digit rows not exercised"
    detail = ("all %d accumulators of CMUX layer 1 recomputed from the dumped acc_t0_l0.bin with the uint64 NTT "
              "(power 2, key_brk[0][1]; NCMUX for j = 0, 1: automorphism X -> X^%d of in[%s] with key switch "
              "(key_aut), then CMUX; CMUX with in[j-2] for j >= 2): SHAKE256 of the recomputed array = hashes.txt "
              "call=0 acc_layer t=0 layer=1 %s (%s); the a-parts of acc_t0_l0.bin are non-zero in %d of %d "
              "accumulators (%d of the %d NCMUX key switch inputs), so %s; the Kronecker products (coefficient "
              "domain, no NTT) give the same words on j = %s (%s)"
              % (in_n, dp.gen, ", ".join(str(j) for j in ncmux_in), mine[:16], fmt_s(t_fast), a_nz, in_n, a_nz_ks,
                 power, exercised, ", ".join(str(j) for j in js), fmt_s(t_kron)))
    if not ok:
        detail = ("recomputed from acc_t0_l0.bin: hash %s, hashes.txt call=0 acc_layer t=0 layer=1 %s%s (no dump file "
                  "of this layer: the digest covers every word); Kronecker vs uint64 NTT on j = %s: %s"
                  % (mine[:16], short(line_digest(line)),
                     "" if line is None or line["words"] == in_n * 2 * n else " with words = %d" % line["words"],
                     ", ".join(str(j) for j in js),
                     "%d words differ (first [j][part][k] = %s)" % (kd.n, kd.first) if kd.n else
                     "equal (both use the dumped keys and acc_t0_l0.bin)"))
    rep.check(ok, "recompute", name, detail)
    rep.cover("exact", "call 0 acc_layer t=0 layer=1 digest from acc_t0_l0.bin (uint64 NTT on all accumulators, "
                       "Kronecker on j = %s; %s)" % (", ".join(str(j) for j in js), cov))


def check_deep(dp, rep):
    """--deep: all r_prec CMUX layers of monomial_mul(0) from acc_tv.bin (Section 5: p[0] = acc, p[1] =
    ping-pong; layer i writes p[(i+1) & 1] from p[i & 1]; odd r_prec: the result is copied back to acc)."""
    if not dp.deep:
        if dp.r_prec > 2:
            text = ("layers 2..%d of monomial_mul(0) are recomputed only with --deep (layer 0: check 11, layer 1: "
                    "check 11b)" % (dp.r_prec - 1))
        elif dp.r_prec == 2:
            text = "--deep only (r_prec = 2: checks 11 and 11b already recompute every layer of monomial_mul(0))"
        else:
            text = ("--deep only (r_prec = %d: check 11 already recomputes the only layer of monomial_mul(0))"
                    % dp.r_prec)
        rep("SKIP", "recompute", "12 deep monomial_mul(0)", text)
        return
    t0 = time.time()
    in_n = dp.in_N
    aut = dp.fast_aut()
    prev = dp.acc("acc_tv.bin")
    bad, done = [], []
    kc_aut = KronAut(dp.key_coeff("key_aut.bin", None), dp.ks_ell, dp.ks_bg, dp.gen)
    nk = 0
    for i in range(dp.r_prec):
        power = 1 << i
        if i == 0 and "layer0" in dp._cache:
            out = dp._cache.pop("layer0")
            hasher = hashlib.shake_256()
            for j0 in range(0, in_n, 256):
                hasher.update(out[j0:j0 + 256].astype("<u8", copy=False).tobytes())
        else:
            hasher = hashlib.shake_256()
            out = run_layer(prev, power, dp.fast_cmux(0, i), aut, dp.block, hasher)
        mine = hasher.hexdigest(32)
        line = dp.hash_of("acc_layer", 0, i)
        if line is None or line["digest"] != mine:
            bad.append("layer %d: recomputed %s, hashes.txt %s" % (i, mine[:16], short(line_digest(line))))
        # Kronecker cross-check of this layer on a few accumulators (NCMUX and CMUX, both ends)
        js = kron_sample(dp, 6, 100 + i, (0, power - 1, power % in_n, in_n - 1))
        kc = KronRgsw(dp.key_coeff("key_brk.bin", (0, i)), dp.ell, dp.bg)
        ko = kron_layer_rows(dp, prev, i, js, kc, kc_aut)
        for j in js:
            nk += 1
            if not np.array_equal(ko[j], out[j]):
                bad.append("layer %d, j = %d: Kronecker != uint64 NTT" % (i, j))
        done.append("%d:%s" % (i, mine[:8]))
        prev = out
    mono = dp.acc("acc_t0_mono.bin")
    dc = DiffCount()
    for j0 in range(0, in_n, 256):
        dc.add(prev[j0:j0 + 256], mono[j0:j0 + 256], j0)
    if dc.n:
        bad.append("result vs acc_t0_mono.bin: %d words differ (first [j][part][k] = %s)" % (dc.n, dc.first))
    copy_back = ("r_prec = %d is odd: the result written to the ping-pong block p[1] is copied back to acc"
                 % dp.r_prec if dp.r_prec & 1 else "r_prec = %d is even: the result is in acc = p[0]" % dp.r_prec)
    detail = ("all %d CMUX layers of monomial_mul(0) recomputed from acc_tv.bin with the uint64 NTT (layer i: "
              "power 2^i, key_brk[0][i], NCMUX for j < 2^i, p[in] = p[i & 1] -> p[out] = p[(i+1) & 1]); every "
              "layer's SHAKE256 = its hashes.txt call=0 acc_layer t=0 layer=i line (%s); %s, and the result equals "
              "acc_t0_mono.bin word for word; Kronecker = uint64 NTT on %d (layer, accumulator) pairs (%s)"
              % (dp.r_prec, " ".join(done), copy_back, nk, fmt_s(time.time() - t0)))
    rep.check(not bad, "recompute", "12 deep monomial_mul(0)", "; ".join(bad[:6]) if bad else detail)
    rep.cover("exact", "call 0 acc_layer t=0 layer=0..%d and acc_t0_mono.bin (--deep)" % (dp.r_prec - 1))


def check_mono_digest(dp, rep):
    line = dp.hash_of("acc_layer", 0, dp.r_prec - 1)
    fh = dp.file_digest("acc_t0_mono.bin")
    ok = line is not None and line["digest"] == fh
    rep.check(ok, "consistency", "13 acc_t0_mono digest",
              "SHAKE256(acc_t0_mono.bin) %s = hashes.txt call=0 acc_layer t=0 layer=%d (the last layer of "
              "monomial_mul(0))" % (fh[:16], dp.r_prec - 1) if ok else
              "SHAKE256(acc_t0_mono.bin) %s, hashes.txt call=0 acc_layer t=0 layer=%d %s"
              % (fh[:16], dp.r_prec - 1, short(line_digest(line))))
    if not dp.deep:
        rep.cover("consistency", "acc_t0_mono.bin: digest = acc_layer t=0 layer=%d line (%s)" % (
            dp.r_prec - 1, "layers 2..%d of monomial_mul(0) not recomputed; run --deep" % (dp.r_prec - 1)
            if dp.r_prec > 2 else "that layer is recomputed by check %s" % ("11b" if dp.r_prec == 2 else "11")))


def check_sub_a0(dp, rep):
    """sub_a(0) from acc_t0_mono.bin (Section 5): p = acc[i] X^rot_a[i]; ternary:
    p + sign[0] (.) (p X^(-2 rot_a[i] mod 2N) - p)."""
    t0 = time.time()
    n, in_n = dp.N, dp.in_N
    mono = dp.acc("acc_t0_mono.bin")
    want = dp.acc("acc_t0_suba.bin")
    _, ra = recompute_rot(dp)
    ra = ra.astype(np.int64)
    eng = dp.fast_sign(0) if dp.ternary else None
    hasher = hashlib.shake_256()
    dc = DiffCount()
    blk = dp.block if dp.ternary else 256
    for j0 in range(0, in_n, blk):
        j1 = min(in_n, j0 + blk)
        p = mono_mul(np.asarray(mono[j0:j1]), ra[j0:j1])
        if eng is not None:
            d = submod(mono_mul(p, (-2 * ra[j0:j1]) % (2 * n)), p)
            p = addmod(p, eng.ext(d))
        hasher.update(p.astype("<u8", copy=False).tobytes())
        dc.add(p, want[j0:j1], j0)
    mine = hasher.hexdigest(32)
    t_fast = time.time() - t0
    line = dp.hash_of("acc_sub_a", 0, 0)
    ok_h = line is not None and line["digest"] == mine
    # independent cross-check on a sample: schoolbook monomial products (and Kronecker external product)
    t1 = time.time()
    ns = (16 if dp.quick else 64) if dp.ternary else 8
    js = kron_sample(dp, ns, 9, (0, in_n - 1))
    kr = KronRgsw(dp.key_coeff("key_sign.bin", 0), dp.ell, dp.bg) if dp.ternary else None
    kd = DiffCount()
    for j in js:
        e = int(ra[j]) % (2 * n)
        x = [0] * n
        x[e % n] = 1 if e < n else Q - 1
        p = np.array([schoolbook_negacyclic(x, mono[j][part]) for part in (0, 1)], dtype=U64)
        if kr is not None:
            e2 = (-2 * e) % (2 * n)
            y = [0] * n
            y[e2 % n] = 1 if e2 < n else Q - 1
            d = np.array([schoolbook_negacyclic(y, p[part]) for part in (0, 1)], dtype=U64)
            p = add_q(p, kr.ext(sub_q(d, p)))
        kd.add(p[None], want[j][None], j)
    t_ind = time.time() - t1
    ok = dc.n == 0 and ok_h and kd.n == 0
    how = ("p = acc[i] X^rot_a[i], then p + sign[0] (.) (p X^(-2 rot_a[i] mod 2N) - p) with key_sign[0] and the "
           "uint64 NTT external product" if dp.ternary else "p = acc[i] X^rot_a[i] (binary key: no external product)")
    detail = ("sub_a(0) recomputed from acc_t0_mono.bin and rot_a for all %d accumulators (%s) equals acc_t0_suba.bin, "
              "and SHAKE256 of the recomputed array = hashes.txt call=0 acc_sub_a t=0 %s (%s); %d accumulators "
              "recomputed independently (schoolbook monomial products%s) give the same words (%s)"
              % (in_n, how, mine[:16], fmt_s(t_fast), len(js),
                 ", Kronecker external product" if dp.ternary else "", fmt_s(t_ind)))
    if not ok:
        detail = ("vs acc_t0_suba.bin: %d words differ (first [j][part][k] = %s); recomputed hash %s, hashes.txt %s; "
                  "independent recomputation on %d accumulators: %d words differ (first %s)"
                  % (dc.n, dc.first, mine[:16], short(line_digest(line)), len(js), kd.n, kd.first))
    rep.check(ok, "recompute", "14 sub_a(0)", detail)
    rep.cover("exact", "call 0 acc_sub_a t=0 from acc_t0_mono.bin (acc_t0_suba.bin and digest)")


# --------------------------------------------------------------------------
# The whole blind rotation by decryption (Section 5, "Result")
# --------------------------------------------------------------------------
def rotation_exponents(dp):
    """E_j = rot_b[j] - sum_t s_t ra(j - c_t) mod 2N, ra(k) = rot_a[k] (k >= 0), -rot_a[k + in_N] (k < 0)."""
    rb, ra = recompute_rot(dp)
    c, _, _ = dp.gaps_signs()
    sk = dp.sk_in()
    in_n, two_n = dp.in_N, 2 * dp.N
    jj = np.arange(in_n, dtype=np.int64)
    ra = ra.astype(np.int64)
    e = rb.astype(np.int64)
    for ct in c:
        k = jj - ct
        rk = np.where(k >= 0, 1, -1) * ra[k % in_n]
        e = e - int(sk[ct]) * rk
    return e % two_n


def check_semantics(dp, rep):
    t0 = time.time()
    n, in_n, bp = dp.N, dp.in_N, dp.b_prec
    F = dp.fntt()
    s = dp.sk_out_signed()
    s_q = dp.sk_out_q()
    S = shoup(F.forward(s_q))
    tvq, _ = recompute_tv_zq(dp)
    tvp = submod(tvq[1], F.inverse(mulmod(F.forward(tvq[0]), *S)))      # phase of tv_zq under s
    tvp_k = sub_q(tvq[1], kron_mul_ternary(tvq[0], s))
    bad = []
    if not np.array_equal(tvp, tvp_k):
        bad.append("phase of tv_zq: uint64 NTT != Kronecker")
    E = rotation_exponents(dp)
    acc = dp.acc("acc_final.bin")
    maxe, maxe0, first_bad = 0, 0, None
    sum2, sum2_0 = 0.0, 0.0
    thr = -(-Q // (1 << (bp + 2)))  # FAIL if max |err| >= Q / 2^(b_prec + 2), i.e. |err| >= ceil(Q / 2^(b_prec+2))
    nbad = 0
    blk = dp.block
    kron_js = {0, in_n - 1}
    for j0 in range(0, in_n, blk):
        j1 = min(in_n, j0 + blk)
        a = np.asarray(acc[j0:j1])
        a_s = F.inverse(mulmod(F.forward(a[:, 0, :]), *S))
        ph = submod(a[:, 1, :], a_s)
        for j in kron_js:
            if j0 <= j < j1 and not np.array_equal(a_s[j - j0], kron_mul_ternary(a[j - j0, 0, :], s)):
                bad.append("a * s of accumulator %d: uint64 NTT != Kronecker" % j)
        expect = automorphism(mono_mul(np.broadcast_to(tvp, (j1 - j0, n)), E[j0:j1]), dp.gen)
        err = np.abs(centered(submod(ph, expect)))
        m = int(err.max())
        if m > maxe:
            maxe = m
        maxe0 = max(maxe0, int(err[:, 0].max()))
        ef = err.astype(np.float64)
        sum2 += float(np.sum(ef * ef))
        sum2_0 += float(np.sum(ef[:, 0] * ef[:, 0]))
        if m >= thr:
            over = err >= thr
            rows = np.nonzero(np.any(over, axis=1))[0]
            nbad += int(np.count_nonzero(over))
            if first_bad is None:
                r = int(rows[0])
                first_bad = (j0 + r, int(np.nonzero(over[r])[0][0]))
    var = sum2 / (in_n * n) / float(Q) ** 2
    var0 = sum2_0 / in_n / float(Q) ** 2
    ok_bound = maxe < thr
    if not ok_bound:
        bad.append("max |error| %s = 2^%.2f Q reaches Q / 2^(b_prec+2) = 2^-%d Q: %d coefficients, first "
                   "[j][k] = %s" % (log2s(maxe), math.log2(maxe / Q), bp + 2, nbad, first_bad))
    tv_a_zero = not np.any(tvq[0])
    detail = ("every accumulator of acc_final.bin decrypted with sk_out_zq.bin (phase b - a s, a s with the uint64 "
              "NTT, Kronecker on j = 0, %d) equals tau(phase(tv_zq) * X^E_j), tau: X -> X^%d, E_j = rot_b[j] - "
              "sum_t s_t ra(j - c_t) mod 2N from input_rlwe.bin and sk_in.bin (h = %d), up to noise: %d x %d "
              "coefficients, max |error| %s = 2^%.2f Q < Q / 2^(b_prec+2) = 2^-%d Q; variance (error / Q)^2 = 2^%.2f "
              "over all coefficients, 2^%.2f over coefficient 0 (the extracted LWE); tv_zq a part %s (%s)"
              % (in_n - 1, dp.gen, dp.h, in_n, n, log2s(maxe), math.log2(maxe / Q) if maxe else float("-inf"),
                 bp + 2, math.log2(var) if var else float("-inf"), math.log2(var0) if var0 else float("-inf"),
                 "zero" if tv_a_zero else "non-zero", fmt_s(time.time() - t0)))
    rep.check(not bad, "recompute", "15 blind rotation result", "; ".join(bad) if bad else detail)
    rep.cover("decrypt", "acc_final.bin: all %d accumulators x %d coefficients vs tau(tv_zq X^E_j) within "
                         "Q / 2^(b_prec+2) (functional check of all h+1 monomial_mul and h sub_a stages, not "
                         "bit-exact)" % (in_n, n))


# --------------------------------------------------------------------------
# Extraction, switch to 2^64, file digests, hashes.txt
# --------------------------------------------------------------------------
def check_extract(dp, rep):
    t0 = time.time()
    n, in_n = dp.N, dp.in_N
    acc = dp.acc("acc_final.bin")
    lz = dp.arr("lwe_zq.bin", (in_n, n + 1))
    lt = dp.arr("lwe_t64.bin", (in_n, n + 1))
    h_z, h_t = hashlib.shake_256(), hashlib.shake_256()
    dz = dt = 0
    noncanon = 0
    half_q = (Q - 1) // 2
    for i0 in range(0, in_n, 128):
        i1 = min(in_n, i0 + 128)
        blk = np.asarray(acc[i0:i1])
        noncanon += int(np.count_nonzero(blk >= QU))
        ext = np.empty((i1 - i0, n + 1), dtype=U64)
        ext[:, 0] = blk[:, 0, 0]                          # a'_0 = a_0
        ext[:, 1:n] = neg_q(blk[:, 0, n - 1:0:-1])        # a'_j = -a_(N-j)
        ext[:, n] = blk[:, 1, 0]                          # b' = b_0
        h_z.update(ext.tobytes())
        dz += int(np.count_nonzero(ext != np.asarray(lz[i0:i1])))
        # zq_to_torus64 (spec Section 2): floor((x 2^64 + (Q-1)/2) / Q), from the recomputed lwe_zq
        t64 = np.array([((v << 64) + half_q) // Q for v in ext.ravel().tolist()], dtype=U64).reshape(ext.shape)
        h_t.update(t64.tobytes())
        dt += int(np.count_nonzero(t64 != np.asarray(lt[i0:i1])))
    res, ok_l = [], True
    for kind, mine in (("lwe_zq", h_z.hexdigest(32)), ("lwe_t64", h_t.hexdigest(32))):
        line = dp.hash_of(kind)
        good = line is not None and line["digest"] == mine
        ok_l = ok_l and good
        res.append("%s %s" % (kind, "= its line" if good else "HASH MISMATCH (%s vs %s)" % (
            mine[:16], short(line_digest(line)))))
    ok = dz == 0 and dt == 0 and ok_l and noncanon == 0
    detail = ("acc_final.bin canonical (< Q); SampleExtract(acc_final.bin, 0) (a'_0 = a_0, a'_j = -a_(N-j), b' = b_0) "
              "= lwe_zq.bin and floor((x 2^64 + (Q-1)/2) / Q) of it = lwe_t64.bin for all %d x %d words; SHAKE256 of "
              "the recomputed arrays: %s (%s)" % (in_n, n + 1, ", ".join(res), fmt_s(time.time() - t0)))
    if not ok:
        detail = ("lwe_zq: %d words differ; lwe_t64: %d words differ; %s; acc_final words >= Q: %d"
                  % (dz, dt, ", ".join(res), noncanon))
    rep.check(ok, "recompute", "16 extraction", detail)
    rep.cover("exact", "lwe_zq, lwe_t64 from acc_final.bin (files and digests)")


def check_file_digests(dp, rep):
    files = [("acc_tv.bin", ("acc_tv", 0, 0)), ("acc_t0_l0.bin", ("acc_layer", 0, 0)),
             ("acc_t0_suba.bin", ("acc_sub_a", 0, 0)), ("acc_final.bin", ("acc_final", 0, 0)),
             ("lwe_zq.bin", ("lwe_zq", 0, 0)), ("lwe_t64.bin", ("lwe_t64", 0, 0)),
             ("out_rlwe.bin", ("out_rlwe", 0, 0))]
    bad, good = [], []
    for fname, (kind, t, layer) in files:
        line = dp.hash_of(kind, t, layer)
        fh = dp.file_digest(fname)
        if line is None or line["digest"] != fh:
            bad.append("%s %s != call=0 %s line %s" % (fname, fh[:16], kind, short(line_digest(line))))
        else:
            good.append(fname)
    last = dp.hash_of("acc_layer", dp.h, dp.r_prec - 1)
    fin = dp.hash_of("acc_final")
    if last is None or fin is None or last["digest"] != fin["digest"]:
        bad.append("call=0 acc_final line %s != acc_layer t=%d layer=%d line %s" % (
            short(line_digest(fin)), dp.h, dp.r_prec - 1, short(line_digest(last))))
    rep.check(not bad, "consistency", "17 file digests",
              "; ".join(bad) if bad else "SHAKE256 of %s = their call=0 lines; acc_final line = acc_layer t=%d "
              "layer=%d line (the last layer of monomial_mul(h))" % (", ".join(good), dp.h, dp.r_prec - 1))
    rep.cover("consistency", "acc_final.bin = acc_final line = acc_layer t=%d layer=%d line (its words are checked by "
                      "decryption, not recomputed)" % (dp.h, dp.r_prec - 1))
    rep.cover("consistency", "out_rlwe.bin = call=0 out_rlwe line (the 2^64 packing and HW key switches that "
              "produce it are not recomputed: their keys are not dumped)")


def expected_sequence(dp):
    """Section 6: (kind, t, layer, words) of the checkpoints of one call, then the chain line."""
    big = dp.in_N * 2 * dp.N
    lwe = dp.in_N * (dp.N + 1)
    seq = [("acc_tv", 0, 0, big)]
    for t in range(dp.h):
        seq += [("acc_layer", t, i, big) for i in range(dp.r_prec)]
        seq.append(("acc_sub_a", t, 0, big))
    seq += [("acc_layer", dp.h, i, big) for i in range(dp.r_prec)]
    seq += [("acc_final", 0, 0, big), ("lwe_zq", 0, 0, lwe), ("lwe_t64", 0, 0, lwe), ("out_rlwe", 0, 0, 2 * dp.in_N)]
    seq.append(("chain", None, None, None))
    return seq


def fmt_entry(k):
    return "kind=%s" % k[0] if k[0] == "chain" else "kind=%s t=%d layer=%d words=%d" % k


def check_hash_file(dp, rep):
    if dp.hf is None:
        rep("FAIL", "consistency", "18 hashes.txt", "cannot read hashes.txt: %s" % dp.hf_error)
        return
    hf = dp.hf
    bad = []
    exp = expected_sequence(dp)
    calls = hf.calls()
    nums = [c for c, _ in calls]
    if dp.calls > 0 and len(calls) != dp.calls:
        bad.append("hashes.txt holds %d call(s), expected %d (%s)" % (
            len(calls), dp.calls, "default --calls 3: main.c test_sab / test_sab_tern and the toy harness chain "
            "reps = 3 bootstraps" if dp.calls_default else "--calls %d" % dp.calls))
    bad += ["line %d is malformed: %r" % (no, s) for no, s in hf.malformed]
    if hf.unterminated is not None and dp.calls > 0:
        bad.append("the last line %d lacks its final newline and does not parse: %r (set aside as a partial line; with "
                   "--calls %d%s the file must be complete)"
                   % (hf.unterminated + (dp.calls, " (default)" if dp.calls_default else "")))
    if not calls:
        bad.append("no checkpoint line")
    elif nums != list(range(len(nums))):
        bad.append("calls appear in the order %s; expected 0, 1, 2, ... each in one block" % nums[:10])
    chains = []
    for c, ents in calls:
        got = [(e["kind"], e["t"], e["layer"], e["words"]) for e in ents]
        if got != exp:
            k = next((i for i, (x, y) in enumerate(zip(got, exp)) if x != y), min(len(got), len(exp)))
            if k < len(got) and k < len(exp):
                bad.append("call=%d line %d: %s, expected %s" % (c, ents[k]["line"], fmt_entry(got[k]), fmt_entry(exp[k])))
            elif len(got) < len(exp):
                bad.append("call=%d has %d lines, expected %d (first missing: %s)" % (c, len(got), len(exp),
                                                                                    fmt_entry(exp[len(got)])))
            else:
                bad.append("call=%d line %d: extra line %s" % (c, ents[k]["line"], fmt_entry(got[k])))
        ch = bytes(32)
        chain_line = None
        for e in ents:
            if e["kind"] == "chain":
                chain_line = e
                break
            ch = hashlib.shake_256(ch + bytes.fromhex(e["digest"])).digest(32)
        if chain_line is None:
            bad.append("call=%d: no chain line" % c)
        elif chain_line["digest"] != ch.hex():
            bad.append("call=%d line %d: chain %s, recomputed from the call's digests %s"
                       % (c, chain_line["line"], chain_line["digest"][:16], ch.hex()[:16]))
        else:
            chains.append("%d:%s" % (c, ch.hex()[:8]))
    note = ""
    if hf.unterminated is not None and dp.calls == 0:
        note = "; unterminated last line %d set aside (a writer still running?): %r" % hf.unterminated
    if hf.accepted_last is not None:
        note += ("; note: the last line (%d) lacks its final newline, but it is a complete, well-formed line and was "
                 "accepted" % hf.accepted_last)
    ncalls = "%d call%s" % (len(calls), "" if len(calls) == 1 else "s")
    if dp.calls == 0:
        count = "%s (count not checked: --calls 0)" % ncalls
    elif len(calls) == dp.calls:
        count = "%s (= --calls %d)" % (ncalls, dp.calls)
    else:
        count = "%s (--calls %d expects %d: FAIL)" % (ncalls, dp.calls, dp.calls)
    detail = ("%s, each %d lines in the order of section 6 for h = %d, r_prec = %d (acc_tv; for t < h: "
              "acc_layer t layer 0..%d, acc_sub_a t; acc_layer %d layer 0..%d; acc_final, lwe_zq, lwe_t64, out_rlwe; "
              "chain) with words = %d / %d / %d; every line well formed; chain of every call recomputed from its "
              "digests (c_0 = 0^32, c_(k+1) = SHAKE256-256(c_k || d_k)) = its chain line (%s)%s"
              % (count, len(exp), dp.h, dp.r_prec, dp.r_prec - 1, dp.h, dp.r_prec - 1, dp.in_N * 2 * dp.N,
                 dp.in_N * (dp.N + 1), 2 * dp.in_N, " ".join(chains), note))
    rep.check(not bad, "consistency", "18 hashes.txt", "; ".join(bad[:6]) + (" ..." if len(bad) > 6 else "") + note
              if bad else detail)
    rep.cover("consistency", "hashes.txt: %s; order, t, layer and words fields of every line of every call and the "
                      "chain of every call; the digests of acc_layer t >= 1, acc_sub_a t >= 1 (call 0) and of calls "
                      ">= 1 (except call=1 acc_tv) are not recomputed" % count)


# --------------------------------------------------------------------------
# Results over 2^64: the LUT, the LWE samples and out_rlwe.bin
# --------------------------------------------------------------------------
def lut_from_tv(dp):
    """Invert sab_LUT_packing: b[0] = int2torus(LUT[0]); b[N-i] = -int2torus(LUT[i / (N/size)]), i >= 1."""
    n, bp = dp.N, dp.b_prec
    shift = 64 - bp
    size = 1 << (bp - 1)
    step = n // size
    bad = []
    if step == 0:
        return None, ["2^(b_prec-1) = %d > N: sab_LUT_packing undefined" % size]
    tv = np.array(dp.arr("tv_torus64.bin", (2, n)))
    if np.any(tv[0] != 0):
        bad.append("test vector a part is not zero")
    lut = [None] * size
    b0 = int(tv[1][0])
    lut[0] = b0 >> shift
    if (lut[0] << shift) != b0:
        bad.append("tv b[0] is not int2torus(x, b_prec)")
    for i in range(1, n):
        k = i // step
        v = (-int(tv[1][n - i])) & MASK64
        if (v >> shift) << shift != v or (lut[k] is not None and v >> shift != lut[k]):
            bad.append("tv b[%d] inconsistent with sab_LUT_packing" % (n - i))
            break
        lut[k] = v >> shift
    return lut, bad


def phase64(a, b, sk):
    """b - a * s over 2^64 modulo X^n + 1 (MOSFHET trlwe_phase), for a sparse integer key s."""
    n = a.shape[0]
    a_s = np.zeros(n, dtype=U64)
    for c in np.nonzero(sk)[0]:
        c = int(c)
        r = np.empty(n, dtype=U64)
        r[c:] = a[:n - c]
        r[:c] = U64(0) - a[n - c:]
        v = int(sk[c])
        if v == 1:
            a_s = a_s + r
        elif v == -1:
            a_s = a_s - r
        else:
            a_s = a_s + r * U64(v & MASK64)
    return b - a_s


def phase64_spot(a, b, sk, i):
    n = a.shape[0]
    acc = 0
    for j in range(n):
        sj = int(sk[(i - j) % n]) * (1 if j <= i else -1)
        acc += int(a[j]) * sj
    return (int(b[i]) - acc) & MASK64


def input_messages(dp):
    """Decrypt input_rlwe.bin with sk_in.bin over 2^64: m_i = torus2int(phase_i, b_prec)."""
    if "m_in" not in dp._cache:
        inp = np.array(dp.arr("input_rlwe.bin", (2, dp.in_N)))
        sk = dp.sk_in()
        ph = phase64(inp[0], inp[1], sk)
        bad = []
        for i in (0, dp.in_N - 1):
            if phase64_spot(inp[0], inp[1], sk, i) != int(ph[i]):
                bad.append("input phase spot check failed")
        shift = 64 - dp.b_prec
        m = (ph + U64(1 << (shift - 1))) >> U64(shift)
        noise = (ph - (m << U64(shift))).view(np.int64)
        dp._cache["m_in"] = (m, noise, bad)
    return dp._cache["m_in"]


def input_validity(dp):
    """Whether input_rlwe.bin is what main.c makes: a fresh encryption of messages m_i in [0, 2^(b_prec-1))
    with small noise (|noise| < 2^(62 - b_prec)).  Returns (m_in, valid, n_pad, max_in, problems): n_pad
    messages >= 2^(b_prec-1), max_in the largest |noise|.  Checks 19 and 20 compare with LUT[m_i] only
    when valid."""
    m_in, noise_in, bad = input_messages(dp)
    size = 1 << (dp.b_prec - 1)
    max_in = int(np.max(np.abs(noise_in)))
    n_pad = int(np.count_nonzero(m_in >= U64(size)))
    valid = n_pad == 0 and max_in < (1 << (62 - dp.b_prec))
    return m_in, valid, n_pad, max_in, list(bad)


def selected_entries(dp):
    """torus2int(coefficient 0 of tv X^E_j, b_prec) for every j: the LUT entry selected by the blind rotation
    exponent E_j (Section 5, "Result"; tau keeps coefficient 0)."""
    if "want_e" not in dp._cache:
        n, shift = dp.N, 64 - dp.b_prec
        tv = np.array(dp.arr("tv_torus64.bin", (2, n)))
        u = (-rotation_exponents(dp)) % (2 * n)
        c0 = np.where(u < n, tv[1][u % n], U64(0) - tv[1][u % n])          # coefficient 0 of tv.b X^E_j
        dp._cache["want_e"] = (c0 + U64(1 << (shift - 1))) >> U64(shift)
    return dp._cache["want_e"]


def check_e2e(dp, rep):
    """lwe_t64.bin decrypted with the extracted output key (trlwe_extract_tlwe_key, tlwe_phase) over 2^64.
    Expected: coefficient 0 of tau(tv X^E_j), i.e. of tv X^E_j (tau keeps coefficient 0), decoded with
    torus2int(., b_prec): the LUT entry selected by the blind rotation itself.  When the input is a fresh
    encryption of m_i in [0, 2^(b_prec-1)) (as in main.c), that is LUT[m_i], which is compared too."""
    t0 = time.time()
    n, in_n, bp = dp.N, dp.in_N, dp.b_prec
    shift = 64 - bp
    size = 1 << (bp - 1)
    lut, bad = lut_from_tv(dp)
    if lut is None:
        rep("FAIL", "recompute", "19 lwe_t64 decrypt", "; ".join(bad))
        return
    m_in, valid, n_pad, max_in, b2 = input_validity(dp)
    bad += b2
    if not valid and dp.param_name is not None:
        bad.append("input_rlwe.bin is not a fresh encryption of messages in [0, 2^(b_prec-1)) as main.c makes for "
                   "%s: %d messages >= 2^(b_prec-1), max |noise| %s" % (dp.param_name, n_pad, log2s(max_in)))
    want_e = selected_entries(dp)
    lut_arr = np.array([x if x is not None else 0 for x in lut], dtype=U64)
    want_l = lut_arr[m_in.astype(np.int64) % size]
    s = dp.sk_out_signed()
    pos, neg = np.nonzero(s == 1)[0], np.nonzero(s == -1)[0]
    lt = dp.arr("lwe_t64.bin", (in_n, n + 1))
    fail_e, fail_l, worst, first_e, first_l = 0, 0, 0, None, None
    for i0 in range(0, in_n, 512):
        i1 = min(in_n, i0 + 512)
        blk = np.asarray(lt[i0:i1])
        sa = blk[:, pos].sum(axis=1, dtype=U64) - blk[:, neg].sum(axis=1, dtype=U64)
        ph = blk[:, n] - sa
        if i0 == 0:   # spot check with Python integers (tlwe_phase)
            row = blk[0].tolist()
            if (row[n] - sum(int(x) * int(y) for x, y in zip(row[:n], s))) & MASK64 != int(ph[0]):
                bad.append("output phase spot check failed")
        dec = (ph + U64(1 << (shift - 1))) >> U64(shift)
        we = want_e[i0:i1]
        wrong = np.nonzero(dec != we)[0]
        if wrong.size:
            fail_e += int(wrong.size)
            if first_e is None:
                first_e = (i0 + int(wrong[0]), int(dec[wrong[0]]), int(we[wrong[0]]))
        noise = (ph - (we << U64(shift))).view(np.int64)
        worst = max(worst, int(np.max(np.abs(noise))))
        if valid:
            wl = want_l[i0:i1]
            wrong = np.nonzero(dec != wl)[0]
            if wrong.size:
                fail_l += int(wrong.size)
                if first_l is None:
                    first_l = (i0 + int(wrong[0]), int(dec[wrong[0]]), int(wl[wrong[0]]))
    if fail_e:
        bad.append("%d of %d samples do not decode to the LUT entry selected by E_j (first: i=%d got %d expected %d)"
                   % ((fail_e, in_n) + first_e))
    if fail_l:
        bad.append("%d of %d samples do not decode to LUT[m_i] (first: i=%d got %d expected %d)"
                   % ((fail_l, in_n) + first_l))
    cnt = np.bincount(m_in.astype(np.int64), minlength=2 * size)
    hist = cnt.tolist() if size <= 8 else "min %d max %d over [0, %d) (every message occurs: %s)" % (
        int(cnt[:size].min()), int(cnt[:size].max()), size, bool(np.all(cnt[:size] > 0)))
    if valid:
        inp = ("the input is a fresh encryption of m_i in [0, %d) (max |noise| %s < 2^%d, counts per message %s), so "
               "they also equal LUT[m_i]" % (size, log2s(max_in), 62 - bp, hist))
    else:
        inp = ("the input is not an encryption of messages in [0, 2^(b_prec-1)) with small noise (%d torus2int "
               "values >= %d, max |noise| %s >= 2^%d: random phases, no main.c parameter set), so LUT[m_i] is not "
               "compared" % (n_pad, size, log2s(max_in), 62 - bp))
    detail = ("LUT recovered from tv_torus64.bin (sab_LUT_packing, %d entries, b_prec = %d): %s; all %d LWE samples of "
              "lwe_t64.bin decrypt with the extracted output key to torus2int(coefficient 0 of tv X^E_j, b_prec), "
              "the entry selected by the blind rotation exponent E_j; %s; max |output noise| %s of 2^64 (decision "
              "margin 2^%d) (%s)" % (size, bp, lut, in_n, inp, log2s(worst), 63 - bp, fmt_s(time.time() - t0)))
    rep.check(not bad, "recompute", "19 lwe_t64 decrypt", "; ".join(bad) if bad else detail)
    rep.cover("decrypt", "lwe_t64.bin: all %d samples decrypt to the LUT entry selected by E_j%s under the extracted "
                         "output key" % (in_n, " (= LUT[m_i])" if valid else ""))


def check_out_rlwe(dp, rep):
    """out_rlwe.bin decrypted with sk_in.bin over 2^64 as the final test of main.c test_sab / test_sab_tern:
    torus2int(phase_i, msg_prec) == LUT[m_i] (one bootstrap: LUT applied once).  With the gate of check 19:
    when input_rlwe.bin is not a valid main.c encryption, LUT[m_i] is not compared; the expected value is
    then the LUT entry selected by E_i (coefficient i of out_rlwe packs LWE sample i)."""
    if dp.N < 1024 or dp.in_N < 1024:
        rep("SKIP", "recompute", "20 out_rlwe decrypt",
            "toy ring sizes (N = %d, in_N = %d < 1024): MOSFHET keeps one FFT processor per N >> 10, so sizes "
            "below 1024 share one and the packing / HW key switch output is wrong in both builds (NTT_BACKEND.md "
            "section 10); out_rlwe.bin of this dump is not a correct bootstrap output" % (dp.N, dp.in_N))
        rep.cover("none", "out_rlwe.bin decryption (toy ring sizes, NTT_BACKEND.md section 10)")
        return
    t0 = time.time()
    in_n, bp = dp.in_N, dp.b_prec
    shift = 64 - bp
    size = 1 << (bp - 1)
    lut, bad = lut_from_tv(dp)
    if lut is None:
        rep("FAIL", "recompute", "20 out_rlwe decrypt", "; ".join(bad))
        return
    m_in, valid, n_pad, max_in, b2 = input_validity(dp)
    bad += b2
    out = np.array(dp.arr("out_rlwe.bin", (2, in_n)))
    sk = dp.sk_in()
    ph = phase64(out[0], out[1], sk)
    for i in (0, in_n - 1):
        if phase64_spot(out[0], out[1], sk, i) != int(ph[i]):
            bad.append("out_rlwe phase spot check failed")
    dec = (ph + U64(1 << (shift - 1))) >> U64(shift)             # torus2int(phase, msg_prec)
    if valid:
        lut_arr = np.array([x if x is not None else 0 for x in lut], dtype=U64)
        want = lut_arr[m_in.astype(np.int64) % size]
        what = "LUT[m_i] for all %d coefficients, m_i from input_rlwe.bin" % in_n
        cov = "LUT[m_i]"
    else:
        want = selected_entries(dp)
        what = ("the LUT entry selected by E_i (as check 19) for all %d coefficients; LUT[m_i] is not compared: "
                "input_rlwe.bin is not a fresh encryption of messages in [0, 2^(b_prec-1)) with small noise (%d "
                "torus2int values >= %d, max |noise| %s)" % (in_n, n_pad, size, log2s(max_in)))
        cov = "the LUT entry selected by E_i (input not a main.c encryption: LUT[m_i] not compared)"
    wrong = np.nonzero(dec != want)[0]
    if wrong.size:
        i = int(wrong[0])
        bad.append("%d of %d coefficients decrypt wrongly (first: i=%d got %d expected %s = %d)"
                   % (wrong.size, in_n, i, int(dec[i]), "LUT[%d]" % int(m_in[i]) if valid else
                      "the entry selected by E_%d" % i, int(want[i])))
    noise = (ph - (want << U64(shift))).view(np.int64).astype(np.float64)
    worst = float(np.max(np.abs(noise)))
    var = float(np.mean(noise * noise)) / 2.0 ** 128
    detail = ("out_rlwe.bin decrypted with sk_in.bin over 2^64 (trlwe_phase, then torus2int(., b_prec = %d)) gives "
              "%s; noise: max |e| %s of 2^64 (decision margin 2^%d), variance (e / 2^64)^2 = 2^%.2f (%s)"
              % (bp, what, log2s(worst), 63 - bp, math.log2(var) if var else float("-inf"), fmt_s(time.time() - t0)))
    rep.check(not bad, "recompute", "20 out_rlwe decrypt", "; ".join(bad) if bad else detail)
    rep.cover("decrypt", "out_rlwe.bin: all %d coefficients decrypt to %s under sk_in.bin" % (in_n, cov))


def check_call1_acc_tv(dp, rep):
    """main.c chains the bootstraps: out_rlwe.bin (call 0 output) is the input of call 1, with the same tv.
    A missing call=1 acc_tv line FAILs when call 1 is expected (--calls >= 2) or present in hashes.txt (a
    call=1 line, or two or more calls with --calls 0); it is a SKIP only with --calls 0 or 1 and no call 1."""
    line = dp.hash_of("acc_tv", call=1)
    if line is None:
        blocks = dp.hf.calls() if dp.hf is not None else []
        has1 = any(c == 1 for c, _ in blocks)
        if dp.calls >= 2 or has1 or (dp.calls == 0 and len(blocks) >= 2):
            why = ("--calls %d expects call 1" % dp.calls if dp.calls >= 2 else
                   "hashes.txt has call=1 lines" if has1 else "hashes.txt holds %d calls" % len(blocks))
            rep("FAIL", "recompute", "21 call=1 acc_tv",
                "hashes.txt has no call=1 acc_tv line (%d call(s) in the file), but %s: the digest that ties "
                "out_rlwe.bin to the second bootstrap cannot be checked" % (len(blocks), why))
            rep.cover("none", "call=1 acc_tv (line missing: FAIL)")
            return
        rep("SKIP", "recompute", "21 call=1 acc_tv", "hashes.txt has no call 1 (%d call(s); --calls %d)"
            % (len(blocks), dp.calls))
        rep.cover("none", "call=1 acc_tv (no call 1 in hashes.txt, --calls %d)" % dp.calls)
        return
    n, in_n = dp.N, dp.in_N
    tvq, _ = recompute_tv_zq(dp)
    out = np.array(dp.arr("out_rlwe.bin", (2, in_n)))
    rb1 = rot_b_of(out[1], dp.b_prec, dp.L)
    hsh = hashlib.shake_256()
    for i0 in range(0, in_n, 256):
        i1 = min(in_n, i0 + 256)
        hsh.update(tv_acc_block(tvq, rb1, i0, i1, n).tobytes())
    mine = hsh.hexdigest(32)
    ok = line["digest"] == mine and line["words"] == in_n * 2 * n
    rep.check(ok, "recompute", "21 call=1 acc_tv",
              "tv_zq * X^rot_b'[i] with rot_b' from the b part of out_rlwe.bin (the input of call 1): SHAKE256 = "
              "hashes.txt call=1 acc_tv %s" % mine[:16] if ok else
              "recomputed from out_rlwe.bin %s, hashes.txt call=1 acc_tv %s" % (mine[:16], line["digest"][:16]))
    rep.cover("exact", "call=1 acc_tv digest, from out_rlwe.bin")


# --------------------------------------------------------------------------
# Key regeneration from the seed (Section 5, Keys)
# --------------------------------------------------------------------------
def check_key_regen(dp, rep):
    t0 = time.time()
    n, T = dp.N, dp.ntt()
    seed_s = dp.man["seed"]
    if seed_s == "random":
        rep("SKIP", "recompute", "22 key regen", "manifest seed = random: the key stream was seeded with 32 bytes of "
            "generate_rnd_seed (NTT_BACKEND.md section 5), which the dump does not hold")
        rep.cover("none", "key regeneration (seed = random)")
        return
    if not (re.fullmatch(r"\d+", seed_s) and int(seed_s) < 1 << 64):
        rep("FAIL", "recompute", "22 key regen", "manifest seed = %r is neither an integer < 2^64 nor 'random': "
            "the keys cannot be regenerated" % seed_s)
        return
    seed_n = int(seed_s)
    sigma = float.fromhex(dp.man["sigma"])
    dq = float(Q)
    seed = SEED_LABEL + seed_n.to_bytes(8, "little")
    s = dp.sk_out_signed()
    s_q = dp.sk_out_q()
    _, gaps, signs = dp.gaps_signs()
    g = gadget(dp.ell, dp.bg)
    gks = gadget(dp.ks_ell, dp.ks_bg)
    shapes = dp.key_shapes()
    brk = dp.arr("key_brk.bin", shapes["key_brk.bin"])
    sign = dp.arr("key_sign.bin", shapes["key_sign.bin"]) if dp.ternary else None
    aut = dp.arr("key_aut.bin", shapes["key_aut.bin"])
    t_last = dp.h if not dp.quick else 0       # quick: key_aut, key_brk[0][*], key_sign[0]
    nrows_total = (dp.ks_ell + (t_last + 1) * dp.r_prec * 2 * dp.ell +
                   (min(t_last + 1, dp.h) * 2 * dp.ell if dp.ternary else 0))
    ks = KeyStream(seed, nrows_total * 3 * n + 4096)
    bad = []
    counts = {"rows": 0, "words": 0, "diff": 0}

    def rlwe(msg_poly):
        """RLWE encryption under s: N uniform elements for a, then b_i = (a s)_i + noise_i + m_i."""
        a = ks.uniform(n)
        e = ks.gaussian(n, sigma, dq)
        return a, add_q(add_q(kron_mul_ternary(a, s), e), msg_poly)

    def compare(label, rows, dumped):
        got = T.forward_u64(np.array([[a, b] for a, b in rows], dtype=U64))
        d = got != np.asarray(dumped)
        counts["rows"] += len(rows)
        counts["words"] += d.size
        if d.any():
            counts["diff"] += int(np.count_nonzero(d))
            if len(bad) < 3:
                bad.append("%s: %d of %d words differ" % (label, int(np.count_nonzero(d)), d.size))

    def rgsw(msg):
        rows = []
        for r in range(2 * dp.ell):
            a, b = rlwe(np.zeros(n, dtype=U64))
            if msg:
                if r < dp.ell:
                    a[0] = (int(a[0]) + g[r]) % Q
                else:
                    b[0] = (int(b[0]) + g[r - dp.ell]) % Q
            rows.append((a, b))
        return rows

    s_gen = automorphism(s_q, dp.gen)
    rows = [rlwe(np.array([gks[j] * int(v) % Q for v in s_gen], dtype=U64)) for j in range(dp.ks_ell)]
    compare("key_aut", rows, aut)
    for t in range(min(t_last, dp.h) + 1):
        for b in range(dp.r_prec):
            compare("key_brk[%d][%d]" % (t, b), rgsw((gaps[t] >> b) & 1), brk[t, b])
        if dp.ternary and t < dp.h:
            compare("key_sign[%d]" % t, rgsw(signs[t]), sign[t])
    what = ("key_aut, key_brk[0][0..%d]%s (quick: t = 0 only)" % (dp.r_prec - 1, ", key_sign[0]" if dp.ternary else "")
            if dp.quick else "key_aut, all key_brk[0..%d][0..%d]%s" % (dp.h, dp.r_prec - 1,
                                                                      ", all key_sign[0..%d]" % (dp.h - 1)
                                                                      if dp.ternary else ""))
    detail = ("%s regenerated from SHAKE256(%r || le64(%d)) (uniform: word >> 2 < Q; Box-Muller u1 then u2, "
              "llround(z * %s * double(Q)); a then noise per row; aut, then brk[t][*]%s per t, then brk[h]): "
              "%d RLWE rows, %d words, all equal the dumped NTT-domain keys; %d stream words used, %d rejected (%s)"
              % (what, SEED_LABEL.decode(), seed_n, dp.man["sigma"], ", sign[t]" if dp.ternary else "",
                 counts["rows"], counts["words"], ks.pos, ks.rejected, fmt_s(time.time() - t0)))
    if bad:
        detail = "%s: %d of %d words differ: %s" % (what, counts["diff"], counts["words"], "; ".join(bad))
    rep.check(not bad, "recompute", "22 key regen", detail)
    rep.cover("exact", "%s regenerated from the seed" % what)
    if dp.quick and dp.h >= 1:
        rep.cover("none", "key_brk[1..%d][*]%s not regenerated from the seed (--quick)"
                  % (dp.h, ", key_sign[1..%d]" % (dp.h - 1) if dp.ternary and dp.h >= 2 else ""))


# --------------------------------------------------------------------------
# main
# --------------------------------------------------------------------------
# name and tag of every check, for the FAIL line of a check that raised an exception
CHECK_LABELS = {"constants": ("1 constants", "self-test"), "manifest": ("2 manifest", "recompute"),
                "sigma": ("3 sigma", "consistency"), "param": ("4 parameter set", "consistency"),
                "gadget": ("5 gadget", "self-test"), "ntt": ("6 ntt", "self-test"),
                "tv_zq": ("7 tv_zq", "recompute"), "rot": ("8 rot_b/rot_a", "recompute"),
                "keys_decrypt": ("9 keys decrypt", "recompute"), "acc_tv": ("10 acc_tv", "recompute"),
                "layer0": ("11 layer t=0 layer=0", "recompute"), "layer1": ("11b layer t=0 layer=1", "recompute"),
                "deep": ("12 deep monomial_mul(0)", "recompute"),
                "mono_digest": ("13 acc_t0_mono digest", "consistency"), "sub_a0": ("14 sub_a(0)", "recompute"),
                "semantics": ("15 blind rotation result", "recompute"), "extract": ("16 extraction", "recompute"),
                "file_digests": ("17 file digests", "consistency"), "hash_file": ("18 hashes.txt", "consistency"),
                "e2e": ("19 lwe_t64 decrypt", "recompute"), "out_rlwe": ("20 out_rlwe decrypt", "recompute"),
                "call1_acc_tv": ("21 call=1 acc_tv", "recompute"), "key_regen": ("22 key regen", "recompute")}

CHECKS = (check_constants, check_manifest, check_sigma, check_param, check_gadget, check_ntt, check_tv_zq, check_rot,
          check_keys_decrypt, check_acc_tv, check_layer0, check_layer1, check_deep, check_mono_digest, check_sub_a0,
          check_semantics, check_extract, check_file_digests, check_hash_file, check_e2e, check_out_rlwe,
          check_call1_acc_tv, check_key_regen)


def where_raised(exc):
    """'ntt_ref.py line L in f()' for the innermost frame of this file in the traceback of exc (plus the line
    of the check function that led there), followed by 'raised in FILE:LINE' when the exception was raised in
    another file (numpy, the standard library)."""
    frames = traceback.extract_tb(exc.__traceback__)
    if not frames:
        return "no traceback"
    here = os.path.realpath(__file__)
    own = [f for f in frames if os.path.realpath(f.filename) == here]
    parts = []
    if own:
        inner = own[-1]
        text = "ntt_ref.py line %d in %s()" % (inner.lineno, inner.name)
        chk = next((f for f in own if f.name.startswith("check_")), None)
        if chk is not None and chk is not inner:
            text += ", called from line %d in %s()" % (chk.lineno, chk.name)
        parts.append(text)
    if not own or frames[-1] is not own[-1]:
        parts.append("raised in %s:%d" % (frames[-1].filename, frames[-1].lineno))
    return "; ".join(parts)


def print_coverage(dp, rep):
    print("# coverage, recomputed bit for bit from the dump's inputs [recompute]: %s"
          % "; ".join(rep.cov["exact"]), flush=True)
    print("# coverage, recomputed by decryption against the mathematical result, within a noise bound "
          "(not bit-exact) [recompute]: %s" % "; ".join(rep.cov["decrypt"]), flush=True)
    print("# coverage, only compared with other dump data or fixed values (digests, hashes.txt structure, spec, "
          "main.c), values not recomputed [consistency]: %s" % "; ".join(rep.cov["consistency"]), flush=True)
    none = ["%s: not checked (exception)" % e for e in rep.cov["exception"]] + list(rep.cov["none"])
    none.append("the words of monomial_mul(t) and sub_a(t) for t >= 1 (only their digests enter the chain; "
                "acc_final.bin checks them functionally)")
    if not dp.deep and dp.r_prec > 2:
        none.append("CMUX layers 2..%d of monomial_mul(0) (layers 0 and 1: checks 11 and 11b; --deep recomputes "
                    "them all)" % (dp.r_prec - 1))
    if dp._cache.get("acc_tv_a_nonzero", 0) == 0:
        none.append("the a-digit rows r < ell of key_brk[0][0] in a CMUX (layer 0 has zero a-parts, so its a-digits "
                    "are 0; the key itself is checked by decryption (9) and, when the seed is known, by regeneration "
                    "(22))")
    # key_aut reaches a recomputed CMUX output only through the gadget digits of Aut(in2) - in1 (NCMUX)
    where = []
    if dp._cache.get("acc_tv_a_nonzero", 0) > 0:
        where.append("1 in layer 0, check 11")
    if layer1_runs(dp):
        where.append("2 in layer 1, check 11b")
    if dp.deep and dp.r_prec > 2:
        where.append("2^i in layer i = 2..%d, check 12" % (dp.r_prec - 1))
    pin = ("key_aut is pinned bit for bit only by check 22 (when the seed is known%s), and check 9 bounds its noise"
           % ("" if dp.man.get("seed") != "random" else "; SKIPped here: seed = random"))
    if where:
        none.append("small changes of key_aut: it enters the recomputed layers only through the gadget digits of "
                    "Aut(in2) - in1 in the NCMUX accumulators (%s), so changes that move the key-switch outputs by "
                    "much less than Q / 2^(ell Bg) = %s summed over the coefficients of those accumulators are "
                    "usually invisible there; %s" % ("; ".join(where), digit_step(dp), pin))
    else:
        none.append("key_aut in a CMUX (no recomputed layer gives it non-zero digits); %s" % pin)
    none.append("the 2^64 packing and HW-reducing key switches themselves (keys not dumped): out_rlwe digests and "
                "chain values are self-consistency only")
    print("# coverage, not recomputed by this run: %s" % "; ".join(none), flush=True)


def main(argv=None):
    ap = argparse.ArgumentParser(description="Independent Python checker of an NTT backend dump directory")
    ap.add_argument("dump_dir")
    g = ap.add_mutually_exclusive_group()
    g.add_argument("--quick", action="store_true", help="sample the Kronecker cross-checks and the key regeneration")
    g.add_argument("--deep", action="store_true", help="also recompute all r_prec layers of monomial_mul(0)")
    ap.add_argument("--param", default="auto", choices=("auto", "SET_2_3_2048", "SET_6_7_8192", "none"),
                    help="parameter set of the original main.c the dump must match (default auto)")
    ap.add_argument("--calls", type=int, default=None, metavar="N",
                    help="number of bootstrap calls hashes.txt must hold (default 3: main.c and the toy harness "
                         "chain reps = 3 bootstraps; 0 = do not check the count)")
    args = ap.parse_args(argv)
    calls_default = args.calls is None
    calls = 3 if calls_default else args.calls
    if calls < 0:
        ap.error("--calls must be >= 0")
    mode = "quick" if args.quick else "deep" if args.deep else "full"
    t0 = time.time()
    rep = Report()
    try:
        dp = Dump(args.dump_dir, mode)
    except Exception as exc:  # noqa: BLE001
        rep("FAIL", "consistency", "0 load", "cannot read %s: %s (%s)" % (args.dump_dir, exc, where_raised(exc)))
        print("# coverage, not recomputed by this run: everything (the dump directory could not be loaded)", flush=True)
        print("# summary: 0 PASS, 1 FAIL, 0 SKIP, wall %.1f s" % (time.time() - t0), flush=True)
        return 1
    dp.calls = calls
    dp.calls_default = calls_default
    print("# ntt_ref.py %s mode=%s param=%s calls=%d N=%d in_N=%d h=%d r_prec=%d b_prec=%d %s ell=%d Bg=%d "
          "aut_ks_ell=%d aut_ks_Bg=%d" % (args.dump_dir, mode, args.param, calls, dp.N, dp.in_N, dp.h, dp.r_prec,
                                          dp.b_prec, "ternary" if dp.ternary else "binary", dp.ell, dp.bg, dp.ks_ell,
                                          dp.ks_bg), flush=True)
    for chk in CHECKS:
        try:
            if chk is check_param:
                chk(dp, rep, args.param)
            else:
                chk(dp, rep)
        except Exception as exc:  # noqa: BLE001
            label, tag = CHECK_LABELS[chk.__name__.replace("check_", "")]
            rep("FAIL", tag, label, "exception %s: %s (%s)" % (type(exc).__name__, exc, where_raised(exc)))
            rep.cover("exception", "%s (%s)" % (label, type(exc).__name__))
    print_coverage(dp, rep)
    print("# summary: %d PASS, %d FAIL, %d SKIP, wall %.1f s" % (rep.n["PASS"], rep.n["FAIL"], rep.n["SKIP"],
                                                               time.time() - t0), flush=True)
    return 1 if rep.n["FAIL"] else 0


if __name__ == "__main__":
    sys.exit(main())
