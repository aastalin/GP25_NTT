#!/usr/bin/env python3
"""Compare the MEASURE_NOISE output of the FFT build and of the NTT build.

SPDX-License-Identifier: Apache-2.0

Usage (same SEED for both builds, so both use the same keys and inputs):

    make -B NOISE=1 SEED=1 PARAM=SET_2_3_2048 && ./main > fft.log
    make -B BACKEND=NTT NOISE=1 SEED=1 PARAM=SET_2_3_2048 && ./main > ntt.log
    python3 scripts/ntt_noise_compare.py fft.log ntt.log

Each value is the log2 of the mean over the bootstrap calls of the variance
that MEASURE_NOISE prints (distance to the nearest multiple of 2^(64-b_prec),
relative to 2^64); sigma is its square root. "After bootstrapping (LWE noise)"
is the output of the part that BACKEND=NTT replaces; packing and the
HW-reducing key switch are the original code in both builds.
"""
import math
import re
import sys


def parse(path):
    calls, cur = [], None
    with open(path, encoding='utf-8', errors='replace') as f:
        for line in f:
            m = re.search(r'Sigma\^2: 2\^(-?[0-9.]+)', line)
            if not m or line.startswith('[hash]'):
                continue
            v = float(m.group(1))
            if line.startswith('Bootstrapping input'):
                cur = {'input': v, 'mul': []}
                calls.append(cur)
            elif cur is None:
                continue
            elif line.startswith('Sparse mul'):
                cur['mul'].append(v)
            elif line.startswith('After bootstrapping'):
                cur['lwe'] = v
            elif '(NTT) extracted LWE in Z_Q' in line:
                cur['lwe_zq'] = v
            elif line.startswith('After repacking'):
                cur['pack'] = v
            elif line.startswith('After HW KS'):
                cur['hwks'] = v
    return [c for c in calls if 'hwks' in c]


def mean_log2(values):
    return math.log2(sum(2.0 ** v for v in values) / len(values))


def main():
    if len(sys.argv) != 3:
        sys.exit(__doc__)
    fft, ntt = parse(sys.argv[1]), parse(sys.argv[2])
    n = min(len(fft), len(ntt))
    if n == 0:
        sys.exit('no complete MEASURE_NOISE report found (build with NOISE=1)')
    fft, ntt = fft[:n], ntt[:n]
    h = min(len(fft[0]['mul']), len(ntt[0]['mul']))
    print(f'{n} bootstrap calls per build; values are log2 of the mean variance (sigma = square root)')
    print(f"{'stage':34s} {'FFT s^2':>9s} {'NTT s^2':>9s} {'NTT-FFT':>8s} {'FFT s':>8s} {'NTT s':>8s}")

    def row(name, key, idx=None):
        f = [c[key] if idx is None else c[key][idx] for c in fft]
        t = [c[key] if idx is None else c[key][idx] for c in ntt]
        a, b = mean_log2(f), mean_log2(t)
        print(f'{name:34s} {a:9.3f} {b:9.3f} {b - a:+8.3f} {a / 2:8.3f} {b / 2:8.3f}')

    row('bootstrapping input', 'input')
    for t in sorted({0, h // 2, h - 1}):
        row(f'sparse mul h={t}', 'mul', t)
    row('after bootstrapping (LWE noise)', 'lwe')
    row('after repacking (original code)', 'pack')
    row('after HW KS (original code)', 'hwks')
    d = [ct['mul'][i] - cf['mul'][i] for cf, ct in zip(fft, ntt) for i in range(h)]
    print(f'sparse mul, all {len(d)} checkpoints: NTT-FFT from {min(d):+.3f} to {max(d):+.3f}, '
          f'mean {sum(d) / len(d):+.3f}')
    if all('lwe_zq' in c for c in ntt):
        print('NTT build, extracted LWE in Z_Q before the switch to 2^64: '
              + ', '.join(f"{c['lwe_zq']:.6f}" for c in ntt))


if __name__ == '__main__':
    main()
