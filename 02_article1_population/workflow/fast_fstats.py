#!/usr/bin/env python3
"""Fast equivalent of TreeMix 1.13 threepop/fourpop, reproducing their estimators exactly.
f3(C;A,B) = mean over SNPs of (c-a)(c-b)  minus  mean_h_C / (2 * mean_n_C),
            h = 2c(1-c) n/(n-1) (unbiased heterozygosity), n = allele count of C (TreeMix correction).
f4(A,B;C,D) = mean over SNPs of (a-b)(c-d).
SE: delete-one-block jackknife of the uncorrected per-SNP values over blocks of k SNPs (last partial block kept).
Raw products come from per-block sums of (x-y)^2: (c-a)(c-b) = 1/2[(c-a)^2+(c-b)^2-(a-b)^2],
(a-b)(c-d) = 1/2[(a-d)^2+(b-c)^2-(a-c)^2-(b-d)^2]. Output layout as threepop/fourpop."""
import argparse, gzip, itertools, sys
import numpy as np
p = argparse.ArgumentParser()
p.add_argument('-i', required=True); p.add_argument('-k', type=int, default=500)
p.add_argument('--out3'); p.add_argument('--out4'); p.add_argument('--check3'); p.add_argument('--check4')
a = p.parse_args()
with gzip.open(a.i, 'rt') as h:
    pops = h.readline().split()
    vals = np.array(h.read().replace(',', ' ').split(), dtype=np.int64)
P = len(pops); X = vals.reshape(-1, 2 * P)
c1 = X[:, 0::2].astype(float); n = c1 + X[:, 1::2]; N = len(n)
if (n < 2).any():
    sys.exit(f'{int((n < 2).any(1).sum())} SNPs have <2 chromosomes in some population; aborting')
f = c1 / n; k = a.k
bid = np.arange(N) // k; nb = int(bid[-1]) + 1; cnt = np.bincount(bid, minlength=nb).astype(float)
hz = 2 * f * (1 - f) * n / (n - 1)
corr3 = hz.mean(0) / (2 * n.mean(0))
S = np.zeros((nb, P, P))
for i, j in itertools.combinations(range(P), 2):
    S[:, i, j] = S[:, j, i] = np.bincount(bid, weights=(f[:, i] - f[:, j]) ** 2, minlength=nb)
def jack(b):
    T = b.sum(); est = T / N; loo = (T - b) / (N - cnt)
    se = np.sqrt((nb - 1) / nb * ((loo - loo.mean()) ** 2).sum())
    return est, se
g = lambda x: f'{x:.6g}'
f3 = {}; f4 = {}
for i, j, l in itertools.combinations(range(P), 3):
    for C, A, B in ((i, j, l), (j, i, l), (l, i, j)):
        e, s = jack(0.5 * (S[:, C, A] + S[:, C, B] - S[:, A, B])); e -= corr3[C]
        f3[f'{pops[C]};{pops[A]},{pops[B]}'] = (e, s, e / s)
for i, j, l, m in itertools.combinations(range(P), 4):
    for A, B, C, D in ((i, j, l, m), (i, l, j, m), (i, m, j, l)):
        e, s = jack(0.5 * (S[:, A, D] + S[:, B, C] - S[:, A, C] - S[:, B, D]))
        f4[f'{pops[A]},{pops[B]};{pops[C]},{pops[D]}'] = (e, s, e / s)
for path, d, lab in ((a.out3, f3, 'f_3'), (a.out4, f4, 'f_4')):
    if path:
        with open(path, 'w') as o:
            o.write(f'npop:{P} nsnp:{N}\nEstimating {lab} in {nb} blocks of size {k}\n')
            for key, (e, s, z) in d.items():
                o.write(f'{key} {g(e)} {g(s)} {g(z)}\n')
print(f'pops {P}  SNPs {N}  blocks {nb} x {k}  f3 {len(f3)}  f4 {len(f4)}')
def check(path, d, kind):
    rf, rs, dz = [], [], []
    for l in open(path):
        t = l.split()
        if len(t) != 4 or ';' not in t[0]: continue
        left, right = t[0].split(';')
        if kind == 3:
            A, B = right.split(','); keys = [t[0], f'{left};{B},{A}']; sign = [1, 1]
        else:
            w, x = left.split(','); y, z = right.split(',')
            keys = [t[0], f'{x},{w};{y},{z}', f'{w},{x};{z},{y}', f'{x},{w};{z},{y}', f'{y},{z};{w},{x}', f'{z},{y};{w},{x}', f'{y},{z};{x},{w}', f'{z},{y};{x},{w}']
            sign = [1, -1, -1, 1, 1, -1, -1, 1]
        hit = [(kk, sg) for kk, sg in zip(keys, sign) if kk in d]
        if not hit: continue
        kk, sg = hit[0]; me = d[kk]; r = tuple(map(float, t[1:]))
        rf.append(abs(sg * me[0] - r[0]) / max(abs(r[0]), 1e-12)); rs.append(abs(me[1] - r[1]) / max(abs(r[1]), 1e-12)); dz.append(abs(sg * me[2] - r[2]))
    print(f'CHECK f{kind}: {len(rf)} lines | max rel diff f {max(rf):.2e} | max rel diff SE {max(rs):.2e} | max |dZ| {max(dz):.4f}' if rf else f'CHECK f{kind}: no lines compared')
if a.check3: check(a.check3, f3, 3)
if a.check4: check(a.check4, f4, 4)
