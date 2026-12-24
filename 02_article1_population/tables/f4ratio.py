"""f4-ratio admixture proportions (Patterson et al. 2012), as used by Wang et al. 2025 (Nat Commun 16:8192).

alpha = f4(A, O; X, C) / f4(A, O; B, C)
  X = admixed population, B = source 1, C = source 2, A = sister of B (not related to C beyond B), O = outgroup.
alpha = share of X ancestry from the B side.

Default test: X = PMP Agrinak, B = Pekin, C = Mojosari, A = Cherry Valley (Pekin-derived), O = spot-billed duck
and mallard. A check on the other side (Mojosari share via Indonesian sisters of Mojosari) should give
roughly 1 - alpha.

SE: delta method from the per-test jackknife SEs, ignoring the covariance between numerator and denominator
(fourpop does not report it). Numerator and denominator share drift, so the covariance is usually positive
and this SE is conservative (too large). Report the range across A/O combinations alongside.

Usage: python3 f4ratio.py <run_dir> [X B C]
"""
import csv
import itertools
import math
import re
import sys
from groups import NAME, ORDER

LINE = re.compile(r'^(\S+)\s+(-?[0-9.eE+-]+)\s+([0-9.eE+-]+)\s+(-?[0-9.eE+-]+|nan|-nan)\s*$')
run = sys.argv[1]
X, B, C = (sys.argv[2:5] if len(sys.argv) >= 5 else ('PMP', 'PEKIN', 'MOJOSARI'))

table = {}
for line in open(f'{run}/06b_fstats/fourpop.txt'):
    m = LINE.match(line.strip())
    if not m or ';' not in m.group(1):
        continue
    left, right = m.group(1).split(';')
    w, x = left.split(','); y, z = right.split(',')
    table[(w, x, y, z)] = (float(m.group(2)), float(m.group(3)))


def f4(a, b, c, d):
    """f4(a,b;c,d) from any stored orientation: f4 is antisymmetric within pairs and symmetric between pairs."""
    for (w, x, y, z), (f, se) in table.items():
        for (p, q), (r, s) in (((w, x), (y, z)), ((y, z), (w, x))):
            if {a, b} == {p, q} and {c, d} == {r, s}:
                return (1 if a == p else -1) * (1 if c == r else -1) * f, se
    return None


def ratio(a, o, x, b, c):
    num, den = f4(a, o, x, c), f4(a, o, b, c)
    if not num or not den or den[0] == 0:
        return None
    al = num[0] / den[0]
    se = abs(al) * math.sqrt((num[1] / num[0]) ** 2 + (den[1] / den[0]) ** 2) if num[0] else float('nan')
    return al, se, den[0] / den[1]


rows = []
sisters_B = {'PEKIN': ['CHERRYVALLEY'], 'CHERRYVALLEY': ['PEKIN']}.get(B, [])
sisters_C = [g for g in ORDER[:6] if g not in (X, C)]          # other Indonesian populations as C-side sisters
outgroups = [o for o in ('SPOTBILLED', 'MALLARD') if o not in (X, B, C)]
for a, o in itertools.product(sisters_B, outgroups):
    r = ratio(a, o, X, B, C)
    if r:
        rows.append((f'{NAME[B]} share', NAME[a], NAME[o], *r))
for a, o in itertools.product(sisters_C, outgroups):
    r = ratio(a, o, X, C, B)
    if r:
        rows.append((f'{NAME[C]} share', NAME[a], NAME[o], *r))

with open(f'f4ratio_{X}.csv', 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Quantity', 'A (sister)', 'Outgroup', 'alpha', 'SE (approx., conservative)', 'Z of denominator'])
    for q, a, o, al, se, zden in rows:
        w.writerow([q, a, o, f'{al:.3f}', f'{se:.3f}', f'{zden:.1f}'])
print(f'X = {NAME[X]}, sources {NAME[B]} and {NAME[C]}')
for q in (f'{NAME[B]} share', f'{NAME[C]} share'):
    v = [r[3] for r in rows if r[0] == q]
    if v:
        print(f'  {q}: {min(v):.3f}-{max(v):.3f} over {len(v)} A/O combinations')
print('  weak denominators (|Z| < 3) make the ratio unreliable; check the last column of the CSV')
