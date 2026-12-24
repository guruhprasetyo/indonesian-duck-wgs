"""Table 3 - hypothesis-driven f-statistics for the Indonesian ducks (main text), plus the minimum f3 per
Indonesian target. Reads <run_dir>/06b_fstats/fourpop.txt, f3_all.tsv and the f4-ratio CSV written by
f4ratio84.py (sources Cherry Valley and Mojosari).
f4(A,B;C,D) = mean (a-b)(c-d); with A = outgroup, Z < 0 means B shares more drift with C than with D.
Usage: python3 table_fstats_curated.py <run_dir> <f4ratio_csv> [out.csv]
"""
import csv
import re
import sys
from groups import NAME

run, ratio_csv = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else 'Table3_fstats.csv'
LINE = re.compile(r'^(\S+)\s+(-?[0-9.eE+-]+)\s+([0-9.eE+-]+)\s+(-?[0-9.eE+-]+|nan|-nan)\s*$')
T = {}
for line in open(f'{run}/06b_fstats/fourpop.txt'):
    m = LINE.match(line.strip())
    if m and ';' in m.group(1):
        L, R = m.group(1).split(';'); w, x = L.split(','); y, z = R.split(',')
        T[(w, x, y, z)] = tuple(float(m.group(i)) for i in (2, 3, 4))


def f4(a, b, c, d):
    for (w, x, y, z), (f, se, zz) in T.items():
        for (p, q), (r, s) in (((w, x), (y, z)), ((y, z), (w, x))):
            if {a, b} == {p, q} and {c, d} == {r, s}:
                sg = (1 if a == p else -1) * (1 if c == r else -1)
                return sg * f, se, sg * zz
    raise KeyError((a, b, c, d))


nm = lambda g: NAME.get(g, g)
LOCAL = ['ALABIO', 'CIHATEUP', 'DEBUNG', 'MOJOSARI', 'PATEMON']
rows = []


def add(section, stat, X, f, se, z, reading):
    rows.append([section, stat, nm(X), f'{f:.5f}', f'{se:.5f}', f'{z:.1f}', reading])


for O in ('SPOTBILLED', 'MALLARD'):
    for Y in ('SEA', 'GUANGXI', 'CN_FUJIAN_LAYER', 'TSAIYA'):
        for X in LOCAL:
            f, se, z = f4(O, X, 'SOUTHASIA', Y)
            add('A. Closest relatives', f'f4({nm(O)}, X; Pakistan & Bangladesh, {nm(Y)})', X, f, se, z,
                f'X closer to Pakistan & Bangladesh than to {nm(Y)}' if z <= -3 else
                (f'X closer to {nm(Y)}' if z >= 3 else 'n.s.'))
for X in LOCAL:
    f, se, z = f4('SPOTBILLED', 'TSAIYA', X, 'SEA')
    add('B. Brown Tsaiya affinity', 'f4(Spot-billed, Brown Tsaiya; X, Vietnam & Cambodia)', X, f, se, z,
        'Brown Tsaiya closer to X' if z <= -3 else ('Brown Tsaiya closer to Vietnam & Cambodia' if z >= 3 else 'n.s.'))
for X in LOCAL:
    f, se, z = f4('SPOTBILLED', 'TSAIYA', X, 'GUANGXI')
    add('B. Brown Tsaiya affinity', 'f4(Spot-billed, Brown Tsaiya; X, Guangxi local breeds)', X, f, se, z,
        'Brown Tsaiya closer to X' if z <= -3 else 'n.s.')
for X in LOCAL + ['SEA', 'SOUTHASIA']:
    f, se, z = f4('SPOTBILLED', X, 'TSAIYA', 'CN_FUJIAN_LAYER')
    add('B. Brown Tsaiya affinity', 'f4(Spot-billed, X; Brown Tsaiya, Fujian layers)', X, f, se, z,
        'X closer to Brown Tsaiya than to Fujian layers' if z <= -3 else 'n.s.')
for C in ('PEKIN', 'CHERRYVALLEY'):
    for X in LOCAL:
        f, se, z = f4('SPOTBILLED', C, 'PMP', X)
        add('C. Commercial ancestry in PMP Agrinak', f'f4(Spot-billed, {nm(C)}; PMP Agrinak, X)', X, f, se, z,
            f'{nm(C)} closer to PMP Agrinak' if z <= -3 else 'n.s.')
with open(ratio_csv) as h:
    rr = list(csv.DictReader(h))
for q in sorted({r['Quantity'] for r in rr}):
    v = [float(r['alpha']) for r in rr if r['Quantity'] == q]
    se = [float(r['SE (approx., conservative)']) for r in rr if r['Quantity'] == q]
    rows.append(['D. f4-ratio, PMP Agrinak', f'{q} (range over {len(v)} sister/outgroup combinations)', 'PMP Agrinak',
                 f'{min(v):.3f}-{max(v):.3f}', f'{min(se):.3f}-{max(se):.3f}', '', 'ancestry proportion'])
f3min = {}
with open(f'{run}/06b_fstats/f3_all.tsv') as h:
    for r in csv.DictReader(h, delimiter='\t'):
        if r['Target'] in LOCAL + ['PMP']:
            z = float(r['Z'])
            if r['Target'] not in f3min or z < f3min[r['Target']][0]:
                f3min[r['Target']] = (z, r['Source1'], r['Source2'], float(r['f3']), float(r['SE']))
for X in LOCAL + ['PMP']:
    z, s1, s2, f, se = f3min[X]
    rows.append(['E. Admixture f3 (lowest per target)', f'f3(X; {nm(s1)}, {nm(s2)})', nm(X), f'{f:.5f}', f'{se:.5f}',
                 f'{z:.1f}', 'no significant negative f3' if z > -3 else 'admixed'])
with open(out, 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Section', 'Statistic', 'X', 'Estimate', 'SE', 'Z', 'Interpretation'])
    w.writerows(rows)
print(f'{out}: {len(rows)} rows')
