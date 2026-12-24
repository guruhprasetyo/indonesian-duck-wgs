"""Table 3 (main text) - key f4 statistics (Z-scores) for the Indonesian local ducks, spot-billed duck as
outgroup throughout (mallard carries domestic admixture, so mallard-outgroup tests are kept for the
supplement only). f4(A,B;C,D) = mean (a-b)(c-d); with A = outgroup, Z < 0 means B shares more drift with C than D.
Usage: python3 table_fstats_main.py <run_dir> <f4ratio_CherryValley_csv> [out.csv]
"""
import csv
import re
import sys
from groups import NAME

run, ratio_csv = sys.argv[1], sys.argv[2]
out = sys.argv[3] if len(sys.argv) > 3 else 'Table3_main.csv'
LINE = re.compile(r'^(\S+)\s+(-?[0-9.eE+-]+)\s+([0-9.eE+-]+)\s+(-?[0-9.eE+-]+|nan|-nan)\s*$')
T = {}
for line in open(f'{run}/06b_fstats/fourpop.txt'):
    m = LINE.match(line.strip())
    if m and ';' in m.group(1):
        L, R = m.group(1).split(';'); w, x = L.split(','); y, z = R.split(',')
        T[(w, x, y, z)] = tuple(float(m.group(i)) for i in (2, 3, 4))


def z(a, b, c, d):
    for (w, x, y, zz), v in T.items():
        for (p, q), (r, s) in (((w, x), (y, zz)), ((y, zz), (w, x))):
            if {a, b} == {p, q} and {c, d} == {r, s}:
                return (1 if a == p else -1) * (1 if c == r else -1) * v[2]
    raise KeyError((a, b, c, d))


O = 'SPOTBILLED'
COLS = [
    ('f4(SB, X; South Asia, Vietnam & Cambodia)', lambda X: z(O, X, 'SOUTHASIA', 'SEA')),
    ('f4(SB, X; South Asia, Guangxi)', lambda X: z(O, X, 'SOUTHASIA', 'GUANGXI')),
    ('f4(SB, Brown Tsaiya; X, Vietnam & Cambodia)', lambda X: z(O, 'TSAIYA', X, 'SEA')),
    ('f4(SB, X; Brown Tsaiya, Fujian layers)', lambda X: z(O, X, 'TSAIYA', 'CN_FUJIAN_LAYER')),
    ('f4(SB, Pekin; PMP Agrinak, X)', lambda X: z(O, 'PEKIN', 'PMP', X)),
    ('f4(SB, Cherry Valley; PMP Agrinak, X)', lambda X: z(O, 'CHERRYVALLEY', 'PMP', X)),
]
ROWS = ['ALABIO', 'CIHATEUP', 'DEBUNG', 'MOJOSARI', 'PATEMON']
CONTROLS = {'SOUTHASIA': [None, None, lambda: z(O, 'TSAIYA', 'SOUTHASIA', 'SEA'), lambda: z(O, 'SOUTHASIA', 'TSAIYA', 'CN_FUJIAN_LAYER'), None, None],
            'SEA': [None, None, None, lambda: z(O, 'SEA', 'TSAIYA', 'CN_FUJIAN_LAYER'), None, None]}


def cell(v):
    if v is None:
        return '-'
    return f'{v:.1f}' + ('' if abs(v) >= 3 else ' (ns)')


with open(out, 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Population (X)'] + [c for c, _ in COLS])
    for X in ROWS:
        w.writerow([NAME[X]] + [cell(f(X)) for _, f in COLS])
    for X, fs in CONTROLS.items():
        w.writerow([f'{NAME[X]} (control)'] + [cell(f() if f else None) for f in fs])
    rr = list(csv.DictReader(open(ratio_csv)))
    cv = [float(r['alpha']) for r in rr if r['Quantity'].startswith('Cherry Valley')]
    mo = [float(r['alpha']) for r in rr if r['Quantity'].startswith('Mojosari')]
    w.writerow([f'f4-ratio, PMP Agrinak: Cherry Valley-like commercial ancestry {min(cv):.3f}-{max(cv):.3f}; '
                f'Mojosari ancestry {min(mo):.3f}-{max(mo):.3f}'])
print(open(out).read())
