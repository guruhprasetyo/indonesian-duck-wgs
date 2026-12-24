"""Table 3 - significant admixture tests involving Indonesian populations (|Z| >= 3).
Usage: python3 table_fstats_all.py <run_dir> [zmin]
Writes Table3_f3.csv (negative f3, Indonesian target or source) and Table3_f4.csv (outgroup f4 with an
Indonesian population as P3, or a foreign P3 between two Indonesian populations), sorted by |Z|.
"""
import csv
import sys
from groups import NAME

run = sys.argv[1]
zmin = float(sys.argv[2]) if len(sys.argv) > 2 else 3.0
d = f'{run}/06b_fstats'
nm = lambda g: NAME.get(g, g)


def tsv(path):
    with open(path) as h:
        return list(csv.DictReader(h, delimiter='\t'))


f3 = [r for r in tsv(f'{d}/f3_indonesia.tsv') if float(r['Z']) <= -zmin]
with open('Table3_f3.csv', 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Direction', 'Target', 'Source 1', 'Source 2', 'f3', 'SE', 'Z'])
    for r in sorted(f3, key=lambda r: float(r['Z'])):
        w.writerow([r['Direction'].replace('_', ' '), nm(r['Target']), nm(r['Source1']), nm(r['Source2']),
                    f"{float(r['f3']):.5f}", f"{float(r['SE']):.5f}", f"{float(r['Z']):.2f}"])
f4 = [r for r in tsv(f'{d}/f4_indonesia.tsv') if abs(float(r['Z'])) >= zmin]
with open('Table3_f4.csv', 'w', newline='') as h:
    w = csv.writer(h)
    w.writerow(['Test', 'P1', 'P2', 'P3', 'Outgroup', 'f4', 'SE', 'Z', 'P3 shares more drift with'])
    for r in sorted(f4, key=lambda r: -abs(float(r['Z']))):
        w.writerow([r['Direction'].replace('_', ' '), nm(r['P1']), nm(r['P2']), nm(r['P3']), nm(r['Outgroup']),
                    f"{float(r['f4']):.5f}", f"{float(r['SE']):.5f}", f"{float(r['Z']):.2f}",
                    nm(r['P3_closer_to'])])
print(f'Table3_f3.csv: {len(f3)} admixed tests (Z <= -{zmin}); Table3_f4.csv: {len(f4)} tests (|Z| >= {zmin})')
