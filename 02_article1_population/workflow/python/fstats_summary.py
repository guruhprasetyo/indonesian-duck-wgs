#!/usr/bin/env python3
"""Summarize TreeMix threepop/fourpop output (f3 admixture tests and outgroup f4 / D-like tests).

f3(T; S1, S2) < 0 with Z <= -Z_THR : T is admixed between populations related to S1 and S2.
f4(P1, P2; P3, OUT) with |Z| >= Z_THR : P3 shares excess drift with P1 (Z > 0) or with P2 (Z < 0),
  i.e. gene flow between P3 and one of P1/P2 (direction NOT identifiable from f4 alone).
Every Indonesian group is tested both as recipient (target / P3) and as donor (source / P1, P2).
"""
import argparse
import itertools
import re
from pathlib import Path

LINE = re.compile(r'^(\S+)\s+(-?[0-9.eE+-]+)\s+([0-9.eE+-]+)\s+(-?[0-9.eE+-]+|nan|-nan)\s*$')


def read_f3(path):
    rows = []
    for line in Path(path).read_text().splitlines():
        m = LINE.match(line.strip())
        if not m or ';' not in m.group(1):
            continue
        target, sources = m.group(1).split(';')
        s1, s2 = sources.split(',')
        rows.append((target, s1, s2, float(m.group(2)), float(m.group(3)), float(m.group(4))))
    return rows


def read_f4(path):
    table = {}
    for line in Path(path).read_text().splitlines():
        m = LINE.match(line.strip())
        if not m or ';' not in m.group(1):
            continue
        left, right = m.group(1).split(';')
        w, x = left.split(','); y, z = right.split(',')
        table[(w, x, y, z)] = (float(m.group(2)), float(m.group(3)), float(m.group(4)))
    return table


def f4_lookup(table, a, b, c, d):
    """f4(a,b;c,d) from any stored orientation of the same partition."""
    for (w, x, y, z), (f, se, zz) in table.items():
        for (p, q), (r, s), _ in (((w, x), (y, z), 0), ((y, z), (w, x), 1)):
            if {a, b} == {p, q} and {c, d} == {r, s}:
                sign = (1 if a == p else -1) * (1 if c == r else -1)
                return sign * f, se, sign * zz
    return None


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--f3', required=True)
    ap.add_argument('--f4', required=True)
    ap.add_argument('--outgroup', required=True)
    ap.add_argument('--indonesia', required=True, help='space-separated Indonesian group labels')
    ap.add_argument('--z', type=float, default=3.0)
    ap.add_argument('--out', required=True)
    a = ap.parse_args()
    out = Path(a.out); indo = set(a.indonesia.split())
    f3 = read_f3(a.f3)
    if not f3:
        raise SystemExit('No f3 lines parsed from ' + a.f3)
    pops = sorted({r[0] for r in f3} | {r[1] for r in f3} | {r[2] for r in f3})
    with (out / 'f3_all.tsv').open('w') as h:
        h.write('Target\tSource1\tSource2\tf3\tSE\tZ\tAdmixed\n')
        for t, s1, s2, f, se, z in sorted(f3, key=lambda r: r[5]):
            h.write(f'{t}\t{s1}\t{s2}\t{f:.6f}\t{se:.6f}\t{z:.3f}\t{"yes" if z <= -a.z else "no"}\n')
    with (out / 'f3_indonesia.tsv').open('w') as h:
        h.write('Direction\tTarget\tSource1\tSource2\tf3\tSE\tZ\tAdmixed\n')
        for t, s1, s2, f, se, z in sorted(f3, key=lambda r: r[5]):
            if t in indo:
                d = 'Indonesia_as_target'
            elif s1 in indo or s2 in indo:
                d = 'Indonesia_as_source'
            else:
                continue
            h.write(f'{d}\t{t}\t{s1}\t{s2}\t{f:.6f}\t{se:.6f}\t{z:.3f}\t{"yes" if z <= -a.z else "no"}\n')
    f4 = read_f4(a.f4)
    if a.outgroup not in pops:
        raise SystemExit(f'Outgroup {a.outgroup} not among populations: {" ".join(pops)}')
    ingroup = [p for p in pops if p != a.outgroup]
    rows = []
    for p1, p2 in itertools.combinations(ingroup, 2):
        for p3 in ingroup:
            if p3 in (p1, p2):
                continue
            r = f4_lookup(f4, p1, p2, p3, a.outgroup)
            if r is None:
                continue
            f, se, z = r
            closer = p1 if z >= a.z else (p2 if z <= -a.z else '-')
            rows.append((p1, p2, p3, f, se, z, closer))
    with (out / 'f4_outgroup_all.tsv').open('w') as h:
        h.write(f'P1\tP2\tP3\tOutgroup\tf4\tSE\tZ\tP3_closer_to\n')
        for p1, p2, p3, f, se, z, c in sorted(rows, key=lambda r: -abs(r[5])):
            h.write(f'{p1}\t{p2}\t{p3}\t{a.outgroup}\t{f:.6f}\t{se:.6f}\t{z:.3f}\t{c}\n')
    with (out / 'f4_indonesia.tsv').open('w') as h:
        h.write('Direction\tP1\tP2\tP3\tOutgroup\tf4\tSE\tZ\tP3_closer_to\n')
        for p1, p2, p3, f, se, z, c in sorted(rows, key=lambda r: -abs(r[5])):
            if p3 in indo and not (p1 in indo and p2 in indo):
                d = 'Indonesian_P3_vs_other_pair'
            elif (p1 in indo) != (p2 in indo) and p3 not in indo:
                d = 'Other_P3_vs_Indonesian_pair'
            elif p1 in indo and p2 in indo and p3 not in indo:
                d = 'Foreign_P3_between_two_Indonesian'
            else:
                continue
            h.write(f'{d}\t{p1}\t{p2}\t{p3}\t{a.outgroup}\t{f:.6f}\t{se:.6f}\t{z:.3f}\t{c}\n')
    n_adm = sum(1 for r in f3 if r[5] <= -a.z)
    n_f4 = sum(1 for r in rows if r[6] != '-')
    print(f'f3 tests: {len(f3)} (admixed, Z <= -{a.z}: {n_adm}); '
          f'outgroup f4 tests: {len(rows)} (|Z| >= {a.z}: {n_f4})')


if __name__ == '__main__':
    main()
