#!/usr/bin/env python3
"""Summarize KING-robust kinship (vcftools --relatedness2) and pick samples to drop.

Degrees follow Manichaikul et al. (2010): >0.354 duplicate/MZ, 0.177-0.354 first,
0.0884-0.177 second, 0.0442-0.0884 third. For each pair above --max-phi, the sample with the
higher missing-genotype rate (PLINK --missing) is dropped, greedily from the highest phi down.
"""
import argparse
import csv
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from metadata import load_metadata  # noqa: E402


def degree(phi):
    if phi > 0.354:
        return 'duplicate/MZ'
    if phi > 0.177:
        return 'first'
    if phi > 0.0884:
        return 'second'
    if phi > 0.0442:
        return 'third'
    return 'unrelated'


def read_missing(path):
    missing = {}
    with open(path) as handle:
        header = handle.readline().split()
        iid, fmiss = header.index('IID'), header.index('F_MISS')
        for line in handle:
            fields = line.split()
            if fields:
                missing[fields[iid]] = float(fields[fmiss])
    return missing


def read_pairs(path):
    pairs = []
    with open(path) as handle:
        reader = csv.DictReader(handle, delimiter='\t')
        for row in reader:
            a, b = row['INDV1'], row['INDV2']
            if a >= b:  # vcftools writes both orders and self pairs
                continue
            try:
                phi = float(row['RELATEDNESS_PHI'])
            except ValueError:
                continue
            pairs.append((a, b, phi))
    return pairs


def choose_exclusions(pairs, missing, max_phi):
    excluded, reasons = [], {}
    for a, b, phi in sorted(pairs, key=lambda x: -x[2]):
        if phi <= max_phi or a in reasons or b in reasons:
            continue
        drop, keep = (a, b) if (missing.get(a, 0), a) > (missing.get(b, 0), b) else (b, a)
        excluded.append(drop)
        reasons[drop] = (keep, phi)
    return excluded, reasons


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rel', required=True)
    parser.add_argument('--imiss', required=True)
    parser.add_argument('--meta', required=True)
    parser.add_argument('--group', default='Group Label')
    parser.add_argument('--max-phi', type=float, default=0.177)
    parser.add_argument('--out', required=True)
    args = parser.parse_args()
    mapping, _ = load_metadata(args.meta, args.group)
    missing = read_missing(args.imiss)
    pairs = read_pairs(args.rel)
    out = Path(args.out)
    with (out / 'kinship_pairs.tsv').open('w') as handle:
        handle.write('Sample1\tPop1\tSample2\tPop2\tKING_phi\tDegree\tSamePop\n')
        for a, b, phi in sorted(pairs, key=lambda x: -x[2]):
            pa, pb = mapping.get(a, 'NA'), mapping.get(b, 'NA')
            handle.write(f'{a}\t{pa}\t{b}\t{pb}\t{phi:.4f}\t{degree(phi)}\t{"yes" if pa == pb else "no"}\n')
    excluded, reasons = choose_exclusions(pairs, missing, args.max_phi)
    with (out / 'exclude_related.txt').open('w') as handle:
        for sample in excluded:
            handle.write(sample + '\n')
    with (out / 'exclude_related_reasons.tsv').open('w') as handle:
        handle.write('Excluded\tPop\tF_MISS\tRelative_kept\tKING_phi\n')
        for sample in excluded:
            keep, phi = reasons[sample]
            handle.write(f'{sample}\t{mapping.get(sample, "NA")}\t{missing.get(sample, float("nan")):.4f}\t{keep}\t{phi:.4f}\n')
    counts = {}
    for _, _, phi in pairs:
        counts[degree(phi)] = counts.get(degree(phi), 0) + 1
    print('Pairs by degree:', ', '.join(f'{k}={counts.get(k, 0)}' for k in
                                          ['duplicate/MZ', 'first', 'second', 'third', 'unrelated']))
    print(f'Samples flagged (phi > {args.max_phi}):', len(excluded), ' '.join(excluded))


if __name__ == '__main__':
    main()
