#!/usr/bin/env python3
"""Summarize evalAdmix residual-correlation matrices (K*.corres.txt).

Outputs
  evaladmix_by_population.tsv : mean residual correlation among members of each population per K
  evaladmix_overall.tsv       : per K, mean within-population and between-population correlation and
                                mean |r| of all off-diagonal pairs
  K*.corres.ordered.tsv       : labelled matrices ordered by population (for plotting)
"""
import argparse
import math
import re
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from metadata import load_metadata  # noqa: E402


def read_matrix(path, n):
    rows = []
    for line in Path(path).read_text().splitlines():
        if not line.strip():
            continue
        vals = []
        for token in line.split():
            try:
                value = float(token)
            except ValueError:
                value = math.nan
            vals.append(value)
        rows.append(vals)
    if len(rows) != n or any(len(r) != n for r in rows):
        raise ValueError(f'{path}: expected {n}x{n} matrix')
    return rows


def mean(values):
    values = [v for v in values if not math.isnan(v)]
    return sum(values) / len(values) if values else math.nan


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--dir', required=True)
    parser.add_argument('--fam', required=True)
    parser.add_argument('--meta', required=True)
    parser.add_argument('--group', default='Group Label')
    args = parser.parse_args()
    out = Path(args.dir)
    mapping, _ = load_metadata(args.meta, args.group)
    samples = [line.split()[1] for line in Path(args.fam).read_text().splitlines() if line.strip()]
    missing = [s for s in samples if s not in mapping]
    if missing:
        raise ValueError('Samples missing from metadata: ' + ' '.join(missing))
    pops = sorted(set(mapping[s] for s in samples))
    order = sorted(range(len(samples)), key=lambda i: (pops.index(mapping[samples[i]]), samples[i]))
    files = sorted(out.glob('K*.corres.txt'), key=lambda p: int(re.search(r'K(\d+)', p.name).group(1)))
    if not files:
        raise ValueError('No K*.corres.txt files found.')
    by_pop, overall = {}, []
    for path in files:
        k = int(re.search(r'K(\d+)', path.name).group(1))
        m = read_matrix(path, len(samples))
        within, between, absolute = [], [], []
        per_pop = {p: [] for p in pops}
        for i in range(len(samples)):
            for j in range(i + 1, len(samples)):
                r = m[i][j]
                if math.isnan(r):
                    continue
                absolute.append(abs(r))
                if mapping[samples[i]] == mapping[samples[j]]:
                    within.append(r); per_pop[mapping[samples[i]]].append(r)
                else:
                    between.append(r)
        by_pop[k] = {p: mean(v) for p, v in per_pop.items()}
        overall.append((k, mean(within), mean(between), mean(absolute), max(absolute) if absolute else math.nan))
        with (out / f'K{k}.corres.ordered.tsv').open('w') as handle:
            handle.write('Sample\tPopulation\t' + '\t'.join(samples[i] for i in order) + '\n')
            for i in order:
                handle.write(f'{samples[i]}\t{mapping[samples[i]]}\t' +
                             '\t'.join('NA' if math.isnan(m[i][j]) else f'{m[i][j]:.5f}' for j in order) + '\n')
    ks = sorted(by_pop)
    with (out / 'evaladmix_by_population.tsv').open('w') as handle:
        handle.write('Population\tN\t' + '\t'.join(f'K{k}' for k in ks) + '\n')
        for p in pops:
            n = sum(mapping[s] == p for s in samples)
            handle.write(f'{p}\t{n}\t' + '\t'.join('NA' if math.isnan(by_pop[k][p]) else f'{by_pop[k][p]:.4f}'
                                                     for k in ks) + '\n')
    with (out / 'evaladmix_overall.tsv').open('w') as handle:
        handle.write('K\tMean_within_pop_r\tMean_between_pop_r\tMean_abs_r\tMax_abs_r\n')
        for row in overall:
            handle.write('\t'.join([str(row[0])] + [f'{v:.4f}' for v in row[1:]]) + '\n')


if __name__ == '__main__':
    main()
