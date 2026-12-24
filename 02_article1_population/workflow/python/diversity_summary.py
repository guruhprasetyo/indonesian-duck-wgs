#!/usr/bin/env python3
"""Genetic diversity summaries.

gt : stdin = bcftools query -f '%CHROM\t%POS[\t%GT:%DP]\n' with a header line '#SAMPLES s1 s2 ...'
     -> per_sample_heterozygosity.tsv (observed heterozygosity rate, mean genotype depth)
     -> population_heterozygosity.tsv (mean HO; HE = 2pq within population and Nei's (1978) unbiased
        HE = 2n/(2n-1) * 2pq; FIS = 1 - HO/HE for both. With 3-5 birds per population the plain 2pq is
        biased downward by 1/(2n), which pushes FIS towards negative values: report the unbiased pair)
pi : vcftools *.windowed.pi files -> population_pi.tsv (mean, SD, windows)
"""
import argparse
import math
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from metadata import load_metadata  # noqa: E402


def parse_gt(token):
    gt, _, dp = token.partition(':')
    alleles = gt.replace('|', '/').split('/')
    if len(alleles) != 2 or '.' in alleles:
        return None, None
    depth = int(dp) if dp not in ('', '.') else None
    alt_count = sum(1 for allele in alleles if allele != '0')
    return (alleles[0] != alleles[1], alt_count), depth


def gt_summary(stream, mapping, out, min_called):
    header = stream.readline().rstrip('\n').split('\t')
    if not header or header[0] != '#SAMPLES':
        raise ValueError('First line must be #SAMPLES header.')
    samples = header[1:]
    unknown = [s for s in samples if s not in mapping]
    if unknown:
        raise ValueError('Samples missing from metadata: ' + ' '.join(unknown))
    pops = sorted(set(mapping[s] for s in samples))
    pop_index = {p: [i for i, s in enumerate(samples) if mapping[s] == p] for p in pops}
    het = [0] * len(samples); called = [0] * len(samples)
    dp_sum = [0] * len(samples); dp_n = [0] * len(samples)
    ho_sum = {p: 0.0 for p in pops}; he_sum = {p: 0.0 for p in pops}; heu_sum = {p: 0.0 for p in pops}
    n_sites = {p: 0 for p in pops}
    total_sites = 0
    for line in stream:
        fields = line.rstrip('\n').split('\t')
        if len(fields) != len(samples) + 2:
            continue
        total_sites += 1
        calls = []
        for i, token in enumerate(fields[2:]):
            call, depth = parse_gt(token)
            calls.append(call)
            if call is None:
                continue
            called[i] += 1
            if call[0]:
                het[i] += 1
            if depth is not None:
                dp_sum[i] += depth; dp_n[i] += 1
        for p, idx in pop_index.items():
            n = n_het = alt = 0
            for i in idx:
                if calls[i] is not None:
                    n += 1; n_het += call_is_het(calls[i]); alt += calls[i][1]
            if n < min_called:
                continue
            freq = alt / (2 * n)
            ho_sum[p] += n_het / n
            he_sum[p] += 2 * freq * (1 - freq)
            heu_sum[p] += 2 * n / (2 * n - 1) * 2 * freq * (1 - freq)
            n_sites[p] += 1
    with (out / 'per_sample_heterozygosity.tsv').open('w') as handle:
        handle.write('Sample\tPopulation\tCalled_sites\tHet_sites\tHet_rate\tMean_genotype_DP\n')
        for i, s in enumerate(samples):
            rate = het[i] / called[i] if called[i] else float('nan')
            depth = dp_sum[i] / dp_n[i] if dp_n[i] else float('nan')
            handle.write(f'{s}\t{mapping[s]}\t{called[i]}\t{het[i]}\t{rate:.5f}\t{depth:.2f}\n')
    with (out / 'population_heterozygosity.tsv').open('w') as handle:
        handle.write('Population\tN\tSites\tHO\tHE\tFIS\tHE_unbiased\tFIS_unbiased\tMean_het_rate\tSD_het_rate\n')
        for p in pops:
            ho = ho_sum[p] / n_sites[p] if n_sites[p] else float('nan')
            he = he_sum[p] / n_sites[p] if n_sites[p] else float('nan')
            fis = 1 - ho / he if he and not math.isnan(he) else float('nan')
            heu = heu_sum[p] / n_sites[p] if n_sites[p] else float('nan')
            fisu = 1 - ho / heu if heu and not math.isnan(heu) else float('nan')
            rates = [het[i] / called[i] for i in pop_index[p] if called[i]]
            sd = statistics.stdev(rates) if len(rates) > 1 else float('nan')
            handle.write(f'{p}\t{len(pop_index[p])}\t{n_sites[p]}\t{ho:.5f}\t{he:.5f}\t{fis:.4f}\t{heu:.5f}\t{fisu:.4f}\t'
                         f'{statistics.mean(rates) if rates else float("nan"):.5f}\t{sd:.5f}\n')
    print('Diversity sites:', total_sites)


def call_is_het(call):
    return 1 if call[0] else 0


def pi_summary(files, out):
    with (out / 'population_pi.tsv').open('w') as handle:
        handle.write('Population\tWindows\tMean_pi\tSD_pi\tMedian_pi\n')
        for path in sorted(files):
            values = []
            with open(path) as f:
                header = f.readline().split()
                # vcftools 0.1.16: ... N_VARIANTS PI ; 0.1.17 adds N_MONOMORPHIC before PI
                col = header.index('PI')
                for line in f:
                    fields = line.split()
                    if len(fields) > col:
                        values.append(float(fields[col]))
            pop = Path(path).name.replace('.windowed.pi', '')
            if not values:
                handle.write(f'{pop}\t0\tnan\tnan\tnan\n'); continue
            sd = statistics.stdev(values) if len(values) > 1 else float('nan')
            handle.write(f'{pop}\t{len(values)}\t{statistics.mean(values):.6f}\t{sd:.6f}\t{statistics.median(values):.6f}\n')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['gt', 'pi'])
    parser.add_argument('--meta')
    parser.add_argument('--group', default='Group Label')
    parser.add_argument('--out', required=True)
    parser.add_argument('--min-called', type=int, default=2)
    parser.add_argument('files', nargs='*')
    args = parser.parse_args()
    out = Path(args.out)
    if args.command == 'gt':
        mapping, _ = load_metadata(args.meta, args.group)
        gt_summary(sys.stdin, mapping, out, args.min_called)
    else:
        pi_summary(args.files, out)


if __name__ == '__main__':
    main()
