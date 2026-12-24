#!/usr/bin/env python3
"""Site masks for low-depth WGS (after Wang et al. 2026, Curr Biol 36:458).

median : read INFO/DP values (one per line, stdin) and print the median.
mask   : read 'CHROM POS DP GT...' lines (stdin, bcftools query) and write
         a BED of sites to exclude:
           - global-depth outliers: DP < DP_LOW*median or DP > DP_HIGH*median
           - excess heterozygosity (likely paralogs / collapsed repeats):
             F = 1 - Ho/He < EXHET_F and one-sided exact HWE p < EXHET_P;
             a window of +/- EXHET_PAD bp around each such site is removed.
"""
import argparse
import math
import sys


def median_from_stream(stream):
    counts, n = {}, 0
    for line in stream:
        value = line.strip()
        if not value or value == '.':
            continue
        dp = int(float(value))
        counts[dp] = counts.get(dp, 0) + 1
        n += 1
    if n == 0:
        raise ValueError('No INFO/DP values found.')
    half, seen = (n - 1) / 2, 0
    keys = sorted(counts)
    lower = upper = None
    for key in keys:
        seen += counts[key]
        if lower is None and seen > math.floor(half):
            lower = key
        if seen > math.ceil(half):
            upper = key
            break
    upper = lower if upper is None else upper
    return (lower + upper) / 2


def hwe_excess_het_p(n_het, n_hom1, n_hom2):
    """One-sided exact test for heterozygote excess (Wigginton et al. 2005)."""
    n_rare = min(2 * n_hom1 + n_het, 2 * n_hom2 + n_het)
    n = n_het + n_hom1 + n_hom2
    if n == 0 or n_rare == 0:
        return 1.0
    n_common = 2 * n - n_rare
    probs = {}
    mid = n_rare * n_common // (2 * n)
    if (mid % 2) != (n_rare % 2):
        mid += 1
    probs[mid] = 1.0
    het, hom_r, hom_c = mid, (n_rare - mid) // 2, n - (n_rare - mid) // 2 - mid
    while het >= 2:
        p = probs[het] * het * (het - 1) / (4.0 * (hom_r + 1) * (hom_c + 1))
        het -= 2; hom_r += 1; hom_c += 1
        probs[het] = p
    het, hom_r, hom_c = mid, (n_rare - mid) // 2, n - (n_rare - mid) // 2 - mid
    while het <= n_rare - 2:
        p = probs[het] * 4.0 * hom_r * hom_c / ((het + 2) * (het + 1))
        het += 2; hom_r -= 1; hom_c -= 1
        probs[het] = p
    total = sum(probs.values())
    return min(1.0, sum(v for k, v in probs.items() if k >= n_het) / total)


def genotype_counts(gts):
    het = hom_ref = hom_alt = 0
    for gt in gts:
        alleles = gt.replace('|', '/').split('/')
        if len(alleles) != 2 or '.' in alleles:
            continue
        if alleles[0] != alleles[1]:
            het += 1
        elif alleles[0] == '0':
            hom_ref += 1
        else:
            hom_alt += 1
    return het, hom_ref, hom_alt


def mask(stream, out, median, args):
    low, high = args.dp_low * median, args.dp_high * median
    stats = dict(sites=0, dp_low=0, dp_high=0, dp_missing=0, excess_het=0)
    intervals = []  # (chrom, start0, end) in input order

    def add(chrom, start, end):
        start = max(0, start)
        if intervals and intervals[-1][0] == chrom and start <= intervals[-1][2]:
            if end > intervals[-1][2]:
                intervals[-1][2] = end
            return
        if intervals and intervals[-1][0] == chrom and start < intervals[-1][1]:
            raise ValueError('Input must be position-sorted per chromosome.')
        intervals.append([chrom, start, end])

    for line in stream:
        fields = line.rstrip('\n').split('\t')
        if len(fields) < 3:
            continue
        chrom, pos, dp = fields[0], int(fields[1]), fields[2]
        stats['sites'] += 1
        if dp in ('.', ''):
            stats['dp_missing'] += 1
            add(chrom, pos - 1, pos)
            continue
        dp = float(dp)
        if dp < low:
            stats['dp_low'] += 1
            add(chrom, pos - 1, pos)
            continue
        if dp > high:
            stats['dp_high'] += 1
            add(chrom, pos - 1, pos)
            continue
        het, hom_ref, hom_alt = genotype_counts(fields[3:])
        n = het + hom_ref + hom_alt
        if n < args.min_called:
            continue
        p = (2 * hom_alt + het) / (2 * n)
        he = 2 * p * (1 - p)
        if he == 0:
            continue
        f = 1 - (het / n) / he
        if f < args.exhet_f and hwe_excess_het_p(het, hom_ref, hom_alt) < args.exhet_p:
            stats['excess_het'] += 1
            add(chrom, pos - 1 - args.exhet_pad, pos + args.exhet_pad)
    masked_bp = 0
    for chrom, start, end in intervals:
        out.write(f'{chrom}\t{start}\t{end}\n')
        masked_bp += end - start
    stats.update(median_dp=median, dp_min_kept=low, dp_max_kept=high,
                 intervals=len(intervals), masked_bp=masked_bp)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('command', choices=['median', 'mask'])
    parser.add_argument('--median', type=float)
    parser.add_argument('--bed')
    parser.add_argument('--summary')
    parser.add_argument('--dp-low', type=float, default=0.5)
    parser.add_argument('--dp-high', type=float, default=1.5)
    parser.add_argument('--exhet-f', type=float, default=-0.95)
    parser.add_argument('--exhet-p', type=float, default=1e-6)
    parser.add_argument('--exhet-pad', type=int, default=5000)
    parser.add_argument('--min-called', type=int, default=10)
    args = parser.parse_args()
    if args.command == 'median':
        print(median_from_stream(sys.stdin))
        return
    if args.median is None or not args.bed or not args.summary:
        parser.error('mask needs --median, --bed and --summary')
    with open(args.bed, 'w') as out:
        stats = mask(sys.stdin, out, args.median, args)
    with open(args.summary, 'w') as handle:
        handle.write('Metric\tValue\n')
        for key in ['sites', 'median_dp', 'dp_min_kept', 'dp_max_kept', 'dp_missing', 'dp_low',
                    'dp_high', 'excess_het', 'intervals', 'masked_bp']:
            handle.write(f'{key}\t{stats[key]}\n')


if __name__ == '__main__':
    main()
