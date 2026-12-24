#!/usr/bin/env python3
"""Summarize PLINK --homozyg output: FROH and ROH length classes per sample and population.

autosome-length: sum of autosome lengths, read from a FASTA index (.fai) or VCF ##contig lines.
FROH = total ROH length / autosomal genome length (McQuillan et al. 2008).
"""
import argparse
import gzip
import re
import statistics
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from metadata import load_metadata  # noqa: E402

CLASSES = [(0, 1), (1, 2), (2, 5), (5, 10), (10, float('inf'))]
LABELS = ['le1Mb', '1to2Mb', '2to5Mb', '5to10Mb', 'gt10Mb']


def autosome_ids(path):
    ids = []
    for line in Path(path).read_text().splitlines():
        fields = line.split()
        if line.startswith('#') or len(fields) != 2:
            continue
        ids.append(fields[0])
    return ids


def autosome_length(ids, fai=None, vcf=None):
    lengths = {}
    if fai and Path(fai).is_file():
        for line in Path(fai).read_text().splitlines():
            fields = line.split('\t')
            lengths[fields[0]] = int(fields[1])
    elif vcf:
        opener = gzip.open if str(vcf).endswith('.gz') else open
        with opener(vcf, 'rt') as handle:
            for line in handle:
                if not line.startswith('#'):
                    break
                match = re.match(r'##contig=<ID=([^,>]+),length=(\d+)', line)
                if match:
                    lengths[match.group(1)] = int(match.group(2))
    missing = [i for i in ids if i not in lengths]
    if missing:
        raise ValueError('No length for autosome(s): ' + ' '.join(missing[:5]) + ' - set REF_FAI.')
    return sum(lengths[i] for i in ids)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--hom', required=True)
    parser.add_argument('--fam', required=True)
    parser.add_argument('--meta', required=True)
    parser.add_argument('--group', default='Group Label')
    parser.add_argument('--autosomes', required=True)
    parser.add_argument('--fai')
    parser.add_argument('--vcf')
    parser.add_argument('--out', required=True)
    args = parser.parse_args()
    mapping, _ = load_metadata(args.meta, args.group)
    genome = autosome_length(autosome_ids(args.autosomes), args.fai, args.vcf)
    samples = [line.split()[1] for line in Path(args.fam).read_text().splitlines() if line.strip()]
    per = {s: {'n': 0, 'kb': 0.0, **{f'n_{l}': 0 for l in LABELS}, **{f'kb_{l}': 0.0 for l in LABELS}}
           for s in samples}
    with open(args.hom) as handle:
        header = handle.readline().split()
        iid, kb_col = header.index('IID'), header.index('KB')
        for line in handle:
            fields = line.split()
            if not fields:
                continue
            sample, kb = fields[iid], float(fields[kb_col])
            mb = kb / 1000
            label = next(l for (lo, hi), l in zip(CLASSES, LABELS) if lo < mb <= hi or (lo == 0 and mb <= hi))
            rec = per[sample]
            rec['n'] += 1; rec['kb'] += kb; rec[f'n_{label}'] += 1; rec[f'kb_{label}'] += kb
    out = Path(args.out)
    with (out / 'per_sample_roh.tsv').open('w') as handle:
        handle.write('Sample\tPopulation\tN_ROH\tTotal_Mb\tFROH\t' +
                     '\t'.join(f'N_{l}' for l in LABELS) + '\t' + '\t'.join(f'FROH_{l}' for l in LABELS) + '\n')
        for s in samples:
            r = per[s]
            handle.write(f'{s}\t{mapping.get(s, "NA")}\t{r["n"]}\t{r["kb"]/1000:.2f}\t{r["kb"]*1000/genome:.5f}\t' +
                         '\t'.join(str(r[f'n_{l}']) for l in LABELS) + '\t' +
                         '\t'.join(f'{r[f"kb_{l}"]*1000/genome:.5f}' for l in LABELS) + '\n')
    pops = sorted(set(mapping.get(s, 'NA') for s in samples))
    with (out / 'population_roh.tsv').open('w') as handle:
        handle.write('Population\tN\tMean_N_ROH\tMean_FROH\tSD_FROH\tMin_FROH\tMax_FROH\n')
        for p in pops:
            members = [s for s in samples if mapping.get(s, 'NA') == p]
            froh = [per[s]['kb'] * 1000 / genome for s in members]
            nroh = [per[s]['n'] for s in members]
            sd = statistics.stdev(froh) if len(froh) > 1 else float('nan')
            handle.write(f'{p}\t{len(members)}\t{statistics.mean(nroh):.1f}\t{statistics.mean(froh):.5f}\t'
                         f'{sd:.5f}\t{min(froh):.5f}\t{max(froh):.5f}\n')
    print(f'Autosomal genome length used for FROH: {genome} bp')


if __name__ == '__main__':
    main()
