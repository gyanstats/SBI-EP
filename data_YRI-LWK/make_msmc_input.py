"""
Turns the YRI and LWK VCF (from extract_YRI_LWK.sh) into a file like the cats data (cats_data/msmc_input_*.txt),
for the summary statistics: one line per SNP, tab-separated,

    chromosome   position   callable sites since the previous line (this one included)   alleles

with the alleles of the 414 haplotypes in the order of popinfo_YRI_LWK.txt: the 108 YRI (two haplotypes each),
then the 99 LWK, as the cats files have the wildcats, then the domestics. This is MSMC's input format. A site is
callable if it passes every --accessible file and is in none of the --exclude regions. As Cousins & Durvasula
(2025), the strict mask and B >= 0.8 (the file of make_bmap_bed.py), and nothing excluded:

    python make_msmc_input.py --accessible 20160622.chr1.mask.fasta.gz Bmap_CADD_bestfit_B0.8_chr1_GRCh38.bed.gz \
        --out msmc_input_YRI_LWK_chr1_B0.8.txt.gz

An --accessible file is the 1000 Genomes strict mask (StrictMask/ of 20160622_genome_mask_GRCh38) as its FASTA,
whose positions marked P passed every filter, or a BED of the sites that pass (the strict mask's, or the B-map's).
The --exclude files (e.g. coding, gencode.v46.basic.annotation.gtf.gz, or low-complexity, LCR-hs38.bed.gz) are
BEDs, or GTFs, whose CDS features are taken. All can be plain or gzipped; lines starting with # are skipped. Only
SNPs at callable sites that vary among the 207 individuals are written. A position with two records (a site with
two ALT alleles among them, split into two lines in the VCF) or with a missing genotype is made not callable. The
output is gzipped, or it would be too big for GitHub: read it with gzip.open(name, 'rt') where the cats files are
read with open(name). The counts printed (sites passing each file, SNPs written or left out and why, callable
sites) are also written to <out without .txt.gz>.counts.txt.

The callable positions themselves, after the SNPs have been read (a position with two records or a missing
genotype is not callable), are written as a gzipped BED, <out without .txt.gz>.callable.bed.gz (--callable-bed): one
line per run of consecutive callable positions, chromosome, start (0-based) and end (excluded). The simulator uses it
to keep exactly the simulated sites at callable positions, where the data file gives only how many callable sites
lie between SNPs.
"""
import argparse
import gzip
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def mark(callable_, path, chrom, start, value):
    """Sets callable_ (index i is position start + i, 1-based) to value over the intervals of chrom in a BED file,
    or in the CDS features of a GTF. Returns the number of intervals that overlap the region."""
    gtf = '.gtf' in os.path.basename(path)
    n = 0
    with open_text(path) as f:
        for line in f:
            if line.startswith(('#', 'track', 'browser')):
                continue
            p = line.rstrip('\n').split('\t')
            if p[0] != chrom or (gtf and p[2] != 'CDS'):
                continue
            # BED is 0-based, end excluded; GTF is 1-based, end included: both give the slice [lo, hi) here
            lo, hi = (int(p[3]) - 1, int(p[4])) if gtf else (int(p[1]), int(p[2]))
            lo, hi = max(lo - (start - 1), 0), min(hi - (start - 1), len(callable_))
            if lo < hi:
                callable_[lo:hi] = value
                n += 1
    return n


def is_fasta(path):
    return path.removesuffix('.gz').endswith(('.fa', '.fasta'))


def mark_fasta(callable_, path, chrom, start):
    """Makes callable_ True where a 1000 Genomes mask FASTA has P (passed every filter) for chrom. Returns the
    number of such sites in the region."""
    names, end = {chrom, chrom.removeprefix('chr')}, start - 1 + len(callable_)
    parts, n, inside = [], 0, False
    with (gzip.open(path, 'rb') if path.endswith('.gz') else open(path, 'rb')) as f:
        for line in f:
            if line.startswith(b'>'):
                if inside:
                    break
                inside = line[1:].split()[0].decode() in names
            elif inside:
                parts.append(line.rstrip())
                n += len(parts[-1])
                if n >= end:
                    break
    if not parts:
        raise SystemExit(f'{chrom} not in {path}')
    passed = np.frombuffer(b''.join(parts)[start - 1:end], dtype='S1') == b'P'
    callable_[:len(passed)] |= passed
    return int(passed.sum())


def single_records(lines, callable_, start, counts):
    """The VCF records (split into 10 fields, the genotypes left as one string) at positions with one record, in
    order; positions with more than one are made not callable."""
    held, extra = None, False
    for line in lines:
        p = line.split('\t', 9)
        pos = int(p[1])
        if held is not None and pos == int(held[1]):
            extra = True
            continue
        if held is not None:
            if extra:
                callable_[int(held[1]) - start] = False
                counts['two records'] += 1
            else:
                yield held
        held, extra = p, False
    if held is not None:
        if extra:
            callable_[int(held[1]) - start] = False
            counts['two records'] += 1
        else:
            yield held


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--vcf', default=os.path.join(HERE, 'YRI_LWK_chr1.vcf.gz'))
    p.add_argument('--popinfo', default=os.path.join(HERE, 'popinfo_YRI_LWK.txt'))
    p.add_argument('--region', default='chr1:1-248956422', help='as in extract_YRI_LWK.sh: all of GRCh38 chr1')
    p.add_argument('--accessible', required=True, nargs='+',
                   help='files of the sites that pass, all of which a callable site must pass: the 1000 Genomes '
                        'strict mask as its FASTA (P: passed) or BED, and BEDs such as the B-map file')
    p.add_argument('--exclude', nargs='*', default=[], help='BEDs, or GTFs (their CDS), of sites to leave out')
    p.add_argument('--out', default=os.path.join(HERE, 'msmc_input_YRI_LWK_chr1.txt.gz'))
    p.add_argument('--callable-bed', default=None,
                   help='BED of the callable positions (default: <out without .txt.gz>.callable.bed.gz)')
    args = p.parse_args()
    callable_bed = args.callable_bed or args.out.removesuffix('.gz').removesuffix('.txt') + '.callable.bed.gz'

    chrom, span = args.region.split(':')
    start, end = (int(x.replace(',', '')) for x in span.split('-'))

    report = []                     # the lines printed, also written to the counts file

    def say(line):
        print(line)
        report.append(line)

    say('make_msmc_input.py ' + ' '.join(sys.argv[1:]))

    # The callable sites of the region: passing every accessible file, and not excluded
    callable_ = np.ones(end - start + 1, dtype=bool)
    for path in args.accessible:
        passed = np.zeros_like(callable_)
        if is_fasta(path):
            mark_fasta(passed, path, chrom, start)
            intervals = ''
        else:
            intervals = f' ({mark(passed, path, chrom, start, True):,} intervals)'
        callable_ &= passed
        say(f'{path}: {passed.sum():,} of the {len(passed):,} sites of {args.region} pass{intervals}; '
            f'{callable_.sum():,} pass it and the files before it')
    for path in args.exclude:
        before = callable_.sum()
        n = mark(callable_, path, chrom, start, False)
        say(f'{path}: {n:,} intervals excluded, {before - callable_.sum():,} callable sites fewer')
    say(f'callable: {callable_.sum():,} of the {len(callable_):,} sites')

    samples = [l.split()[0] for l in open(args.popinfo) if l.strip()]
    counts = {'written': 0, 'not callable': 0, 'two records': 0, 'missing genotype or not a SNP': 0,
              'not varying': 0}
    last = -1                       # index of the last written SNP
    with open_text(args.vcf) as f, gzip.open(args.out, 'wt') as out:
        for line in f:
            if line.startswith('#CHROM'):
                header = line.rstrip('\n').split('\t')[9:]
                missing = [s for s in samples if s not in header]
                if missing:
                    raise SystemExit(f'{len(missing)} samples of {args.popinfo} not in {args.vcf}: {missing[:5]}')
                cols = [header.index(s) for s in samples]
                break
        lines = (l for l in f if l.split('\t', 2)[0] == chrom and start <= int(l.split('\t', 2)[1]) <= end)
        for rec in single_records(lines, callable_, start, counts):
            i = int(rec[1]) - start
            if not callable_[i]:
                counts['not callable'] += 1
                continue
            ref, alt = rec[3], rec[4]
            gts = rec[9].rstrip('\n').split('\t')
            gts = [gts[c] if rec[8] == 'GT' else gts[c].split(':', 1)[0] for c in cols]
            if len(ref) != 1 or len(alt) != 1 or any(len(g) != 3 or '.' in g for g in gts):
                callable_[i] = False
                counts['missing genotype or not a SNP'] += 1
                continue
            haps = ''.join(g[0] + g[2] for g in gts)
            if '0' not in haps or '1' not in haps:
                counts['not varying'] += 1     # stays callable: counted in the next line
                continue
            out.write(f'{chrom}\t{rec[1]}\t{np.count_nonzero(callable_[last + 1:i + 1])}\t'
                      f'{haps.translate({48: ref, 49: alt})}\n')
            last = i
            counts['written'] += 1

    say(', '.join(f'{k} {v:,}' for k, v in counts.items()) + ' (SNPs)')
    say(f'{args.out}: {counts["written"]:,} SNPs of {2 * len(samples)} haplotypes; {callable_[:last + 1].sum():,} '
        f'callable sites up to the last SNP, {callable_[last + 1:].sum():,} after it (not in the file), so '
        f'{callable_[:last + 1].sum() // 500_000} full batches of 500 kb')
    # The callable positions, as runs: [start, end) 0-based, from the final callable_ (index i is position start + i)
    edges = np.flatnonzero(np.diff(np.concatenate([[0], callable_.view(np.int8), [0]])))
    runs = edges.reshape(-1, 2)                                   # [first, last + 1) indices of each run
    with gzip.open(callable_bed, 'wt') as f:
        for a, b in runs:
            f.write(f'{chrom}\t{start - 1 + a}\t{start - 1 + b}\n')
    say(f'{callable_bed}: {len(runs):,} runs of callable positions, {int((runs[:, 1] - runs[:, 0]).sum()):,} '
        f'positions')
    counts_file = args.out.removesuffix('.gz').removesuffix('.txt') + '.counts.txt'
    with open(counts_file, 'w') as f:
        f.writelines(line + '\n' for line in report)
    print(f'counts written to {counts_file}')


if __name__ == '__main__':
    main()
