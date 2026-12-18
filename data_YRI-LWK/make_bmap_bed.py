"""
Makes the B-map file for make_msmc_input.py: the positions of a GRCh38 chromosome (chr1 by default) to keep, those
with background-selection B >= 0.8 in Murphy et al.'s (2023) map, lifted over from hg19 (GRCh37), as Cousins &
Durvasula (2025) did ("Positions that could not be confidently lifted over were excluded from the analysis"):

    python make_bmap_bed.py --bmap CADD_bestfit.tar.gz --chain hg19ToHg38.over.chain.gz --liftover ./liftOver

The inputs, downloaded once:
    CADD_bestfit.tar.gz       Murphy et al.'s best-fitting CADD-based map, inferred in YRI (or its chr1.bmap.txt)
        wget https://raw.githubusercontent.com/sellalab/HumanLinkedSelectionMaps/master/Bmaps/CADD_bestfit.tar.gz
    hg19ToHg38.over.chain.gz  UCSC's chain from hg19 to GRCh38
        wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
    liftOver                  UCSC's liftOver program (Hinrichs et al. 2006), for Linux:
        wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver && chmod +x liftOver
        (other builds are under admin/exe/; or conda install -c bioconda ucsc-liftover)

The steps:
 1. The map's rows are [B, length], B from 0 to 1000 (717 is B = 0.717), the segments in order along hg19 chr1.
    Each position is B >= 0.8 or B < 0.8 (0.8 itself is kept: Cousins & Durvasula's code drops B < 0.8).
 2. hg19 chr1 is cut into pieces of 100 bp (--piece) within runs of one class, so each piece is all B >= 0.8 or all
    B < 0.8. Both classes are lifted, so that a B < 0.8 piece landing where a B >= 0.8 piece lands shows up as an
    overlap.
 3. liftOver lifts each piece to GRCh38 with -minMatch=0.95 (its default, made explicit): a piece fails if under
    95% of its bases map. A failed piece is dropped, so the positions it would have covered get no piece. hg19's
    gaps (runs of N, which the map also covers) are among the pieces that fail.
 4. Pieces landing on another chromosome or contig are dropped. Only hg19 chr1 is lifted, so a GRCh38 chr1 position
    whose hg19 counterpart is on another chromosome gets no piece either.
 5. A GRCh38 chr1 position is kept if exactly one piece covers it and that piece is B >= 0.8. Positions covered by
    no piece, by two or more, or by one B < 0.8 piece are left out.

The output (--out, by default Bmap_<map>_B0.8_chr1_GRCh38.bed.gz next to this script) is a gzipped BED of the kept
positions, for make_msmc_input.py --accessible alongside the strict mask. Its first lines (starting with #) record
the inputs, the settings and how many bases went where: on hg19, by class, lifted to chr1, lifted elsewhere, or not
lifted with liftOver's reason; on GRCh38, kept or left out for each reason, over the whole chromosome and over
--region (the region of extract_YRI_LWK.sh). The same lines are printed.
"""
import argparse
import gzip
import os
import subprocess
import sys
import tarfile
import tempfile
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_bmap(path, chrom):
    """B (0-1000) and length of each segment of chrom's map, from its .bmap.txt or a tar.gz holding it."""
    if path.endswith(('.tar.gz', '.tgz')):
        with tarfile.open(path) as tar:
            members = [m for m in tar.getmembers() if m.isfile() and os.path.basename(m.name) == f'{chrom}.bmap.txt']
            if len(members) != 1:
                raise SystemExit(f'{path}: {len(members)} files named {chrom}.bmap.txt, expected one')
            text = tar.extractfile(members[0]).read().decode()
    else:
        with open_text(path) as f:
            text = f.read()
    rows = np.array([l.split() for l in text.splitlines() if l.strip()], dtype=np.int64)
    b, length = rows[:, 0], rows[:, 1]
    if b.min() < 0 or b.max() > 1000 or length.min() <= 0:
        raise SystemExit(f'{path}: B outside 0-1000 or a segment of length <= 0; not a map of [B, length] rows?')
    return b, length


def chain_sizes(path, chrom):
    """The length of chrom in the chain's old assembly (hg19) and in its new one (GRCh38), from its chain lines."""
    old = new = None
    with open_text(path) as f:
        for line in f:
            if line.startswith('chain'):
                p = line.split()        # chain score tName tSize tStrand tStart tEnd qName qSize ...
                if p[2] == chrom:
                    old = int(p[3])
                if p[7] == chrom:
                    new = int(p[8])
    if old is None or new is None:
        raise SystemExit(f'{path}: no chain from or to {chrom}')
    return old, new


def pieces(b, length, threshold, piece):
    """hg19 pieces of at most `piece` bp, within runs of segments of one class (B >= threshold or not): their start
    and end (0-based, end excluded) and class (True: B >= threshold)."""
    end = np.cumsum(length)
    start = end - length
    keep = b >= threshold
    first = np.r_[0, np.flatnonzero(keep[1:] != keep[:-1]) + 1]          # first segment of each run
    last = np.r_[first[1:], len(b)] - 1
    run_start, run_end, run_keep = start[first], end[last], keep[first]
    n = -(-(run_end - run_start) // piece)                                 # pieces per run, rounded up
    run = np.repeat(np.arange(len(n)), n)
    offset = np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n)
    p_start = run_start[run] + offset * piece
    return p_start, np.minimum(p_start + piece, run_end[run]), run_keep[run]


def coverage(start, end, keep):
    """Splits the positions covered by the intervals [start, end) into segments [seg_start, seg_end) with the number
    of intervals covering them (n) and how many of those are keep intervals (n_keep)."""
    pos = np.r_[start, end]
    breaks, at = np.unique(pos, return_inverse=True)
    d = np.zeros(len(breaks), dtype=np.int64)
    d_keep = np.zeros(len(breaks), dtype=np.int64)
    one = np.ones(len(start), dtype=np.int64)
    kept = np.asarray(keep, dtype=np.int64)
    np.add.at(d, at, np.r_[one, -one])
    np.add.at(d_keep, at, np.r_[kept, -kept])
    return breaks[:-1], breaks[1:], np.cumsum(d)[:-1], np.cumsum(d_keep)[:-1]


def clipped(start, end, lo, hi):
    """Total length of the intervals [start, end) inside [lo, hi)."""
    return int(np.maximum(np.minimum(end, hi) - np.maximum(start, lo), 0).sum())


def merge(start, end):
    """Merges touching intervals (sorted, not overlapping)."""
    if len(start) == 0:
        return start, end
    cut = np.flatnonzero(start[1:] != end[:-1]) + 1
    return start[np.r_[0, cut]], end[np.r_[cut - 1, len(end) - 1]]


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--bmap', required=True, help="Murphy et al.'s map: CADD_bestfit.tar.gz, or its <chrom>.bmap.txt")
    p.add_argument('--chain', required=True, help='hg19ToHg38.over.chain.gz')
    p.add_argument('--liftover', default='liftOver', help='the liftOver program (default: liftOver on the PATH)')
    p.add_argument('--chrom', default='chr1')
    p.add_argument('--min-b', type=float, default=0.8, help='positions with B below this are left out')
    p.add_argument('--piece', type=int, default=100, help='length of the pieces lifted (bp)')
    p.add_argument('--min-match', type=float, default=0.95, help="liftOver's -minMatch")
    p.add_argument('--region', default='chr1:1-100000000', help='also count over this region (1-based, inclusive)')
    p.add_argument('--out', default=None, help='default: Bmap_<map>_B<min-b>_<chrom>_GRCh38.bed.gz next to this script')
    p.add_argument('--tmp', default=None, help='folder for the temporary files (default: the system one)')
    args = p.parse_args()

    name = os.path.basename(args.bmap)
    label = (name.removesuffix('.tar.gz').removesuffix('.tgz') if name.endswith(('.tar.gz', '.tgz'))
             else os.path.basename(os.path.dirname(os.path.abspath(args.bmap))))
    out = args.out or os.path.join(HERE, f'Bmap_{label}_B{args.min_b:g}_{args.chrom}_GRCh38.bed.gz')
    r_chrom, r_span = args.region.split(':')
    r_lo, r_hi = (int(x.replace(',', '')) for x in r_span.split('-'))
    r_lo -= 1                                                              # 0-based, end excluded
    if r_chrom != args.chrom:
        raise SystemExit(f'--region {args.region} is not on {args.chrom}')
    threshold = round(args.min_b * 1000)

    # 1. The map, checked against hg19's length of the chromosome
    b, length = read_bmap(args.bmap, args.chrom)
    old_len, new_len = chain_sizes(args.chain, args.chrom)
    if length.sum() != old_len:
        raise SystemExit(f'{args.bmap}: the segments add up to {length.sum():,} bp, but hg19 {args.chrom} is '
                         f'{old_len:,} bp in {args.chain}')

    # 2. The pieces
    p_start, p_end, p_keep = pieces(b, length, threshold, args.piece)
    p_len = p_end - p_start
    n = len(p_start)

    # 3. liftOver
    with tempfile.TemporaryDirectory(dir=args.tmp) as tmp:
        old_bed, new_bed, failed_bed = (os.path.join(tmp, f) for f in ('hg19.bed', 'grch38.bed', 'failed.bed'))
        with open(old_bed, 'w') as f:
            f.writelines(f'{args.chrom}\t{s}\t{e}\t{i}\n' for i, (s, e) in enumerate(zip(p_start.tolist(),
                                                                                       p_end.tolist())))
        cmd = [args.liftover, f'-minMatch={args.min_match:g}', old_bed, args.chain, new_bed, failed_bed]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f'liftOver failed:\n{r.stdout}{r.stderr}')

        fate = np.full(n, -1)                       # 0: lifted to the chromosome, 1: lifted elsewhere, 2: failed
        reason = {}                                 # id of a failed piece: liftOver's reason
        new_id, new_start, new_end = [], [], []
        with open(new_bed) as f:
            for line in f:
                q = line.split('\t')
                i = int(q[3])
                if fate[i] != -1:
                    raise SystemExit(f'liftOver gave piece {i} twice')
                if q[0] == args.chrom:
                    fate[i] = 0
                    new_id.append(i)
                    new_start.append(int(q[1]))
                    new_end.append(int(q[2]))
                else:
                    fate[i] = 1
        why = None
        with open(failed_bed) as f:
            for line in f:
                if line.startswith('#'):
                    why = line[1:].strip()
                    continue
                i = int(line.split('\t')[3])
                if fate[i] != -1:
                    raise SystemExit(f'liftOver gave piece {i} twice')
                fate[i] = 2
                reason[i] = why
    if (fate == -1).any():
        raise SystemExit(f'liftOver lost {(fate == -1).sum()} pieces')

    # 4-5. GRCh38: the pieces on the chromosome, and which positions exactly one B >= 0.8 piece covers
    new_id = np.array(new_id, dtype=np.int64)
    s, e, k, k_keep = coverage(np.array(new_start, dtype=np.int64), np.array(new_end, dtype=np.int64),
                               p_keep[new_id])
    kept = (k == 1) & (k_keep == 1)
    low = (k == 1) & (k_keep == 0)
    many = k >= 2
    covered = k >= 1
    out_start, out_end = merge(s[kept], e[kept])

    # The counts
    def bp(x, total):
        return f'{x:,} bp ({100 * x / total:.2f}%)' if total else f'{x:,} bp'

    lines = [f'Positions of GRCh38 {args.chrom} to keep: B >= {args.min_b:g} in the B-map {name} (hg19), lifted to '
             f'GRCh38, each covered by exactly one lifted piece',
             f'made by make_bmap_bed.py --bmap {name} --chain {os.path.basename(args.chain)} --chrom {args.chrom} '
             f'--min-b {args.min_b:g} --piece {args.piece} --min-match {args.min_match:g} --region {args.region}',
             f'hg19 {args.chrom}: {old_len:,} bp, {len(b):,} map segments, cut into {n:,} pieces of up to '
             f'{args.piece} bp; liftOver -minMatch={args.min_match:g}']
    for cls, label_ in ((True, f'B >= {args.min_b:g}'), (False, f'B < {args.min_b:g}')):
        c = p_keep == cls
        total = int(p_len[c].sum())
        lines.append(f'  {label_}: {bp(total, old_len)} of hg19 {args.chrom}')
        lines.append(f'    lifted to {args.chrom}: {bp(int(p_len[c & (fate == 0)].sum()), total)}')
        lines.append(f'    lifted to another chromosome or contig (dropped): '
                     f'{bp(int(p_len[c & (fate == 1)].sum()), total)}')
        lines.append(f'    not lifted: {bp(int(p_len[c & (fate == 2)].sum()), total)}')
        by_reason = defaultdict(int)
        for i in np.flatnonzero(c & (fate == 2)).tolist():
            by_reason[reason[i]] += int(p_len[i])
        for why_, x in sorted(by_reason.items(), key=lambda t: -t[1]):
            lines.append(f'      {why_}: {bp(x, total)}')
    lines.append(f'GRCh38 {args.chrom}: {new_len:,} bp | {args.region}: {r_hi - r_lo:,} bp')
    for label_, x in ((f'kept (one piece, B >= {args.min_b:g})', kept),
                      (f'left out: one piece, B < {args.min_b:g}', low),
                      ('left out: two or more pieces', many)):
        lines.append(f'  {label_}: {bp(int((e - s)[x].sum()), new_len)} | '
                     f'{bp(clipped(s[x], e[x], r_lo, r_hi), r_hi - r_lo)}')
    none_all = new_len - int((e - s)[covered].sum())
    none_reg = (r_hi - r_lo) - clipped(s[covered], e[covered], r_lo, r_hi)
    lines.append(f'  left out: no piece (not lifted, or no hg19 {args.chrom} counterpart): {bp(none_all, new_len)} | '
                 f'{bp(none_reg, r_hi - r_lo)}')

    with gzip.open(out, 'wt') as f:
        f.writelines(f'# {l}\n' for l in lines)
        f.writelines(f'{args.chrom}\t{a}\t{z}\n' for a, z in zip(out_start.tolist(), out_end.tolist()))
    print('\n'.join(lines))
    print(f'{out}: {len(out_start):,} intervals')


if __name__ == '__main__':
    main()
