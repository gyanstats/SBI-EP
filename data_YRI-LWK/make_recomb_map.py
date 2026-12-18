"""
Makes the recombination map for the human simulator: the African-American map of Hinch et al. (2011), which is on
hg18 (NCBI Build 36), lifted over to GRCh38, as make_bmap_bed.py lifts the B-map:

    python make_recomb_map.py --map AAmap.chr1.txt --chain hg18ToHg38.over.chain.gz --liftover ./liftOver

The inputs, downloaded once:
    AAmap.chr1.txt             Hinch et al.'s map of chr1: a header line, then per marker its position on hg18 (bp)
                               and its genetic position (cM)
    hg18ToHg38.over.chain.gz   UCSC's chain from hg18 to GRCh38
        wget https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz
    liftOver                   UCSC's liftOver program (Hinrichs et al. 2006), as for make_bmap_bed.py

The steps:
 1. The markers are read, and checked to be a map: positions strictly increasing, cM never decreasing.
 2. Each marker, as the 1-bp BED interval [position - 1, position), is lifted to GRCh38 by liftOver
    (-minMatch=0.95, its default, as make_bmap_bed.py; a 1-bp interval either maps or fails).
 3. Dropped: markers that fail (with liftOver's reason), that land on another chromosome or contig, and markers that
    land on the same GRCh38 position as another marker (all of them).
 4. Along GRCh38 the cM must not decrease. Where the assembly changed the order of a stretch between the builds (an
    inversion, or a stretch moved), they do. The largest set of markers whose cM do not decrease along GRCh38 is kept
    (the longest non-decreasing subsequence), and the others are dropped: as few markers as possible are lost, and
    the result is a map.
 5. The rate between neighbouring kept markers is their cM difference over their GRCh38 distance. Where the liftover
    changed the distance between neighbours (bases inserted or deleted between the builds), the rate changes with
    it; the number of intervals whose length changed by more than 10% is reported, not filtered.

The output (--out, by default AAmap_chr1_GRCh38.txt next to this script) is in HapMap format, as the cats maps
(recombination_map_chr*.txt) and msprime.RateMap.read_hapmap read it: a header line, then per marker
    Chromosome  Position(bp)  Rate(cM/Mb)  Map(cM)
with the position on GRCh38 (1-based), the rate from this marker to the next (0 on the last) and the genetic
position as in Hinch et al.'s map (not shifted). The counts (markers read, lifted, dropped and why, cM and bp
spanned) are printed and written to <out without .txt>.counts.txt.
"""
import argparse
import bisect
import gzip
import os
import subprocess
import sys
import tempfile
from collections import Counter

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def open_text(path):
    return gzip.open(path, 'rt') if path.endswith('.gz') else open(path)


def read_map(path):
    """Positions (bp) and genetic positions (cM) of the markers of a map with a header line."""
    with open_text(path) as f:
        header = next(f)
        rows = np.array([l.split()[:2] for l in f if l.strip()], dtype=float)
    pos, cm = rows[:, 0].astype(np.int64), rows[:, 1]
    if np.any(np.diff(pos) <= 0):
        raise SystemExit(f'{path}: positions not strictly increasing')
    if np.any(np.diff(cm) < 0):
        raise SystemExit(f'{path}: cM decreasing somewhere, not a genetic map')
    return header.strip(), pos, cm


def longest_nondecreasing(values):
    """Indices of a longest non-decreasing subsequence of values (O(n log n), patience sorting)."""
    tails, tails_idx, prev = [], [], np.full(len(values), -1)
    for i, v in enumerate(values):
        k = bisect.bisect_right(tails, v)
        if k == len(tails):
            tails.append(v)
            tails_idx.append(i)
        else:
            tails[k], tails_idx[k] = v, i
        prev[i] = tails_idx[k - 1] if k > 0 else -1
    out, i = [], tails_idx[-1] if tails_idx else -1
    while i >= 0:
        out.append(i)
        i = prev[i]
    return np.array(out[::-1], dtype=np.int64)


def lift(pos, chrom, chain, liftover, min_match):
    """liftOver of the 1-bp intervals of the markers: for each marker, its GRCh38 chromosome and position (None and
    -1 if it failed), and the reason of each failure."""
    new_chrom, new_pos, reason = [None] * len(pos), np.full(len(pos), -1, dtype=np.int64), {}
    with tempfile.TemporaryDirectory() as tmp:
        old_bed, new_bed, failed_bed = (os.path.join(tmp, f) for f in ('old.bed', 'new.bed', 'failed.bed'))
        with open(old_bed, 'w') as f:
            for i, p in enumerate(pos):
                f.write(f'{chrom}\t{p - 1}\t{p}\tm{i}\n')
        cmd = [liftover, f'-minMatch={min_match:g}', old_bed, chain, new_bed, failed_bed]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode != 0:
            raise SystemExit(f'liftOver failed ({" ".join(cmd)}):\n{r.stderr}')
        with open(new_bed) as f:
            for line in f:
                c, s, e, name = line.split()[:4]
                i = int(name[1:])
                new_chrom[i], new_pos[i] = c, int(e)              # BED end = the 1-based position
        why = 'unknown'
        with open(failed_bed) as f:
            for line in f:
                if line.startswith('#'):
                    why = line[1:].strip()
                elif line.strip():
                    reason[int(line.split()[3][1:])] = why
    return new_chrom, new_pos, reason


def main():
    p = argparse.ArgumentParser(description=__doc__.split('\n\n')[0])
    p.add_argument('--map', default=os.path.join(HERE, 'AAmap.chr1.txt'), help="Hinch et al.'s map of one chromosome")
    p.add_argument('--chain', default=os.path.join(HERE, 'hg18ToHg38.over.chain.gz'))
    p.add_argument('--liftover', default='liftOver', help='the liftOver program (default: liftOver on the PATH)')
    p.add_argument('--chrom', default='chr1', help='the chromosome of the map')
    p.add_argument('--min-match', type=float, default=0.95, help="liftOver's -minMatch")
    p.add_argument('--out', default=None, help='output map (default: AAmap_<chrom>_GRCh38.txt next to this script)')
    args = p.parse_args()
    out = args.out or os.path.join(HERE, f'AAmap_{args.chrom}_GRCh38.txt')

    header, pos, cm = read_map(args.map)
    n = len(pos)
    report = [f'Recombination map of GRCh38 {args.chrom}: {os.path.basename(args.map)} (Hinch et al. 2011, hg18) '
              f'lifted over with {os.path.basename(args.chain)}, liftOver -minMatch={args.min_match:g}',
              f'made by {" ".join([os.path.basename(sys.argv[0])] + sys.argv[1:])}',
              f'{os.path.basename(args.map)} (header: {header}): {n:,} markers, {pos[0]:,} to {pos[-1]:,} bp, '
              f'{cm[0]:.3f} to {cm[-1]:.3f} cM']

    new_chrom, new_pos, reason = lift(pos, args.chrom, args.chain, args.liftover, args.min_match)
    failed = np.array([c is None for c in new_chrom])
    elsewhere = np.array([c is not None and c != args.chrom for c in new_chrom])
    on = ~failed & ~elsewhere
    report.append(f'  lifted to {args.chrom}: {on.sum():,}')
    report.append(f'  lifted to another chromosome or contig (dropped): {elsewhere.sum():,}')
    report.append(f'  not lifted (dropped): {failed.sum():,}')
    for why, k in Counter(reason.values()).most_common():
        report.append(f'    {why}: {k:,}')

    # markers that share a GRCh38 position: all dropped
    idx = np.flatnonzero(on)
    counts = Counter(new_pos[idx].tolist())
    dup = np.array([counts[x] > 1 for x in new_pos[idx]], dtype=bool)
    report.append(f'  on the same GRCh38 position as another marker (dropped): {dup.sum():,}')
    idx = idx[~dup]

    # along GRCh38, the longest run of markers whose cM do not decrease
    idx = idx[np.argsort(new_pos[idx], kind='stable')]
    keep = idx[longest_nondecreasing(cm[idx])]
    report.append(f'  out of order along GRCh38, cM decreasing (dropped): {len(idx) - len(keep):,}')
    report.append(f'  kept: {len(keep):,} of {n:,} ({100 * len(keep) / n:.2f}%)')

    p38, c38 = new_pos[keep], cm[keep]
    d38, d18 = np.diff(p38), np.diff(pos[keep])
    changed = np.abs(d38 / d18 - 1) > 0.1
    report.append(f'GRCh38 {args.chrom}: {p38[0]:,} to {p38[-1]:,} bp, {c38[0]:.3f} to {c38[-1]:.3f} cM '
                  f'({c38[-1] - c38[0]:.3f} cM, against {cm[-1] - cm[0]:.3f} in the input)')
    report.append(f'  intervals between neighbouring kept markers whose length changed by more than 10% in the '
                  f'liftover: {changed.sum():,} of {len(d38):,} (their rates change with their lengths; '
                  f'{np.diff(c38)[changed].sum():.3f} cM in them)')

    rate = np.append(np.diff(c38) / d38 * 1e6, 0.0)                     # cM/Mb, to the next marker
    with open(out, 'w') as f:
        f.write('Chromosome\tPosition(bp)\tRate(cM/Mb)\tMap(cM)\n')
        for x, r_, c in zip(p38, rate, c38):
            f.write(f'{args.chrom}\t{x}\t{r_:.6f}\t{c:.6f}\n')
    report.append(f'wrote {out}')
    counts_file = out[:-4] + '.counts.txt' if out.endswith('.txt') else out + '.counts.txt'
    with open(counts_file, 'w') as f:
        f.write('\n'.join(report) + '\n')
    print('\n'.join(report + [f'wrote {counts_file}']))


if __name__ == '__main__':
    main()
