# YRI–LWK data (chromosome 1)

Phased genomes of 108 Yoruba (YRI) and 99 Luhya (LWK) individuals from the 1000 Genomes Project's high-coverage panel (Byrska-Bishop et al. 2022), covering all of chromosome 1 on GRCh38. Only *callable* sites are kept. A site is callable if it passes the 1000 Genomes strict mask and has weak background selection (B ≥ 0.8 in the map of Murphy et al. 2023), as in Cousins & Durvasula (2025). A recombination map (Hinch et al. 2011), lifted over to GRCh38, comes with the data.

- **To use the data**, see section 1. You don't need to repeat any processing.
- **To see how the data were made**, or to redo it, see section 2.

## 1. Using the processed data

| File | Contents |
|---|---|
| `msmc_input_YRI_LWK_chr1_B0.8.txt.gz` | The SNPs: positions and the alleles of all 414 haplotypes |
| `msmc_input_YRI_LWK_chr1_B0.8.callable.bed.gz` | The callable positions |
| `msmc_input_YRI_LWK_chr1_B0.8.counts.txt` | How many sites and SNPs each filter kept or removed |
| `AAmap_chr1_GRCh38.txt` | The recombination map |
| `AAmap_chr1_GRCh38.counts.txt` | How many map markers were kept or dropped, and why |
| `popinfo_YRI_LWK.txt` | The 207 individuals and their population, in the order used in the SNP file |
| `Bmap_CADD_bestfit_B0.8_chr1_GRCh38.bed.gz` | The positions with B ≥ 0.8 (an intermediate file; not needed to use the data) |

### The SNP file

The file is in MSMC's input format: one tab-separated line per SNP.

```
chr1    <position>    <callable sites>    <alleles>
```

- **position**: the SNP's position on GRCh38, counting from 1.
- **callable sites**: the number of callable sites since the previous line, counting this SNP. The running total gives each SNP's rank among the callable sites. Over the whole file, the total is 99,780,265.
- **alleles**: 414 letters (A, C, G or T), one per haplotype. The order is:
  - the 108 YRI first (216 haplotypes), then the 99 LWK (198 haplotypes);
  - individuals in the order of `popinfo_YRI_LWK.txt`;
  - each individual's two haplotypes next to each other.

  The haplotypes are phased.

Every SNP has exactly two alleles and varies among the 414 haplotypes. No genotypes are missing. A callable site with no line in the file is treated as having the same allele in all 414 haplotypes.

Reading the file in Python:

```python
import gzip
import numpy as np

pos, n_callable, alleles = [], [], []
with gzip.open("msmc_input_YRI_LWK_chr1_B0.8.txt.gz", "rt") as f:
    for line in f:
        _, p, n, a = line.split()
        pos.append(int(p))
        n_callable.append(int(n))
        alleles.append(a)
pos = np.array(pos)
rank = np.cumsum(n_callable) - 1      # each SNP's rank among the callable sites, counting from 0
letters = np.frombuffer("".join(alleles).encode(), dtype=np.uint8).reshape(len(pos), 414)
hap = (letters == letters.max(axis=1, keepdims=True)).astype(np.int8)   # 0/1 for each haplotype
yri, lwk = hap[:, :216], hap[:, 216:]
```

Here, 1 means the allele later in the alphabet. It does not mean the ALT allele or the derived allele (see *Things to know* below).

### The callable positions

`msmc_input_YRI_LWK_chr1_B0.8.callable.bed.gz` is a BED file. Each line, `chr1  start  end`, is a run of callable positions. As in all BED files, `start` counts from 0 and `end` is excluded, so a line covers positions `start + 1` to `end` counting from 1. The file also covers the callable sites after the last SNP.

To mask simulations in the same way as the data, keep only the simulated sites at callable positions.

### The recombination map

`AAmap_chr1_GRCh38.txt` is in HapMap format: a header line, then one line per marker with these columns:

```
Chromosome  Position(bp)  Rate(cM/Mb)  Map(cM)
```

Positions are on GRCh38. Each rate applies from its marker to the next one. To load the map in msprime:

```python
import msprime
rate_map = msprime.RateMap.read_hapmap("AAmap_chr1_GRCh38.txt", rate_col=2)
```

Keep `rate_col=2`. Hinch et al.'s map does not start at 0 cM. Without this argument, msprime places all of the first marker's cM before that marker. With it, the stretch before the first marker gets an unknown rate (NaN), which is correct.

### Things to know

- **Singletons are incomplete.** The 1000 Genomes phased panel kept only variants seen at least twice among all of its 3,202 individuals. So many variants seen once among these 414 haplotypes are missing. Our analyses dropped singletons (the SBI methods) or masked them (dadi's frequency spectrum). To drop them in Python:

  ```python
  count = hap.sum(axis=1)
  keep = np.minimum(count, 414 - count) > 1
  ```
- **Alleles are not polarised.** The letters are the reference and alternative bases, but the file does not say which is which, or which one is ancestral. Use folded statistics, such as a folded frequency spectrum.
- **Our analyses used the first 99,000,000 callable sites.** This round number splits into 198 batches of 500,000 callable sites.

## 2. How the data were made

You need [bcftools](https://samtools.github.io/bcftools/), Python 3 with NumPy, and UCSC's liftOver. Run all commands in this folder. The top of each script describes its steps in more detail.

### Inputs

Where each input came from (some are also in this folder):

| Input | Source |
|---|---|
| 1000 Genomes 30x phased panel, chr1, and its index | <http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/> |
| 1000 Genomes strict mask, chr1 (`StrictMask/20160622.chr1.mask.fasta.gz`) | <http://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/> |
| Murphy et al.'s B-map (`CADD_bestfit.tar.gz`) | <https://github.com/sellalab/HumanLinkedSelectionMaps/tree/master/Bmaps> |
| Hinch et al.'s recombination map (`aamap.tar.gz`) | <https://web.archive.org/web/20161226012633/http://www.well.ox.ac.uk/~anjali/AAmap/> (see below) |
| UCSC chain files (`hg19ToHg38.over.chain.gz`, `hg18ToHg38.over.chain.gz`) | <https://hgdownload.soe.ucsc.edu/downloads.html#human> |
| UCSC's liftOver program | <http://hgdownload.cse.ucsc.edu/admin/exe/linux.x86_64/> |

`popinfo_YRI_LWK.txt` is in this folder. It lists the 108 YRI and 99 LWK among the panel's 2,504 unrelated individuals, so the YRI trio children are left out.

The recombination map's original page (`http://www.well.ox.ac.uk/~anjali/AAmap/`) no longer works, and the map isn't available anywhere else. So we downloaded it from the Wayback Machine's copy of that page, linked in the table above. Download `aamap.tar.gz` there, unpack it with `tar -xzf aamap.tar.gz`, and put `AAmap.chr1.txt` in this folder.

The other inputs can be downloaded with these commands:

```bash
# The 1000 Genomes 30x phased panel, chr1 (2.4 GB), and its index
KGP=https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV
wget $KGP/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
wget $KGP/1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz.tbi

# The 1000 Genomes strict mask, chr1, GRCh38
wget https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000_genomes_project/working/20160622_genome_mask_GRCh38/StrictMask/20160622.chr1.mask.fasta.gz

# Murphy et al.'s B-map (CADD_bestfit, on hg19)
wget https://raw.githubusercontent.com/sellalab/HumanLinkedSelectionMaps/master/Bmaps/CADD_bestfit.tar.gz

# UCSC's chain files and liftOver (the Linux build; other builds are at
# https://hgdownload.soe.ucsc.edu/admin/exe/, or use: conda install -c bioconda ucsc-liftover)
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg19/liftOver/hg19ToHg38.over.chain.gz
wget https://hgdownload.soe.ucsc.edu/goldenPath/hg18/liftOver/hg18ToHg38.over.chain.gz
wget https://hgdownload.soe.ucsc.edu/admin/exe/linux.x86_64/liftOver && chmod +x liftOver
```

### Steps

**1. Lift the B-map over to GRCh38.**

```bash
python make_bmap_bed.py --bmap CADD_bestfit.tar.gz --chain hg19ToHg38.over.chain.gz --liftover ./liftOver
```

The script does the following:

1. It cuts the hg19 map into pieces of up to 100 bp. Each piece is either all B ≥ 0.8 or all B < 0.8.
2. It lifts each piece to GRCh38 with liftOver (`-minMatch=0.95`).
3. It keeps a GRCh38 position only if exactly one piece lands on it and that piece has B ≥ 0.8.

So three kinds of position are left out:

- positions with B < 0.8;
- positions that could not be lifted over confidently;
- positions where two pieces land.

The output is `Bmap_CADD_bestfit_B0.8_chr1_GRCh38.bed.gz`. Its header lines (starting with `#`) give the counts.

**2. Extract YRI and LWK.**

```bash
bash extract_YRI_LWK.sh 1kGP_high_coverage_Illumina.chr1.filtered.SNV_INDEL_SV_phased_panel.vcf.gz
```

The script keeps:

- the 207 individuals in `popinfo_YRI_LWK.txt`, out of the panel's 3,202;
- SNPs with exactly two alleles, where at least one of the 207 carries the ALT allele.

Indels, structural variants and SNPs with more than two alleles are dropped. The output is `YRI_LWK_chr1.vcf.gz` and its index. No masks are applied at this step.

**3. Apply the masks and write the SNP file.**

```bash
python make_msmc_input.py --accessible 20160622.chr1.mask.fasta.gz Bmap_CADD_bestfit_B0.8_chr1_GRCh38.bed.gz \
    --out msmc_input_YRI_LWK_chr1_B0.8.txt.gz
```

A position is callable if the strict mask marks it `P` (passed) and it is in the B-map file. Some positions are then made not callable:

- positions with two VCF records (a site with three alleles among the 207, which the VCF splits into two lines);
- positions with a missing genotype.

The script writes three files:

- the SNP file, holding the callable SNPs that vary among the 414 haplotypes;
- the callable BED;
- the counts file.

**4. Lift the recombination map over to GRCh38.**

```bash
python make_recomb_map.py --map AAmap.chr1.txt --chain hg18ToHg38.over.chain.gz --liftover ./liftOver
```

The script lifts each marker from hg18 to GRCh38 with liftOver (`-minMatch=0.95`). It drops these markers:

- markers that fail to lift over;
- markers that land on another chromosome;
- markers that land on the same position as another marker.

Where the order of markers changed between the two builds, it drops as few markers as possible so that cM never decreases along GRCh38. The output is `AAmap_chr1_GRCh38.txt` and `AAmap_chr1_GRCh38.counts.txt`.

## References

- 1000 Genomes Project Consortium (2015). A global reference for human genetic variation. *Nature* 526, 68–74. (The strict mask.)
- Byrska-Bishop, M. et al. (2022). High-coverage whole-genome sequencing of the expanded 1000 Genomes Project cohort including 602 trios. *Cell* 185, 3426–3440.
- Cousins, T. & Durvasula, A. (2025). Insufficient evidence for a severe bottleneck in humans during the Early to Middle Pleistocene transition. *Molecular Biology and Evolution*.
- Hinch, A. G. et al. (2011). The landscape of recombination in African Americans. *Nature* 476, 170–175.
- Hinrichs, A. S. et al. (2006). The UCSC Genome Browser Database: update 2006. *Nucleic Acids Research* 34, D590–D598. (liftOver.)
- Murphy, D. A., Elyashiv, E., Amster, G. & Sella, G. (2023). Broad-scale variation in human genetic diversity levels is predicted by purifying selection on coding and non-coding elements. *eLife* 12, e76065.
