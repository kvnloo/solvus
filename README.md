# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs, indels, and structural deletions (up to 2,000 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One compiled C++20/Python engine runs identically across full 3.1-Gb WGS, exomes, targeted amplicon panels, FFPE DNA, low-purity mixtures, duplex ctDNA, tumor-only inputs, and single-cell counts. It exposes no user-facing statistical cutoffs or mode switches; constants and sweeps are audited in [METHOD.md](METHOD.md) and [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks (v0.4.0 baseline)](figures/fig1_somatic_benchmarks.png)

*Figure 1 plots v0.4.0 baseline values; see the updated v0.5.0 tables below.*

## What's new in 0.5.0

SOLVUS 0.5.0 makes full human whole-genome calling practical, rebuilds single-cell CNV and low-purity ploidy inference, and fixes targeted amplicon and indel realignment. Three prior v0.4.1 cliffs are resolved; tumor-only 2500 moved to open hyperprior `kRtbbPriorKappa` (20 known open cliffs; unnamed-literal inventory deferred — see [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md)).

- **Full 3.09-Gb 50x WGS & bounded memory:** Calls `SEQC2 WGS_FD_T_1` / `N_1` (3,088,269,832 bp, 32 threads) in **466.9 s** (7.78 min) at **31.566 GB** peak RSS (SNV F1 0.928, indel <=50 bp F1 0.822). `COLO829` chr20 peak RSS drops **7.24x** at 4t (18.79 to 2.59 GB) and **5.21x** at 16t (20.22 to 3.88 GB).
- **Exome BED memory & nulls:** Small-first-block `PagedVec` keeps 295k-interval SureSelectV6 exome RSS at **0.74 to 1.20 GB** (down from 1.79 to 2.25 GB in v0.4.1). Whole-BAM fresh vs. FFPE drops to **0 / 0 / 1**, and all 12 BED-restricted exome nulls emit **0 SNVs**.
- **Amplicon & indel realignment:** Removes the 400-read coordinate cap in `realign_bam` and adds a two-level hierarchical cross-tube strand prior plus `H_shared_abs`. `SEQC2 AmpliSeq` rises to **0.9515** SNV (255/1) and **0.8276** indel (12/1), beating Strelka2 (0.9242 / 0.7333).
- **Single-cell CNV rebuild:** Gauss-Markov BLUE profiles, even/odd cross-fitted cell-mixture EM, and quadrature spike-and-slab ARD lift `DCIS1` from **0.0000 to 0.9982** (`TNBC1` 0.9969, `ATC1` 0.9823, 0/0 normal-split false CNAs).
- **Ploidy & low-purity calibration:** Algebraic `box-t4` LRR kernel, golden-ratio dynamic `sigma_p`, shared 37-point `_SIGMA_SEG_GRID` (PR #7), and Gerstung molecular-clock `tau` achieve **0/960** synthetic null FPs up to `S = 1,280` and detect **15/16** tumor panels (including 10% 30x and 5% 50x).
- **Unclamped `kappa_sub` & 145-model VAF-BMA:** Removes the 200 and 25,000 clamps in favor of unclamped MAP plus exact Binomial limit (`1e13`), recovers `fd_chr20` 20–30 Mb (0.895 to 0.921) and 30–40 Mb (0.906 to 0.920), and adds an unmarked-duplicate (`0x400`) warning.

| Null control (SNV / indel / SV FP) | Reference | SOLVUS 0.4.0 | SOLVUS 0.4.1 | SOLVUS 0.5.0 | 0.5.0 RSS |
| --- | --- | ---: | ---: | ---: | ---: |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.d1.vd1.fa | 9,041 / 1 / 1 | 6 / 0 / 1 | 0 / 0 / 1 | 1106 MB |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.fa (no alt) | 8,245 / 1 / 1 | 5 / 0 / 1 | 0 / 0 / 1 | — |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.d1.vd1.fa | 5 / 6 / 0 | 4 / 0 / 0 | 3 / 0 / 0 | 1196 MB |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.fa (no alt) | — | — | 0 / 0 / 0 | — |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 698 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 1061 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 1 / 0 / 4 | 1 / 0 / 2 | 0 / 0 / 2 | 884 MB |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 3 / 2 / 0 | 0 / 0 / 0 | 0 / 1 / 0 | 994 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 3 / 0 / 3 | 1 / 0 / 2 | 0 / 0 / 2 | 824 MB |
| SEQC2 69.87 Mb FFPE union (in / out / union) | GRCh38.d1.vd1.fa | 3 / 0 / 1,428 SNV | 0 / 0 / 0 SNV | 0 / 0 / 0 SNV | 1033 MB |
| SEQC2 69.87 Mb fresh vs. FFPE union | GRCh38.d1.vd1.fa | 74 / 0 / 1 | 2 / 0 / 2 | 0 / 0 / 2 | 773 MB |
| SEQC2 WES N1 vs. N2 / N2 vs. N1 (whole BAM) | GRCh38.d1.vd1.fa | 4 / 1 / 0 & 477 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 970 MB |
| COLO829BL chr22 50/50 split (markdup, both orders) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 527 MB |
| COLO829BL chr22 50/50 split (unmarked 11.92% dups) | GRCh38.d1.vd1.fa | 313 / 0 / 0 & 295 / 28 / 5 | 37 / 0 / 0 & 39 / 24 / 5 | 6 / 0 / 0 & 23 / 24 / 5 | 654 MB |
| SEQC2 chr20 thinned normal (5x / 10x / 20x / 40x) | GRCh38.d1.vd1.fa | 459 / 0 / 1 / 0 SNV | 0 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | — |
| COLO829BL chr22 markdup thinned (5x / 10x / 16.5x) | GRCh38.d1.vd1.fa | 1,436 / 129 / 0 & 1,498 / 93 / 0 | 87 / 5 / 0 & 273 / 3 / 0 | 66 / 0 / 0 & 238 / 2 / 0 | — |

## Known issues (0.5.0)

- **24-contig whole-chromosome BED ploidy:** The full 3.09-Gb WGS run passed 24 whole-chromosome intervals from `primary_3gb.bed` (which disables intra-chromosome adaptive PELT in `somatic.py:478-482`), returning ploidy **4.609** (vs. **3.15** ASCAT and **2.887** on the 62-block 22-autosome panel). Fix queued for v0.5.1.
- **Inbred-mouse / zero-het-SNP inputs & sample swaps:** On inputs with ~0 informative het SNPs (e.g., inbred mouse WES), CNV/ploidy returns diploid 2.0 as converged without a dedicated warning. Low-het-SNP, sample-swap, and trinucleotide-context error diagnostics are queued for v0.5.1.
- **Tumor-only calling:** Without a matched normal, 0.5.0 uses 3-component RT-BB plus optional `--germline-vcf` (real GATK `af-only-gnomad` chr20 gives 0/0 false calls on fresh normal nulls, 7/5 on FFPE normal, and conservative recall 0.112 on pure HCC1395 30–40 Mb). A matched normal remains strongly recommended.
- **Extreme 5x normal, 5% purity & 4-start EM:** `COLO829BL` 5x normal emits 66/238 SNVs (0/2 at 10x). Held-out 2 5% chr21 drops 0.148 to 0.015 (2/0; `kap_t = 6,095` vs. `29,657`) while 6h FFPE null drops 6 to 0/0. On unmarked-duplicate `COLO829BL`, 4-start EM ends at 0/0/15/18 SNVs (default 6; 5/5 deduplicated nulls give 0).

## Key capabilities

- **Unified 17-hypothesis locus caller:** Scores SNVs and indels symmetrically under a shared-overdispersion null, exact Binomial shared-artifact model, germline het/hom, orientation damage (FFPE/8-oxoG), strand, read-end, soft-clip, quality, mismatch, multi-allelic, duplex-discordance, and untruncated `H_shared_abs` hypotheses.
- **LOH-invariant dispersion and region-robust `kappa_sub`:** Estimates baseline SNV `kappa_sub` from the matched normal via centered chunk-level Student-t4 IRLS (paired with `fit_rtbb_tumor_2d_bma` tumor-channel dispersion) right-truncated MAP (invariant to tumor LOH), and fits 10 of 12 repeat-bin SNV/indel dispersions via pooled normal-only 2- and 3-component RT-BB MAP.
- **Hierarchical-Bayes VAF prior:** Replaces fixed pseudo-count shrinkage with a 145-model `q`-marginalized 2-component Bayesian model average over Beta VAF priors under a unit-information KL prior and exact Gamma-Poisson thinned-process marginal evidence (Jeffreys rate prior).
- **Indels and structural deletions up to 2,000 bp:** Combines CIGAR extraction (up to 250 bp), symmetric right/left soft-clip resolution (15 to 250 bp), banded affine-gap Viterbi local realignment, and supplementary `SA`-tag split-read plus discordant-pair deletion calling (251 to 2,000 bp) with exact normalized alleles.
- **Hierarchical marginalized CNV, purity/ploidy, and CCF:** Runs exact 2-channel PELT segmentation over 100 kb depth and folded-BAF bins when no BED is supplied, then marginalizes discrete copy-number states using an algebraic symmetric `box-t4` LRR kernel, shared 37-point `_SIGMA_SEG_GRID`, golden-ratio dynamic `sigma_p`, Gerstung molecular-clock `tau`, and a 2D marginal Bayes factor.
- **Automatic duplex ctDNA collapsing:** Detects `MI` (or `RX`) UMI tags automatically, collapsing PCR duplicates and separating concordant duplex pairs from single-strand damage without a separate mode switch.
- **Single-cell allele-specific CNV:** Uses Gauss-Markov BLUE gene weighting, deterministic even/odd cross-fitted 2-component cell-mixture EM, exact quadrature spike-and-slab ARD, and optional phased allele balance to suppress depth shifts and focal lineage bursts while detecting copy-neutral LOH.
- **Deterministic, safe, and portable:** Disjoint-slice OpenMP parallelism guarantees byte-identical VCF, JSON, and segment outputs across 1 and 4 threads, with strict `SEQ='*'` and `QUAL='*'` guards, GCC 15 compatibility, and clean Clang builds (`-Wall -Wextra -Werror`) under Apache-2.0.

## Installation

```bash
pip install solvus
```

For native streaming speed (recommended), install `htslib` (`conda install -c bioconda htslib` or `brew install htslib`) before building from source. When `htslib` is absent, SOLVUS compiles cleanly and falls back with a warning to a simplified SNV-only `pysam` scanner.

## Quick start

```bash
# Paired tumor/normal SNV, indel/SV (<= 2,000 bp), adaptive CNV, purity/ploidy, and clonal CCF
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --out results/ --threads 8

# Optional phased germline VCF (for example from CHIASM or CARINA)
solvus call --tumor tumor.bam --normal normal.bam --ref GRCh38.fa --phased-vcf phased.vcf.gz --out results/

# Direct array-level CNV, purity/ploidy, WGD, and CCF inference
solvus ploidy --input panel.npz --out ploidy.json

# Single-cell allele-specific CNV inference
solvus sccnv --input scrna.npz --out sccnv.json
```

```python
import solvus

res = solvus.call_somatic("tumor.bam", "GRCh38.fa", "results/", normal_bam="normal.bam", threads=8)
print(res["purity"], res["ploidy"], res["is_wgd"], res["n_clones"])
```

## Benchmarks (v0.5.0)

All numbers below are read directly from [benchmarks/numbers.json](benchmarks/numbers.json). Every SNV, indel, null, and panel accuracy cell is freshly measured on v0.5.0; SEQC2 table wall-time columns retain carried-over v0.4.0 32-vCPU reference times (see CPU scaling below for paired v0.4.1 vs. v0.5.0 timings).

### Independent Open Benchmark (eval pack rev 2) & v0.4.0 Sealed Baseline

On the frozen 15-dataset open-tier eval pack rev 2 (16 threads, 1,269 s, peak RSS **4.64 GB**, down 4.37x from 20.27 GB in v0.4.1), `solvus==0.5.0` reaches mean SNV F1 **0.8149** (**+5.65 pp** vs. best incumbent) and mean Indel F1 **0.6117** (**+10.70 pp**).

*Note on rev 1 vs. rev 2:* Eval pack rev 2 fixed 67 of 709 `giab_ctdna` `HG004`-minus-`HG005` indels and the open-gate trap stride (`i * 380`). Deltas above are strictly against rev 2's own incumbent bars; v0.4.1 on rev 1 was 0.8048 SNV (+4.65 pp) and 0.5330 indel (+5.95 pp).

- **AmpliSeq & WES:** `SEQC2 AmpliSeq` reaches **0.9515** SNV (255/1) and **0.8276** indel (12/1) in 15.4 s. `SEQC2 WES FD1` is 0.8822 / 0.7765 (903 MB); `24h FFPE WES` is 0.7079 / 0.6420 (2,951 MB); `WGS chr16` is 0.9218 / 0.8056 (4,162 MB).
- **COLO829:** `chr20` reaches 0.9105 SNV / 0.5517 indel at **3.89 GB** RSS (down from 20.27 GB); `chr22` is 0.7915 / 0.2857 (2.99 GB); `25% purity chr20` is 0.8864 / 0.3200 (1.99 GB); 22-autosome ploidy is **3.2327** (with covered BED; **3.2365** without BED).
- **ctDNA titration (200x GIAB, rev 2 truth):** 1% VAF: SNV 0.3002, indel 0.2857; 2% VAF: SNV 0.6719, indel 0.5183; 5% VAF: SNV 0.9543, indel 0.8027; 10% VAF: SNV 0.9857, indel 0.9132 (1.75 to 1.90 GB RSS).
- **Single-cell CNV (`GSE148673`):** `DCIS1` **0.9982** (up from 0.0000; 15/15 verified vs. diploid epithelial cells alone), `TNBC1` **0.9969**, `ATC1` **0.9823**, all in <0.9 s with 0/0 normal-split false CNAs.
- **Open-tier nulls (8/8):** `COLO829BL` markdup **0/0/0**, `HG005` chr21 **0/0/0**, `SEQC2 WES N1 vs N2` **0/0/0**, 69.87 Mb FFPE union **0 FPs**, open-gate traps **49/50** (0/20 strand, 0/20 read-end, 0 bg), whole-BAM fresh vs. FFPE **0/0/1**, reverse **3/0/0**, unmarked `COLO829BL` **25/4/1** (down from 79/5).
- **Sealed-tier somatic (v0.5.0, 6 unseen standard datasets vs. v0.4.0):** SNV F1 rose **0.7228 to 0.7267** (+0.0039, 95% CI [+0.0014, +0.0064]; **5W/0T/1L** vs. best incumbent). Indel F1 rose **0.5419 to 0.5505** (+0.0086, CI spans zero; **5W/0T/1L**, up from 3W/0T/3L, precision-driven).
- **Sealed-tier memory, scRNA & caveats (4 more unseen sets):** Standard somatic peak RSS fell from 0.84–27.23 to **0.83–8.51 GiB** (1.08x–3.33x lower on matched anchors; wall time 0.62x–1.44x). Two labeled scRNA cohorts jumped **0.0000 to 0.9802** (vs. 0.9785 published-label reference, with circularity caveat; 0 false CNAs/cells); 1 unlabeled cohort recovered all expected events (0/0).
- **Sealed-tier limits:** The sole standard-somatic loss remains a disjoint 9.99% low-purity mixture (0.0000 F1), and 1 out-of-modality stress input remains unsolved (SNV ~0.03, indel 0.0; RSS halved ~40 to ~18 GiB). Open-tier mean gains exceed sealed-tier gains because the single amplicon panel (+10.3 pp SNV, +18.8 pp indel) accounts for most of the open mean delta.

### Full 3.09-Gb 50x Human WGS (SEQC2 HCC1395 / HCC1395BL)

End-to-end calling on `WGS_FD_T_1.bwa.dedup.bam` (64.6 GB) vs. `WGS_FD_N_1.bwa.dedup.bam` (67.3 GB) across all 24 primary contigs (`chr1–22, X, Y`; 3,088,269,832 bp) on 32 threads:

- **Runtime & memory:** **466.9 s** (7.78 min, faster than the 480.1 s download), peak `VmHWM` **31.566 GB**, `converged = true`, `bound_hit = false`, 0 warnings.
- **Genome-wide `SEQC2_HC_v1.2.bed` accuracy (exact `bcftools` match):** SNV F1 **0.92828** (35,868 TP / 1,963 FP / 3,579 FN; precision 0.9481, recall 0.9093); indel <=50 bp F1 **0.82196** (1,295 / 238 / 323); all indels **0.77917** (1,302 / 415). Total PASS: 120,658 SNVs, 11,611 indels, 81 SVs (>250 bp).

### New held-out centers, FFPE, 1 ng input, and CASTLE 200x lines

Across five new SEQC2 chr15 slices (40 to 60 Mb, 19.63 Mb HC), SOLVUS 0.5.0 beats both Mutect2 and LoFreq on NC fresh (0.958), NV NovaSeq (0.978), and all three FFPE and 1 ng SNV slices, and beats Mutect2 on all five indel slices by 35 to 48 points (6 true indels/slice; 2 on Hs578T, 12 on HCC1954).

Carried-over v0.4.0 4-thread wall times are 55x to 64x faster than Mutect2 (19x to 28x faster than LoFreq).

| Dataset | SOLVUS 0.5.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.5.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NC fresh WGS (chr15, 20 Mb) | 0.958 | 0.936 | 0.957 | 0.800 (0.727) | 0.375 | 6.0 s / 389 s |
| NV NovaSeq WGS (chr15, 20 Mb) | 0.978 | 0.963 | 0.970 | 1.000 | 0.526 | 14.2 s / 850 s |
| 6h FFPE IL WGS (chr15, 20 Mb) | 0.891 | 0.840 | 0.848 | 0.727 (0.667) | 0.250 | 11.6 s / 747 s |
| 2h FFPE GZ WGS (chr15, 20 Mb) | 0.891 | 0.860 | 0.847 | 0.600 (0.545) | 0.182 | 8.0 s / 480 s |
| 1 ng input WGS (chr15, 20 Mb) | 0.919 | 0.869 | 0.864 | 0.667 | 0.320 | 7.7 s / 426 s |
| Hs578T 200x WGS (chr16, 20 Mb)* | 0.783 | 0.871 | 0.944 | 0.667 | 0.083 | 47.3 s / 3575 s |
| HCC1954 200x WGS (chr16, 20 Mb)* | 0.936 | 0.944 | 0.915 | 0.800 | 0.414 | 49.0 s / 3544 s |

*On the two 200x CASTLE chr16 slices (10 to 30 Mb), Mutect2 timed out at 40 min unsharded and was run across four parallel 5 Mb shards at 2 threads each; the table reports the summed shard time (wall time 1051 s and 1010 s).

### Earlier held-out SEQC2 suites (EA/LL, NS, and IL centers)

Across all 19 matched 4-thread SEQC2 held-out slices (carried-over v0.4.0 wall times below), carried-over v0.4.0 ran 37.8x to 114.0x faster than Mutect2 and 17.5x to 54.3x faster than LoFreq. Indels are scored up to 50 bp to match the SEQC2 truth VCF cap (unfiltered F1 in parentheses when larger deletions are called).

| Dataset | SOLVUS 0.5.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.5.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| EA fresh WGS (chr18, 20 Mb) | 0.962 | 0.970 | 0.960 | 0.961 | 0.966 (0.933) | 0.875 | 10.9 s / 579 s |
| LL fresh WGS (chr18, 20 Mb) | 0.938 | 0.933 | 0.929 | 0.895 | 0.857 (0.828) | 0.757 | 7.6 s / 415 s |
| EA fresh WGS (chr17, 15 Mb) | 0.942 | 0.945 | 0.939 | 0.935 | 0.615 | 0.667 | 10.4 s / 446 s |
| 6h FFPE WGS (chr18, 20 Mb) | 0.841 | 0.865 | 0.823 | 0.726 | 0.786 (0.759) | 0.533 | 13.0 s / 821 s |
| 20% DNA, 80x (chr18, 20 Mb) | 0.845 | 0.836 | 0.793 | 0.793 | 0.636 (0.609) | 0.667 | 11.2 s / 691 s |
| 10% DNA, 80x (chr18, 20 Mb) | 0.631 | 0.618 | 0.529 | 0.560 | 0.400 | 0.444 | 10.2 s / 653 s |
| 5% DNA, 80x (chr18, 20 Mb) | 0.342 | 0.280 | 0.239 | 0.220 | 0.333 | 0.300 | 10.8 s / 626 s |

| Dataset | SOLVUS 0.5.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.5.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.932 | 0.914 | 0.906 | 0.908 | 0.952 (0.909) | 0.667 | 3.3 s / 380 s |
| NS fresh WGS (chr19, 15 Mb) | 0.936 | 0.928 | 0.929 | 0.851 | 0.759 | 0.667 | 8.2 s / 544 s |
| 24h FFPE-F WGS (chr21, 20 Mb) | 0.905 | 0.903 | 0.861 | 0.837 | 0.957 (0.917) | 0.667 | 10.7 s / 807 s |
| 50% DNA, 50x (chr21, 20 Mb) | 0.899 | 0.888 | 0.848 | 0.874 | 0.952 (0.909) | 0.710 | 12.0 s / 453 s |
| 20% DNA, 50x (chr21, 20 Mb) | 0.688 | 0.686 | 0.607 | 0.583 | 0.625 (0.588) | 0.364 | 4.4 s / 452 s |
| 10% DNA, 80x (chr21, 20 Mb) | 0.480 | 0.521 | 0.380 | 0.335 | 0.308 | 0.471 | 7.2 s / 752 s |
| 5% DNA, 80x (chr21, 20 Mb) | 0.015 | 0.140 | 0.084 | 0.093 | 0.000 | 0.000 | 7.2 s / 738 s |

| Dataset | SOLVUS 0.5.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.5.0 Indel <=50 (all) | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IL fresh WGS (chr22, 15 Mb) | 0.968 | 0.963 | 0.937 | 0.932 | 0.828 (0.774) | 0.667 |
| 24h FFPE IL WGS (chr22, 15 Mb) | 0.820 | 0.818 | 0.728 | 0.582 | 0.769 (0.714) | 0.417 |
| 10% DNA, 80x (chr22, 15 Mb) | 0.688 | 0.700 | 0.616 | 0.657 | 0.529 (0.500) | 0.480 |
| 5% DNA, 80x (chr22, 15 Mb) | 0.424 | 0.420 | 0.400 | 0.373 | 0.077 (0.074) | 0.111 |

On full-chromosome benchmarks (16t), SOLVUS 0.5.0 reaches SNV F1 0.951, indel <=50 bp 0.815, all 0.733 on IL chr22 and SNV F1 0.946, indel <=50 bp 0.889, all 0.847 on dev chr20.

### Real null controls (bidirectional)

All 19 forward-order real normal-vs-normal and FFPE-normal slices below are freshly run on v0.5.0 and return diploid purity 0.000 and ploidy 2.000; the historical 50-run bidirectional reverse-order purity checks are carried over from v0.4.1. On the five chr15 nulls, SOLVUS 0.5.0 emits 1 SNV FP vs. 132 for Mutect2 and 121 for LoFreq (3 indel FPs vs. 100).

| Null pair | 0.5.0 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | Indel FP (0.5.0 / M2) | 0.5.0 Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: |
| NV1 vs NV2 N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.000 | 0.102 | 0 / 3 | 0.000 / 2.000 |
| NC vs NV N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.051 | 0.153 | 1 / 0 | 0.000 / 2.000 |
| 6h FFPE-IL-N vs NC-N (chr15, 20 Mb, new) | 0.000 | 3.769 | 3.209 | 0 / 14 | 0.000 / 2.000 |
| 2h FFPE-GZ-N vs NV-N (chr15, 20 Mb, new) | 0.051 | 0.662 | 1.019 | 0 / 8 | 0.000 / 2.000 |
| 1 ng N vs NC-N (chr15, 20 Mb, new) | 0.000 | 2.241 | 1.681 | 2 / 75 | 0.000 / 2.000 |
| EA vs LL N-vs-N (chr18, 20 Mb) | 0.000 | 0.993 | 0.567 | 0 / 14 | 0.000 / 2.000 |
| EA vs LL N-vs-N (chr17, 15 Mb) | 0.000 | 1.479 | 1.218 | 1 / 14 | 0.000 / 2.000 |
| 6h FFPE-A-N vs EA-N (chr18, 20 Mb) | 0.000 | 4.537 | 2.978 | 0 / 28 | 0.000 / 2.000 |
| NS N-vs-N (chr21, 20 Mb) | 0.000 | 0.558 | 1.723 | 0 / 5 | 0.000 / 2.000 |
| NS N-vs-N (chr19, 15 Mb) | 0.000 | 1.189 | 2.237 | 0 / 7 | 0.000 / 2.000 |
| 24h FFPE-F-N (chr21, 20 Mb) | 0.051 | 2.839 | 1.419 | 0 / 15 | 0.000 / 2.000 |
| IL N-vs-N full (chr22, 50.8 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| IL N-vs-N slice (chr22, 15 Mb) | 0.000 | 0.701 | 0.771 | 0 / 8 | 0.000 / 2.000 |
| 24h FFPE-IL-N (chr22, 15 Mb) | 1.612 | 6.658 | 4.275 | 1 / 14 | 0.000 / 2.000 |
| GIAB HG002 N-vs-N (chr22, 10 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N full (chr20, 64.4 Mb) | 0.000 | — | — | 0 / — | 0.000 / 2.000 |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.101 | 0.505 | 0 / 1 | 0.000 / 2.000 |
| Dev 24h FFPE-N (chr20, 15 Mb) | 0.000 | 2.424 | 2.491 | 0 / 26 | 0.000 / 2.000 |
| Dev GIAB N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.000 | 0 / 0 | 0.000 / 2.000 |

### Allele-specific CNV, purity, ploidy, and WGD (20 panels)

![SOLVUS v0.4.0 CNV, ploidy, WGD, single-cell CNV, and CPU scaling (v0.4.0 baseline)](figures/fig2_cnv_wgd_sccnv_scaling.png)

*Figure 2 plots v0.4.0 baseline values; see the updated v0.5.0 panel table below (15/16 tumor panels detected vs. 13/16 in v0.4.0/v0.4.1).*

Without a phased VCF, SOLVUS 0.5.0 detects **15 of 16** tumor panels (up from 13/16) under the exact 2D marginal Bayes factor (threshold 2.30), rescuing both 10% 30x (gain 10.91, f_DNA 0.092, ploidy 2.667, LOH F1 0.919) and 5% 50x (gain 2.59, f_DNA 0.037, ploidy 3.019, LOH F1 0.897). All 4 panel nulls remain diploid (gain -12.41 to -33.06); 5% 30x sits at gain 1.93 vs. 2.30.

Across the 11 existing detected panels, mean f_DNA error is **0.0075** (0.0080 excluding 10% 50x) and matched-block ASCAT ploidy MAE is **0.135** (v0.4.1: 0.107).

| Panel (SOLVUS 12t / FACETS 1t) | Split | True f_DNA | 0.5.0 f_DNA | FACETS f_DNA | 0.5.0 Ploidy | 0.3.1* Ploidy | FACETS Ploidy | LOH F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% NC (40x) | New | 1.000 | 0.996 | 0.962 | 2.887 | 2.943 | 5.795 | 0.986 |
| HCC1395 100% NV (80x) | New | 1.000 | 0.996 | 0.969 | 2.887 | 3.075 | 5.569 | 0.986 |
| HCC1395BL NC vs NV null | New | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% EA (50x) | Held-out 3 | 1.000 | 0.996 | 0.841 | 2.868 | 2.962 | 2.979 | 0.986 |
| HCC1395 100% LL (40x) | Held-out 3 | 1.000 | 0.997 | 0.962 | 2.943 | 2.943 | 5.681 | 0.986 |
| HCC1395 75% (50x) | Held-out 3 | 0.750 | 0.741 | 0.986 | 2.685 | 2.815 | 7.512 | 0.986 |
| HCC1395 10% (50x) | Held-out 3 | 0.100 | 0.098 | 0.313 | 2.741 | 2.000 | 2.126 | 0.959 |
| HCC1395 5% (50x) | Held-out 3 | 0.050 | 0.037 | 0.000 | 3.019 | 2.000 | 2.000 | 0.897 |
| HCC1395BL EA vs LL null | Held-out 3 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% NS (50x) | Held-out 2 | 1.000 | 0.996 | 0.944 | 3.151 | 3.792 | 2.591 | 0.986 |
| HCC1395 20% (50x) | Held-out 2 | 0.200 | 0.188 | 0.153 | 2.574 | 2.593 | 1.795 | 0.959 |
| HCC1395BL NS null | Held-out 2 | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% IL (50x) | Held-out 1 | 1.000 | 0.997 | 0.960 | 2.981 | 3.259 | 2.805 | 1.000 |
| HCC1395 75% (30x) | Held-out 1 | 0.750 | 0.738 | 0.986 | 2.667 | 2.815 | 7.614 | 0.986 |
| HCC1395 10% (30x) | Held-out 1 | 0.100 | 0.092 | 0.229 | 2.667 | 2.000 | 2.042 | 0.919 |
| HCC1395 5% (30x) | Held-out 1 | 0.050 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |
| HCC1395 100% (30x) | Dev | 1.000 | 0.996 | 0.988 | 2.849 | 2.925 | 4.775 | 0.986 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.484 | 0.495 | 2.648 | 2.667 | 2.854 | 0.986 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.187 | 0.448 | 2.556 | 2.500 | 2.944 | 0.959 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.000 | 2.000 | 2.000 | — |

*v0.3.0 ploidy shown for the three new panels (NC, NV, and NC vs NV null). Across the 13 existing detected panels (now including 10% 30x and 5% 50x), mean f_DNA error is 0.0079.

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), carried-over v0.4.0 reached 14/14 WGD (v0.5.0 re-verified 9/9 dev) and 14/14 clone-count accuracy (0.000 ploidy MAE; dev purity MAE 0.0011 phased and 0.0009 unphased, down from 0.0119 in v0.3.1; held-out 0.0014 phased and 0.0013 unphased).

### Traps, long indels, ctDNA, single-cell CNV, and null battery

- **Synthetic traps and duplex ctDNA:** 45/45 true variants (30 SNVs, 10 indels, 5 TiN, 0/30 traps, 0 bg); 48/48 duplex ctDNA (0 null FPs); 10/10 large indels (90–220 bp); 5/5 structural deletions (350–1,400 bp). Pooled `jointH` amplicon challenge: 0/96 traps in both orders; `ampNA/ampNB`: 0/0/0 in both orders.
- **Ploidy & base-quality nulls:** 0/960 synthetic ploidy nulls (0/400 Uniform-LRR up to `S = 1,280`, 0/180 `sigma_p` up to 0.35, 0/240 `_SIGMA_P_HI_MULT`, 0/60 `Beta`/ramp, 0/80 hypermutated diploid; max log-BF -1.74), 0/20 replicate `f00` nulls, 0/16 real bidirectional nulls, and 0/6 NovaSeq Q30/Q37/Q10 base-quality shift nulls.
- **Single-cell CNV:** 0 false calls across all 45+ null checks (PBMC 3k random/cross-lineage, Poisson redraws, 3x/5x depth shifts, linear ramps, deepest-vs-shallowest, 16/16 `log1p`/binary nulls, `DCIS1` `N_epi` vs. `N_nonepi` 0/0, `gene_chr` shuffle 0/5), and 4/4 spiked events recovered (TPR 1.0, FPR 0.0).
- **Determinism, CRAM, and RC parity:** Zero RNG calls in `src/` or `python/`. Byte-identical 1t vs. 4t and CRAM vs. BAM (40-interval BED >32 chunks, `kappa = 15807.04`). Full-`chr22` (50.8 Mb) reverse complement: 640 vs. 639 SNVs (637 shared, 5 non-shared = 0.39%), purity 0.99491 == 0.99491, ploidy 1.854 vs. 1.850.

### CPU scaling and peak memory (paired v0.4.1 vs. v0.5.0)

Paired isolated interleaved runs (3 repeats after 1 warmup, fresh-subprocess `VmHWM` on a dedicated 16-vCPU host; median reported):

| Workload | v0.4.1 wall | v0.5.0 wall | v0.4.1 RSS | v0.5.0 RSS |
| --- | ---: | ---: | ---: | ---: |
| 10 Mb dev chr20 (1t) | 18.08 s | 19.48 s | 195.8 MB | 198.4 MB |
| 10 Mb dev chr20 (4t) | 6.48 s | 7.59 s | 267.2 MB | 269.5 MB |
| 10 Mb dev chr20 (8t) | 4.97 s | 5.99 s | 350.3 MB | 365.2 MB |
| 10 Mb dev chr20 (16t) | 5.22 s | 6.41 s | 520.9 MB | 554.8 MB |
| Full chr20 (16t) | 22.09 s | 23.50 s | 2402.3 MB | 1265.9 MB |
| Full chr22 (16t) | 25.79 s | 31.22 s | 1479.1 MB | 1038.7 MB |
| 20% 22-autosome panel (16t) | 14.93 s | 18.18 s | 628.9 MB | 689.2 MB |
| 2000x duplex ctDNA (4t) | 1.68 s | 1.75 s | 219.2 MB | 220.3 MB |
| 24h FFPE chr20 15 Mb (4t) | 18.60 s | 22.83 s | 307.0 MB | 292.8 MB |
| SEQC2 AmpliSeq BED (4t) | 23.85 s | 27.00 s | 2452.8 MB | 2401.4 MB |
| COLO829 chr20 ~100x (4t) | 293.01 s | 281.49 s | 18785.1 MB | 2593.5 MB |
| COLO829 chr20 ~100x (16t) | 168.35 s | 146.90 s | 20222.6 MB | 3882.9 MB |

## Limitations

- **Structural variants:** Detects local deletions and insertions up to 2,000 bp; inter-chromosomal translocations, inversions, and large rearrangements remain out of scope.
- **Unmarked duplicates:** Always run `samtools markdup` on shotgun WGS/WES BAMs (not targeted amplicon panels). On non-UMI BAMs lacking `0x400` flags with >=3% exact R1 coordinate duplicates, SOLVUS emits a diagnostic warning.
- **Short-read DNA focus:** Calibrated for short-read paired DNA; out-of-modality stress inputs (e.g., long reads or spliced RNA) are not yet supported.
- **Small-panel & low-het-SNP ploidy:** Whole-genome ploidy works best on multi-chromosome segment panels with informative heterozygous SNPs; passing whole-chromosome BED intervals (like `primary_3gb.bed`, disabling intra-chromosome PELT; 4.609 on HCC1395) and low-het-SNP warnings are queued for v0.5.1.
- **Open C3 constants:** 20 known open cliffs (17 call-level, 3 cell-level); unnamed-literal inventory incomplete (147 float- and 244 int-literal diff lines archived in `docs/c3_v050_*_literals.tsv`, deferred to v0.5.1). See [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

## License and citation

Licensed under Apache-2.0 (`Copyright 2026 Alexander Tarashansky, OpenEvidence`). See [CITATION.cff](CITATION.cff), [METHOD.md](METHOD.md), [CLAIM.md](CLAIM.md), [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md), and [CHANGELOG.md](CHANGELOG.md) for citation metadata, mathematical specification, verification contracts, and release history.
