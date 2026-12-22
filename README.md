# SOLVUS

**SOLVUS** is an open-source, zero-tuning-knob caller for joint somatic SNVs, indels, and structural deletions (up to 2,000 bp), allele-specific copy number, tumor purity and ploidy, whole-genome doubling (WGD), clonal cancer cell fraction (CCF), duplex ctDNA, and single-cell CNV.

One C++20/Python engine exposes no tuning knobs or mode switches across WGS, exomes, panels, FFPE, dilute mixtures, duplex ctDNA, tumor-only, and single-cell counts. It adapts internally for UMI/duplex tags, calibration chunking (<=2 Mb, >=3 chunks), and GC correction (>=25 bins); see [METHOD.md](METHOD.md) and [C3_CONSTANT_AUDIT.md](C3_CONSTANT_AUDIT.md).

![Somatic SNV, indel, null-calibration, trap, large-indel, and ctDNA benchmarks (v0.4.0 baseline)](figures/fig1_somatic_benchmarks.png)

*Figure 1 plots v0.4.0 baseline values; see the updated v0.6.0 tables below.*

## What's new in 0.6.0

- **Uncapped read-end prior concentration (`bam_scanner.hpp`):** Removes `end_t_max = 4.0` while keeping `str_prior_t` capped at 4.0 (cliff #20), cutting 705 false positives (-35.9%) on full 3.09-Gb 50x human WGS (**0.9283 -> 0.9371** SNV F1; **0.8220 -> 0.8243** indel <=50 bp F1) and lifting 5 broad WGS/WES/FFPE open datasets with 0 regressions.
- **SQUAREM-1 clonal CCF EM (`ploidy.py`):** Precomputed `gammaln` terms, continuous golden-section `alpha` updates, and monotone SQUAREM-1 eliminate the 2,000-iter clonal EM cap hit on 3.09-Gb adaptive PELT WGS (`converged = true, cap_hit = false`) and cut runtime from 798.3 s to **584.1 s** (-26.8%) at **30.73 GB** RSS (-1.12 GB).
- **Structural cleanup & twin parity:** Exports and reads all seven previously omitted channel fields (`str_prior_p/t`, `end_prior_p/t`, `kappa_sub_tumor`, `pi_art_shared_abs`, `pi_art_shared_abs_indel`) in `bindings.cpp`, removes dead `eval_ploidy_grid`/`interp_baf` and obsolete `em_channel_weights`, rewrites `METHOD.md` Sections 1-7 from live code, and passes **104/104** `pytest -W error`.
- **Five additional untouched human scRNA tumors (`GSE148673`, 4 of 5 detected):** `TNBC2` **0.9984** (15 chr), `TNBC3` **0.9600** (17), `TNBC4` **0.9631** (16), `ATC2` (2.4% purity) **0.9433** (3); `ATC3` (12.8% purity, chr6 log2FC -0.46) is missed (**F1 0.0000**, 0/418 labelled cells; all 5 have 0/0 normal splits; `sccnv.py` unchanged from v0.5.2).
- **Open C3 constants (21 known open, 40 advisory WARN down from 44):** 17 call-level (`end_t_max` removed from #20; `str_t_max = 4.0` remains) + 4 cell-level; all **414** literal rows classified in `docs/c3_v060_literal_classification.tsv`.

## What's new in 0.5.2

SOLVUS 0.5.2 is a surgical `sccnv.py`-only hotfix restoring high-depth single-cell CNV diploid-drift calibration (0 bytes changed in C++ or somatic/ploidy code; reported by `@birnayt`). Re-opening `_TAU0_PRIOR_MIN_SD = 0.022` sets the open-cliff count to **21** (17 call-level, 4 cell-level; 411 literal rows in `docs/c3_v052_literal_classification.tsv`).

- **High-depth scCNV drift fix (`python/solvus/sccnv.py`):** Floors Gelman's unit-SE diploid scale at `_TAU0_PRIOR_MIN_SD = 0.022`, cutting false-call rates from 53.0% to **1.0%** (2/200, 40-cell matrix), 39.0% to **0.0%** (0/100, 100-cell 22-chr sd 0.05; 4.0% at 0.08, 15.0% at 0.10), and 54.5% to **6.0%** (12/200, 4-chr sd 0.05; 35.0% at 0.08).
- **Real tumors & altered genomes preserved:** Matches v0.5.1 on `GSE148673` (`DCIS1` **0.9982**, `TNBC1` **0.9969**, `ATC1` **0.9818**, 0/0 normal splits), 0 FPs on 14 `PBMC3k` nulls, 4/4 `semisyn_cna`, and 0/30 collapsed 12-gain tumors (trades some high-depth 0.2-log2 sensitivity under drift; 100% without drift).
- **Zero somatic/ploidy drift:** All C++ (`src/solvus_core/*`) and somatic/ploidy modules are byte-identical to v0.5.1 (`902c6b63`), confirmed by live `fd_chr20_10m` VCF body parity (`fc5716ed25bcb412`, 151 SNVs / 8 indels) and 101/101 `pytest -W error`.

## What's new in 0.5.1

SOLVUS 0.5.1 adds adaptive whole-chromosome WGS ploidy segmentation, 3 cliff closures (one re-opened in v0.5.2 above), community PR #9 (CRAM) and PR #11 (5.77x ploidy kernel speedup), and diagnostic warnings.

- **3.09-Gb 50x WGS adaptive PELT & PR #11 speedup:** Whole-chromosome BEDs (such as `primary_3gb.bed`) enable intra-chromosome adaptive PELT (`is_full_contig_bed`), recovering HCC1395 ploidy **3.10290** (vs. 3.15 ASCAT; fixed-24 was 4.609) and purity **0.99491** in **798.3 s** at **31.85 GB** RSS (SNV F1 **0.92828**, indel <=50 bp **0.82196**).
- **5.77x ploidy kernel & 1.76x end-to-end speedup (PR #11):** Exact total-CN collapse (25 to 9 states) and 64-segment chunking in `_profile_sigma_seg_alphas` (thanks to `@birnayt`) cut 3.09-Gb adaptive PELT runtime by 330 s (1,128 to 798 s) and large-segment ploidy runtime 1.60–1.76x with exact parity (`max_abs_diff <= 2.7e-12`).
- **Cliff closures & ploidy continuity:** Replaced `pi_grid`/exp 4.0 with uniform `Beta(1,1)` and `kPiGrid` with continuous 1D golden-section profile-MLE (`b2 10% chr21` **0.480 to 0.541**); per-ploidy `_class_log_weights(psi)` removes `log 2`/`log 1.5` steps (**0/960** Suite C nulls, `max_dll = -1.39`); concordant overlapping mates take `std::min` mismatch bin and saturating `uint32_t` counters.
- **CRAM reference binding & diagnostics (PR #9):** Binds the reference FASTA for relocated CRAM decoding with `.crai`/`.csi` companion indexes (thanks to `@kvnloo`), and adds warning-only `low_informative_het_snps` and multi-chromosome `possible_sample_swap_or_contamination` flags.

## What's new in 0.5.0

SOLVUS 0.5.0 makes full human whole-genome calling practical, rebuilds single-cell CNV and low-purity ploidy inference, and fixes targeted amplicon and indel realignment. Three prior v0.4.1 cliffs were resolved and tumor-only 2500 moved to `kRtbbPriorKappa` (see v0.5.2 above for the current **21** open cliffs).

- **Full 3.09-Gb 50x WGS & bounded memory:** Calls `SEQC2 WGS_FD_T_1` / `N_1` (3,088,269,832 bp, 32 threads) in **466.9 s** (7.78 min) at **31.566 GB** peak RSS (SNV F1 0.928, indel <=50 bp F1 0.822). `COLO829` chr20 peak RSS drops **7.24x** at 4t (18.79 to 2.59 GB) and **5.21x** at 16t (20.22 to 3.88 GB).
- **Exome BED memory & nulls:** Small-first-block `PagedVec` keeps 295k-interval SureSelectV6 exome RSS at **0.74 to 1.20 GB** (down from 1.79 to 2.25 GB in v0.4.1). Whole-BAM fresh vs. FFPE drops to **0 / 0 / 1**, and all 12 BED-restricted exome nulls emit **0 SNVs**.
- **Amplicon & indel realignment:** Removes the 400-read coordinate cap in `realign_bam` and adds a two-level hierarchical cross-tube strand prior plus `H_shared_abs`. `SEQC2 AmpliSeq` rises to **0.9515** SNV (255/1) and **0.8276** indel (12/1), beating Strelka2 (0.9242 / 0.7333).
- **Single-cell CNV rebuild:** Gauss-Markov BLUE profiles, even/odd cross-fitted cell-mixture EM, and quadrature spike-and-slab ARD lift `DCIS1` from **0.0000 to 0.9982** (`TNBC1` 0.9969, `ATC1` 0.9823, 0/0 normal-split false CNAs).
- **Ploidy & low-purity calibration:** Algebraic `box-t4` LRR kernel, golden-ratio dynamic `sigma_p`, 37-point `_SIGMA_SEG_GRID` for diploid null and refined modes (11-point `alpha=0` coarse scan), and Gerstung `tau` achieve **0/960** synthetic null FPs up to `S = 1,280` and detect **15/16** tumor panels (including 10% 30x and 5% 50x).
- **Unclamped `kappa_sub` & 145-model VAF-BMA:** Removes the 200 and 25,000 clamps in favor of unclamped MAP plus exact Binomial limit (`1e13`), recovers `fd_chr20` 20–30 Mb (0.895 to 0.921) and 30–40 Mb (0.906 to 0.920), and adds an unmarked-duplicate (`0x400`) warning.

| Null control (SNV / indel / SV FP) | Reference | SOLVUS 0.4.1 | SOLVUS 0.5.0 | SOLVUS 0.6.0 | RSS (v0.5.0) |
| --- | --- | ---: | ---: | ---: | ---: |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.d1.vd1.fa | 6 / 0 / 1 | 0 / 0 / 1 | 0 / 0 / 1 | 1121 MB |
| SEQC2 exome fresh vs. 24h FFPE (whole BAM) | GRCh38.fa (no alt) | 5 / 0 / 1 | 0 / 0 / 1 | 0 / 1 / 0 | — |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.d1.vd1.fa | 4 / 0 / 0 | 3 / 0 / 0 | 3 / 0 / 0 | 1188 MB |
| SEQC2 exome 24h FFPE vs. fresh (whole BAM) | GRCh38.fa (no alt) | — | 0 / 0 / 0 | 0 / 0 / 0 | — |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 0 / 0 / 0 | 0 / 0 / 0 | 0 / 0 / 0 | 1068 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 raw) | GRCh38.d1.vd1.fa | 1 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 882 MB |
| SEQC2 exome 24h FFPE vs. fresh (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 0 / 0 / 0 | 0 / 1 / 0 | 0 / 1 / 0 | 993 MB |
| SEQC2 exome fresh vs. 24h FFPE (SureSelectV6 HC) | GRCh38.d1.vd1.fa | 1 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 826 MB |
| SEQC2 69.87 Mb FFPE union (in / out / union) | GRCh38.d1.vd1.fa | 0 / 0 / 0 SNV | 0 / 0 / 0 SNV | 0 / 0 / 0 SNV | 1033 MB |
| SEQC2 69.87 Mb fresh vs. FFPE union | GRCh38.d1.vd1.fa | 2 / 0 / 2 | 0 / 0 / 2 | 0 / 0 / 2 | 777 MB |
| SEQC2 WES N1 vs. N2 / N2 vs. N1 (whole BAM) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 1052 MB |
| COLO829BL chr22 50/50 split (markdup, both orders) | GRCh38.d1.vd1.fa | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 0 / 0 / 0 & 0 / 0 / 0 | 532 MB |
| COLO829BL chr22 50/50 split (unmarked 11.92% dups) | GRCh38.d1.vd1.fa | 37 / 0 / 0 & 39 / 24 / 5 | 6 / 0 / 0 & 23 / 24 / 5 | 6 / 0 / 0 & 32 / 24 / 5 | 665 MB |
| SEQC2 chr20 thinned normal (5x / 10x / 20x / 40x) | GRCh38.d1.vd1.fa | 0 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | 0 / 0 / 0 / 0 SNV | — |
| COLO829BL chr22 markdup thinned (5x / 10x / 16.5x) | GRCh38.d1.vd1.fa | 87 / 5 / 0 & 273 / 3 / 0 | 66 / 0 / 0 & 238 / 2 / 0 | 69 / 0 / 0 & 240 / 2 / 0 | — |

## Known issues (0.6.0)

- **3.09-Gb adaptive PELT runtime:** Adaptive PELT across 24 full contigs recovers ploidy **3.10290** in **584.1 s** (32t, `OPENBLAS=1`) at **30.73 GB** RSS with clonal EM converging cleanly (`converged = true, cap_hit = false`), vs. 347.1 s for fixed-24-contig ploidy (4.609).
- **Unmarked duplicates & extreme 5x normal:** Markdup `COLO829BL` stays 0/0/0, while unmarked `COLO829BL` (11.9% unmarked dups) emits 33/5/1 (`eval/solvus`), 32 SNVs in B vs. A, and 4-start EM yields 0/0/21/26 SNVs (5/5 deduplicated nulls have 0 spread). 5x normal `COLO829BL` emits 69/240 SNVs (10x stays 0/2).
- **Low-purity, `ATC3` scRNA & small-target limits:** Held-out 2 5% chr21 stays at 0.015 (2/0); untouched `GSE148673` `ATC3` (12.8% purity, chr6 log2FC -0.46) is missed at F1 0.0000 (0/418 labelled cells; 0/0 normal splits); tumor-only mode uses a conservative germline prior; mate-pair `CalNormalSlot` R1/R2 swap symmetry & multi-haplotype indel assembly are queued for v0.7.0.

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

## Benchmarks (v0.6.0)

All numbers below are read directly from [benchmarks/numbers.json](benchmarks/numbers.json). Somatic, indel, ploidy, WGS, and open-benchmark cells are freshly measured on v0.6.0; scCNV drift and core GSE148673 rows carry over from v0.5.2 (`sccnv.py` unchanged) alongside 5 untouched GSE148673 tumors.

### Independent Open Benchmark (eval pack rev 2) & v0.6.0 Sealed Evaluation

On the frozen 15-dataset open-tier eval pack rev 2 (16 threads, 1,365 s, peak RSS **4.72 GB**, down 4.29x from 20.27 GB in v0.4.1), `solvus==0.6.0` reaches mean SNV F1 **0.8166** (**+5.82 pp** vs. best incumbent) and mean Indel F1 **0.6116** (**+10.69 pp**).

*Note on rev 1 vs. rev 2:* Eval pack rev 2 fixed 67 of 709 `giab_ctdna` `HG004`-minus-`HG005` indels and the open-gate trap stride (`i * 380`). Deltas above are strictly against rev 2's own incumbent bars; v0.4.1 on rev 1 was 0.8048 SNV (+4.65 pp) and 0.5330 indel (+5.95 pp).

- **AmpliSeq & WES:** `SEQC2 AmpliSeq` reaches **0.9534** SNV (256/1) and **0.8276** indel (12/1). `SEQC2 WES FD1` is 0.8848 / 0.7765; `24h FFPE WES` is 0.7108 / 0.6420; `WGS chr16` is **0.9326** / 0.8056.
- **COLO829:** `chr20` reaches 0.9105 SNV / 0.5517 indel at **3.89 GB** RSS (down from 20.27 GB); `chr22` is 0.7923 / 0.2857; `25% purity chr20` is 0.8864 / 0.3200; 22-autosome ploidy is **3.2327**.
- **ctDNA titration (200x GIAB, rev 2 truth):** 1% VAF: SNV 0.3004, indel 0.2857; 2% VAF: SNV 0.6719, indel 0.5183; 5% VAF: SNV 0.9539, indel 0.8018; 10% VAF: SNV 0.9856, indel 0.9132.
- **Single-cell CNV (`GSE148673`):** `DCIS1` **0.9982** (15 chr CNAs), `TNBC1` **0.9969** (14), `ATC1` **0.9818** (8), all in <0.9 s with 0/0 normal-split false CNAs.
- **Open-tier nulls (8/8):** `COLO829BL` markdup **0/0/0**, `HG005` chr21 **0/0/0**, `SEQC2 WES N1 vs N2` **0/0/0**, 69.87 Mb FFPE union **0 FPs**, open-gate traps **49/50** (0/20 strand, 0/20 read-end, 0 bg), whole-BAM fresh vs. FFPE **0/0/1**, reverse **3/0/0**, unmarked `COLO829BL` **33/5/1** (markdup 0/0/0).
- **Sealed-tier somatic (v0.6.0 blind eval, 6 datasets):** SNV F1 **0.7275** (+0.0009 vs. v0.5.2; 5W/0T/1L vs. best incumbent, mean +0.0013, 95% CI [-0.0399, +0.0425]). Indel F1 **0.5519** (+0.0014 vs. v0.5.2; 5W/0T/1L, precision-driven, mean +0.0698, 95% CI [-0.0043, +0.1439]). Both CIs span zero; 6/6 converged, 0 cap hits; 3/3 sealed scRNA exact parity (0/0 normal splits).
- **Sealed-tier memory (v0.5.0) & scRNA (exact v0.6.0 parity):** Standard somatic peak RSS fell from 0.84–27.23 to **0.83–8.51 GiB** (1.08x–3.33x lower on matched anchors; speedup 0.62x–1.44x vs. 0.4.0). Two labeled scRNA cohorts jumped **0.0000 to 0.9802** (vs. 0.9785 published-label reference, with circularity caveat; 0 false CNAs/cells); 1 unlabeled cohort recovered all expected events (0/0).
- **Sealed-tier limits:** The sole standard-somatic loss remains a disjoint 9.99% low-purity mixture (0.0000 F1), and 1 out-of-modality stress input remains unsolved (SNV ~0.03, indel 0.0; RSS halved ~40 to ~18 GiB). Open-tier mean gains exceed sealed-tier gains because the single amplicon panel (+10.3 pp SNV, +18.8 pp indel) accounts for most of the open mean delta.

### Full 3.09-Gb 50x Human WGS (SEQC2 HCC1395 / HCC1395BL)

End-to-end calling on `WGS_FD_T_1.bwa.dedup.bam` (64.6 GB) vs. `WGS_FD_N_1.bwa.dedup.bam` (67.3 GB) across all 24 primary contigs (`chr1–22, X, Y`; 3,088,269,832 bp) on 32 threads:

- **Runtime, memory & ploidy (v0.6.0):** Adaptive PELT (`is_full_contig_bed`) finishes in **584.1 s** (-26.8% vs. 798.3 s) at **30.73 GB** `VmHWM` (`OPENBLAS=1`, 32t; fixed-24 in v0.5.1 ran 347.1 s, ploidy 4.609). Recovers purity **0.99491**, DNA fraction **0.99671**, ploidy **3.10290** (vs. 3.15 ASCAT), and **0** warnings (`clonal EM converged=true, cap_hit=false`).
- **Genome-wide `SEQC2_HC_v1.2.bed` accuracy:** SNV F1 **0.93714** (35,890 TP / 1,258 FP / 3,557 FN; precision 0.9661, recall 0.9098, -705 FPs); indel <=50 bp F1 **0.82432** (1,295 TP / 229 FP / 323 FN; all-size indel F1 0.78128).

### New held-out centers, FFPE, 1 ng input, and CASTLE 200x lines

Across five new SEQC2 chr15 slices (40 to 60 Mb, 19.63 Mb HC), SOLVUS 0.6.0 beats both Mutect2 and LoFreq on NC fresh (0.961), NV NovaSeq (0.984), and all three FFPE and 1 ng SNV slices, and beats Mutect2 on all five indel slices by 35 to 48 points (6 true indels/slice; 2 on Hs578T, 12 on HCC1954).

Carried-over v0.4.0 4-thread wall times are 55x to 64x faster than Mutect2 (19x to 28x faster than LoFreq).

| Dataset | SOLVUS 0.6.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.6.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| NC fresh WGS (chr15, 20 Mb) | 0.961 | 0.936 | 0.957 | 0.800 (0.727) | 0.375 | 6.0 s |
| NV NovaSeq WGS (chr15, 20 Mb) | 0.984 | 0.963 | 0.970 | 1.000 (1.000) | 0.526 | 14.2 s |
| 6h FFPE IL WGS (chr15, 20 Mb) | 0.898 | 0.840 | 0.848 | 0.727 (0.667) | 0.250 | 11.6 s |
| 2h FFPE GZ WGS (chr15, 20 Mb) | 0.895 | 0.860 | 0.847 | 0.600 (0.545) | 0.182 | 8.0 s |
| 1 ng input WGS (chr15, 20 Mb) | 0.924 | 0.869 | 0.864 | 0.667 (0.667) | 0.320 | 7.7 s |
| Hs578T 200x WGS (chr16, 20 Mb)* | 0.783 | 0.871 | 0.944 | 0.667 (0.667) | 0.083 | 47.3 s |
| HCC1954 200x WGS (chr16, 20 Mb)* | 0.936 | 0.944 | 0.915 | 0.800 (0.800) | 0.414 | 49.0 s |

*On the two 200x CASTLE chr16 slices (10 to 30 Mb), Mutect2 timed out at 40 min unsharded and was run across four parallel 5 Mb shards at 2 threads each; the table reports the summed shard time (wall time 1051 s and 1010 s).

### Earlier held-out SEQC2 suites (EA/LL, NS, and IL centers)

Across all 19 matched 4-thread SEQC2 held-out slices (carried-over v0.4.0 wall times below), carried-over v0.4.0 ran 37.8x to 114.0x faster than Mutect2 and 17.5x to 54.3x faster than LoFreq. Indels are scored up to 50 bp to match the SEQC2 truth VCF cap (unfiltered F1 in parentheses when larger deletions are called).

| Dataset | SOLVUS 0.6.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.6.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| EA fresh WGS (chr18, 20 Mb) | 0.962 | 0.970 | 0.960 | 0.961 | 0.966 (0.933) | 0.875 | 10.9 s |
| LL fresh WGS (chr18, 20 Mb) | 0.942 | 0.933 | 0.929 | 0.895 | 0.857 (0.828) | 0.757 | 7.6 s |
| EA fresh WGS (chr17, 15 Mb) | 0.955 | 0.945 | 0.939 | 0.935 | 0.667 (0.615) | 0.667 | 10.4 s |
| 6h FFPE WGS (chr18, 20 Mb) | 0.841 | 0.865 | 0.823 | 0.726 | 0.786 (0.759) | 0.533 | 13.0 s |
| 20% DNA, 80x (chr18, 20 Mb) | 0.845 | 0.836 | 0.793 | 0.793 | 0.636 (0.609) | 0.667 | 11.2 s |
| 10% DNA, 80x (chr18, 20 Mb) | 0.620 | 0.618 | 0.529 | 0.560 | 0.400 (0.400) | 0.444 | 10.2 s |
| 5% DNA, 80x (chr18, 20 Mb) | 0.342 | 0.280 | 0.239 | 0.220 | 0.333 (0.333) | 0.300 | 10.8 s |

| Dataset | SOLVUS 0.6.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.6.0 Indel <=50 (all) | Mutect2 Indel | Wall time (SOLVUS / Mutect2) |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| NS fresh WGS (chr21, 20 Mb) | 0.934 | 0.914 | 0.906 | 0.908 | 0.952 (0.909) | 0.667 | 3.3 s |
| NS fresh WGS (chr19, 15 Mb) | 0.939 | 0.928 | 0.929 | 0.851 | 0.759 (0.759) | 0.667 | 8.2 s |
| 24h FFPE-F WGS (chr21, 20 Mb) | 0.905 | 0.903 | 0.861 | 0.837 | 0.957 (0.917) | 0.667 | 10.7 s |
| 50% DNA, 50x (chr21, 20 Mb) | 0.899 | 0.888 | 0.848 | 0.874 | 0.952 (0.909) | 0.710 | 12.0 s |
| 20% DNA, 50x (chr21, 20 Mb) | 0.686 | 0.686 | 0.607 | 0.583 | 0.625 (0.588) | 0.364 | 4.4 s |
| 10% DNA, 80x (chr21, 20 Mb) | 0.543 | 0.521 | 0.380 | 0.335 | 0.308 (0.308) | 0.471 | 7.2 s |
| 5% DNA, 80x (chr21, 20 Mb) | 0.015 | 0.140 | 0.084 | 0.093 | 0.000 (0.000) | 0.000 | 7.2 s |

| Dataset | SOLVUS 0.6.0 SNV | SOLVUS 0.2.0 SNV | Mutect2 SNV | LoFreq SNV | SOLVUS 0.6.0 Indel <=50 (all) | Mutect2 Indel |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| IL fresh WGS (chr22, 15 Mb) | 0.968 | 0.963 | 0.937 | 0.932 | 0.828 (0.774) | 0.667 |
| 24h FFPE IL WGS (chr22, 15 Mb) | 0.824 | 0.818 | 0.728 | 0.582 | 0.769 (0.714) | 0.417 |
| 10% DNA, 80x (chr22, 15 Mb) | 0.698 | 0.700 | 0.616 | 0.657 | 0.529 (0.500) | 0.480 |
| 5% DNA, 80x (chr22, 15 Mb) | 0.425 | 0.420 | 0.400 | 0.373 | 0.077 (0.074) | 0.111 |

On full-chromosome benchmarks (16t), SOLVUS 0.6.0 reaches SNV F1 0.950, indel <=50 bp 0.815, all 0.733 on IL chr22 and SNV F1 0.948, indel <=50 bp 0.889, all 0.847 on dev chr20.

### Real null controls (bidirectional)

All 19 forward-order real normal-vs-normal and FFPE-normal slices below are freshly measured on v0.6.0 and return diploid purity 0.000 and ploidy 2.000; the historical 50-run bidirectional reverse-order purity checks are carried over from v0.4.1. On the five chr15 nulls, SOLVUS 0.6.0 emits 1 SNV FP vs. 132 for Mutect2 and 121 for LoFreq (3 indel FPs vs. 100).

| Null pair | 0.6.0 SNV/Mb | Mutect2 SNV/Mb | LoFreq SNV/Mb | Indel FP (0.6.0 / M2) | 0.6.0 Purity / Ploidy |
| --- | ---: | ---: | ---: | ---: | ---: |
| NV1 vs NV2 N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.000 | 0.102 | 0 / 3 | 0.00 / 2.00 |
| NC vs NV N-vs-N (chr15, 20 Mb, new) | 0.000 | 0.051 | 0.153 | 1 / 0 | 0.00 / 2.00 |
| 6h FFPE-IL-N vs NC-N (chr15, 20 Mb, new) | 0.000 | 3.769 | 3.209 | 0 / 14 | 0.00 / 2.00 |
| 2h FFPE-GZ-N vs NV-N (chr15, 20 Mb, new) | 0.051 | 0.662 | 1.019 | 0 / 8 | 0.00 / 2.00 |
| 1 ng N vs NC-N (chr15, 20 Mb, new) | 0.000 | 2.241 | 1.681 | 2 / 75 | 0.00 / 2.00 |
| EA vs LL N-vs-N (chr18, 20 Mb) | 0.000 | 0.993 | 0.567 | 0 / 14 | 0.00 / 2.00 |
| EA vs LL N-vs-N (chr17, 15 Mb) | 0.000 | 1.479 | 1.218 | 1 / 14 | 0.00 / 2.00 |
| 6h FFPE-A-N vs EA-N (chr18, 20 Mb) | 0.000 | 4.537 | 2.978 | 0 / 28 | 0.00 / 2.00 |
| NS N-vs-N (chr21, 20 Mb) | 0.000 | 0.558 | 1.723 | 0 / 5 | 0.00 / 2.00 |
| NS N-vs-N (chr19, 15 Mb) | 0.000 | 1.189 | 2.237 | 0 / 7 | 0.00 / 2.00 |
| 24h FFPE-F-N (chr21, 20 Mb) | 0.051 | 2.839 | 1.419 | 0 / 15 | 0.00 / 2.00 |
| IL N-vs-N full (chr22, 50.8 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| IL N-vs-N slice (chr22, 15 Mb) | 0.000 | 0.701 | 0.771 | 0 / 8 | 0.00 / 2.00 |
| 24h FFPE-IL-N (chr22, 15 Mb) | 1.612 | 6.658 | 4.275 | 1 / 14 | 0.00 / 2.00 |
| GIAB HG002 N-vs-N (chr22, 10 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| Dev fresh N-vs-N full (chr20, 64.4 Mb) | 0.000 | — | — | 0 / — | 0.00 / 2.00 |
| Dev fresh N-vs-N (chr20, 10 Mb) | 0.000 | 0.101 | 0.505 | 0 / 1 | 0.00 / 2.00 |
| Dev 24h FFPE-N (chr20, 15 Mb) | 0.000 | 2.424 | 2.491 | 0 / 26 | 0.00 / 2.00 |
| Dev GIAB N-vs-N (chr20, 10 Mb) | 0.000 | 0.000 | 0.000 | 0 / 0 | 0.00 / 2.00 |

### Allele-specific CNV, purity, ploidy, and WGD (20 panels)

![SOLVUS v0.4.0 CNV, ploidy, WGD, single-cell CNV, and CPU scaling (v0.4.0 baseline)](figures/fig2_cnv_wgd_sccnv_scaling.png)

*Figure 2 plots v0.4.0 baseline values; see the updated v0.6.0 panel table below (15/16 tumor panels detected vs. 13/16 in v0.4.0/v0.4.1).*

Without a phased VCF, SOLVUS 0.6.0 detects **15 of 16** tumor panels under the 2D quadrature Bayes factor with refined-mode peak substitution (threshold 2.30), catching 10% 50x (20.40), 10% 30x (11.68), and 5% 50x (3.31) while keeping all 4 nulls cleanly negative (-31.96 to -11.43; 5% 30x abstains at 1.63).

Across the 11 existing detected panels, mean f_DNA error is **0.0075** (0.0080 excluding 10% 50x) and matched-block ASCAT ploidy MAE is **0.135** (v0.4.1: 0.107).

| Panel (SOLVUS 12t / FACETS 1t) | Split | True f_DNA | 0.6.0 f_DNA | FACETS f_DNA | 0.6.0 Ploidy | 0.3.1* Ploidy | FACETS Ploidy | LOH F1 |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| HCC1395 100% NC (40x) | New | 1.000 | 0.996 | 0.962 | 2.887 | 2.943 | 5.795 | 0.986 |
| HCC1395 100% NV (80x) | New | 1.000 | 0.996 | 0.969 | 2.887 | 3.075 | 5.569 | 0.986 |
| HCC1395BL NC vs NV null | New | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% EA (50x) | Held-out 3 | 1.000 | 0.996 | 0.841 | 2.868 | 2.962 | 2.979 | 0.986 |
| HCC1395 100% LL (40x) | Held-out 3 | 1.000 | 0.997 | 0.962 | 2.943 | 2.943 | 5.681 | 0.986 |
| HCC1395 75% (50x) | Held-out 3 | 0.750 | 0.741 | 0.986 | 2.685 | 2.815 | 7.512 | 0.986 |
| HCC1395 10% (50x) | Held-out 3 | 0.100 | 0.098 | 0.313 | 2.741 | 2.000 | 2.126 | 0.959 |
| HCC1395 5% (50x) | Held-out 3 | 0.050 | 0.037 | 0.000 | 3.019 | 2.000 | 2.000 | 0.897 |
| HCC1395BL EA vs LL null | Held-out 3 | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% NS (50x) | Held-out 2 | 1.000 | 0.996 | 0.944 | 3.151 | 3.792 | 2.591 | 0.986 |
| HCC1395 20% (50x) | Held-out 2 | 0.200 | 0.188 | 0.153 | 2.574 | 2.593 | 1.795 | 0.959 |
| HCC1395BL NS null | Held-out 2 | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% IL (50x) | Held-out 1 | 1.000 | 0.997 | 0.960 | 2.981 | 3.259 | 2.805 | 1.000 |
| HCC1395 75% (30x) | Held-out 1 | 0.750 | 0.738 | 0.986 | 2.667 | 2.815 | 7.614 | 0.986 |
| HCC1395 10% (30x) | Held-out 1 | 0.100 | 0.092 | 0.229 | 2.667 | 2.000 | 2.042 | 0.919 |
| HCC1395 5% (30x) | Held-out 1 | 0.050 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |
| HCC1395 100% (30x) | Dev | 1.000 | 0.996 | 0.988 | 2.849 | 2.925 | 4.775 | 0.986 |
| HCC1395 50% (30x) | Dev | 0.500 | 0.484 | 0.495 | 2.648 | 2.667 | 2.854 | 0.986 |
| HCC1395 20% (30x) | Dev | 0.200 | 0.187 | 0.448 | 2.556 | 2.500 | 2.944 | 0.959 |
| HCC1395BL N-vs-N null | Dev | 0.000 | 0.000 | 0.000 | 2.00 | 2.000 | 2.000 | — |

*v0.3.0 ploidy shown for the three new panels (NC, NV, and NC vs NV null). Across the 13 existing detected panels (now including 10% 30x and 5% 50x), mean f_DNA error is 0.0079.

On the 14 synthetic diploid-vs-WGD and clonal CCF suites (9 dev + 5 held-out), carried-over v0.4.0 reached 14/14 WGD (v0.6.0 verified 9/9 dev and 0/960 Suite C nulls) and 14/14 clone-count accuracy (0.000 ploidy MAE; dev purity MAE 0.0011 phased and 0.0009 unphased, down from 0.0119 in v0.3.1; held-out 0.0014 phased and 0.0013 unphased).

### Traps, long indels, ctDNA, single-cell CNV, and null battery

- **Synthetic traps and duplex ctDNA:** 45/45 true variants (30 SNVs, 10 indels, 5 TiN, 0/30 traps, 0 bg); 48/48 duplex ctDNA (0 null FPs); 10/10 large indels (90–220 bp); 5/5 structural deletions (350–1,400 bp). Pooled `jointH` amplicon challenge: 0/96 traps in both orders; `ampNA/ampNB`: 0/0/0 in both orders.
- **Ploidy & base-quality nulls:** 0/960 synthetic ploidy nulls (0/400 Uniform-LRR up to `S = 1,280`, 0/180 `sigma_p` up to 0.35, 0/240 `_SIGMA_P_HI_MULT`, 0/60 `Beta`/ramp, 0/80 hypermutated diploid; max log-BF -1.39), 0/20 replicate `f00` nulls, 0/16 real bidirectional nulls, and 0/6 NovaSeq Q30/Q37/Q10 base-quality shift nulls.
- **Single-cell CNV:** 0 false calls across all 45+ null checks (PBMC 3k random/cross-lineage, Poisson redraws, 3x/5x depth shifts, linear ramps, deepest-vs-shallowest, 16/16 `log1p`/binary nulls, `DCIS1` `N_epi` vs. `N_nonepi` 0/0, `gene_chr` shuffle 0/5), and 4/4 spiked events recovered (TPR 1.0, FPR 0.0).
- **Determinism, CRAM, and RC parity:** Zero RNG calls in `src/` or `python/`. Byte-identical 1t vs. 4t and 40-interval CRAM vs. BAM; `tied`/`high`/`low_pooled` hold 58/0 (`first = 68`). Full-`chr22` RC: 639 vs. 638 SNVs (636 shared, 5 diff; 8.0% `kappa_sub` drift); R1/R2 swap diffs (32 / 4 / 9) are queued for v0.7.0.

### CPU scaling and peak memory (paired v0.5.2 vs. v0.6.0)

Paired isolated interleaved runs (live `v0.5.2` `a5f4ca63` vs. `v0.6.0`; 3 repeats after 1 warmup, fresh-subprocess `VmHWM` on a 16-vCPU host; median reported):

| Workload | v0.5.2 wall | v0.6.0 wall | v0.5.2 RSS | v0.6.0 RSS |
| --- | ---: | ---: | ---: | ---: |
| 10 Mb dev chr20 (1t) | 20.69 s | 20.18 s | 196.7 MB | 196.7 MB |
| 10 Mb dev chr20 (4t) | 7.52 s | 7.32 s | 268.6 MB | 268.7 MB |
| 10 Mb dev chr20 (8t) | 4.96 s | 4.83 s | 365.5 MB | 365.6 MB |
| 10 Mb dev chr20 (16t) | 6.87 s | 6.63 s | 556.7 MB | 556.6 MB |
| Full chr20 (16t) | 19.29 s | 18.36 s | 1256.9 MB | 1253.3 MB |
| Full chr22 (16t) | 29.62 s | 27.15 s | 1042.4 MB | 1037.2 MB |
| 20% 22-autosome panel (16t) | 18.35 s | 16.46 s | 649.3 MB | 649.6 MB |
| 2000x duplex ctDNA (4t) | 1.55 s | 1.55 s | 221.0 MB | 221.2 MB |
| 24h FFPE chr20 15 Mb (4t) | 28.32 s | 25.79 s | 303.4 MB | 303.8 MB |
| SEQC2 AmpliSeq BED (4t) | 34.39 s | 32.55 s | 2366.9 MB | 2332.9 MB |
| COLO829 chr20 ~100x (4t) | 237.92 s | 229.67 s | 2610.7 MB | 2591.2 MB |
| COLO829 chr20 ~100x (16t) | 131.29 s | 123.20 s | 3891.8 MB | 3886.4 MB |

## Limitations

- **Structural state-space limits:** Copy-number states cap at CN <= 8, ploidy search spans 1.40–4.70 (refined to <= 6.0), purity >= 1.5%, <= 5 clones, `pi_som <= 2e-3`, human germline priors 7e-4/3e-4, >= 2 alt molecules, VAF >= 0.0005, and `alpha_TiN <= 0.25`.
- **Whole-genome runtime & unmarked duplicates:** 3.09-Gb adaptive PELT runs in 584.1 s (32t, `OPENBLAS=1`) at 30.73 GB RSS; unmarked duplicates (no `0x400` flags) emit a warning and require `samtools markdup` on shotgun WGS/WES.
- **Deferred v0.7.0 symmetry, realignment & priors:** Mate-pair `CalNormalSlot` template collapse (`giab_05` 32-SNV R1/R2 swap), `B >= 0.5` contact-direction math, and a non-spike `str_t_max` prior are queued for v0.7.0.
- **Open C3 constants:** **21** measured open cliffs (17 call-level, 4 cell-level); all **414** literal rows are classified verbatim in `docs/c3_v060_literal_classification.tsv` (broader 73 static constant groups from a whole-codebase review are queued for v0.7.0).
- **Indels & SV span:** Structural deletions cover 51–2,000 bp (larger SVs, inversions, and translocations are out of scope); very long microhomology indels (>50 bp) have lower recall than <=50 bp indels.
