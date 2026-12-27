# SOLVUS v0.11.0 Release Claim & Evidence Ledger

- **Package version:** `0.11.0` (base `v0.10.0` `a1d0cb4c4e90c2b485c050dfe3d984c0c3d2a112`)
- **Canonical 30-file `source_sha256`:** `c0fcb1618535c149df5bb17162094ea22b565a2a32e22af835f28e42210c9b78`
- **Warm-cache AB/BA paired benchmark platform:** 16-thread Google Spot `c3d-highcpu-16` (`cap_memory=True`, `v0.10.0` and `v0.11.0` executed in symmetric `AB/BA` order inside the exact same container per dataset)
- **Full unpacked-sdist test suite:** `25/25` files, `226/226` tests `100%` PASS (`python3 -W error -m build`, `twine check --strict`, `8/8` `g++`/`clang++` `-Werror` + `T-297` UBSan guards included)


## Release v0.11.0 (2026-12-27)

- **Canonical 30-file `source_sha256`:** `c0fcb1618535c149df5bb17162094ea22b565a2a32e22af835f28e42210c9b78`
- **Warm-cache symmetric AB/BA 16-thread wall time (`0.10.0 -> 0.11.0`):** 12-BAM open total `908.7 -> 618.5 s` (`1.47x` faster; 11-dataset Illumina `580.3 s` is `1.13x` faster in total than `0.8.1`'s `653.3 s` (linked via `0.10.0` whose 11-set total agrees within 0.15%; faster on 7 of 11, tied on COLO829 chr22 [+0.26 s], slower on SEQC2 chr16, amplicon, and COLO829 25%; open 11-set indel mean `0.5908` remains below `0.8.1`'s `0.6201`)); 20-BAM total `2,085.9 -> 1,228.4 s` (`1.70x` faster; every one of 20 runs accelerates `1.02x` to `2.34x`, max order drift `4.0%`).
- **Long-read & short-read accuracy:** HG008 PacBio HiFi chr19 indels `0.5604 -> 0.8372` (+27.68 pp, 2.34x faster), HiFi chr20 `0.6825 -> 0.8368` (+15.44 pp, 2.00x faster), HiFi 15 Mb `0.7917 -> 0.9020` (+11.03 pp, 23/0 = 100% precision), ONT 15 Mb `0.2791 -> 0.3636` (+8.46 pp, 2.30x faster), ONT full chr20 `0.1196 -> 0.1677` (+4.82 pp, 50 -> 19 FPs, 2.12x faster). Open 11-dataset short-read indel mean `0.5871 -> 0.5908` (+0.37 pp: SEQC2 WES `0.7500 -> 0.8000`, SEQC2 chr16 `0.5833 -> 0.6286`, ctDNA 2/5/10% all up); open SNV mean `0.8552 -> 0.8551`. Honest short-read dips: HG008 Illumina chr20 indels `0.9262 -> 0.8917`, COLO829 chr20 `0.2903 -> 0.2373`, COLO829 25% `0.3750 -> 0.3429`, ctDNA 1% `0.4189 -> 0.3964`, FFPE `0.6250 -> 0.6136`, AmpliSeq `0.8485 -> 0.8421`; SEQC2 chr16 SNV `0.8549 -> 0.8533` (610 -> 608 TP).
- **Memory & BGZF storage invariance:** Peak memory falls by up to 40% (1.68x on ONT chr20) in 15 of 20 runs (`1,866 -> 1,321 MiB` COLO829 chr20, `1,687 -> 1,029 MiB` CNV, `1,835 -> 1,146 MiB` HiFi chr19, `2,911 -> 1,733 MiB` ONT chr20) and rises by up to 17% in the 5 deep ctDNA/exome runs (`1,403–1,422 -> 1,636–1,656 MiB` ctDNA). Full-chromosome HG008 HiFi chr19 recompressed at BGZF level-1 vs level-9 yields bit-identical PASS calls (`127` SNVs, `135` indels, `sha256 = d3faf9f5ccfc118d`).
- **Null calibration & invariance:** All 16 normal-vs-normal runs (12 open short-read, 2 HG008 HiFi, and 2 unbedded WES runs cured from `59 -> 0` on N1 vs N2 (`N2 vs N1` was already 0)) emit `0 SNV / 0 IND / 0 SV`; `2 Mb RC SNV sym_diff = 0 (46/46)`, `bed_shuffle = 0 (319/319)`, `bam_shuffle = 0 (52/52)`, `5-repeat = 0 flips`, `td076 = 50/0`, `opengate = 50/50`, `low_tmb = 1/1 & 3/3`; `GSE148673` exact `0.9982 / 0.9969 / 0.9813` (`0/0` normal-split CNAs); Tumor-Only exact `109 SNV / 3 IND` (`9.62 -> 9.20 s`).
- **C3 constant audit:** `0` unswept constants remain (`docs/c3_v011_literal_classification.tsv`, `123` total constants).

## Release v0.10.0 (2026-12-26)

- **Canonical 28-file `source_sha256` (`benchmarks/numbers.json` recipe):** `7a46c777ae90c517cbb1ef500ab0cefa64b283a3d6e3d98948a935fbf5bb2059`
- **12-BAM open warm-cache symmetric AB/BA 16-thread wall time:** `1,136.5 -> 909.9 s` (`1.25x` faster; 18-BAM total `1,588.5 -> 1,308.9 s`, `1.21x`; all 18 paired SR/LR/CNV/null runs accelerate `1.03x` to `1.47x`, max AB/BA order drift `3.5%`, exact original `0.9.0` EM tolerances in both SNV and indel models).
- **Open 11-dataset short-read accuracy & honest trade-offs:** SNV mean `0.8554 -> 0.8552` (SEQC2 chr16 `0.8533 -> 0.8549`, SEQC2 WES `0.9015 -> 0.9023`), Indel mean `0.5870 -> 0.5871` (`ctDNA 1%` `0.4167 -> 0.4189`, `ctDNA 10%` `0.8582 -> 0.8574`, all other 9 open SR indel sets match `0.9.0` F1 exactly). Peak host memory stays within `1.54%` across all 18 runs (`1,865 -> 1,862 MiB` peak somatic BAM RSS), with identical PASS VCF checksums across AB/BA repeats on all 18 datasets (`7/18` bit-identical to `0.9.0`).
- **GIAB HG008 SR/HiFi/ONT accuracy:** Illumina chr20 PASS call list matches `0.9.0` exactly (`0.9836 / 0.9262`), ONT 15 Mb PASS call list matches `0.9.0` exactly (`0.9157 / 0.2791`), HiFi chr19 truth-region F1 identical (`0.9772 / 0.5604`), HiFi 15 Mb indel truth-region F1 identical (`0.7917`) with one honest extra SNV FP (`0.9647 -> 0.9535`, `-1.12 pp`).
- **Reverse-complement SNV symmetry:** Exact symmetric drawn-block/probe selection for any contig length (`2 Mb sym_diff: 1 -> 0`, `46/46`); `bed_shuffle = 0 (303/303)`, `bam_shuffle = 0 (53/53)`, `5-repeat = 0 flips (303/303)`.
- **Null calibration:** `14/14` normal-vs-normal runs (7 pairs in both orders) return `0` false SNVs and `0` false indels, with `1 -> 0` false large deletions across the 12 short-read normal runs (`0/0/0` structureless 3-size scaling).

## Verified Claims

1. **Short-read somatic SNV accuracy (`+3.71 pp` mean across 11 open benchmarks):**
   Mean open short-read SNV F1 rises from 0.818347 (`v0.8.1`) to 0.855428 (`v0.9.0`), improving on 10 of 11 datasets (+9.706 pp ahead of the best incumbent). Key gains: GIAB ctDNA 1% (0.3005 -> 0.5050), 2% (0.6731 -> 0.8256), 5% (0.9540 -> 0.9834), 10% (0.9851 -> 0.9955), SEQC2 AmpliSeq (0.9534 -> 0.9788), COLO829 25% purity chr20 (0.8878 -> 0.9051), COLO829 chr20 (0.9116 -> 0.9128), COLO829 chr22 (0.7984 -> 0.8225), SEQC2 WES FD1 (0.8852 -> 0.9015), and SEQC2 FFPE 24h (0.7108 -> 0.7262).
2. **HG008 draft v0.4 assembly-truth short- and long-read gains:**
   - Illumina chr20: SNV 0.9739 -> 0.9836 (+0.97 pp), Indel 0.5810 -> 0.9262 (+34.52 pp).
   - PacBio HiFi chr19: SNV 0.9123 -> 0.9772 (+6.49 pp), Indel 0.0672 -> 0.5604 (+49.32 pp).
   - PacBio HiFi chr20 15 Mb: SNV 0.8842 -> 0.9647 (+8.05 pp), Indel 0.3529 -> 0.7917 (+43.87 pp).
   - ONT chr20 15 Mb: SNV 0.9070 -> 0.9157 (+0.87 pp), Indel 0.1333 -> 0.2791 (+14.57 pp).
3. **Zero false small-variant calls across all 14 bidirectional normal-vs-normal null pairs (`50 -> 0`):**
   Every one of the 12 short-read/WES/FFPE/5x/unmarked/depth-asymmetry null pairs plus 2 HG008 HiFi normal-vs-normal pairs emits 0 SNVs and 0 indels (down from 48 SNVs and 2 indels in `v0.8.1`; 1 unchanged large deletion on `wholebam_fresh_vs_ffpe`). Isolated 1-variant and 3-variant 1 Mb low-TMB spikes recall 1/1 and 3/3 with 0 FPs; planted repeat-error stutter guard recalls 50/50 with 0 FPs.
4. **Memory reduction (`1.1x to 5.1x` lower across all 16 paired runs) & net `-4.0%` 12-BAM wall time:**
   Peak somatic BAM RSS drops 2.39x from 4456.74 to 1866.06 MiB (AmpliSeq 4,457 -> 880 MiB, 5.1x; FFPE 2,884 -> 866 MiB, 3.3x; SEQC2 chr16 3,895 -> 1,651 MiB, 2.4x; COLO829 chr20 3,658 -> 1,866 MiB, 2.0x). Total 12-BAM open wall time falls from 1181.52 to 1134.45 s (-4.0%), with 7 of 16 runs 1.1x to 3.7x faster and 9 runs 1.01x to 4.3x slower.
5. **CNV, ploidy, scCNV, and invariance parity:**
   COLO829 multi-chromosome CNV (`purity=0.99491`, `ploidy=3.23269`, `is_wgd=True`) and `gse148673` scCNV (`0.9813 / 0.9982 / 0.9969`, `0/0` normal-split false CNAs) are bit-identical. BED shuffle (`0/303`), BAM read-order shuffle (`0/53`), 5-repeat determinism (`0/303` flips), and 3-size null scaling (`0/0/0`) are clean; 2 Mb reverse-complement SNV has `sym_diff = 1` (`47` vs `46`, single borderline `3/98` site from probe-window grid alignment).

## Honest Limitations & Tradeoffs

- **Open short-read indel mean:** Shifts from 0.620096 to 0.586978 (-3.31 pp, +8.228 pp vs best incumbent), declining on 7 of 11 open short-read datasets (most on COLO829 chr20 0.5517 -> 0.2903 and SEQC2 chr16 0.8378 -> 0.5833, plus 10% ctDNA 0.9136 -> 0.8582 where orthogonal 300x HG004/HG005 inspection confirmed 129 of 142 extra calls are true HG004 indels absent from `ctdna_v2.atom.vcf.gz`; SEQC2 AmpliSeq indels rise 0.8387 -> 0.8485).
- **SEQC2 chr16 normal-LOH stretch:** Missed reference SNVs rise from 56 to 200, mostly (153 of 160 lost reference SNVs) inside `chr16:34.3-38.4 Mb` where the matched normal `HCC1395BL` lost one parental copy and 32 of 165 reference SNVs are common `dbSNP 155` germline polymorphisms.
- **WGS runtime on Illumina tumor chromosomes:** While FFPE exome (3.7x), WES (3.3x), ctDNA (1.1x-1.6x), and ONT (1.4x) accelerate, Illumina tumor WGS chromosomes run 2.0x to 4.3x slower than `v0.8.1` (`colo829_illumina_purity25_chr20` 39.5 -> 170.5 s).
- **C3 constant inventory:** 113 named constants audited in `docs/c3_v090_literal_classification.tsv` (`52 INFRA/TILE`, `57 EMPIRICAL_UNSWEPT`, `1 HARMLESS_FLAT`, `3 CLIFF/HEURISTIC`: `kUsualTilt`, `kContrast`, `kStep`).
