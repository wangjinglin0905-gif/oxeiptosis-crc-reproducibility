# OX4 analysis update for 0.21.0

This release adds the section and patient detection components (S44), leave-one-gene-out contrasts (S45), and tie-preserving whole-section comparisons (S46). It also includes two Benjamini–Hochberg adjustments for the survival analyses in S7. In the matched background, two sections change percentile coordinates. OX4 estimates and patient-level comparisons are unchanged.

## Which estimates to use

Use tables/S46_constructs.csv for the tumour–stroma contrast and median whole-section split correlation, and tables/S46_percentiles.csv for positions in Figure 2c,d. These estimates take precedence over the corresponding background results in S34, S36–S37 and S41–S43. The older files remain intact, including the gene memberships used for recomputation. No subgroup or residualised random-set results were recomputed.

For each half and for full counts, dividing the log-normalised counts by the full-section gene SD and adding the four terms in fixed order preserves ties at zero. Subtracting a section-wide constant is unnecessary for ranks. Floating-point differences previously separated some tied scores. Of 2,000 matched set–section pairs, 8 contrasts and 21 median correlations changed by more than 1e-10. All 52 fixed construct–section results were stable within that tolerance. With the same seed schedule and matched genes, the percentiles for absolute contrast and split correlation moved from (72, 37) to (73, 39) for SN124_A551763_Rep2 and from (87, 79) to (87, 80) for SN84_A120838_Rep2. Each percentile counts the 100 matched sets at or below the OX4 value for that measure.

S44 and S45 are post hoc descriptive analyses of the same two cohorts. Components are calculated within each section, then averaged within patient. The split halves assess sensitivity to count sampling within the original sections. They do not provide new patients or experimental replicates.

## Verification

From the unzipped root, run the offline check with Python 3.11+, NumPy, pandas and SciPy. To verify an independent rerun, supply the directory containing checks.csv as the optional final argument.

    python increment/verify_increment.py

The full 45-row Table S7 with both BH columns is in increment/tables/. The variant label primary corresponds to frozen in the historical file. All model estimates are identical. The adjusted columns apply to all 45 rows and to the three OX4 M1 rows, respectively. Empty entries outside the latter family are intentional.

## Table guide

Table S44. OX4 detection, contributions to Cliff’s delta and fixed-score coverage in both pathology cohorts.
  tables/S44_detection_by_section.csv
  tables/S44_detection_by_patient.csv
  tables/S44_coverage.csv
T and S denote tumour and stroma. zero counts refer to spots with no count for any member. one_detected is the tumour minus stromal detection fraction. both_detected is the weighted contribution among pairs with detection on both sides. conditional_delta is the corresponding unweighted contrast among detected spots. The first two contributions sum to delta. Patient rows average sections equally. Coverage includes other eligible areas under eligible and zero_all. rho, rho_T and rho_S are medians across 30 splits for all eligible, tumour and stromal spots.

Table S45. Changes in the tumour–stroma contrast after omission of each OX4 member in turn.
  tables/S45_deletion_by_section.csv
  tables/S45_deletion_by_patient.csv
Each omit column identifies the excluded gene. Values are the resulting contrasts on the remaining three genes. OX4 denotes the complete score.

Table S46. Tie-preserving section contrasts, whole-section rank agreement and positions of OX4 among 100 matched gene sets per section.
  tables/S46_percentiles.csv
  tables/S46_constructs.csv
The two columns in S46_constructs report Cliff’s delta and the median Spearman correlation over 30 count splits. Matched sets have names random_001 through random_100. See the correction note above.

## Reproducing Tables S44–S46
Copy increment/code/ to a new writable directory and run the following commands there. Use the unzipped 0.21.0 release as RELEASE_ROOT. Its root must contain tables/. Obtain the twelve sample ZIPs and Pathology_SpotAnnotations.zip from https://doi.org/10.5281/zenodo.7760264 (the release lists the filenames in S35_verified_inputs.csv). Obtain the eight primary sample archives from GEO GSE294385. Place them directly in GEO_DIR. Table S40_input_provenance.json lists the filenames, the annotation URL at commit b6c40903 and the file hashes. Download that RDS file as LABELS.RDS. The script checks these hashes before analysis. The package contains no raw sequencing reads.
Test environment: Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, pandas 3.0.1, h5py 3.16.0 and R 4.6.1. Put Rscript on PATH. Replace the four path arguments with paths to the corresponding local files or directories. Run without Python optimisation so that checks remain active.

    python prepare.py RELEASE_ROOT ZENODO_DIR GEO_DIR LABELS.RDS
    python rerank.py
    python extension.py

prepare.py calls export_annotations.R. Per-section CSV and NPZ files and source.csv are intermediates. The first step reconstructs target and reference scores and checks their agreement with the public archive. Error columns in intermediate files also compare historical background calculations. rerank.py recomputes full contrasts and 30 whole-section correlations for each score using fixed summation. Its checks.csv is S46_constructs.csv. extension.py verifies the decomposition against direct pair ordering and writes the other S44–S46 files. Empty cells indicate quantities outside a calculation or unavailable estimates. Recalculate each contrast within section and average sections equally within each patient. For Table S7, apply p.adjust with method BH to the p column across 45 rows and separately to the three rows where score is OX4 and model is M1.

## Current figures

The six analytical PNGs in increment/figures/ are Figures 1–3 and S2–S4. Figure 1 shows the registered tissue, labels, OX4 and patient contrasts. Figure 2 shows detection components and matched ranks. Figure 3 summarises bulk transcript correlations. S2–S4 show survival models, matched null distributions and reference overlap. The original image corresponding to S1 is in SN048_A121573_Rep1.zip at https://doi.org/10.5281/zenodo.7760264. Use the unaltered spatial/tissue_hires_image.png inside the sample folder. The source credit and transformations for Figure 1a–c are documented in FIGURES.md.

From the unpacked root, place that sample ZIP directly in ZENODO_DIR. Use a fresh OUTPUT_DIR outside the package. The plotting script reads the archived tables and checks the image and archive hashes. The tested environment used Matplotlib 3.11.2, Pillow 13.0.0 and Arial regular and bold. Fonts and rendering may vary by system.

    python increment/plot.py ZENODO_DIR OUTPUT_DIR

The root figures/ directory, earlier plotting scripts and methods documents retain the numbering and results of prior releases. Use increment/figures/ for the updated display.
