[Complete archive](https://github.com/wangjinglin0905-gif/oxeiptosis-crc-reproducibility/releases/download/v0.21.0/OX4_CRC_reproducibility_0.21.0.zip) · [Version DOI](https://doi.org/10.5281/zenodo.25334620)

Download the release asset to run the analysis. Paths in these notes refer to the unzipped asset. The repository contains the edition index and the new scripts.

# OX4 in colorectal cancer

Reproducibility materials for the tumour–stroma comparison and count-split analysis, version 0.21.0. Jinglin Wang, Pan Sun, Wei Zhu, Yan Zhang, Yao Tang and Juan Yang. Juan Yang is the corresponding author. The initial bulk archive was released by Xia Zhang and Jinglin Wang (https://doi.org/10.5281/zenodo.22882797). The earlier six-creator spatial edition is https://doi.org/10.5281/zenodo.24330126. Reuse these version-specific citations for their respective contributions.

[Cite version 0.21.0](https://doi.org/10.5281/zenodo.25334620) · [GitHub release](https://github.com/wangjinglin0905-gif/oxeiptosis-crc-reproducibility/releases/tag/v0.21.0) · [Previous version](https://doi.org/10.5281/zenodo.24432899)

This release adds the section and patient detection components (S44), leave-one-gene-out contrasts (S45), and tie-preserving whole-section comparisons (S46). It also includes two Benjamini–Hochberg adjustments for the survival analyses in S7. In the matched background, two sections change percentile coordinates. OX4 estimates and patient-level comparisons are unchanged.

Start with [the corrections, data dictionary and reproduction instructions](increment/README.md). Use increment/figures/ for the current figures. For the current matched-set results use S46. The root figures/ folder preserves the previous display.

## Contents and verification

The tables directory contains results S1 through S46. The two pathology cohorts are Valdeolivas (6 patients, 12 sections) and GSE294385 (5 patients, 8 sections). GSE280315 and GSE226997 are technical assessments. See methods/Archive_index.md for the baseline identifiers. Historical figure and document labels in the methods identify the source edition.

From the unpacked top-level directory, run these commands with Python 3.11+ and NumPy and pandas installed:

    python checks/verify_frozen_morphology.py
    python checks/verify_external.py
    python checks/verify_direction.py

For the bulk models, change into reproducibility/ and run python verify_inputs.py. Follow its README to refit the 45 or 6,345 models in R. The historical_spatial/ directory contains the original analysis routines for the earlier spatial modules as source documentation; those require their original reference directories, package layouts and inputs. The archived full earlier workflows and purchase-free source data locations are linked above and in the methods.

## Recalculate the external morphology endpoint

Obtain the eight original GEO archives and the pinned annotation RDS using the URLs and checksums in tables/S40_input_provenance.json. Place them in inputs/ at the top of this package. Create run/ first. From the top level run:

    Rscript external/export_annotations.R inputs/visium_meta_after_qc.rds run/source_primary_labels.csv
    python external/prepare_inputs.py
    python external/replicate_endpoint.py

Copy external/analysis_contract.md to run/ before running the last command. Python dependencies are NumPy, pandas, SciPy, openpyxl, requests and threadpoolctl. Preparation also fetches the published cohort table, GEO file catalogue and pinned source annotation for identity checks. Override OX4_INPUTS and OX4_OUTPUT for alternative directories and adjust the R paths accordingly. The distributed table check works entirely offline.

Public source matrices and tissue images remain with their originating repositories. Original analysis code is available under MIT and original derived results under CC BY 4.0. Source data and upstream contributed materials retain their original terms and attributions.
