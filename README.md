# An integrated workflow for pyrolysis–gas chromatography–mass spectrometry analysis of soil organic matter

Xiangxia Yang, Zhujun Wang and Kazuo Isobe

This repository contains the R and Python scripts, calibration tables and curated compound library used to analyze soil organic matter by Py-GC–MS. The workflow takes netCDF chromatograms through peak alignment, compound annotation and manual review to produce a table of peak areas by sample and structural category.

[Example data (30 chromatograms)](https://doi.org/10.5281/zenodo.23941748) · [Case study settings](#case-study-settings) · [Run the workflow](#run-the-workflow) · [Outputs](#outputs) · [Tests](#tests)

## Workflow and manuscript guide

| Stage | What to do | Where to find the method |
|---|---|---|
| 1. Align peaks | Use tetracosane-d50 and chrysene-d12 retention times to guide sample grouping and transfer retention times to the reference scale. Calculate retention indices (RIs) using the C₇–C₄₀ *n*-alkane ladder. | Sections 2.4.1–2.4.4 and Supplementary Methods S2–S3 |
| 2. Review annotations | Compare NIST and MoNA hits with RI and diagnostic-ion evidence. Check the two strongest ions against the curated table for additional candidates. After manual review, examine extracted ion chromatograms (EICs) for competing isomers. | Section 2.4.5, Supplementary Methods S4 and Fig. S2 |
| 3. Retrieve structures | Look up SMILES for annotations that support a unique structure. | Section 2.4.6 and Table S2 |
| 4. Classify products | Apply structural and name-based rules, then export the classified peak areas. | Section 2.4.6, Table S2 and Fig. S3 |

**Stage 2 runs twice.** First, inspect `annotation_review_CHECK.csv`, including rows with prefilled names. Save your decisions as `annotation_review.csv` in the same folder and rerun Stage 2 before retrieving SMILES.

## Requirements

Run the scripts in a Bash terminal with Python 3.10 or newer and R available as `python3` and `Rscript`.

```bash
python3 -m pip install "openpyxl>=3.1,<4" numpy scipy
```

Install the R packages from an R session:

```r
install.packages(c("erah", "ncdf4", "igraph", "dplyr", "readr", "ggplot2", "rcdk", "tidyverse"))
```

Chemical classification uses `rcdk`, which requires Java. Check the installation with `Rscript -e 'library(rcdk)'`. Annotation and SMILES retrieval use internet access for NIST WebBook and PubChem queries.

## Input files and paths

Open a terminal in the repository root. Set the dataset name and replace the three input paths below with your own locations:

```bash
export DATASET_ID="example"
export CDF_DIR_OVERRIDE="/path/to/example_cdf"
export MONA_FILE="/path/to/MoNA-GC-MS.msp"
export NIST_FILES="/path/to/nist-main.MSP;/path/to/nist-replicates.MSP"
```

- `DATASET_ID` names the output folder. Use a new name when processing another dataset or comparing parameter settings.
- `CDF_DIR_OVERRIDE` points to the folder containing the sample CDF chromatograms.
- `MONA_FILE` points to the MoNA EI spectral library in MSP format.
- `NIST_FILES` contains one or more NIST EI library files. Separate multiple paths with semicolons inside the quotation marks.

For library preparation, see [Exporting the NIST Mass Spectral Library to MSP Format](NIST_to_MSP.md).

The [Zenodo example dataset](https://doi.org/10.5281/zenodo.23941748) contains 30 anonymized netCDF chromatograms. Download `Example_PyGCMS_data.zip`, extract it and set `CDF_DIR_OVERRIDE` to the `example_cdf/` folder containing `Sample_001.cdf` through `Sample_030.cdf`. The [dataset DOI](https://doi.org/10.5281/zenodo.22830472) links to the latest version. The example demonstrates the workflow and is separate from the reviewed case-study outputs.

Use internal-standard-guided alignment for the example.

```bash
export ALIGNMENT_MODE="blockwise"
```

Prepare the EI spectral libraries separately using [MoNA](https://mona.fiehnlab.ucdavis.edu/) and your [NIST library installation](https://www.nist.gov/srd/nist-standard-reference-database-1a).

Keep these environment settings in the same terminal for all four stages. To use another Python installation, also set `PYTHON_BIN` to its executable path.

The repository includes the calibration and compound-reference files used by the workflow. For a different analytical setup, replace calibration inputs with matching measurements while retaining their column names:

| Setting in `config.sh` | Default input | Purpose |
|---|---|---|
| `ALKANE_RI_FILE` | `alkane_RI.csv` | Alkane carbon numbers, RI values, and retention times |
| `REFERENCE_RI_INTERNAL_STANDARD_RT_FILE` | `reference_internal_standard_rts.csv` | Internal-standard reference retention times |
| `SOM_REFERENCE_FILE` | `SOM_PyGCMS_EI_pipeline_reference_library_v1.0.xlsx` | Compound, diagnostic-ion, and literature references |

### Query caching

NIST WebBook RI queries and PubChem identity queries reuse cached responses in `pygcms_method_outputs/shared_cache/nist_webbook_db5_ri/` and `pygcms_method_outputs/shared_cache/pubchem_identity/`, respectively. Missing entries are queried online, and transient query failures are retried. Keep these folders to reuse the cached information across datasets, or set `RI_CACHE_DIR` and `PUBCHEM_IDENTITY_CACHE_DIR` to existing cache directories.

SMILES queries use a separate cache at `pygcms_method_outputs/<DATASET_ID>/work_files/08_smiles/pubchem_smiles_cache.csv`, which is reused when Stage 3 is rerun for that dataset. Cache files are generated during processing and are not required downloads with the example data.

### Preparing the two calibration tables

Both CSV files are stored in the repository root. They were prepared from separate standard measurements before sample processing; the four-stage workflow reads these tables without regenerating them.

**`alkane_RI.csv` — n-alkane RI calibration**

1. Deconvolute the direct GC-MS C7–C40 standard run (`C7-C40-3uL-2.cdf`) and identify the n-alkanes using their elution order and EI spectra, including molecular ions where available.
2. Retain one confirmed RT per carbon number. The supplied table contains 34 selected component RTs, rounded to three decimal places in minutes.
3. Export `carbon_number`, `RI`, and `RT_min`, assigning `RI = 100 × carbon_number`; `source` records the identification notes. The workflow interpolates between these RT–RI points to calculate sample RI.

**`reference_internal_standard_rts.csv` — internal-standard RT references**

1. Deconvolute the separate Py-GC-MS reference run containing the internal standards (`C7-C40-IS.cdf`) with eRah.
2. Select tetracosane-d50 and chrysene-d12 using their expected RT regions and characteristic ions at m/z 66 and 240. Cross-check the selected component RTs against the corresponding extracted-ion chromatogram (EIC) apex RTs.
3. Save the selected eRah component RTs in `reference_rt_min`: **50.1545 min** for tetracosane-d50 and **51.9803 min** for chrysene-d12. These are the values used for RT correction; `eic_rt_min` and `erah_eic_delta_sec` record the cross-check only.

For new reference measurements, replace the calibration values while keeping the column names and internal-standard names unchanged. The `source` and `source_cdf` fields are provenance records, not file paths opened during sample processing.

Sample grouping searches for tetracosane-d50 at m/z 66 around 50.7 min and chrysene-d12 at m/z 240 around 52.7 min. These expected RTs locate the peaks; they are separate from the reference RTs used for correction. If the peak locations change, update the `find_eic_apex()` calls in `scripts/pygcms_method_pipeline/lib/01_preprocessing/01_internal_standard_guided_sample_grouping.R`.

## Processing parameters

The main default settings in [`config.sh`](scripts/pygcms_method_pipeline/config.sh) are:

| Parameter | Default | What it controls |
|---|---|---|
| `MIN_PEAK_HEIGHT` | `8000` | Minimum peak height for detection |
| `MIN_PEAK_WIDTH` | `2.5` | Minimum peak width in seconds |
| `NOISE_THRESHOLD` | `1000` | Noise threshold for deconvolution |
| `ANALYSIS_START_MIN`, `ANALYSIS_END_MIN` | `3`, `90` | Retention-time interval to process, in minutes |
| `AREA_FRACTION_FILTER` | `0.005` | Retain peaks contributing at least 0.5% of the sample's total peak area after peak cleanup |
| `FOUNDIN_MIN` | `3` | Minimum number of samples in which a feature must occur |
| `ALIGNMENT_MODE` | `auto` | Use one alignment group for up to 25 samples; otherwise group samples by internal-standard RT drift |
| `ALIGNMENT_MIN_BLOCK_SIZE`, `ALIGNMENT_MAX_BLOCK_SIZE` | `10`, `25` | Target sample-group sizes for blockwise alignment |
| `ALIGNMENT_ALIGN_TIME_DIST` | `60` | Within-group alignment search limit in seconds |
| `ALIGNMENT_MIN_SPECTRA_COR` | `0.90` | Minimum spectral correlation for alignment |
| `ALIGNMENT_MZ_MIN`, `ALIGNMENT_MZ_MAX` | `46`, `650` | Mass range used for processing |
| `ALIGNMENT_AVOID_PROCESSING_MZ` | `74:75,147:149,207,281` | Ions excluded during processing; a colon denotes an inclusive range |
| `ALIGNMENT_GLOBAL_MERGE_RT_SEC` | `60` | RT window for merging features across sample groups, in seconds |
| `ALIGNMENT_RT_CORRECTION_METHOD` | `adaptive_landmark` | Adaptive RT correction using matched spectral landmarks across sample groups |
| `TOP_HITS_PER_LIBRARY` | `20` | Number of spectral candidates retained from each library |
| `PRIMARY_TOP_HITS_PER_LIBRARY`, `RESCUE_TOP_HITS_PER_LIBRARY` | `5`, `20` | Evaluate the top 5 candidates first, then use top-20 rescue for unresolved features |
| `SPECTRAL_AUTO_THRESHOLD` | `850` | Spectral score required for automatic annotation eligibility, on a 0–1000 scale |
| `RI_SUPPORT_WINDOW`, `RI_WEAK_WINDOW` | `30`, `50` | Absolute RI-difference limits for supported and weakly supported candidates |
| `POST_REVIEW_MERGE_RT_SEC` | `60` | RT window in seconds for flagging same-name candidates. |
| `POST_REVIEW_DECISIONS` | unset | Optional reviewed peak decisions CSV. |

The default search evaluates the first five candidates per library and can expand to 20 for unresolved features. The manuscript uses five candidates per library and a narrower RI support window. Apply the [case study settings](#case-study-settings) before starting a new run if you want those limits.

For another dataset, adjust the detection thresholds, RT/mass ranges, and minimum sample occurrence to match the acquisition and study design. Edit the default values in `config.sh`, or override individual settings before running:

```bash
export MIN_PEAK_HEIGHT="8000"
export AREA_FRACTION_FILTER="0.005"
export FOUNDIN_MIN="3"
```

Exported values take precedence over the defaults in `config.sh`.

## Case study settings

The study used the 20 most intense ions of each representative EI spectrum to search NIST 2020 and MoNA. Each library contributed up to five nonredundant candidates. To use the limits in Supplementary Methods S4, set these variables in the same terminal as the input paths before Stage 1.

```bash
export TOP_HITS_PER_LIBRARY=5 PRIMARY_TOP_HITS_PER_LIBRARY=5 RESCUE_TOP_HITS_PER_LIBRARY=5
export RI_SUPPORT_WINDOW=20 RI_WEAK_WINDOW=50 SPECTRAL_AUTO_THRESHOLD=850
```

For general candidate evaluation, an absolute RI difference of 20 units or less supports the match. Differences above 20 through 50 give weak support, and differences above 50 indicate a conflict. Review both groups manually. When a comparable RI is unavailable, automatic annotation requires a unique candidate with a score of at least 850, compound-level diagnostic-ion evidence and compound-level support in the curated table.

| Dataset | Alignment selected by `auto` | `MIN_PEAK_HEIGHT` | `FOUNDIN_MIN` | `AREA_FRACTION_FILTER` |
|---|---|---:|---:|---:|
| Case 1 · Contrasting habitats (Section 2.5) | Single group | 5000 | 2 | 0.002 (0.2%) |
| Case 2 · Soil depths and fractions (Section 2.6) | Blockwise | 8000 | 3 | 0 (disabled) |

Choose one set of filtering parameters for your dataset. For example, to use the Case 1 settings, run the following command.

```bash
export ALIGNMENT_MODE=auto MIN_PEAK_HEIGHT=5000 FOUNDIN_MIN=2 AREA_FRACTION_FILTER=0.002
```

For Case 2, use this command instead.

```bash
export ALIGNMENT_MODE=auto MIN_PEAK_HEIGHT=8000 FOUNDIN_MIN=3 AREA_FRACTION_FILTER=0
```

The group selected by `auto` depends on sample count. For the 30-file Zenodo example, follow the blockwise setup above. Reproducing Tables S3 and S4 also requires the corresponding case study chromatograms and manual annotation decisions.

## Run the workflow

Run the following commands from the repository root. The files in `scripts/pygcms_method_pipeline/lib/` are called by these entry scripts and should remain in place.

### Dataset selection and interpretation

Set `DATASET_ID` explicitly for reproducible runs. The project root defaults to the repository containing the launcher. With no ID, the input folder override or a single folder ending in ` spectrum` can supply the dataset name. Downstream stages can resume the last dataset under the run root. Check the printed dataset and CDF directory. The same files must be available when reviewing an existing run. Set `PYTHON_BIN` to select a particular interpreter. Otherwise the active virtual environment, Conda environment, or python3 on PATH is used, in that order.

### Script directories

| Folder under `lib/` | Responsibility |
|---|---|
| `01_preprocessing/` | Sample grouping, deconvolution, area filtering, alignment, RT correction, and RI calculation |
| `02_annotation/` | Library search, evidence assessment, curated candidate screening, manual review and isomer evaluation |
| `03_smiles/` | SMILES retrieval for reviewed identities |
| `04_classification/` | Structural classification and final area tables |
| `shared/` | Dataset checks, processing summaries, and output export used across stages |

### 1. Deconvolution, alignment, and RI calculation

```bash
bash scripts/pygcms_method_pipeline/01_pre_annotation_processing_alignment.sh
```

This stage groups samples, deconvolves and aligns peaks, and applies the area and sample-occurrence filters. Globally aligned retention times are corrected using the internal-standard reference RTs, then used directly for RI interpolation against `alkane_RI.csv`.

Inside `lib/01_preprocessing/`, steps `01`–`05` follow the processing order. `00_run_alignment_pipeline.R` calls steps `01`–`03`; the Stage 1 shell script then calls `04` and `05`. Module `06` supplies functions used within step `02`. These files are called automatically by the Stage 1 shell script.

| File prefix or folder | Role |
|---|---|
| `00_` | Coordinate sample grouping and alignment (`01`–`03`) |
| `01_` | Group samples using internal-standard RT drift |
| `02_` | Deconvolute peaks, clean and filter them by area, and align within sample groups |
| `03_` | Correct RT differences between groups and align features globally |
| `04_` | Apply the minimum sample-occurrence filter and export annotation inputs |
| `05_` | Correct RT against internal-standard references and calculate RI from the alkane table |
| `06_` | Match and merge unaligned peaks (`AlignID=0`); called within step `02` |

### Within-group retention times

Stage 1 loads `within_rt.R` automatically. Set `ALIGNMENT_WITHIN_RT_MODE` before launching the shell script. The R entry point reads `WITHIN_RT_MODE`.

| Mode | Behavior |
|---|---|
| `auto` (default) | Validate the scan clock, select a correction model and compare alignment windows within each group. Check competing features during cross-group matching. |
| `clock` | Restore the recorded scan times, retain the configured window and skip the fitted model. |
| `off` | Run the legacy alignment and consolidation rules. Use a separate output directory for comparisons. |

The clock check supports native, unresampled eRah 2.2.0 CDF input. It checks sample names, monotonic times, the reader's scan interval, profile coordinates and apex indices. Missing CDF time units are interpreted as seconds. Explicit incompatible units or a failed check in any sample leave the entire group on its original axis. A `review_*` result needs inspection. The first two modes prevent merging aligned features that share a sample, including through a chain of merges. They also cap within-group consolidation and singleton matching at the selected window. Unassigned peaks remain accounted for in the repaired feature tables.

For `auto`, the configured window and grouping recommendation bound the search. Landmark candidates need multiple ions, reciprocal spectral matches, no nearby same-sample competitor and support from at least three samples. Model fitting requires at least ten landmark families with sufficient RT coverage and a connected sample network. Five contiguous RT bands are held out in turn to compare identity, shift, robust linear and bounded local corrections. Model choice and internal error estimates use the same folds. A regional window up to twice the pooled window can be selected only if it restores more landmark links without increasing mixed-family links, order reversals beyond three scan periods or the unassigned peak count. The cross-group check rejects a weaker candidate when a closer, spectrally stronger competitor exists. Inside the fitted median RT residual, greater sample support and a spectral advantage above the configured ambiguity margin can also resolve a competition.

Inspect `within_rt_summary.csv`, `within_rt_clocks.csv`, `within_rt_landmarks.csv`, `within_rt_cv.csv`, `within_rt_windows.csv`, `within_rt_fit.rds` and `within_rt_peaks.csv` in each block. The peak table links original, CDF, measured and matching times in minutes to the source peak ID and repaired feature ID. The saved pre-alignment experiment preserves original coordinates. Aligned eRah objects and matching audits use matching times. For restored groups the repaired tables use the median measured member time for downstream group alignment and RI mapping. AlignID values can change between runs. Review split candidates and isomer assignments using the original sample and peak ID before transferring annotations.

Run `Rscript scripts/pygcms_method_pipeline/tests/test_within_rt.R` from the project root to check synthetic spectra, profile gaps, fallback behavior and competing candidates.

### Co-occurrence protection and peak shape review

Use a fresh run directory when changing alignment. Stage 2 recognizes existing review checkpoints, and feature numbers can change between runs. Preserve previous decisions by matching original samples and deconvolution IDs.

With the default automatic alignment, co-occurrence within any sample prevents feature consolidation. The single-group route measures both internal standard times from the CDF files for RI mapping. Stage 1 then audits same-sample pairs before frequency filtering, using verified scan times and the original ion traces. The audit changes no peak memberships or areas.

- Inspect `main_outputs/tail_review_candidates.csv` together with `work_files/04_alignment/tail_review_pairs.csv` and `tail_review_samples.csv`. An unverified clock is recorded as a skipped assessment.
- The screen uses distinct scans within 60 s, deconvolved EI cosine at least 0.90 and base ions within 1 nominal mass unit. An evaluable shallow valley (ratio at least 0.80), a gap at most one local half-height width, at least two shared ions and compatible ion profiles flag a pair for review. The profile comparison uses the two marked scans plus two scans on each side, after local background subtraction. An ion with relative abundance at least 10% in either spectrum and adequate signal must have shape cosine at least 0.97 and maximum normalized deviation at most 0.25. The 8% conflict list and falling-segment indicator provide additional context. These are exploratory screening settings. Wide or overlapping peaks can also meet them.
- Stage 2 provisionally groups reviewed names and evaluates isomer competition against the original ion traces. Explicit peak decisions override this grouping path.

### Optional review of split features

After Stage 1, run this from the project root with the alignment directory and a separate review directory. Replace the two paths with the locations for the current run.

```bash
Rscript scripts/pygcms_method_pipeline/lib/01_preprocessing/07_local_rescue.R \
  "/path/to/work_files/04_alignment" "/path/to/split_review"
```

Keep the Stage 1 block folders, deconvolved peak exports and within-group RT audits. The module checks shared landmarks before and after each candidate in measured time. At least three independent landmark families and two supporting samples per source peak are required. Support must exceed half of the assessable comparisons for that peak. Sample overlap, competing assignments and elution-order conflicts can veto a proposal. Inspect `block_status.csv`, `candidate_audit.csv`, `neighbor_evidence.csv` and `proposals.csv`. Times and residuals in the evidence table are seconds. Review the actual chromatograms before changing assignments.

The command writes a separate `scenario_area_only.csv` to illustrate the combined effect of the proposals. It preserves the original Stage 1 outputs. The scenario has no updated feature metadata, RI or annotations and must stay separate from downstream analysis. Spectrally similar compounds with indistinguishable relative retention and no co-occurrence can remain ambiguous.

### 2. Compound annotation and manual review

```bash
bash scripts/pygcms_method_pipeline/02_compound_annotation_and_review.sh
```

This stage searches both spectral libraries, combines spectral and RI evidence, and prepares the annotation review table.

**Homologous series (Fig. S2).** Verify proposed series assignments against Supplementary Methods S4 during review. For *n*-alkanes and alkenes, the measured RI must be within 20 units of 100 × the carbon number.

| Assignment | Required ions among the five most intense (m/z) | Additional checks |
|---|---|---|
| Cₙ *n*-alkane | 57, 71, 85 | Base peak at m/z 57 |
| Cₙ alkene | 55, 69, 83 | An alkene library hit scoring ≥850. Leave the double bond position unresolved. |
| Cₙ fatty acid | 60, 73 | A fatty acid library hit scoring ≥850 and a carbon count from its molecular formula |

**Two review flags in Stage 2.** The first pass checks all retained features, including prefilled rows. Inspect both columns in `annotation_review_CHECK.csv` before saving `annotation_review.csv`. The flags supplement the existing evidence and leave the proposed identities unchanged.

- `Isomer_Competition` lists distinct library candidates of the same molecular formula with different InChIKey connectivity blocks. Each must rank in the top five of its library, score at least 950 and have a supported RI with absolute ΔRI ≤20. A flag alone cannot separate peaks or identify a positional isomer.
- `SOM_Alternative_Candidate` lists a supplementary candidate from the curated workbook’s `Pipeline_ion_library` sheet. The two most intense experimental ions must match a single entry. All recorded diagnostic ions must occur among the five most intense experimental ions and the base peak must agree when specified. Candidates already present among the top five hits per library are omitted. Review suggestions even for automatically annotated features. A workbook without the ion sheet produces a warning.

**After manual review.** With the default workflow, the second pass provisionally groups identical reviewed names within a 60 s total RT span and screens every entry, including single-feature entries. For competing structures, it examines both leading ion traces at the original component positions (±4 scans). Both maxima must fall within two scans of the position and of each other. At one common intervening scan both traces must fall to ≤80% of the smaller respective peak maximum. The full pattern must recur in at least `max(2, FOUNDIN_MIN)` samples (2 and 3 for the two manuscript cases). Interpeak intervals may vary by at most eight scans. Incomplete patterns require an unambiguous assignment after local RT correction.

Separate peaks receive numbered suffixes in elution order. The pipeline reassigns component areas without reintegration and verifies every sample total. Ambiguous patterns retain one entry. Review `isomer_competition.csv`, `isomer_eic_pairs.csv`, `isomer_decisions.csv`, `isomer_positions.csv` and `isomer_source_members.csv`. Use the original CDFs and Stage 01 component records. Explicit peak decisions use their own review path.

When a resolved synonym misses the reference table, Stage 02 retains the original hit only if the full InChIKey and molecular formula agree. For repeated name keys in the versioned reference table, it prefers a profile with a base peak and an additional ion, then a base peak, then more cited papers and finally the lowest compound ID. It uses one intact profile, independent of the observed peak. To compare a previous run, recompute from the saved Top20 hits in a separate run directory and keep the original manual decisions.

Open `pygcms_method_outputs/example/main_outputs/annotation_review_CHECK.csv` (replace `example` with your dataset ID). Review the candidate names, spectral scores, RI evidence, and diagnostic ions. Fill or correct `Final_Identification`; use `Unidentified` where no identity can be assigned, and record comments in `Review_Notes`. Keep all feature rows, IDs, and column names, including the automatically filled assignments.

When changing `Final_Identification`, also update `Formula` to the reviewed identity, or clear it if uncertain. The script does not infer a new formula from the edited name. Spectral scores, reference RI, and diagnostic evidence remain records of the original candidate assessment.

Save the completed table as **`annotation_review.csv`** in the same folder, then run Stage 2 again to finalize the reviewed identities and run the isomer EIC checks.

```bash
bash scripts/pygcms_method_pipeline/02_compound_annotation_and_review.sh
```

### Optional review of nearby peaks

This optional route applies when explicit `POST_REVIEW_DECISIONS` are supplied. Stage 2 screens names conservatively. Case and whitespace are standardized. An explicit list of alternatives separated by a vertical bar is compared as a set. Greek characters, signs, locants and punctuation are retained. Names, co-occurrence, and the RT window only generate candidates. No decisions from other datasets are loaded automatically.

`peak_review_evidence.csv` gives an assessment for each shared sample. NumPy and SciPy are used for raw EIC assessment. Without the reader, original CDF or verified member trace, the assessment remains unavailable. The sample and the feature must map uniquely through the original alignment. Aggregate areas alone never establish membership.

- `separate_signals` requires non-overlapping fitted profiles and a common interior scan below half of the lower marked intensity on **both** selected ions. This conservative screen protects independent peaks. One such observation blocks whole-pair consolidation.
- `overlap_review` denotes intersecting fitted profiles at identical or adjacent scans. Fit scores describe agreement with the raw ions over the union of profile scans. `better_fit_GF` is set only when both traces favor the same component. It cannot establish duplicate area or chemical identity.
- `review` denotes unresolved separation. `alignment_review` denotes disjoint sample membership and requires independent evidence before stitching. `unavailable` records a missing or ambiguous link. Inspect these entries before making a decision.

The screen chooses two nominal ions by ranking the smaller relative intensity across the two spectra. Raw intensity is summed by integer mass without baseline subtraction or smoothing. The joint valley ratio minimizes the larger of the two valley-to-endpoint ratios across interior scans. Profile overlap is the summed pointwise minimum of the fitted curves divided by the smaller fitted area. This evidence is separate from the pre-filter Stage 1 audit. Ion selectivity and the checklist require review for the intended sample matrix. No decision is inferred from a fit score or a small RT difference.

After finalizing the annotation table, copy `main_outputs/peak_review_template.csv` to a separate decisions file. This is a second review of peak membership. Preserve the first seven columns exactly, including sample identifiers and the input fingerprint. Inspect the raw ion traces and fitted component profiles. Record the evidence and choose one action per pair.

- `keep` preserves distinct peaks. `review` leaves unresolved cases separate.
- `stitch` joins a verified alignment split across disjoint samples. The source area passes through unchanged.
- `deduplicate` requires an explicit `retain_GF` for every shared sample. Choose the source that captures the verified signal. The choice may differ by sample. Samples with only one source keep that source. A similar RT, a shared name or a single broad peak alone cannot establish duplicate quantification.

Set `POST_REVIEW_DECISIONS` to the decisions file when rerunning Stage 2 with the reviewed annotation table. Supply it on subsequent finalizations to apply the same choices. Omitted pairs stay separate. Rerun the review if the input fingerprint changes. A feature can be included in only one merge per run. Inspect `peak_review_applied.csv`, `peak_area_audit.csv` and `final_compound_membership.csv` before downstream processing. Membership and the original feature matrix preserve pre-review areas. Use `final_compound_area_matrix.csv` for reviewed quantification. Rebuild downstream outputs after any change to compound IDs.

### 3. Retrieve SMILES

```bash
bash scripts/pygcms_method_pipeline/03_retrieve_smiles.sh
```

This stage retrieves SMILES for the reviewed compound names from the local libraries and PubChem.

Local lookup prioritizes InChIKey matches over name matches. Within each lookup type, it checks MoNA before the configured NIST files, then queries PubChem if no local match is found.

### 4. Chemical classification

Check the SMILES table before classification. When an annotation covers several possible isomers, a homologous series or a chemical family, leave the unique structure unassigned. Stage 4 reads `work_files/08_smiles/final_compounds_with_smiles.csv` in the dataset directory.

```bash
bash scripts/pygcms_method_pipeline/04_chemical_classification.sh
```

The [classification rules](scripts/pygcms_method_pipeline/lib/04_classification/classification.R) use an ordered set of structural tests and predefined name-based rules for broader annotations. The six broad classes are lignin-derived products, phenolic compounds, N-containing compounds, carbohydrates, aliphatic products and other aromatic products. The workflow keeps “Others” and “Unidentified” separate.

For example, a phenolic hydroxyl group alone does not establish a lignin-derived assignment. The rules check for lignin-related motifs before assigning the phenolic category. Within the aliphatic class, the short- and long-chain alkane groups cover C₇–C₂₂ and C₂₃–C₃₃, respectively. See Table S2 and Fig. S3 for the full hierarchy.

## Outputs

Results are saved under `pygcms_method_outputs/<DATASET_ID>/main_outputs/`. Intermediate files are stored in the adjacent `work_files/` folder.

In the annotation and review tables, `corrected_RT_min` or `RT_min` reports the internal-standard-corrected RT used to calculate the measured RI.

| Output | Contents |
|---|---|
| `features_for_annotation.csv`, `feature_area_matrix.csv` | Aligned features and sample peak areas retained for annotation |
| `tail_review_candidates.csv` | Peak pairs flagged for inspection before sample-occurrence filtering |
| `annotation_review_CHECK.csv` | First-pass annotations with `SOM_Alternative_Candidate` and `Isomer_Competition` flags |
| `annotation_evidence_full.csv` | Candidate evidence for manual review |
| `isomer_competition.csv`, `isomer_eic_pairs.csv`, `isomer_decisions.csv` | Competing candidates, two-ion EIC checks and decisions from the default second pass |
| `isomer_positions.csv`, `isomer_source_members.csv` | Peak positions and original component membership for tracing area assignments |
| `final_compound_membership.csv` | Links from final compounds to reviewed features |
| `final_compounds.csv`, `final_compound_area_matrix.csv` | Final identities and compound peak areas after review and merging |
| `final_compounds_with_smiles.csv` | Final compound identities with retrieved SMILES |
| `classified_area_table.csv` | Compound identities, structural categories, and sample peak areas for downstream analysis |

## Tests

Run the [test scripts](scripts/pygcms_method_pipeline/tests) from the repository root. They use synthetic examples to check retention time correction, peak review, alternative candidate screening, isomer separation and conservation of peak areas.

```bash
tests=scripts/pygcms_method_pipeline/tests
"${PYTHON_BIN:-python3}" -m unittest discover -s "$tests" -p 'test_*.py'
for test in "$tests"/test_*.R
do
  Rscript --vanilla "$test"
done
```
