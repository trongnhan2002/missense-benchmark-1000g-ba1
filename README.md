# missense-benchmark-1000g-ba1

**Evaluation of Concordance and False-Positive Rates of AlphaMissense, ESM1b, and REVEL on Common Benign Missense Variants Across Five Human Populations**

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25650943.svg)](https://doi.org/10.5281/zenodo.25650943)
[![License: MIT](https://img.shields.io/badge/License-MIT-blue.svg)](LICENSE)
[![Reference Genome: GRCh38](https://img.shields.io/badge/Genome-GRCh38%2Fhg38-brightgreen.svg)](#reference-datasets--direct-download-links)
[![ClinVar Snapshot](https://img.shields.io/badge/ClinVar-2026--12--21-orange.svg)](environment/tools_versions.txt)

---

## 1. Study Overview

This repository provides the complete reproducible bioinformatics pipeline, standalone scripts, standardized source data tables, and English publication figures accompanying our study evaluating three widely adopted missense variant pathogenicity predictors—**AlphaMissense v1.0**, **ESM1b v1.0**, and **REVEL v1.3**—on ClinVar-independent common benign missense variants (**ACMG/AMP BA1 criterion: allele frequency > 5%**) across **five non-overlapping human ancestry superpopulations** from the **1000 Genomes Project 30x High-Coverage WGS (NYGC, GRCh38)** cohort (*n* = 2,504 unrelated individuals: `AFR` = 661, `AMR` = 347, `EAS` = 504 [incorporating 99 KHV], `EUR` = 503, `SAS` = 489; 698 related individuals excluded).

### Key Benchmark Summary (Frozen Dataset: 2026-12-25)

| Metric | Value |
|---|---|
| Raw 1000G 30x GRCh38 variants (22 autosomes + chrX) | **128,534,756** |
| Coding-sequence SNVs (`2,504` unrelated samples, `PASS`, ±2 bp padded CDS, `AC_ALL ≥ 1`) | **1,181,873** |
| Unique canonical missense variants (`MANE Select` priority: **71.86%**) | **630,351** across **18,326** genes |
| Complete-Case set (scored by all 3 AI models) | **594,437** (**94.30%**) |
| Model coverage on unique missense variants | AlphaMissense **100.00%** \| ESM1b **99.51%** \| REVEL **94.43%** |
| Common benign **BA1** (`AF > 5%`) union across 5 superpopulations | **33,363** unique variants (**30,790** Complete-Case; **102,812** superpopulation rows) |
| BA1 variants absent from ClinVar (`fileDate=2026-12-21`) | **65.24%** (65.76% in AFR to 68.87% in EUR/SAS) |
| Default BA1 Complete-Case FPR range across 5 superpopulations | **ESM1b**: 11.16%–11.63% \| **AlphaMissense**: 2.11%–2.47% \| **REVEL ≥ 0.50**: 1.47%–1.55% \| **REVEL ≥ 0.75**: 0.21%–0.27% |
| Mean FPR reduction under ClinGen SVI `PP3` thresholds (vs. Default) | `PP3_Supporting+ (+1 pt)`: **60.9%–82.9%** \| `PP3_Moderate+ (+2 pts)`: **86.1%–94.2%** \| `+3 pts`: **95.3%–98.3%** \| `PP3_Strong (+4 pts)`: **98.1%–98.9%** |
| Primary Fisher exact tests across 5 superpopulations vs. EUR (48 Default + 80 ClinGen SVI) | **0 / 128** significant at BH-FDR < 0.05 |
| Genome-wide discordant variants (Complete-Case) | **169,253** (**28.47%**; Fleiss' $\kappa$ = **0.3540**) |
| BA1 discordant variants (Complete-Case, union of 5 superpopulations) | **4,325** (**74.22%** [3,210] ESM1b-only false positives) |
| BA1 unanimous false positives (all 3 models predict pathogenic) | **176** |

---

## 2. Repository Structure

```text
missense-benchmark-1000g-ba1/
├── README.md                                              # Full reproducibility guide, dataset links & file map
├── LICENSE                                                # MIT License (code); CC BY 4.0 applies to source data & figures
├── CITATION.cff                                           # FORCE11-compliant software & manuscript citation metadata
├── environment/
│   ├── requirements.txt                                   # Pinned core Python libraries (Python >=3.12; executed on 3.13.18)
│   └── tools_versions.txt                                 # Locked CLI versions (BCFtools/HTSlib 1.25, BEDTools v2.31.1) & DB dates
├── notebooks/                                             # Clean standalone Google Colab / Jupyter notebooks (outputs stripped)
│   ├── Step1_HTTPS_Streaming_CDS_1000G.ipynb
│   ├── Step2_Missense_MANE_Select_Deduplication.ipynb
│   ├── Step3_Integrate_AM_ESM1b_REVEL_ClinVar.ipynb
│   ├── Step4_Missingness_Audit_and_BA1_Set.ipynb
│   ├── Step5_FPR_Fisher_Concordance_UpSet.ipynb
│   └── Step6_Generate_Figures_300dpi.ipynb
├── scripts/                                               # Lightweight standalone shell & Python scripts for rapid review
│   ├── download_references.sh                             # curl/aria2c script for 1000G metadata, GENCODE v47, MANE v1.4, ClinVar & AI scores
│   └── plot_figures_en_300dpi.py                          # Reproduces English Figure 1 & Figure 2 (300/600 DPI) from source_data/
├── source_data/                                           # Standardized CSV source tables & consolidated Excel workbook
│   ├── Table2_Variant_Distribution_BA1.csv
│   ├── Table3_FPR_Default_and_ClinGenSVI.csv
│   ├── Table3b_Fisher_Exact_OR_95CI_BHFDR_All128Tests.csv
│   ├── Table4_Concordance_Spearman_Cohen_Fleiss.csv
│   ├── Table5_UpSet_6_Discordant_Patterns.csv
│   ├── Top1000_Discordant_BA1_Variants.csv                # Includes ENST, MANE v1.4 RefSeq, ClinVar rsID/CLNHGVS, HGVSp, AI scores & 5-pop AFs
│   ├── AF_5Bands_Distribution_5Ancestries.csv             # Underlying data for Figure 1B
│   └── Source_Data_Complete.xlsx                          # 11-sheet consolidated English workbook (< 250 KB; includes Sensitivity S5 & Audit S1)
└── figures/                                               # Pre-rendered 300 DPI English publication previews
    ├── Figure1_English_300dpi.png
    └── Figure2_English_300dpi.png
```

### Source Data to Manuscript Cross-Reference

| File in `source_data/` | Manuscript Reference | Contents |
|---|---|---|
| `Table2_Variant_Distribution_BA1.csv` | Manuscript Table 2, Figure 1C & Supplementary Table S3 | Missense variant counts across 5 AF bands and BA1 characteristics (ALL + 5 ancestry groups) |
| `Table3_FPR_Default_and_ClinGenSVI.csv` | Manuscript Table 3 & Supplementary Table S4a | BA1 FPR (%) across 5 ancestry groups under Default and ClinGen SVI `PP3` cutoffs |
| `Table3b_Fisher_Exact_OR_95CI_BHFDR_All128Tests.csv` | Manuscript Table 3 & Supplementary Table S4b | All 128 primary two-sided Fisher exact tests (48 Default + 80 ClinGen SVI; Ref = EUR) with Crude OR, 95% CI, *P*, BH-FDR |
| `Table4_Concordance_Spearman_Cohen_Fleiss.csv` | Manuscript Table 5, Figure 2B/2C & Supplementary Table S6 | Multi-model Fleiss' $\kappa$ and pairwise Spearman $\rho$ & Cohen's $\kappa$ across all coding missense and BA1 sets |
| `Table5_UpSet_6_Discordant_Patterns.csv` | Manuscript Table 6, Figure 2A & Supplementary Table S7 | Six discordant conflict patterns plus unanimous all-3-model false-positive UpSet intersection (`n = 176`) |
| `Top1000_Discordant_BA1_Variants.csv` | Supplementary Table S8 | Top 1,000 discordant BA1 variants ranked by `AF_MAX_5SUPER`, enriched with MANE v1.4 `RefSeq_nuc`/`RefSeq_prot` and ClinVar `rsID`/`CLNHGVS` |
| `AF_5Bands_Distribution_5Ancestries.csv` | Figure 1B & Supplementary Table S2 | Exact variant counts and percentages across 5 allele-frequency bands in AFR, AMR, EAS, EUR, and SAS |
| `Source_Data_Complete.xlsx` | Supplementary Dataset S9 (All Main & Supplementary Tables) | Consolidated 11-sheet English workbook including **Manuscript Table 4** (Disjoint Target-Only vs. EUR-Only sensitivity analysis, `Sensitivity_Analysis_S5`) and Step 4 Missingness Bias Audit (`Missingness_Bias_Audit_S1`) |

---

## 3. Environment Setup

### Option A: Fast Figure Reproduction Only (< 5 seconds, no large downloads)

```bash
python -m venv .venv
source .venv/bin/activate   # Windows PowerShell: .\.venv\Scripts\Activate.ps1
pip install -r environment/requirements.txt

# Reproduce English 300 DPI PNG figures directly from source_data/
python scripts/plot_figures_en_300dpi.py

# Optional: export 600 DPI publication-ready PNG, PDF, and SVG figures
python scripts/plot_figures_en_300dpi.py --dpi 600 --formats png pdf svg
```

### Option B: Full End-to-End 6-Step Pipeline Reproduction (Linux / Google Colab Pro)

1. **Install Bioinformatics CLI Tools** (via `micromamba` or `conda`, matching `environment/tools_versions.txt`):
   ```bash
   micromamba create -y -n bioinfo -c conda-forge -c bioconda \
     bcftools=1.25 htslib=1.25 bedtools=2.31.1 aria2=1.37.0
   micromamba activate bioinfo
   ```
2. **Install Python Dependencies**:
   ```bash
   pip install -r environment/requirements.txt
   ```
3. **Configure Working Directory**:
   Each notebook uses a portable `BENCHMARK_BASE_DIR` environment variable (default `./pipeline_work`). No personal Google Drive paths are hardcoded. If executing on Google Colab with Drive persistence, set `USE_GOOGLE_DRIVE = True` in Cell 1 of each notebook.
   ```bash
   export BENCHMARK_BASE_DIR="$(pwd)/pipeline_work"
   ```

---

## 4. Reference Datasets & Direct Download Links

All public reference files can be fetched automatically via `scripts/download_references.sh`:

```bash
# Download lightweight metadata, GENCODE v47, MANE v1.4, and ClinVar GRCh38
bash scripts/download_references.sh --out-dir ./pipeline_work/References

# Download everything (including GRCh38 FASTA ~3.1 GB, AlphaMissense, REVEL, ESM1b & 1000G URL manifest)
bash scripts/download_references.sh --out-dir ./pipeline_work/References --all
```

| Dataset | Version / Snapshot | Primary Source URL |
|---|---|---|
| **1000 Genomes 30x WGS (NYGC)** | `20201028_3202_raw_GT_with_annot` (GRCh38, chr1–22 + chrX) | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot/` |
| **1000G Pedigree Metadata** | `20130606_g1k_3202_samples_ped_population.txt` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt` |
| **1000G Unrelated 2,504 Panel** | `integrated_call_samples_v3.20130502.ALL.panel` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel` |
| **GRCh38 Reference Genome** | `GRCh38_full_analysis_set_plus_decoy_hla.fa` | `https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa` |
| **GENCODE Annotation** | Human Release 47 (`gencode.v47.annotation.gtf.gz`) | `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz` |
| **NCBI MANE Summary** | GRCh38 Release 1.4 (`MANE.GRCh38.v1.4.summary.txt.gz`) | `https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4.summary.txt.gz` |
| **AlphaMissense** | v1.0 GRCh38 (`AlphaMissense_hg38.tsv.gz`, Zenodo `8208688`) | `https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz` |
| **ESM1b** | v1.0 (`ALL_hum_isoforms_ESM1b_LLR.zip`, Brandes et al. 2023) | `https://huggingface.co/spaces/ntranoslab/esm_variants/resolve/main/ALL_hum_isoforms_ESM1b_LLR.zip` |
| **REVEL** | v1.3 GRCh38 (`revel-v1.3_all_chromosomes.zip`, Zenodo `7072866`) | `https://zenodo.org/records/7072866/files/revel-v1.3_all_chromosomes.zip?download=1` |
| **ClinVar** | GRCh38 VCF (`##fileDate=2026-12-21`) | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz` (weekly archives: `archive_2.0/`) |

---

## 5. Step-by-Step Reproducibility Guide (Notebooks 1–6)

Execute the six cleaned notebooks in `notebooks/` sequentially:

1. **`notebooks/Step1_HTTPS_Streaming_CDS_1000G.ipynb`** *(Original Cells 1–9)*
   - Filters `3,202` NYGC samples down to `2,504` unrelated individuals mapped to 5 non-overlapping superpopulations (`AFR`, `AMR`, `EAS`, `EUR`, `SAS`).
   - Builds `CDS_GRCh38_pad2bp.bed` from GENCODE v47 and streams all 23 chromosomes directly over HTTPS via `bcftools` (`-R`, multiallelic split `-m -any`, left-normalization `-f`, SNV filtering, `+fill-tags` per-superpopulation `AF/AC/AN`, genotype drop `-G`), including chrX PAR vs. non-PAR `AN_ALL` ploidy QC.
   - Output: `Step1_Outputs/step1_cds_af_merged.parquet` (`1,181,873` coding-sequence SNVs with `AC_ALL ≥ 1`).

2. **`notebooks/Step2_Missense_MANE_Select_Deduplication.ipynb`** *(Original Cells 10–16)*
   - Intersects CDS SNVs with GRCh38 missense catalog using out-of-core DuckDB and performs strictly **score-agnostic** canonical transcript deduplication (`MANE Select` > `MANE Plus Clinical` > `Ensembl Canonical` > AlphaMissense canonical).
   - Output: `Step2_Outputs/step2_missense_MANE_catalog.parquet` (`630,351` unique missense variants; `71.86%` MANE Select).

3. **`notebooks/Step3_Integrate_AM_ESM1b_REVEL_ClinVar.ipynb`** *(Original Cells 17–23)*
   - Integrates `AlphaMissense v1.0`, `REVEL v1.3` (score-agnostic tie-breaking by `Exact_ENST` → exact `AA_REF/AA_ALT` → lexicographic transcript ID), `ESM1b v1.0` (parallel in-ZIP extraction with strict wild-type `AA_REF` check, rejecting `545` mismatches), and `ClinVar GRCh38` (multiallelic-aware minimal-allele normalization with 0–4 review stars).
   - Output: `Step3_Outputs/step3_missense_scored_master.parquet` (`594,437` Complete-Case variants).

4. **`notebooks/Step4_Missingness_Audit_and_BA1_Set.ipynb`** *(Original Cells 24–29)*
   - Audits score missingness across 5 superpopulations (global Chi-square & pairwise Fisher vs. EUR with BH-FDR), stratifies variants into 5 allele-frequency bands, and defines the ClinVar-independent `BA1` (`AF > 5%`) and `Complete-Case` cohorts.
   - Outputs: `Step4_Outputs/step4_5superpop_complete_case.parquet` and `Step4_Outputs/step4_5superpop_BA1.parquet` (`33,363` unique BA1 variants).

5. **`notebooks/Step5_FPR_Fisher_Concordance_UpSet.ipynb`** *(Original Cells 30–36)*
   - Evaluates BA1 FPR under Default (`AM ≥ 0.564`, `ESM1b ≤ -7.5`, `REVEL ≥ 0.50 / ≥ 0.75`) and ClinGen SVI `PP3` thresholds (Pejaver et al. 2022; Bergquist et al. 2025), executes all 128 primary Fisher exact tests (Ref = EUR, BH-FDR), calculates Spearman $\rho$, Cohen's $\kappa$, Fleiss' $\kappa$, decomposes 6 binary conflict patterns, and runs sensitivity analyses (excluding ClinVar P/LP BA1 exceptions & disjoint Target-Only vs. EUR-Only tests).
   - Outputs: `Excel_Reports/Step5_FPR_and_Concordance_5Superpop.xlsx` and `Step5_Outputs/step5_5superpop_discordant_variants.parquet`.

6. **`notebooks/Step6_Generate_Figures_300dpi.ipynb`** *(Original Cells 37–43)*
   - Renders Figure 1 and Figure 2 (configurable `FIGURE_DPI=300` or `600`), exports `Step6_Data_Figures_SourceData.xlsx`, packages SHA-256 checksums, consolidates the Master Final Report, and optionally converts vector PDFs to LZW-compressed TIFFs.

---

## 6. Classification Cutoffs Used

| Model | Score Polarity | Default Pathogenic Cutoff | ClinGen SVI `PP3` Calibrated Cutoffs |
|---|---|---|---|
| **AlphaMissense v1.0** | Higher = more pathogenic | $\ge 0.564$ | Supporting (+1 pt) $\ge 0.792$ \| Moderate (+2 pts) $\ge 0.906$ \| +3 pts $\ge 0.972$ \| Strong (+4 pts) $\ge 0.990$ |
| **ESM1b v1.0** | More negative = more pathogenic | $\le -7.5$ | Supporting (+1 pt) $\le -10.7$ \| Moderate (+2 pts) $\le -12.2$ \| +3 pts $\le -14.0$ |
| **REVEL v1.3** | Higher = more pathogenic | $\ge 0.50$ (Standard) / $\ge 0.75$ (High-Spec.) | Supporting (+1 pt) $\ge 0.644$ \| Moderate (+2 pts) $\ge 0.773$ \| Strong (+4 pts) $\ge 0.932$ |

---

## 7. Authors, Licensing & Citation

### Authors & Affiliations
- **NHAN TRAN TRONG LE**¹\* (Corresponding Author; Email: `lttnhan.ths.xnyh25@ump.edu.vn`; ORCID: [0009-0009-2448-2896](https://orcid.org/0009-0009-2448-2896)), **DONG THI THANH DO**¹, **HUYNH LY NHU NGUYEN**¹, **VINH PHU DO**², **DUC KIEN NGO**¹˒³
  1. University of Medicine and Pharmacy at Ho Chi Minh City, Ho Chi Minh City, Vietnam
  2. Nguyen Tat Thanh University, Ho Chi Minh City, Vietnam
  3. Thong Nhat Hospital, Ho Chi Minh City, Vietnam

### Licensing & Citation
- **Source Code (`notebooks/`, `scripts/`, `environment/`):** Released under the [MIT License](LICENSE).
- **Source Data & Figures (`source_data/`, `figures/`):** Released under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) (attribution required).
- **Zenodo Archive (Permanent DOI):**
  - **Version `v1.0.0` DOI:** [`10.5281/zenodo.25650943`](https://doi.org/10.5281/zenodo.25650943) (Record: [zenodo.org/records/25650943](https://zenodo.org/records/25650943))
  - **Concept DOI (all versions):** [`10.5281/zenodo.25650942`](https://doi.org/10.5281/zenodo.25650942)
- **Citation:** See [CITATION.cff](CITATION.cff) for machine-readable citation metadata (GitHub "Cite this repository" & FORCE11 compliant), or cite as:
  > Le, N. T. T., Do, D. T. T., Nguyen, H. L. N., Do, V. P., & Ngo, D. K. (2026). *missense-benchmark-1000g-ba1: Multi-ancestry concordance and false-positive rate evaluation pipeline and source data for AlphaMissense, ESM1b, and REVEL* (Version 1.0.0) [Computer software]. Zenodo. https://doi.org/10.5281/zenodo.25650943
