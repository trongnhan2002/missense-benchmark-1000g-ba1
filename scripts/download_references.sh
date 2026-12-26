#!/usr/bin/env bash
# ==============================================================================
# download_references.sh
# Download all public reference datasets required to reproduce Steps 1-3 of
# missense-benchmark-1000g-ba1 (GRCh38 / hg38).
#
# Usage:
#   bash scripts/download_references.sh [OPTIONS]
#
# Options:
#   --out-dir DIR       Destination directory (default: ./pipeline_work/References)
#   --include-fasta     Also download GRCh38 reference FASTA (~3.1 GB) + .fai
#   --include-models    Also download AlphaMissense (~610 MB), REVEL (~667 MB),
#                       and ESM1b (~1.34 GB) precomputed score archives
#   --all               Download every metadata, annotation, FASTA, and model file
#   --print-1000g-urls  Write the 23 NYGC 1000G 30x VCF/TBI HTTPS URLs to a manifest
#   -h, --help          Show this help message
#
# Note:
#   1000 Genomes 30x per-chromosome VCFs (~100+ GB total) are streamed directly
#   over HTTPS in Step 1 (`bcftools view -R CDS_GRCh38_pad2bp.bed ...`) and do
#   NOT need to be downloaded in full.
# ==============================================================================

set -euo pipefail

OUT_DIR="./pipeline_work/References"
INCLUDE_FASTA=0
INCLUDE_MODELS=0
PRINT_1000G=0

while [[ $# -gt 0 ]]; do
  case "$1" in
    --out-dir)          OUT_DIR="$2"; shift 2 ;;
    --include-fasta)    INCLUDE_FASTA=1; shift ;;
    --include-models)   INCLUDE_MODELS=1; shift ;;
    --all)              INCLUDE_FASTA=1; INCLUDE_MODELS=1; PRINT_1000G=1; shift ;;
    --print-1000g-urls) PRINT_1000G=1; shift ;;
    -h|--help)
      sed -n '2,24p' "$0" | sed 's/^# \{0,1\}//'
      exit 0
      ;;
    *)
      echo "[ERROR] Unknown option: $1" >&2
      exit 1
      ;;
  esac
done

mkdir -p "${OUT_DIR}"

download_file() {
  local dest="$1"
  shift
  local min_bytes="$1"
  shift

  if [[ -f "${dest}" && $(wc -c < "${dest}") -ge "${min_bytes}" ]]; then
    echo "[SKIP] Valid file already exists: ${dest}"
    return 0
  fi
  rm -f "${dest}"

  local dest_dir dest_name
  dest_dir="$(dirname "${dest}")"
  dest_name="$(basename "${dest}")"

  for url in "$@"; do
    echo "[INFO] Downloading: ${url}"
    if command -v aria2c >/dev/null 2>&1; then
      if aria2c -q -x 8 -s 8 --file-allocation=none --max-tries=3 --retry-wait=3 \
         -d "${dest_dir}" -o "${dest_name}" "${url}"; then
        if [[ -f "${dest}" && $(wc -c < "${dest}") -ge "${min_bytes}" ]]; then
          echo "[OK]   Saved via aria2c: ${dest}"
          return 0
        fi
      fi
      rm -f "${dest}"
    fi

    if curl -fSL --retry 3 --connect-timeout 30 "${url}" -o "${dest}"; then
      if [[ -f "${dest}" && $(wc -c < "${dest}") -ge "${min_bytes}" ]]; then
        echo "[OK]   Saved via curl: ${dest}"
        return 0
      fi
    fi
    rm -f "${dest}"
    echo "[WARN] Failed source, trying fallback (if any)..." >&2
  done

  echo "[ERROR] Unable to download ${dest}" >&2
  return 1
}

echo "=== [1/4] Downloading 1000 Genomes Sample Pedigree & Unrelated Panel ==="
download_file \
  "${OUT_DIR}/20130606_g1k_3202_samples_ped_population.txt" 50000 \
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/20130606_g1k_3202_samples_ped_population.txt"

download_file \
  "${OUT_DIR}/integrated_call_samples_v3.20130502.ALL.panel" 30000 \
  "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/release/20130502/integrated_call_samples_v3.20130502.ALL.panel"

echo "=== [2/4] Downloading GENCODE v47, MANE v1.4, and ClinVar GRCh38 ==="
download_file \
  "${OUT_DIR}/gencode.v47.annotation.gtf.gz" 10000000 \
  "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_47/gencode.v47.annotation.gtf.gz"

download_file \
  "${OUT_DIR}/MANE.GRCh38.v1.4.summary.txt.gz" 100000 \
  "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.4/MANE.GRCh38.v1.4.summary.txt.gz" \
  "https://ftp.ncbi.nlm.nih.gov/refseq/MANE/MANE_human/release_1.3/MANE.GRCh38.v1.3.summary.txt.gz"

# NOTE: The benchmark snapshot used ClinVar GRCh38 VCF fileDate=2026-12-21.
# Archived weekly snapshots are available at:
#   https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/archive_2.0/
download_file \
  "${OUT_DIR}/clinvar_GRCh38.vcf.gz" 50000000 \
  "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz"

if [[ "${INCLUDE_FASTA}" -eq 1 ]]; then
  echo "=== [3/4] Downloading GRCh38 Reference FASTA (~3.1 GB) + .fai ==="
  download_file \
    "${OUT_DIR}/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai" 1000 \
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa.fai"

  download_file \
    "${OUT_DIR}/GRCh38_full_analysis_set_plus_decoy_hla.fa" 3000000000 \
    "https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/technical/reference/GRCh38_reference_genome/GRCh38_full_analysis_set_plus_decoy_hla.fa"
else
  echo "=== [3/4] Skipping GRCh38 FASTA (pass --include-fasta or --all to download) ==="
fi

if [[ "${INCLUDE_MODELS}" -eq 1 ]]; then
  echo "=== [4/4] Downloading AlphaMissense v1.0, REVEL v1.3, and ESM1b v1.0 ==="
  download_file \
    "${OUT_DIR}/AlphaMissense_hg38.tsv.gz" 400000000 \
    "https://storage.googleapis.com/dm_alphamissense/AlphaMissense_hg38.tsv.gz" \
    "https://zenodo.org/records/8208688/files/AlphaMissense_hg38.tsv.gz?download=1"

  download_file \
    "${OUT_DIR}/revel-v1.3_all_chromosomes.zip" 500000000 \
    "https://zenodo.org/records/7072866/files/revel-v1.3_all_chromosomes.zip?download=1"

  download_file \
    "${OUT_DIR}/ALL_hum_isoforms_ESM1b_LLR.zip" 1000000000 \
    "https://huggingface.co/spaces/ntranoslab/esm_variants/resolve/main/ALL_hum_isoforms_ESM1b_LLR.zip"
else
  echo "=== [4/4] Skipping AI model archives (pass --include-models or --all to download) ==="
fi

if [[ "${PRINT_1000G}" -eq 1 ]]; then
  MANIFEST="${OUT_DIR}/1000G_30x_NYGC_23chroms_HTTPS_URLs.tsv"
  BASE_1KG="https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20201028_3202_raw_GT_with_annot"
  printf "Chromosome\tVCF_URL\tTBI_URL\n" > "${MANIFEST}"
  for i in $(seq 1 22) X; do
    CHR="chr${i}"
    FNAME="20201028_CCDG_14151_B01_GRM_WGS_2020-08-05_${CHR}.recalibrated_variants.vcf.gz"
    printf "%s\t%s/%s\t%s/%s.tbi\n" "${CHR}" "${BASE_1KG}" "${FNAME}" "${BASE_1KG}" "${FNAME}" >> "${MANIFEST}"
  done
  echo "[OK]   Wrote 1000G 30x streaming URL manifest: ${MANIFEST}"
fi

echo "[DONE] Reference download complete in: ${OUT_DIR}"
