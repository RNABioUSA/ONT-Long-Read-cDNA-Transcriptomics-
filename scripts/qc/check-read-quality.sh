# scripts/Read_QualityCheck_after_triming_with_Pychopper.sh
#!/usr/bin/env bash
# Why: Avoids NanoPlot legacy path that triggers 'stat_func' crash on modern seaborn/matplotlib.

set -euo pipefail

FASTQ="/bigdrive/Troy/Davis/barcode03/pychopped/barcode03.pychopper.fastq"
OUTROOT="/bigdrive/Troy/Davis_Quality_Check"
STATDIR="${OUTROOT}/NanoStat_barcode03"
PLOTDIR="${STATDIR}/NanoPlot_barcode03"

mkdir -p "${PLOTDIR}"

# 1) NanoStat
NanoStat \
  --fastq "${FASTQ}" \
  --outdir "${STATDIR}" \
  --name barcode01_nanostat \
  --threads 24

# 2) NanoPlot (modern path; no --legacy)
NanoPlot \
  --fastq "${FASTQ}" \
  --outdir "${PLOTDIR}" \
  --threads 24

# ---- Optional: if you *must* keep "legacy hex", run it in a pinned env (example) ----
# conda create -n nanoplot-legacy -c conda-forge -c bioconda python=3.10 nanoplot=1.46.1 seaborn=0.11.2 "matplotlib<3.6" -y
# conda activate nanoplot-legacy
# NanoPlot --fastq "${FASTQ}" --outdir "${PLOTDIR}" --legacy hex --threads 24

# ---- Or update NanoPlot and stay on modern plots (recommended) ----
# conda install -n Nanoplot -c bioconda nanoplot -y
