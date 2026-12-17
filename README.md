# Endothelial Tau Nanopore RNA-seq

This repository accompanies the Nanopore cDNA RNA-seq analysis of wild-type and tau-knockout rat pulmonary microvascular endothelial cells in the endothelial Tau manuscript. The study compares host gene expression at baseline and across infection time points, and includes a separate influenza A segment abundance analysis.

This is a review package for the historical analysis. Start with the workflow below, then see [manuscript code provenance](docs/manuscript-code-provenance.md) for the source commits, the original filenames, and the link between the archived scripts and manuscript figures.

## Data and review materials

The manuscript lists [GEO series GSE355056](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE355056). Access to the deposit was unconfirmed when this package was prepared. If the series is unavailable, request reviewer access and the accompanying files from the manuscript's lead contact. The biological sample and library metadata, raw FASTQs, exact count tables, and final plotting inputs are maintained separately from Git.

The historical host script expects `Sample1.tsv` with `files`, `names`, and `condition` columns. The segment analysis expects a separate `Sample.tsv` with sample names and conditions and a saved segment summary table. Obtain the reviewed copies, including the barcode-to-library mapping and exclusions, before interpreting sample counts or contrast labels. Technical sequencing runs are distinct from biological replicates.

## Workflow and outputs

| Stage | Historical code | Inputs and outputs for review |
| --- | --- | --- |
| Reference preparation | [Genome and annotation download](scripts/prep/download-genome-and-annotation.sh), [annotation conversion](scripts/prep/create-gtf-from-genbank.py), and [reference assembly](scripts/prep/combine-reference-fasta-and-annotation.sh) | Reference preparation examples and a [historical annotation asset](resources/legacy/iav-pr8-historical.gtf). Use the original reference files and run logs to identify the exact analytical inputs. |
| Read preparation and QC | [Pychopper](scripts/prep/trim-cdna-reads.sh) and [post-trimming QC](scripts/qc/check-read-quality.sh) | Previously merged barcode FASTQs, trimmed and oriented FASTQs, and Pychopper and NanoStat/NanoPlot reports. The historical read merge is external to this repository. |
| Alignment and quantification | [IsoQuant example](scripts/analysis/quantify-reads-with-isoquant.sh) | Trimmed reads and the selected reference and annotation. The example illustrates one barcode's IsoQuant invocation. Expected outputs include per-sample count tables and alignments. |
| Host differential expression | [Host DESeq2 analysis](scripts/analysis/host-differential-gene-expression.R) | Per-sample gene counts and `Sample1.tsv`. The script exports pairwise DE tables, normalized expression, and diagnostic plots. |
| Segment abundance | [Alignment summary](scripts/analysis/summarize-alignments.sh) and [segment DESeq2 analysis](scripts/analysis/segment-differential-abundance.R) | Saved alignment summaries and `Sample.tsv`. The R script exports normalized abundance and contrast tables. See the [Figure 3 provenance notes](docs/manuscript-code-provenance.md#figure-and-table-sources) for the unresolved links to the manuscript display and tests. |

## Software and references

The host Methods in the reviewed draft name Pychopper 2.5.0, minimap2 2.28 (r1209), IsoQuant 3.6.3, DESeq2 1.46.0, and the mRatBN7.2 rat assembly with Ensembl release 113 annotation. These are manuscript-reported versions. Establish the exact reference files, tool versions and options from the original run records before treating them as execution provenance. The scripts also depend on Bash utilities, samtools, NanoStat/NanoPlot, Python with Biopython, and the R libraries imported by each script. This repository has no validated environment lock.

The scripts retain their historical path assumptions. Review inputs, outputs, and sample membership against the original records before any future execution. The manuscript describes SRplot for volcano plots, heatmaps, and enrichment figures. The saved SRplot inputs, parameters, and projects are needed to recreate those displays.
