# Manuscript code provenance

Figure numbering below follows the November 18, 2026 manuscript and figure review copies held separately from this repository. The Git snapshots document the code reviewed by the authors. The commit used to produce the final figures remains unconfirmed.

| Git snapshot | Evidence |
| --- | --- |
| [`4b684ba`](https://github.com/RNABioUSA/ONT-Long-Read-cDNA-Transcriptomics-/tree/4b684ba1054cb846d358bb705d7a9359a9c994d1) | All 11 files in the code ZIP supplied for coauthor review match the corresponding Git blobs. |
| [`57ed883`](https://github.com/RNABioUSA/ONT-Long-Read-cDNA-Transcriptomics-/tree/57ed88314bc941fe9bf44b66a212af6d2a2fbbb3) | Base of this review package. The segment analysis script corrects segment labels and changes its output directory name relative to the ZIP. The other ten files match the ZIP. |
| [`8406df3`](https://github.com/RNABioUSA/ONT-Long-Read-cDNA-Transcriptomics-/commit/8406df3) | Ten exact file renames from the review base. Software logic, options, in-script references, and historical outputs were left intact. |

Keep the reviewed ZIP and the pre-reorganization Git snapshots available for comparison. A submission tag requires evidence that links a specific snapshot to the uploaded manuscript assets. No analysis was executed for this review package.

## Original filenames

| At the manuscript review base | In the reorganized repository |
| --- | --- |
| `Download_genome_and_annotation.sh` | [`scripts/prep/download-genome-and-annotation.sh`](../scripts/prep/download-genome-and-annotation.sh) |
| `Create_gtf_from_downloaded_annotation.py` | [`scripts/prep/create-gtf-from-genbank.py`](../scripts/prep/create-gtf-from-genbank.py) |
| `Combine_two_genome_fasta_and_annotation.sh` | [`scripts/prep/combine-reference-fasta-and-annotation.sh`](../scripts/prep/combine-reference-fasta-and-annotation.sh) |
| `pychopper1.sh` | [`scripts/prep/trim-cdna-reads.sh`](../scripts/prep/trim-cdna-reads.sh) |
| `Read_QualityCheck.sh` | [`scripts/qc/check-read-quality.sh`](../scripts/qc/check-read-quality.sh) |
| `Isoquant_reads_quantification.sh` | [`scripts/analysis/quantify-reads-with-isoquant.sh`](../scripts/analysis/quantify-reads-with-isoquant.sh) |
| `Host_Differential_Gene_Expression.R` | [`scripts/analysis/host-differential-gene-expression.R`](../scripts/analysis/host-differential-gene-expression.R) |
| `Rat_IAV_counts_and_summary.sh` | [`scripts/analysis/summarize-alignments.sh`](../scripts/analysis/summarize-alignments.sh) |
| `IAV Segment-Level Differential Abundance Analysis.R` | [`scripts/analysis/segment-differential-abundance.R`](../scripts/analysis/segment-differential-abundance.R) |
| `IAV_PR8_for_quantifying_IAV_transcripts.gtf` | [`resources/legacy/iav-pr8-historical.gtf`](../resources/legacy/iav-pr8-historical.gtf) |

## Figure and table sources

The workflow stages below identify where to look for supporting results. A figure is traceable only when the saved table, plot inputs, and relevant settings can be matched to its final asset.

| Manuscript item | Relevant code or output | What is needed to complete the trace |
| --- | --- | --- |
| Figure 3A–C | Alignment summaries, abundance tables, and the segment analysis script | Exact count tables and plotting inputs for all panels. Establish which code revision and segment labels fed each figure. The summary code uses a segment counting rule that differs from the primary-alignment description in the draft. Figure 3C also requires the separate ANOVA output described in Methods. |
| Figure 4A–B | Host DESeq2 comparisons for each wild-type time point versus mock | Exact DE tables, tally settings, and SRplot inputs. The script uses adjusted P < 0.10 for its significant tables while the draft gives a nominal P and fold-change rule for its plotted volcano panels. |
| Figure 5A–B | Host normalized expression and contrast outputs | Exact expression matrix, curated gene sets, row scaling and aggregation order for the heatmap, and transformation for the line plots. |
| Figure 6A | Host mock tau-knockout versus wild-type DE comparison | Exact DE table, selected fold-change column, and SRplot threshold settings. |
| Figure 6B–D and Tables S1–S3 | External SRplot KEGG, GO Biological Process, and GO Cellular Component outputs | Submitted gene lists, tested universes, complete output tables, and display settings. The Methods and supplementary tables give different background sizes. |
| Figure 7A–E | Baseline host contrast and the five time-point contrast tables | Gene-ID joins, lists of mutually significant genes, unrounded fold changes, correlations, and display-only clipping settings. |
| Figure 7F | Normalized host expression across conditions | Exact expression matrix, selected genes, replicate aggregation, and row scaling. |
| Figure S1 | Archived alignment and figure source assets | Saved panels and source output or session records for each subpanel. |

Use the same recovered input and output snapshots when comparing revisions. The configuration, read-merging provenance, sample inclusion, references, normalized matrices and final figure assets are needed to establish the historical workflow end to end.
