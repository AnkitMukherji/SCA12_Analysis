# Targeted 5′ RACE long-read workflow

The numbered steps start at demultiplexed FASTQs and a barcode assignment table. Supply the matching genome and reference annotations, confirm software and study paths, and follow the dependency order below. The two scripts numbered 09 address primer location and reference boundaries. SQANTI3 needs external short-read alignments, junctions and CAGE peaks.

## Script and notebook guide

| File | Purpose |
| --- | --- |
| [`01_merge_barcodes.py`](01_merge_barcodes.py) | Groups compressed reads from barcode folders into a sample FASTQ and tabulates contributing reads. |
| [`02_detect_primer.sh`](02_detect_primer.sh) | Screens both orientations for expected primers or overhangs and writes primer-screening outputs. |
| [`03_primer_matches.sh`](03_primer_matches.sh) | Checks for primer matches with Cutadapt to assess the expected primer sequence in the data. |
| [`04_trim_5race_primers.sh`](04_trim_5race_primers.sh) | Trims the universal primer and cloning overhang and writes trimmed FASTQs and per-run logs. |
| [`05_run_alignment.sh`](05_run_alignment.sh) | Aligns trimmed long reads with minimap2 and writes BAM and alignment QC summaries. |
| [`06_assess_alignment.sh`](06_assess_alignment.sh) | Extracts locus alignments, summarizes eligible primary reads and exports corresponding FASTQ reads. |
| [`07_pool_alignments.sh`](07_pool_alignments.sh) | Merges locus BAMs, indexes the pooled BAM and checks its integrity. |
| [`08_long_read_junctions.sh`](08_long_read_junctions.sh) | Extracts supported introns from the pooled BAM with intron-prospector. |
| [`09_blast_gsp.sh`](09_blast_gsp.sh) | Uses BLAST on the chr5 genome sequence to locate the gene-specific primer. |
| [`09_cap_gtf.py`](09_cap_gtf.py) | Clips target reference transcript boundaries for primer-aware comparison and records the adjustments. |
| [`10_flair_transcriptome.sh`](10_flair_transcriptome.sh) | Merges short-read STAR junction evidence by biological group and runs FLAIR v3.0.1 for each capped annotation, writing isoform models and logs. |
| [`11_star_junction_prob.sh`](11_star_junction_prob.sh) | Reports malformed rows and invalid strand encodings in the short-read STAR junction files. Review this check before step 10. |
| [`12_prepare_sqanti3_input_data.sh`](12_prepare_sqanti3_input_data.sh) | Creates SQANTI3 input directories and stages chr5 genome/annotation, reconstructed isoforms, indexed short-read BAMs, STAR junctions and CAGE peaks. |
| [`13_sqanti3_qc.sh`](13_sqanti3_qc.sh) | Calls the SQANTI3 installation selected by TOOL on RefSeq-based models, with short-read coverage, BAMs and CAGE evidence, and writes QC output. |


## Inputs, execution order and environment

Prepare demultiplexed long-read FASTQs, the barcode assignment table, the compatible hg38 genome, and GENCODE v50 and RefSeq GRCh38.p14 annotations. The reference-capping utility uses the primer context to adjust transcript boundaries for comparison. Short-read BAMs and their STAR `SJ.out.tab` files must use the same reference coordinates as the long-read alignments.

The workflow uses Python and Bash with Cutadapt, minimap2, SAMtools, intron-prospector, BLAST+, FLAIR and SQANTI3. The FLAIR command is labeled v3.0.1 in the script. A complete tool-environment lockfile for these stages is absent. Check the configured installations, paths and sample lists before execution.

The file numbering reflects the workflow's development. Use this dependency order:

1. Run 01–04 to assemble sample FASTQs, inspect primer matches and trim the selected primer/overhang sequences.
2. Run 05–07 to align reads, inspect locus support and prepare the pooled indexed BAM. Step 08 produces a long-read intron evidence file for inspection.
3. Use the two step-09 scripts for primer location and reference capping. Provide both capped GTFs to FLAIR.
4. Stage the short-read STAR junction files in `short_read_junctions/`. Run `11_star_junction_prob.sh` to inspect row format and strand encoding **before** step 10. The check prints counts of malformed rows and invalid strand values. Review those counts before proceeding.
5. Run `10_flair_transcriptome.sh` to merge junction evidence and reconstruct models.
6. Run `12_prepare_sqanti3_input_data.sh` to stage the reconstructed RefSeq isoforms and orthogonal data, then `13_sqanti3_qc.sh` for QC.

Launch each script from an environment containing its tools after adapting its configuration. For example, from the repository root:

```bash
bash scripts/isoform_analysis/long_read_transcript_estimation/11_star_junction_prob.sh
bash scripts/isoform_analysis/long_read_transcript_estimation/10_flair_transcriptome.sh
bash scripts/isoform_analysis/long_read_transcript_estimation/12_prepare_sqanti3_input_data.sh
bash scripts/isoform_analysis/long_read_transcript_estimation/13_sqanti3_qc.sh
```

These commands identify the entry points and dependency order. The study inputs and configured software installations must be prepared first.

## FLAIR junction aggregation and reconstruction

Step 10 reads STAR's nine-column junction records and groups them by chromosome, intron start, intron end, strand and splice motif within each configured biological group. It retains the maximum annotation flag, sums uniquely and multiply mapped read support, and takes the largest observed overhang. It writes one sorted junction file per group in `short_read_junctions/merged/`, then concatenates those files into `all_samples.SJ.out.tab`. That final operation concatenates the group summaries. The script does not collapse repeated junction rows across groups again.

Missing or empty files within a group produce warnings. A group with no usable junction files stops that merge and, under the script's error handling, the run. Confirm that the groups represented by the short-read evidence match the pooled long-read analysis.

FLAIR runs once per reference under `flair/primary/GENCODE/` and `flair/primary/RefSeq/`, using the `pooled_reads_transcriptome` output prefix. Each reference directory receives a `flair_transcriptome.log`. The current configured values are:

| Option | Configured value and analysis role |
| --- | --- |
| `--junction_tab` | Combined STAR junction table used as external splice evidence |
| `--junction_support` | 2, the configured support requirement for external junction evidence |
| `--ss_window` | 15, the configured splice-site correction window |
| `--support` | 5, the configured read support for reconstructed models |
| `--end_window` | 75, the configured transcript-end grouping window |
| `--max_ends` | 1, limiting retained end alternatives |
| `--filter` | `default`, together with `--stringent` and `--check_splice` |
| `-t` | 24 threads |

These settings describe the current analysis choices. Evaluate their effects on splice correction, retained transcript support and alternative ends when interpreting candidate isoforms.

## SQANTI3 evidence and outputs

Step 12 creates `sqanti3/input_data/` subdirectories for references, isoforms, BAMs, junction tables and orthogonal data. It extracts chr5 from the genome and both capped annotations, then subsets the RefSeq-based FLAIR isoforms. It extracts, checks and indexes the selected short-read BAMs. Junction rows are retained when the chromosome is chr5, there are nine fields, and strand is encoded as 0, 1 or 2. It also extracts chr5 CAGE peaks from the configured RefTSS input.

Step 13 uses the installation selected by `TOOL`. Its inputs are `hg38.chr5.fa`, `refseq.chr5.gtf`, `flair_isoforms.chr5.gtf`, and the staged short-read and CAGE evidence. It requests isoform hits, both report formats, 24 CPUs and four chunks, with the output prefix `PPP2R2B_SQANTI3` under `sqanti3/refseq/`. Inspect the classification, junction and QC report files emitted by the installed SQANTI3 version, along with its logs.

## Interpretation and reproduction status

The scripts assemble candidate transcript structures and summarize supporting evidence. Primer selection constrains the observable transcript ends, and the reference annotation affects the comparison. Inspect read support, splice structure, end evidence and QC together before interpreting a candidate transcript.

The short-read aggregation, FLAIR settings and SQANTI3 arguments above were checked against the committed source. This documentation update did not rerun the workflow. Study data, generated outputs and a complete cross-tool execution record are needed to reproduce and validate a particular analysis.

[Repository overview](../../../README.md)
