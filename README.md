# Salivary microbiome of Pakistani pre-school children: 16S rRNA processing scripts

Scripts used to process the 16S rRNA gene (V3-V4) amplicon data deposited in the European Nucleotide Archive under project **[PRJEB127047](https://www.ebi.ac.uk/ena/browser/view/PRJEB127047)**, from raw paired-end reads to amplicon sequence variant (ASV) tables, taxonomy, a phylogenetic tree and phyloseq objects.

## Dataset

Saliva samples from 54 children, sequenced as 2 x 250 bp paired-end reads with primers 341F (CCTACGGGNGGCWGCAG) and 805R (GACTACHVGGGTATCTAATCC). Samples are coded KMUS-001 to KMUS-098 as deposited in ENA (numbering is not contiguous). `scripts/samples_ENA.tsv` lists every sample code with its ENA run, sample and experiment accession and its per-sample nutritional status.

## Repository layout

```
README.md
scripts/
  config.R               all parameters; the only file you normally edit
  samples_ENA.tsv        sample code to ENA accession map, with per-sample metadata
  utils_log.R            logging, progress, output checks, checkpoints
  utils_samples.R        FASTQ indexing for both ENA file-naming schemes
  00_inventory.R         raw data audit: pairing, read length, primer presence
  00c_metadata_prep.R    builds metadata/sample_data_clean.csv
  01_qc_primers.R        primer detection and removal (cutadapt)
  02_dada2.R             truncation, filtering, error learning, denoising,
                         merging, chimera and length filtering, read tracking
  03_taxonomy.R          taxonomy against SILVA and HOMD, kept separate
  04_tree.R              neighbour-joining phylogeny
  05_phyloseq.R          phyloseq assembly, filtering and validation
  run_all.R              preflight checks, then modules 01 to 05
  run_pipeline.ps1       Windows launcher (activates the conda environment)
qc_and_tracking/
  cutadapt_summary.csv   read pairs kept at primer removal, per sample
  filter_stats.csv       filterAndTrim input and output, per sample
  read_tracking.csv      reads at each DADA2 step, per sample
```

## Requirements

R with dada2, phyloseq, DECIPHER, phangorn, ape, Biostrings, ShortRead, ggplot2 and readxl (for Excel metadata), plus cutadapt on the PATH. Versions used: cutadapt 5.2, DADA2 1.40.0, DECIPHER 3.7.1.

Reference databases, placed in `04_taxonomy/` and left gzipped:

- SILVA 138.2, DADA2-formatted (`toGenus` training set and `assignSpecies` file): https://zenodo.org/records/14169026
- HOMD, DADA2-formatted: https://doi.org/10.5281/zenodo.7380291

## Setup

1. Create the project folder (default `D:/oral data`; set the `ORAL_PROJ` and `ORAL_SCRIPTS` environment variables to use another location) and copy `scripts/` into it.
2. Download the paired FASTQ files for all 54 runs of PRJEB127047 into `00_raw/`. Either ENA naming scheme works: run accessions (`ERR17965600_1.fastq.gz`) or the submitted names (`KMUS-088_1.fq.gz`). Run accessions are translated to sample codes through `samples_ENA.tsv`.
3. Put the participant metadata table (`.csv`, `.tsv` or `.xlsx`, with a `Code` column holding the KMUS sample codes) in `metadata/` and run `00c_metadata_prep.R`.
4. Optionally run `00_inventory.R` to audit the raw files.

## Running

```powershell
powershell -ExecutionPolicy Bypass -File "D:\oral data\scripts\run_pipeline.ps1"
```

Rerun selected modules with `-Modules 03,04,05`, and start clean with `-Fresh`. Progress is written to `logs/STATUS.txt`; the full log goes to `logs/pipeline_<timestamp>.log`. Expensive steps are checkpointed in `03_dada2/cache/`, so an interrupted run resumes where it stopped.

## Processing parameters

| Step | Setting |
|---|---|
| Primer removal | cutadapt, primers anchored at the 5' end of each read, `-e 0.20`, `-m 100`, `--discard-untrimmed` |
| Truncation | `truncLen = c(232, 227)`, chosen from quality profiles and capped so that at least 98% of trimmed reads exceed it |
| Filtering | `maxN = 0`, `maxEE = c(2, 2)`, `truncQ = 2`, `rm.phix = TRUE` |
| Error learning | `learnErrors`, `nbases = 1e8`, `randomize = TRUE` |
| Denoising | `dada`, `pool = "pseudo"` |
| Merging | `mergePairs`, `minOverlap = 12`, `maxMismatch = 0`; expected overlap about 32 bp |
| Chimeras | `removeBimeraDenovo`, `method = "consensus"` |
| Length filter | merged ASVs of 350 to 480 bp retained |
| Taxonomy | `assignTaxonomy`, `minBoot = 80`, SILVA 138.2 and HOMD separately, plus `assignSpecies` |
| phyloseq filtering | Bacteria and Archaea only; chloroplast and mitochondria removed; ASVs present in at least 2 samples with at least 5 reads in total; samples with fewer than 1,000 reads removed |

## Outputs

```
01_qc/        primer_detection.csv, filter_stats.csv, read_tracking.csv
02_trimmed/   primer-trimmed FASTQ, per-sample cutadapt logs, cutadapt_summary.csv
03_dada2/     seqtab_final.rds, trunclen_decision.rds
04_taxonomy/assignments/  SILVA and HOMD assignments, kept in separate files
05_phyloseq/  ps_silva.rds, ps_homd.rds and relative-abundance versions
08_export/    ASVs.fasta, ASVs_tree.nwk, asv_table_<db>.csv, taxonomy_<db>.csv
```

## Read retention

The files in `qc_and_tracking/` are the per-sample counts reported in the data article. In `read_tracking.csv`, `input` is the number of read pairs entering DADA2 after primer removal. Primer removal itself is summarised in `cutadapt_summary.csv`. Per-sample denoised and merged counts were not written in the original run; `02_dada2.R` now records them.

## Citation

If you use these data or scripts, please cite the data article [citation to be added on publication] and ENA project PRJEB127047.
