# 00 — Basecalling & Demultiplexing

## What was done in this study

All basecalling, demultiplexing and barcode/adapter trimming for this study were done in **MinKNOW**, Oxford Nanopore's sequencing software, on the sequencing computer. **No basecalling scripts were run on Gadi.** The pipeline starts from the MinKNOW per-barcode FASTQ output (`pass` reads) at stage 01.

The Dorado scripts in this folder come from the original workflow (Wu, 2025). They are kept as an alternative for anyone who wants to re-basecall raw POD5 data offline on an HPC GPU node (see [Alternative: offline basecalling with Dorado](#alternative-offline-basecalling-with-dorado)).

### Sequencing and basecalling settings

<!-- TODO: fill in from the MinKNOW run reports -->

| Setting | Value |
|---|---|
| Chemistry | R10.4.1 |
| Flowcells | A = PBG68004, B = PBG09173 |
| Runs | Each flowcell sequenced across two consecutive runs (because of disk space on the acquisition computer) |
| Barcoding kit | `[e.g. SQK-NBD114-96]` |
| MinKNOW version | `[version]` |
| Basecaller (Dorado, within MinKNOW) | `[version]` |
| Basecalling model | `[e.g. dna_r10.4.1_e8.2_400bps_sup@v5.x]` |
| Basecalling mode | `[live / post-run]` |
| Min. Q-score for `pass` | `[e.g. 10]` |
| Barcode / adapter trimming | `[yes / no]` |

### Output

MinKNOW writes one folder of FASTQ chunks per barcode for each run:

```
<run>/
└── basecalling/
    ├── pass/
    │   ├── barcode01/*.fastq.gz
    │   ├── barcode02/*.fastq.gz
    │   └── ...
    └── fail/
```

Only `pass` reads are used downstream. Totals after basecalling were ~60.2 M reads (~62 GB); read N50 was 1,729 bp for flowcell A, 2,654 bp for flowcell B and 2,270 bp overall.

### Merging runs per barcode

Each flowcell was sequenced in two runs, so the reads for each barcode are split across two run folders. They are concatenated into one file per barcode before stage 01. For example:

```bash
for bc in barcode{01..78}; do
    cat RUN1/basecalling/pass/${bc}/*.fastq.gz \
        RUN2/basecalling/pass/${bc}/*.fastq.gz \
        > merged/${bc}.fastq.gz
done
```

Concatenated gzip files are valid gzip, so they don't need to be decompressed first.

---

## Alternative: offline basecalling with Dorado

These are the original workflow's PBS scripts for basecalling raw POD5 files with Dorado on NCI GPU nodes. **They were not used in this study.** Use them to re-basecall with a newer model, to call modified bases, or when live basecalling was not available.

| Script | Purpose |
|---|---|
| `dorado_model_download.sh` | Download a Dorado model once to a persistent directory |
| `run_dorado_basecaller.sh` | Basecall POD5 → BAM (all barcodes, trimmed) |
| `resume_dorado_basecaller.sh` | Resume a basecalling job that timed out |
| `run_dorado_demux.sh` | Demultiplex BAM → per-barcode BAM and FASTQ.gz |

### Workflow

```
[0] Download Dorado model (once)
    ↓
[1] Organise POD5 files by run ID (only if several runs are mixed)
    ↓
[2] run_dorado_basecaller.sh  → one BAM per run
    ↓   (if it times out: [3] resume_dorado_basecaller.sh)
[4] run_dorado_demux.sh       → per-barcode FASTQ.gz
    ↓
[5] Merge the same barcode across runs (optional)
```

### Configuration

Edit the placeholders in each script before running:

| Placeholder | Meaning |
|---|---|
| `<PROJECT>` | NCI project code |
| `<DORADO_INSTALLATION_PATH>` | Dorado install directory |
| `<DORADO_MODEL_DIR>` | Persistent directory for models |
| `<DORADO_MODEL_NAME>` | Model identifier, e.g. `dna_r10.4.1_e8.2_400bps_sup@v5.2.0` |
| `<BARCODE_KIT>` | e.g. `SQK-NBD114-96` |
| `<INPUT_POD5_DIR>` / `<OUTPUT_BAM_DIR>` | Basecaller input and output |
| `<INCOMPLETE_BAM_PATH>` / `<RESUMED_BAM_OUTPUT_PATH>` | Resume input and output |
| `<INPUT_BAM_PATH>` / `<OUTPUT_DEMUX_BAM_DIR>` / `<OUTPUT_FASTQ_DIR>` | Demux input and outputs |

### Resources (NCI Gadi)

| Script | Queue | GPUs | CPUs | Memory | Walltime |
|---|---|---|---|---|---|
| `run_dorado_basecaller.sh` | `gpuvolta` (V100) | 1 | 12 | 384 GB | 48 h |
| `resume_dorado_basecaller.sh` | `dgxa100` (A100) | 1 | 16 | 384 GB | 48 h |
| `run_dorado_demux.sh` | `dgxa100` (CPU-bound) | 1 | 16 | 96 GB | 20 h |

The scripts were tested with Dorado v1.1.0. Detailed notes on resuming, modified-base (MM/ML) tags and troubleshooting are in the [original repository](https://github.com/AdriaWu/soil-metagenome-workflow/tree/main/scripts/00-basecalling).

## Next step

Continue to [`01-quality-control`](../01-quality-control/) with the merged per-barcode FASTQ files.

## References

- Dorado: https://github.com/nanoporetech/dorado
- MinKNOW: https://nanoporetech.com/document/experiment-companion-minknow
- NCI GPU nodes: https://opus.nci.org.au/display/Help/GPU+Nodes
