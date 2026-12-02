# 01 — Quality Control & Filtering

PBS scripts for read quality assessment and length/quality filtering of Oxford Nanopore reads.

## What was done in this study

The input is the merged per-barcode `pass` FASTQ from MinKNOW (see [`00-basecalling`](../00-basecalling/)). Reads were filtered with **Chopper**, and read statistics were checked before and after filtering.

<!-- TODO: confirm the quality threshold and which QC tools were run -->

| Setting | Value |
|---|---|
| Filtering tool | Chopper |
| Minimum read length | **500 bp** |
| Minimum mean read quality | `[Q value]` |
| QC tools | `[NanoPlot / FastQC / MultiQC — keep the ones you ran]` |
| Input | `barcodeNN` merged `pass` FASTQ (two runs per flowcell) |
| Output | `barcodeNN` filtered FASTQ.gz |

These thresholds differ from the original workflow (≥300 bp, mean Q≥15 in the published data; the script default is 2,000 bp, Q18). Before running, set `MIN_LENGTH` and `MIN_QUALITY` in `filter_chopper.sh` to the values above.

### Effect of the length filter across fractions

The 500 bp filter was applied in the same way to every sample, but read retention differs a lot between soil fractions. That is because read length differs:

| Fraction | Read N50 (mean ± SD) |
|---|---|
| Bulk | 372 ± 144 bp |
| Rhizosphere (Rz) | 1,472 ± 809 bp |
| Rhizoplane (Rp) | 2,687 ± 808 bp |

Bulk samples have mostly sub-500 bp reads, so they lose most of their reads at this step. For example, barcode01 (Bulk) kept 2.2% of its reads and barcode50 (Rz) kept 52.3%. That is why Bulk later fails the coverage rule and is excluded from downstream analyses (see the main [README](../../README.md#analysis-decisions)).

## Prerequisites

- Conda environment with `chopper`, `nanoplot`, `fastqc`, `multiqc`
- PBS cluster with jobfs support (run on NCI Gadi)

## Configuration

Edit each script to replace the placeholders before running:

| Placeholder | Meaning |
|---|---|
| `<PROJECT>` | NCI project code |
| `<CONDA_PATH>` | Path to your conda installation |
| `<QC_ENV_PATH>` | Path to the QC conda environment |
| `<INPUT_FASTQ_DIR>` | Directory of merged per-barcode FASTQ files |
| `<OUTPUT_BASE_DIR>` | Base directory for QC reports |
| `<OUTPUT_FILTERED_DIR>` | Directory for filtered reads |

## Workflow

```
Merged per-barcode FASTQ (from stage 00)
    ↓
[1] run_nanoplot.sh     → read length / quality statistics (raw)
[2] run_fastqc.sh       → per-base quality (optional)
[3] multiqc_report.sh   → aggregated report
    ↓
[4] filter_chopper.sh   → filtered FASTQ (≥500 bp)
    ↓
[5] Re-run [1]–[3] on the filtered reads
    ↓
Stage 02: host-read removal
```

```bash
# QC on raw reads
qsub run_nanoplot.sh
qsub run_fastqc.sh
qsub multiqc_report.sh      # after the jobs above finish

# Filter
qsub filter_chopper.sh

# QC on filtered reads (point INPUT_FASTQ_DIR at the filtered directory)
qsub run_nanoplot.sh
qsub run_fastqc.sh
qsub multiqc_report.sh
```

## Resource requirements (NCI Gadi)

| Script | Memory | CPUs | Walltime | Jobfs |
|---|---|---|---|---|
| `run_nanoplot.sh` | 64 GB | 8 | 5 h | 400 GB |
| `run_fastqc.sh` | 64 GB | 8 | 5 h | 400 GB |
| `filter_chopper.sh` | 32 GB | 8 | 10 h | 400 GB |
| `multiqc_report.sh` | 16 GB | 1 | 1 h | — |

## Output structure

```
<OUTPUT_BASE_DIR>/
├── nanoplot/
│   ├── barcodeNN.txt
│   └── barcodeNN.html
├── fastqc/
│   ├── barcodeNN_fastqc.html
│   └── barcodeNN_fastqc.zip
└── multiqc/
    ├── multiqc_report.html
    └── multiqc_data/

<OUTPUT_FILTERED_DIR>/
└── barcodeNN_filtered.fastq.gz
```

## Troubleshooting

- **FastQC `OutOfMemoryError`:** increase `_JAVA_OPTIONS` in `run_fastqc.sh` (currently `-Xmx48G`).
- **NanoPlot "no reads found":** check the input is gzipped FASTQ and that reads start with `@`.
- **Empty MultiQC report:** check the NanoPlot/FastQC jobs finished and their output folders exist.

## Notes

- Scripts copy inputs to jobfs for faster I/O, copy results back, and clean up temporary files.
- All scripts use `set -euo pipefail`.
- Notes on keeping methylation (MM/ML) tags during BAM → FASTQ conversion are in the [original repository](https://github.com/AdriaWu/soil-metagenome-workflow/tree/main/scripts/01-quality-control). They don't apply here, because MinKNOW produced FASTQ directly.

## Next step

Continue to [`02-host-removal`](../02-host-removal/) with the filtered reads.
