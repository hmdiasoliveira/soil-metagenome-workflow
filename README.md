# Long-Read Wheat Rhizosphere Metagenomics Pipeline

Workflow for long-read co-assembly, host-read removal, taxonomic profiling and functional (KEGG / DRAM) analysis of Oxford Nanopore shotgun metagenomes from wheat rhizosphere soil under nitrogen fertiliser and inhibitor treatments.

This repository is an adapted fork of [AdriaWu/soil-metagenome-workflow](https://github.com/AdriaWu/soil-metagenome-workflow) by Heyue Wu (ANU, Borevitz Lab). The QC, competitive-mapping and co-assembly stages follow that workflow. The downstream analysis (sample structure, filtering rules and taxonomic analyses) has been rewritten for this study. The functional analysis (stage 06: gene coverage, KEGG / DRAM annotation and N-cycling gene analysis) is a new addition that is not part of the original pipeline.

## Overview

This pipeline produced the metagenomic results in Chapter 4 of:

> Dias de Oliveira, H. M. (2026). Effects of novel urease inhibitors in enhancing nitrogen acquisition in wheat: insights from a multi-omics approach. *PhD Thesis*, The University of Melbourne. *Under examination.*

It is based on the original pipeline used in:

> Wu, H. (2025). Long-Read Soil Metagenomic Assembly and Differential Abundance Analysis Across Plant Shoot Biomass Gradients. *Master's Thesis*, Australian National University.

> [!NOTE]
> The thesis is currently under examination. Methods and results in this repository may change during revision.

**📄 The thesis document will be made available here once the examination and embargo periods are over.**

The thesis looks at how novel urease inhibitors (NUIs) change wheat development and the wheat rhizosphere microbiome. Chapter 4 covers Nanopore shotgun metagenomics across soil regions and 8 treatments.

### Study design

- **Host:** wheat (*Triticum aestivum*)
- **Soil regions / fractions:** Bulk (no plant), Rhizosphere (Rz) and Rhizoplane (Rp), plus T0 baseline soils (original field soil, ORI, and 9:1 sand:soil mix)
- **Treatments:** CtNull (no N), CtA, CtU (urea only), NBPT, BQ1, BromCat, Cat, Hyd
- **Samples:** 156 metagenomes (48 Bulk, 48 Rz, 48 Rp, 12 T0)
- **Sequencing:** ONT R10, two flowcells (each run across two consecutive sessions); ~60.2 M reads / ~62 GB after basecalling

## Workflow

### Pipeline summary

```
Raw ONT reads (basecalled, pass)
    ↓
01  Quality control & filtering         Chopper (≥500 bp), NanoPlot
    ↓
02  Host-read removal                   minimap2 competitive mapping against
                                        SMAG catalogue + plant genomes
    ↓
03  Co-assembly & assembly QC           metaMDBG; contig length / coverage /
                                        circularity summaries; per-sample
                                        mapping rates (primary alignments only)
    ↓
04  Read mapping & count matrix         minimap2 → per-sample sorted BAMs
    ↓
05  Taxonomy & community analysis       contig taxonomy inherited from best
                                        SMAG reference hit (GTDB naming);
                                        relative-abundance differential
                                        abundance; PERMANOVA
    ↓
06  Functional analysis                 gene calling + CoverM gene coverage;
                                        eggNOG KO assignment; DRAM annotation
                                        & distillation; NMDS / PERMANOVA
                                        (Bray–Curtis); N-cycling gene analysis
```

Scripts live in `scripts/`, grouped by stage number (for example `scripts/03-assembly/`). The four-digit prefix in each filename (`0301`, `0305`, `0606`…) gives its position in the workflow.

### Analysis decisions

These are the choices that differ from the original workflow by Wu (2025):

- **Host removal by competitive mapping.** Reads are mapped against one combined reference: the SMAG catalogue plus plant genomes (*Triticum aestivum*, *Hordeum vulgare*, *Brassica napus*, *Brassica carinata*, *Cicer arietinum*, *Medicago truncatula*, *Eucalyptus regnans*). Reads that hit plant genomes are removed. Reads that hit SMAG or map nowhere are kept.
- **Mapping rates use primary alignments only** (`samtools view -F 0x904`). `samtools flagstat` counts supplementary alignments, which are common in long-read data, so it inflates the rates.
- **Contig retention rule.** A contig is kept if it belongs to a MAG with at least 10 reads of coverage at the treatment level. Bulk samples do not pass this rule. Their short reads (read N50 ≈ 370 bp) are mostly lost at the 500 bp filter, so Bulk is left out of downstream analyses.
- **T0 is analysed separately** as a baseline and is never pooled with Rz/Rp.
- **Relative abundance for compositional tests.** CoverM trimmed-mean coverage is not normalised for sequencing depth. Total coverage also differs between treatments: CtNull has much less microbial biomass under N limitation. Per-gene and per-taxon tests therefore use relative abundance (% of each sample's total). Ordinations use Bray–Curtis distances.
- **Gene coverage instead of pathway completeness.** All samples share one co-assembly, so KEGG pathway completeness does not vary between samples. Functional tests use coverage-weighted KO abundance. Results describe metabolic potential, not gene expression.

## Key results (co-assembly)

| Metric | Value |
|---|---|
| Contigs | 146,736 |
| Total length | 1.65 Gbp |
| Longest contig | 4.09 Mb |
| N50 / N90 | 13.9 kb / 5.8 kb |
| Circular contigs | 157 (including 1 closed contig ≥1 Mb) |

## Quick start

### Prerequisites

- [Conda](https://docs.conda.io/en/latest/) or [Mamba](https://mamba.readthedocs.io/)
- R ≥ 4.3 with `vegan`, `dplyr`, `ggplot2`, `zCompositions`
- An HPC system. This workflow was run on NCI Gadi under PBS. Job scripts contain project-specific paths and resource requests, so edit those before you run them.

### Installation

```bash
git clone https://github.com/hmdiasoliveira/soil-metagenome-workflow.git
cd soil-metagenome-workflow

conda env create -f environment.yml
conda activate soil-meta
```

## Data availability

### Thesis data

The sequencing data generated for the thesis are under embargo. They will be deposited in the [European Nucleotide Archive (ENA)](https://www.ebi.ac.uk/ena) when the embargo ends, and the accession number will be added here.

### Original pipeline data

This repository keeps the data references from the original workflow, because those data were used for:

- building the **SMAG reference catalogue**
- the **competitive mapping** step that removes host reads

The original raw sequencing data are publicly available through NCBI:

**🔗 [NCBI BioProject PRJNA1400213](https://www.ncbi.nlm.nih.gov/bioproject/?term=PRJNA1400213)**

- **358 BioSamples** across three experimental datasets
- **193 Gbp** of Oxford Nanopore R10 sequencing data
- Quality-filtered reads (≥300 bp, mean Q≥15)
- Comprehensive sample metadata included

See the [original repository](https://github.com/AdriaWu/soil-metagenome-workflow) for full details of those datasets.

## Citation

If you use this workflow, please cite the thesis and this repository, as well as the original workflow it is based on:

```bibtex
@phdthesis{diasdeoliveira2026,
  author = {Dias de Oliveira, Heber Miguel},
  title  = {Effects of novel urease inhibitors in enhancing nitrogen acquisition
            in wheat: insights from a multi-omics approach},
  school = {The University of Melbourne},
  year   = {2026},
  note   = {Under examination}
}

@misc{diasdeoliveira2026workflow,
  author    = {Dias de Oliveira, Heber},
  title     = {soil-metagenome-workflow: Long-read wheat rhizosphere
               metagenomics pipeline},
  year      = {2026},
  publisher = {GitHub},
  url       = {https://github.com/hmdiasoliveira/soil-metagenome-workflow},
  note      = {Software. Adapted from Wu (2025)}
}

@mastersthesis{wu2025longread,
  author = {Wu, Heyue},
  title  = {Long-Read Soil Metagenomic Assembly and Differential
            Abundance Analysis Across Plant Shoot Biomass Gradients},
  school = {Australian National University},
  year   = {2025},
  type   = {Master's Thesis}
}

@misc{wu2025soilmeta,
  author    = {Wu, Heyue},
  title     = {soil-metagenome-workflow},
  year      = {2025},
  publisher = {Zenodo},
  doi       = {10.5281/zenodo.18974276},
  url       = {https://doi.org/10.5281/zenodo.18974276},
  note      = {Software}
}
```

## License

[MIT License](LICENSE). The original workflow is © Heyue Wu, also released under the MIT License.

## Contact

- **Author:** Héber Miguel Dias de Oliveira
- **Institution:** School of BioSciences, The University of Melbourne; Research School of Biology, Australian National University
- **Supervisors:** Prof. Uta Wille, Dr. Sneha Gupta, Prof. Ulrike Mathesius, Prof. Ute Roessner

## Acknowledgments

### Funding and research support

- Melbourne Research Scholarship
- Grains Research and Development Corporation (GRDC)
- Australian Plant Phenomics Network (APPN)
- ARC Research Hub for Smart Fertilisers
- National Computational Infrastructure (NCI) Australia, for computation on Gadi

### Thanks

- The Wille, Roessner and Mathesius research groups, for their support throughout this project
- Heyue Wu for the original long-read soil metagenomics workflow
- The Borevitz Lab (ANU) for supporting the workflow's development and for access to the Gadi supercomputer

---

> 🚧 **This repository is still under construction.** Expect frequent updates and changes to scripts, documentation and structure.
>
> <p align="center">
  <img src="https://64.media.tumblr.com/7546194517bd3b0ec3f4520065318e06/tumblr_n5a4kweQn71re3x32o1_500.gif" width="400" alt="animated gif">
</p>
