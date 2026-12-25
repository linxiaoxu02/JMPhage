<p align="center">
  <img src="img/JMPhage_logo.png" alt="JMPhage logo" height="300">
</p>

<h1 align="center">JMPhage</h1>

<p align="center">
  <b>A modular one-stop pipeline for annotation, characterization, and comparative analysis of tailed phages (<i>Caudoviricetes</i>)</b>
</p>

<p align="center">
  <a href="https://doi.org/10.5281/zenodo.25331285">
    <img src="https://img.shields.io/badge/Database-10.5281%2Fzenodo.25331285-blue" alt="JMPhage Database">
  </a>
  <a href="https://doi.org/10.5281/zenodo.25603852">
    <img src="https://img.shields.io/badge/Benchmark-10.5281%2Fzenodo.25603852-green" alt="JMPhage Benchmark Datasets">
  </a>
  <a href="https://www.gnu.org/licenses/gpl-3.0">
    <img src="https://img.shields.io/badge/License-GPL%20v3-blue.svg" alt="License: GPL v3">
  </a>
  <img src="https://img.shields.io/badge/version-v1.0-blue" alt="Version">
  <img src="https://img.shields.io/badge/platform-Linux-lightgrey" alt="Platform">
</p>

---

## Overview

JMPhage is a command-line workflow for end-to-end analysis of tailed bacteriophages. Starting from assembled phage genomes, with optional paired-end sequencing reads, JMPhage connects read mapping, packaging-mechanism inference, gene prediction, functional annotation, genome visualization, reference genome selection, comparative genome visualization, intergenomic similarity analysis, and phylogenetic placement.

The pipeline is designed for small batches of cultured or isolate phages and for mixed analyses that combine newly sequenced phages with reference genomes. JMPhage uses isolated Conda environments to manage tools with incompatible dependencies, including Pharokka, PhageTerm, Vclust, vConTACT2, Clinker, VIRIDIC, and GLUVAB.

<p align="center">
  <img src="img/Figure 1.png" alt="JMPhage workflow" width="850">
</p>

## Main Features

- **One-stop tailed-phage workflow**: run mapping, annotation, and characterization with a single command.
- **Flexible input modes**: analyze one genome or a directory containing multiple phage genomes (up to five recommended per run).
- **Optional sequencing-read support**: map paired-end reads, generate depth profiles, and infer packaging mechanisms with PhageTerm.
- **Functional annotation and genome maps**: predict ORFs with Pharokka and annotate protein functions using VOG-based DIAMOND/HMMER searches.
- **Flexible reference genome selection**: identify related reference genomes using Vclust (default), vConTACT2, or a combination of both methods.
- **Comparative characterization**: visualize genome collinearity with Clinker using the selected reference genomes.
- **Species-level and phylogenetic context**: compute intergenomic similarity using VIRIDIC and construct GLUVAB-based phylogenetic trees.
- **Joint multi-phage characterization**: perform per-phage comparative analyses and joint intergenomic similarity and phylogenetic analyses for multiple input phages.
- **Restart-aware execution**: completed steps are detected and skipped on re-run.

## Contents

- [Installation](#installation)
- [Quick Start](#quick-start)
- [Input Requirements](#input-requirements)
- [Usage](#usage)
- [Output Structure](#output-structure)
- [JMPhage Database](#jmphage-database)
- [Benchmark Datasets and Performance](#benchmark-datasets-and-performance)
- [Integrated Software and References](#integrated-software-and-references)
- [Re-running and Resuming](#re-running-and-resuming)
- [Troubleshooting](#troubleshooting)
- [Citation](#citation)
- [Data and Code Availability](#data-and-code-availability)
- [License](#license)
- [Contact](#contact)

## Installation

JMPhage requires Linux and Conda. The repository provides six Conda environment files under `jm_envs/` and a built-in `install` subcommand for environment deployment and database installation.

### System Requirements

| Requirement | Recommendation |
|:--|:--|
| Operating system | Linux x86_64; tested on Ubuntu 18.04 LTS and CentOS 7 |
| Python for launcher | Python 3 |
| Conda | Miniconda3, Anaconda3, or compatible Conda distribution |
| Disk space | ~17 GB for Conda environments; ~17 GB for `jm_db` after extraction |
| Database download | ~4.96 GB compressed archive |
| CPU | Default `-t 4`; increase according to available cores |
| Memory | Depends on batch size, reference selection method, and database search steps; vConTACT2 (when enabled) and HMMER can be memory-intensive |

### Step 1: Clone and Install the Launcher

```bash
git clone https://github.com/linxiaoxu02/JMPhage.git
cd JMPhage
pip install .
```

After installation, the command-line entry point is:

```bash
jmphage --help
jmphage --version
```

Expected version output:

```text
JMPhage v1.0
```

### Step 2: Install Conda Environments

JMPhage uses six isolated environments:

| Environment | Purpose | Main tools |
|:--|:--|:--|
| `JM_mapping` | Read mapping and depth profiling | Bowtie2, SAMtools |
| `JM_annotation` | ORF prediction and functional annotation | Pharokka, DIAMOND, HMMER |
| `JM_characterization` | Reference genome selection and comparative genomics | Vclust, vConTACT2, Clinker, Pharokka |
| `jmp_Phageterm` | Packaging mechanism and terminus detection | PhageTerm |
| `jmp_VIRIDIC` | Intergenomic similarity analysis | VIRIDIC, R |
| `jmp_GLUVAB` | Phylogenetic tree construction and visualization | GLUVAB, ggtree |

Install all environments:

```bash
jmphage install -e ./jm_envs
```

If an environment already exists, JMPhage skips it. To reinstall an environment, remove it first with `conda env remove -n <environment_name>`.

### Step 3: Install the Reference Database

The JMPhage database, `jm_db`, is hosted on Zenodo.

```bash
jmphage install -d /path/to/jm_db
```

This command downloads `jm_db.tar.gz`, verifies its MD5 checksum, extracts the archive, and writes an installation marker file.

- Zenodo DOI: [10.5281/zenodo.25331285](https://doi.org/10.5281/zenodo.25331285)
- Compressed size: ~4.96 GB
- Extracted size: ~17 GB
- Expected MD5: `d5ea36fe23c1018a06bdb87aee4c0c76`

For offline servers, download `jm_db.tar.gz` manually from Zenodo, then extract it:

```bash
mkdir -p /path/to/jm_db
tar -xzf jm_db.tar.gz -C /path/to/jm_db
```

### One-step Installation

```bash
jmphage install -e ./jm_envs -d /path/to/jm_db
```

## Quick Start

### Full Pipeline with Paired-end Reads

```bash
jmphage all \
  -i my_phage.fasta \
  -1 my_phage.R1.fastq \
  -2 my_phage.R2.fastq \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

By default, PhageTerm reports are generated but the downstream annotation and characterization steps continue to use the original input FASTA. To use PhageTerm-reoriented sequences when they are detected:

```bash
jmphage all \
  -i my_phage.fasta \
  -1 my_phage.R1.fastq \
  -2 my_phage.R2.fastq \
  -d /path/to/jm_db \
  -o results \
  -t 8 \
  --use-phageterm
```

### Genome-only Analysis

For genomes without sequencing reads:

```bash
jmphage no_mapping \
  -i my_phage.fasta \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

### Reference Genome Selection Modes

By default, JMPhage uses Vclust for fast nucleotide-based reference genome selection. Users can optionally select vConTACT2 or combine both methods using the `--reference-method` argument.

Vclust (default):

```bash
jmphage no_mapping -i my_phage.fasta -d /path/to/jm_db -o results -t 8
```

vConTACT2 only:

```bash
jmphage no_mapping -i my_phage.fasta -d /path/to/jm_db -o results_vcontact2 -t 8 --reference-method vcontact2
```

Combined reference selection:

```bash
jmphage no_mapping -i my_phage.fasta -d /path/to/jm_db -o results_both -t 8 --reference-method both
```

The `--reference-method` argument is available for the `characterization`, `no_mapping`, and `all` subcommands. Use separate output directories when comparing different reference selection methods.

### Batch Analysis

Pass a directory containing multiple `.fasta` files:

```bash
jmphage all \
  -i input_dir/ \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

If reads are available, JMPhage searches for paired files with matching names in the input directory or in the directory supplied by `-r/--reads-dir`.

```bash
jmphage all \
  -i assemblies/ \
  -r reads/ \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

For manageable runtime and memory usage, a maximum of **5 phages per batch** is recommended. Split larger collections into multiple runs.

## Input Requirements

JMPhage uses strict naming rules so that FASTA files, read files, and downstream tool outputs remain synchronized.

### File Names

| File type | Required suffix | Example |
|:--|:--|:--|
| Genome assembly | `.fasta` | `myphage01.fasta` |
| Forward reads | `.R1.fastq` | `myphage01.R1.fastq` |
| Reverse reads | `.R2.fastq` | `myphage01.R2.fastq` |

Suffixes are case-sensitive. Files ending in `.fa`, `.fna`, `.fq`, `.fastq.gz`, or `.FASTA` are not recognized by the current strict-mode parser.

Each input FASTA file must contain exactly one phage genome sequence.

### Name Consistency

For each phage, these identifiers must match:

1. FASTA file name without the `.fasta` suffix
2. Paired-read prefix before `.R1.fastq` and `.R2.fastq`
3. Primary FASTA header ID immediately after `>`

Correct example:

```text
File:          myphage01.fasta
FASTA header:  >myphage01
Reads:         myphage01.R1.fastq / myphage01.R2.fastq
```

Incorrect examples:

```text
File:          myphage_v1.fasta
FASTA header:  >Sequence_1
Reads:         myphage.R1.fastq / myphage.R2.fastq
```

```text
File:          Phage_A.fasta
FASTA header:  >Phage_A genome assembled by SPAdes
```

The FASTA header should contain only the phage name, with no spaces or trailing description. Avoid periods in phage names other than the required `.fasta` suffix.

### Mixed Batches

JMPhage supports mixed batches containing newly sequenced isolates and reference genomes. In `all` mode, genomes with paired reads run through mapping, while genomes without paired reads skip the mapping module and continue to annotation and characterization. In multi-phage `all`, `no_mapping`, and `mapping` runs, a per-phage status report is written to `results/summary/pipeline_report.tsv`.

## Usage

JMPhage provides six subcommands.

| Subcommand | Purpose | Reads required |
|:--|:--|:--:|
| `install` | Install Conda environments and/or `jm_db` | No |
| `mapping` | Read mapping, depth profile, and PhageTerm analysis | Yes |
| `annotation` | ORF prediction, functional annotation, and genome map | No |
| `characterization` | Reference selection, collinearity, ANI, and phylogenetic analyses | No |
| `no_mapping` | Run `annotation` then `characterization` | No |
| `all` | Run `mapping` (when reads are available), `annotation`, and `characterization` | Optional |

Common arguments for analysis subcommands:

| Argument | Required | Description |
|:--|:--:|:--|
| `-i, --input` | Yes | Input `.fasta` file or directory containing `.fasta` files |
| `-d, --database` | Yes | Path to installed `jm_db` |
| `-o, --output` | Yes | Output directory |
| `-t, --threads` | No | Number of threads; default `4` |

Additional arguments for specific subcommands:

| Argument | Subcommands | Description |
|:--|:--|:--|
| `-1, --read1` / `-2, --read2` | `mapping`, `all` | Explicit paired-end read files for single-genome input |
| `-r, --reads-dir` | `mapping`, `all` | Directory containing paired reads |
| `--use-phageterm` | `all` | Use a valid PhageTerm-reoriented sequence for downstream analysis; disabled by default |
| `--reference-method` | `characterization`, `no_mapping`, `all` | `vclust` (default), `vcontact2`, or `both` |

### `mapping`

Runs Bowtie2 and SAMtools to map paired-end reads to the input genome, calculates per-base depth, plots a coverage profile, and runs PhageTerm.

```bash
jmphage mapping \
  -i my_phage.fasta \
  -1 my_phage.R1.fastq \
  -2 my_phage.R2.fastq \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

For directory input, reads are auto-paired by name:

```bash
jmphage mapping -i input_dir/ -d /path/to/jm_db -o results -t 8
```

With reads in a separate directory:

```bash
jmphage mapping -i assemblies/ -r reads/ -d /path/to/jm_db -o results -t 8
```

### `annotation`

Runs Pharokka for ORF prediction, annotates proteins using VOG-based searches, and produces a circular genome map.

```bash
jmphage annotation \
  -i my_phage.fasta \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

### `characterization`

Selects related reference genomes using Vclust, vConTACT2, or both methods, visualizes genome collinearity with Clinker, computes VIRIDIC intergenomic similarity, and constructs GLUVAB phylogenetic trees.

```bash
jmphage characterization \
  -i my_phage.fasta \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

#### Reference Genome Selection

| Argument | Method | Description |
|:--|:--|:--|
| `--reference-method vclust` | Vclust (default) | Nucleotide-based reference genome selection |
| `--reference-method vcontact2` | vConTACT2 | Protein-sharing network-based reference genome selection |
| `--reference-method both` | Vclust + vConTACT2 | Union of references independently selected by both methods |

Vclust ranks reference candidates by descending total average nucleotide identity (tANI), with ANI as a secondary ranking criterion. vConTACT2 ranks reference candidates by protein-sharing network edge weight. Input genome identifiers are excluded from reference selection.

| Downstream analysis | Maximum references per input genome per method |
|:--|:--:|
| Collinearity analysis | 3 |
| Intergenomic similarity analysis (individual or joint) | 20 |
| Individual small phylogenetic tree | 50 |
| Joint small phylogenetic tree | 30 |

In `both` mode, the top candidates from each method are merged and deduplicated by genome identifier; the combined set may therefore contain up to twice the number of candidates shown above. These limits apply to selected references, not the genus-balanced backbone used for large-tree construction.

For directory input, JMPhage uses joint characterization mode. Vclust reference selection is performed independently for each input phage, whereas a shared protein-sharing network is constructed once when vConTACT2 is enabled. JMPhage then performs per-phage collinearity, ANI, and small-tree analyses, together with joint ANI and phylogenetic analyses in `results/summary/`.

### `no_mapping`

Runs annotation and characterization without read mapping:

```bash
jmphage no_mapping \
  -i my_phage.fasta \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

### `all`

Runs the complete workflow, skipping read mapping for genomes without paired reads:

```bash
jmphage all \
  -i my_phage.fasta \
  -1 my_phage.R1.fastq \
  -2 my_phage.R2.fastq \
  -d /path/to/jm_db \
  -o results \
  -t 8
```

Optional PhageTerm reorientation:

```bash
jmphage all \
  -i my_phage.fasta \
  -1 my_phage.R1.fastq \
  -2 my_phage.R2.fastq \
  -d /path/to/jm_db \
  -o results \
  -t 8 \
  --use-phageterm
```

## Output Structure

JMPhage organizes outputs differently for single-phage and multi-phage runs. The generated files and directories depend on the selected modules, reference selection method, and availability of suitable reference genomes.

- **Single-phage mode** writes all module outputs directly under the output directory.
- **Multi-phage (joint) mode** creates a subdirectory for each input phage, plus a shared `summary/` directory containing joint ANI and phylogenetic analyses. A shared protein-sharing network is generated only when vConTACT2 is enabled.

### Single-phage Output

```text
output/
├── .characterization_reference_run.json
├── 1.read_mapping/                ← only present if mapping was run
├── 2.ORF_prediction/
├── 3.function_annotation/
├── 4.genome_visualization/
├── 5.reference_selection/
├── 6.collinearity_analysis/
├── 7.ANI_analysis/
├── 8.phylogenetic_tree/
└── logs/
```

### Multi-phage Output

```text
output/
├── _joint_manifest.json           ← internal manifest of the joint run
├── .characterization_reference_run.json
├── <phage_1>/
│   ├── 1.read_mapping/            ← only present if reads were provided
│   ├── 2.ORF_prediction/
│   ├── 3.function_annotation/
│   ├── 4.genome_visualization/
│   ├── 5.reference_selection/    ← per-phage reference results and annotation, when generated
│   ├── 6.collinearity_analysis/
│   ├── 7.ANI_analysis/            ← per-phage ANI vs its top neighbors
│   ├── 8.phylogenetic_tree/       ← per-phage small tree only
│   └── logs/
├── <phage_2>/
│   └── ...
└── summary/
    ├── pipeline_report.tsv        ← per-phage status table, when generated
    ├── reference_selection/      ← only when vConTACT2 is enabled
    ├── ANI_analysis/              ← joint ANI heatmap across all inputs and their neighbors
    ├── phylogenetic_tree/         ← joint small tree, joint big tree, and joint ggtree visualization
    └── logs/
```

In multi-phage mode, the **big phylogenetic tree** is computed only once at the `summary/` level (using all input phages plus the genus-balanced backbone). Each per-phage `8.phylogenetic_tree/` directory contains only its own small tree to keep runtime manageable.

### Module Outputs

The following trees show representative outputs; not every file is generated in every mode. Comparative analyses may be skipped if insufficient reference genomes are available.

#### `1.read_mapping/`

```text
1.read_mapping/
├── <phage>.sorted.bam
├── base_depth.tsv
├── depth_plot.pdf
├── depth_plot.png
├── <phage>_phageterm.fasta        ← present only when PhageTerm identifies a fixed terminus
└── phageterm/
    ├── <phage>_PhageTerm_report.pdf
    ├── <phage>_sequence.fasta
    └── <phage>_direct-term-repeats.fasta
```

#### `2.ORF_prediction/`

```text
2.ORF_prediction/
├── combined_output.faa            ← predicted proteins (cleaned headers)
└── pharokka_output/               ← full Pharokka native output (GFF, GBK, tsv, etc.)
```

#### `3.function_annotation/`

```text
3.function_annotation/
├── <phage>_vog.tsv                ← DIAMOND blastp full hits against VOG
└── <phage>_top_vog.tsv            ← best VOG hit per protein
```

#### `4.genome_visualization/`

```text
4.genome_visualization/
├── genome_features_classified.tsv ← per-ORF: ID, start, end, strand, functional category
├── protein_function_summary.tsv   ← per-protein: VOG ID + functional annotation
└── genome_plot.pdf                ← circular genome map colored by functional category
```

The genome map uses a fixed color scheme for ten functional categories: structure, DNA replication and repair, transcriptional regulation, lysogeny/lysis, host interaction, metabolism, packaging, hypothetical protein, other, and unclassified.

#### `5.reference_selection/`

This directory contains reference selection results and query annotation files for downstream comparative analyses. In single-phage mode:

```text
5.reference_selection/
├── pharokka_output/               ← Pharokka output for the input phage
├── vclust_output/                 ← when Vclust is enabled
│   ├── all.fasta                  ← combined query and reference genomes
│   ├── filter.txt                 ← query-to-reference comparison inputs
│   ├── <phage>_ani.tsv            ← Vclust genome similarity results
│   └── .completed.json            ← internal completion marker
├── all.faa                        ← when vConTACT2 is enabled
├── out_map.csv                    ← merged gene-to-genome mapping
└── vcontact2_output/              ← when vConTACT2 is enabled
    └── c1.ntw                     ← protein-sharing network
```

In multi-phage mode, Vclust results are stored independently under each phage's `5.reference_selection/vclust_output/`. When vConTACT2 is enabled, the shared network and its input files are stored once under `summary/reference_selection/`, with the query FAA and GBK files prepared or copied into per-phage directories as needed. In Vclust-only mode, no shared network directory is generated.

#### `6.collinearity_analysis/`

```text
6.collinearity_analysis/
├── <phage>.html                   ← interactive Clinker visualization (query vs top related genomes)
├── gene_functions.csv             ← gene functional annotations used by Clinker
├── gbk/                           ← GenBank files of the query and selected references
└── faa/                           ← protein FASTA files used during annotation
```

#### `7.ANI_analysis/`

```text
7.ANI_analysis/
├── ANI.fasta                      ← merged FASTA of the query and selected neighbors
└── ANI_result/
    └── 04_VIRIDIC_out/
        ├── Heatmap.PDF            ← VIRIDIC heatmap
        └── sim_MA_genCol.csv      ← pairwise intergenomic similarity matrix
```

#### `8.phylogenetic_tree/`

In single-phage mode, both small and big trees are computed:

```text
8.phylogenetic_tree/
├── <phage>_tree.pdf               ← ggtree visualization (based on the small tree)
├── small_tree_in.fasta            ← input FASTA used for the small tree
├── big_tree_in.fasta              ← input FASTA used for the big tree
├── small_tree/
│   └── <phage>_Tree_With_node_IDs.newick
└── big_tree/
    └── <phage>_Tree_With_node_IDs.newick
```

In multi-phage mode, each per-phage `8.phylogenetic_tree/` directory contains only `small_tree/` (no big tree). The joint big tree is generated once under `summary/phylogenetic_tree/big_tree/`.

#### `summary/` (multi-phage mode only)

```text
summary/
├── pipeline_report.tsv            ← per-phage status, when generated
├── reference_selection/           ← only when vConTACT2 is enabled
│   ├── pharokka/<phage_name>/     ← Pharokka outputs for each input phage
│   ├── all.faa
│   ├── out_map.csv
│   └── vcontact2_output/c1.ntw    ← joint network across all input phages
├── ANI_analysis/
│   ├── ANI.fasta
│   └── ANI_result/04_VIRIDIC_out/
│       ├── Heatmap.PDF            ← joint VIRIDIC heatmap
│       └── sim_MA_genCol.csv
├── phylogenetic_tree/
│   ├── joint_tree.pdf             ← joint ggtree visualization
│   ├── small_tree_in.fasta
│   ├── big_tree_in.fasta
│   ├── small_tree/
│   │   └── joint_Tree_With_node_IDs.newick
│   └── big_tree/
│       └── joint_Tree_With_node_IDs.newick
└── logs/
```

## JMPhage Database

The installed `jm_db` directory contains reference data, scripts, and bundled third-party resources used by the pipeline. The reference genome database was dereplicated at the nucleotide sequence level, retaining one representative genome among identical sequences while preserving distinct genome sequences.

| Database component | Used by | Purpose |
|:--|:--|:--|
| `mapping_profile/` | `mapping` | Depth-profile plotting and PhageTerm wrapper resources |
| `pharokka_db/` | `annotation`, `characterization` | Pharokka database for phage gene prediction and annotation |
| `VOG_HMM/` | `annotation`, `characterization` | VOG DIAMOND/HMMER annotation and functional categories |
| `coline_profile/` | `characterization` | Reference proteins, genomes, and scripts for Vclust, vConTACT2, and Clinker analyses |
| `VIRIDIC/` | `characterization` | Stand-alone VIRIDIC scripts |
| `GLUVAB_tree/` | `characterization` | GLUVAB scripts, backbone references, taxonomy table, and tree plotting resources |
| `cluster_one-1.0.jar` | `characterization` | ClusterONE dependency used by vConTACT2 |

### Reference Genome Selection Resources

| File or directory | Purpose |
|:--|:--|
| `coline_profile/ref.fasta` | Combined reference genome sequences for Vclust |
| `coline_profile/vclust_filter.py` | Preparation of query-to-reference comparison inputs |
| `coline_profile/ref.faa` | Reference protein sequences for vConTACT2 |
| `coline_profile/out_map.csv` | Reference gene-to-genome mapping |
| `coline_profile/ref_fasta/` | Individual reference genome FASTA files |
| `coline_profile/ref_gb/` | Reference GenBank files for collinearity analysis |

The database is versioned separately from the Python package and should be cited via its Zenodo DOI ([10.5281/zenodo.25331285](https://doi.org/10.5281/zenodo.25331285)) when used in published analyses.

## Benchmark Datasets and Performance

### Benchmark Datasets

The benchmark datasets and analysis results are available on Zenodo: [10.5281/zenodo.25603852](https://doi.org/10.5281/zenodo.25603852).

JMPhage was evaluated using 114 genomes, including 104 tailed phage genomes (positive test cases) and 10 bacterial plasmid genomes (negative controls). The phage dataset covers diverse Caudoviricetes lineages, including small, jumbo, and distantly related phages. The plasmid dataset includes both circular and linear plasmids from diverse bacterial hosts.

| Dataset | Genome count | Genome size range (bp) |
|:--|--:|--:|
| Positive test cases (phages) | 104 | 17,214–305,647 |
| Negative controls (plasmids) | 10 | 32,884–50,153 |
| **Total** | **114** | — |

### Computational Performance

The benchmark included individual-genome and joint multi-genome runs. For a consistent comparison of individual-genome runtime without read mapping, the table below summarizes 35 independently analyzed phages and all 10 plasmid controls. Joint-run runtimes are excluded because they include shared analyses and cannot be interpreted as individual-genome wall-clock runtimes.

| Module | Phages (n = 35) | Plasmids (n = 10) |
|:--|--:|--:|
| Mean annotation runtime | 7.82 min | 7.82 min |
| Mean characterization runtime | 83.13 min | 73.68 min |
| **Mean total runtime** | **90.95 min** | **81.49 min** |
| Total runtime range | 68.07–119.49 min | 77.53–96.26 min |

The representative jumbo phage Z90 (234,057 bp) was analyzed using the complete workflow, including read mapping:

| Module | Z90 runtime |
|:--|--:|
| Mapping | 25.85 min |
| Annotation | 7.82 min |
| Characterization | 80.07 min |
| **Total** | **113.74 min** |

Runtime depends on genome size, the number of predicted ORFs, selected references, reference selection method, batch size, and available computational resources. These values describe the reported benchmark runs rather than guaranteed runtimes for new genomes.

### Negative Control Evaluation

Among the 104 phage genomes, 94 (90.38%) had a maximum VIRIDIC intergenomic similarity of at least 70% to their selected reference genomes, including 43 (41.35%) with similarities of at least 95%. The remaining 10 phages had maximum similarities below 70%. Maximum similarities ranged from 3.694% to 100.000% for phages and from 0.138% to 1.310% for the 10 plasmid controls.

The median VOG annotation rate was 85.35% for all phages, 40.15% for phages with maximum VIRIDIC similarities below 70%, and 12.32% for plasmids. These observations illustrate contrasting annotation and reference similarity patterns in the tested datasets, not a validated classification threshold or an estimate of viral identification accuracy.

JMPhage is designed for characterization of tailed phage genomes rather than de novo identification of viral sequences from unknown genomic data.

## Integrated Software and References

JMPhage is a wrapper pipeline. It does not replace the original software packages it integrates; instead, it coordinates them in a reproducible workflow for tailed-phage analysis. If you use JMPhage in a publication, please cite JMPhage and the original tools that contributed to your reported results.

### Core Tools Used by JMPhage

| Module | Tool | Role | Reference |
|:--|:--|:--|:--|
| `mapping` | Bowtie2 | Read alignment | Langmead & Salzberg, 2012, *Nat Methods*, [10.1038/nmeth.1923](https://doi.org/10.1038/nmeth.1923) |
| `mapping` | SAMtools | BAM processing & depth calculation | Danecek et al., 2021, *GigaScience*, [10.1093/gigascience/giab008](https://doi.org/10.1093/gigascience/giab008) |
| `mapping` | PhageTerm | Terminus & packaging mechanism detection | Garneau et al., 2017, *Sci Rep*, [10.1038/s41598-017-07910-5](https://doi.org/10.1038/s41598-017-07910-5) |
| `annotation` / `characterization` | Pharokka | ORF prediction & phage annotation | Bouras et al., 2023, *Bioinformatics*, [10.1093/bioinformatics/btac776](https://doi.org/10.1093/bioinformatics/btac776) |
| `annotation` / `characterization` | DIAMOND | Protein similarity search | Buchfink et al., 2015, *Nat Methods*, [10.1038/nmeth.3176](https://doi.org/10.1038/nmeth.3176) |
| `annotation` / `characterization` | HMMER | HMM-based functional classification | http://hmmer.org |
| `annotation` / `characterization` | VOG | HMM profile database | Trgovec-Greif et al., 2024, *Viruses*, [10.3390/v16081191](https://doi.org/10.3390/v16081191) |
| `characterization` | Vclust | Nucleotide-based reference genome selection | Zielezinski et al., 2025, *Nat Methods*, [10.1038/s41592-025-02701-7](https://doi.org/10.1038/s41592-025-02701-7) |
| `characterization` | vConTACT2 | Protein-sharing network-based reference genome selection | Bin Jang et al., 2019, *Nat Biotechnol*, [10.1038/s41587-019-0100-8](https://doi.org/10.1038/s41587-019-0100-8) |
| `characterization` | Clinker | Gene collinearity visualization | Gilchrist & Chooi, 2021, *Bioinformatics*, [10.1093/bioinformatics/btab007](https://doi.org/10.1093/bioinformatics/btab007) |
| `characterization` | VIRIDIC | Intergenomic similarity (ANI) heatmap | Moraru et al., 2020, *Viruses*, [10.3390/v12111268](https://doi.org/10.3390/v12111268) |
| `characterization` | GLUVAB | Whole-genome phylogenetic tree construction | Coutinho et al., 2019, *BMC Biol*, [10.1186/s12915-019-0723-8](https://doi.org/10.1186/s12915-019-0723-8) |
| `characterization` | ggtree | Tree visualization in R | Yu et al., 2017, *Methods Ecol Evol*, [10.1111/2041-210X.12628](https://doi.org/10.1111/2041-210X.12628) |


## Re-running and Resuming

JMPhage is restart-aware. If key output files are already present, the corresponding step is skipped on re-run.

- `mapping` skips the read-mapping pipeline when a depth-profile PDF exists in `1.read_mapping/`. PhageTerm will still run if it has not been executed before.
- `annotation` skips Pharokka if a non-empty `2.ORF_prediction/combined_output.faa` already exists.
- `annotation` skips HMMscan if `protein_function_summary.tsv` and `genome_features_classified.tsv` already exist, and only regenerates the genome plot.
- `characterization` reuses completed Vclust results when input and reference-file metadata match.
- `characterization` skips completed vConTACT2, VIRIDIC, tree, and Clinker steps when their expected output files are present.

The reference selection method, input genome metadata, database path, and key reference-file metadata are recorded in `.characterization_reference_run.json` to guard against incompatible characterization results.

To force a step to run again under the same configuration, remove the corresponding output folder before re-running JMPhage. Always use a new output directory when changing input genomes, sequencing reads, reference selection methods, or databases. Older characterization outputs without reference-mode metadata also require a new output directory.

## Troubleshooting

- **`conda` command not found**: install Miniconda/Anaconda and make sure Conda is available in your shell.
- **Input FASTA not recognized**: rename files to end exactly with `.fasta`.
- **Reads not found**: check that read files are named `<phage>.R1.fastq` and `<phage>.R2.fastq`, and use `-r/--reads-dir` if reads are stored separately.
- **FASTA header mismatch**: ensure the first token after `>` matches the FASTA file name without `.fasta`.
- **Database file missing**: verify that `jm_db` was fully extracted and contains `pharokka_db/`, `VOG_HMM/`, `coline_profile/`, `VIRIDIC/`, `GLUVAB_tree/`, `mapping_profile/`, and `cluster_one-1.0.jar`.
- **Large batches**: split collections into batches of up to five genomes to keep runtime and memory usage manageable.
- **Vclust command not found**: verify that Vclust is installed in the `JM_characterization` Conda environment. Existing environments are skipped by the installer; update or recreate the environment if upgrading from an earlier version.
- **Reference mode, input or database changed**: use a new output directory to prevent incompatible characterization results from being reused.
- **No related reference genomes found**: collinearity, intergenomic similarity, or small-tree analyses may be skipped when insufficient references are available. Backbone-based phylogenetic analysis can still be attempted.

## Citation

If JMPhage is useful in your work, please cite the JMPhage software and database. A manuscript citation will be added here when available.

JMPhage integrates multiple third-party tools. Please also cite the original software papers listed in [Integrated Software and References](#integrated-software-and-references), according to the modules and results used in your analysis.

## Data and Code Availability

The JMPhage source code is available from this GitHub repository. The accompanying `jm_db` reference database is available from Zenodo at [10.5281/zenodo.25331285](https://doi.org/10.5281/zenodo.25331285). The benchmark datasets and analysis results are available from Zenodo at [10.5281/zenodo.25603852](https://doi.org/10.5281/zenodo.25603852).

## License

JMPhage is distributed under the GNU General Public License v3.0. See the [GPL-3.0 license](https://www.gnu.org/licenses/gpl-3.0.en.html) for details.

## Contact

Please use the GitHub issue tracker for bug reports, installation problems, feature requests, and questions about JMPhage output interpretation.
