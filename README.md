
# Fungal Functional Genomics and Comparative Annotation

**Diana Franco | Computational Genomics Portfolio – Project 03**

Functional annotation and comparative analysis of fungal plant pathogens within the genus *Colletotrichum*, with a particular focus on the *destructivum* species complex.

## Scientific background

Understanding fungal functional diversity is essential for investigating pathogen evolution, genome plasticity and host-associated adaptation.

Comparative functional genomics provides complementary information to phylogenomic relationships and gene content variation by investigating predicted protein functions and functional repertoires across fungal lineages.

This project investigates the functional characterization of candidate orthogroups and the distribution of predicted pathogenicity-associated features across *Colletotrichum* genomes, with particular attention to two local fungal isolates collected from winter pea crops in France.

The analysis extends:

- [Project 01 – Fungal Phylogenomics](https://github.com/diana-franco/fungal-phylogenomics)
- [Project 02 – Fungal Comparative Genomics](https://github.com/diana-franco/fungal-comparative-genomics)

## Biological questions

- Which predicted protein domains characterize the candidate orthogroups identified in the two local isolates?
- How are CAZyme families distributed across annotated orthogroups?
- How do predicted functional repertoires vary across the sampled fungal genomes?
- How are functional signatures distributed across phylogenomic relationships?
- Do the two local isolates exhibit distinctive functional profiles?

## Dataset

| Dataset characteristic | Value |
|---|---:|
| Genome entries in the functional comparison | 61 |
| Local isolates | 2 |
| Candidate orthogroups | 36 |
| Orthogroups with Pfam hits | 6 |
| Orthogroups retained after filtering | 4 |
| Functional categories investigated | 5 |

The functional comparison integrates predicted secreted proteins, effectors, transporters, DUF3435 domain hits and carbohydrate-active enzymes (CAZymes).

## Scientific report and source code

The computational analyses are documented in executable Quarto notebooks and complementary Bash and Python scripts.

### Pfam functional annotation

- [Quarto source notebook](scripts/R/pfam_candidate_orthogroups.qmd)
- [Rendered scientific report](scripts/R/pfam_candidate_orthogroups.md)
- [Bash annotation script](scripts/bash/pfam_local_ogs.sh)

### CAZyme annotation

- [Bash / SLURM annotation pipeline](scripts/bash/dbcan_full_pipe.sh)
- [Python annotation summary script](scripts/python/summarize_dbcan.py)

### Comparative functional signatures

- [Quarto source notebook](scripts/R/Signature_Functional_Annotation.qmd)
- [Rendered scientific report](scripts/R/Signature_Functional_Annotation.md)

## Computational workflow

```mermaid
flowchart TD
    A[Fungal proteome datasets] --> B[Orthogroups - Project 02]

    B --> C[Candidate orthogroups]
    C --> D[Pfam annotation - HMMER]
    D --> E[Filtering and quality control - R]
    E --> F[Candidate functional characterization]

    B --> G[dbCAN annotation - Bash / SLURM]
    G --> H[CAZyme family summaries - Python]

    A --> I[Genome-level functional annotations]
    I --> J[SignalP - Secreted proteins]
    I --> K[EffectorP - Effectors]
    I --> L[Transporters]
    I --> M[DUF3435]
    I --> N[CAZymes]

    J --> O[Data integration - R]
    K --> O
    L --> O
    M --> O
    N --> O

    O --> P[Functional normalization]
    P --> R[Comparative functional signatures]

    Q[Phylogenomic tree - Project 01] --> R

    R --> S[Scientific figures and tables]
```

### Key computational steps

1. Selection of candidate lineage-associated orthogroups.
2. Protein domain annotation using Pfam and HMMER.
3. Annotation filtering and quality control.
4. Large-scale CAZyme annotation using dbCAN.
5. Extraction and aggregation of CAZyme families using Python.
6. Integration of genome-level functional annotation datasets.
7. Genome identifier harmonization and consistency checks.
8. Functional normalization using a common proteome-size denominator.
9. Phylogenetically informed visualization.
10. Reproducible scientific reporting.

## Main results

### 1. Functional characterization of candidate orthogroups

A total of 36 candidate orthogroups identified during the comparative genomic investigation were examined for predicted protein domains using Pfam.

| Annotation category | Orthogroups | Percentage of candidates |
|---|---:|---:|
| Candidate orthogroups | 36 | 100% |
| Without Pfam hits | 30 | 83.33% |
| With Pfam hits | 6 | 16.67% |
| Retained after filtering | 4 | 11.11% |

Four orthogroups were retained following annotation filtering.

| Orthogroup | Predicted Pfam domains | Hits |
|---|---|---:|
| OG0023718 | tRNA-synt_1g; tRNA-synt_1; tRNA-synt_1e | 11 |
| OG0023734 | Vps5; PX | 6 |
| OG0023743 | Ran-binding | 2 |
| OG0023752 | MMR_HSR1; YchF-GTPase_C | 3 |

The retained annotations suggest potential functions associated with aminoacyl-tRNA synthesis, intracellular trafficking and GTPase-related processes.

These predictions provide hypotheses for further functional investigation rather than direct evidence of lineage-specific adaptation or pathogenicity.

**Result tables**

- [All Pfam hits](results/pfam/pfam_all_hits.tsv)
- [Filtered Pfam hits](results/pfam/pfam_filtered_hits.tsv)
- [Orthogroup annotation summary](results/pfam/pfam_orthogroup_summary.tsv)
- [Annotation quality control summary](results/pfam/pfam_qc_summary.tsv)

### 2. CAZyme annotation across orthogroups

A Bash pipeline was developed for large-scale annotation of orthogroup protein sequences using dbCAN, integrating HMMER and DIAMOND searches.

The workflow includes:

- Configurable input, output and database directories.
- SLURM configuration for high-performance computing.
- Resume capability for previously processed orthogroups.
- Annotation progress monitoring.
- Extraction of predicted CAZyme families.
- Python-based aggregation of orthogroup-level annotations.

| CAZyme class | Functional category |
|---|---|
| GH | Glycoside hydrolases |
| GT | Glycosyltransferases |
| PL | Polysaccharide lyases |
| CE | Carbohydrate esterases |
| AA | Auxiliary activities |
| CBM | Carbohydrate-binding modules |

The annotation workflow provides a computational framework for investigating carbohydrate metabolism and potential plant cell wall-associated functions.

### 3. Comparative functional signatures

Genome-level functional annotation summaries were integrated into a common dataset comprising 61 genome entries.

To improve comparability across proteomes, selected functional features were normalized using the total number of predicted proteins as a common denominator.

| Functional feature | Measurement |
|---|---|
| DUF3435 | Domain hits per 1,000 proteins |
| Secreted proteins | Predicted proteins per 1,000 proteins |
| Effectors | Predicted effectors per 1,000 proteins |
| Transporters | Predicted transporters per 1,000 proteins |
| CAZymes | Absolute counts by functional class |

**Phylogenetically informed functional signatures**

![Comparative functional signatures across Colletotrichum genomes](results/functional_signatures/Figure_signature_annotations_fonctionnelles.png)

*Distribution of predicted functional features across phylogenetically ordered Colletotrichum genomes. DUF3435 hits, secreted proteins, effectors and transporters are expressed per 1,000 predicted proteins, whereas CAZyme repertoires are represented by absolute counts across functional classes.*

The integrated visualization provides a framework for exploring functional variation across fungal lineages and identifying candidate features for further investigation.

**Result files**

- [High-resolution figure (PDF)](results/functional_signatures/Figure_signature_annotations_fonctionnelles.pdf)
- [Functional annotation summary table](results/functional_signatures/table_interpretation_annotations.csv)

## Repository structure

```text
fungal-functional-genomics/
├── README.md
├── example_data/
│   ├── candidate_orthogroups/
│   └── functional_signatures/
├── results/
│   ├── pfam/
│   └── functional_signatures/
└── scripts/
    ├── bash/
    │   ├── pfam_local_ogs.sh
    │   └── dbcan_full_pipe.sh
    ├── python/
    │   └── summarize_dbcan.py
    └── R/
        ├── pfam_candidate_orthogroups.qmd
        ├── pfam_candidate_orthogroups.md
        ├── Signature_Functional_Annotation.qmd
        └── Signature_Functional_Annotation.md
```

## Computational environment

| Tool or language | Application |
|---|---|
| Bash | Pipeline development and automation |
| SLURM | High-performance computing |
| Python | Annotation extraction and aggregation |
| R | Data processing, normalization and visualization |
| HMMER | Protein domain annotation |
| Pfam | Protein domain database |
| dbCAN | CAZyme annotation |
| DIAMOND | Protein sequence similarity searches |
| SignalP | Signal peptide prediction |
| EffectorP | Effector prediction |
| Quarto | Reproducible scientific reporting |
| Markdown | Scientific documentation |

### R dependencies

- readr
- dplyr
- tidyr
- ggplot2
- patchwork
- ape
- ggtree

## Reproducibility

### Rendering the scientific analyses

From the repository root, with the required R packages and Quarto installed:

```bash
quarto render scripts/R/pfam_candidate_orthogroups.qmd
```

```bash
quarto render scripts/R/Signature_Functional_Annotation.qmd
```

### Running the dbCAN annotation pipeline

With a compatible dbCAN environment activated:

```bash
bash scripts/bash/dbcan_full_pipe.sh \
    /path/to/orthogroups \
    /path/to/output \
    /path/to/dbcan_database
```

For execution on a SLURM cluster, the scheduler configuration must be adapted to the local computing environment.

### Summarizing dbCAN annotations

```bash
python3 scripts/python/summarize_dbcan.py \
    /path/to/dbcan_results
```

### Computational validation

The comparative functional signature notebook was successfully rendered under Linux/WSL.

The reproduced functional annotation table was compared with the original reference table.

| Validation criterion | Result |
|---|---|
| Original table dimensions | 61 × 7 |
| Reproduced table dimensions | 61 × 7 |
| Identical sample identifiers | TRUE |
| Duplicated sample identifiers | 0 |
| Exact identity after sample alignment | TRUE |
| Functional figure regeneration | Successful |
| dbCAN Bash syntax validation | Successful |
| Python syntax validation | Successful |
| Python command-line interface | Successful |

The dbCAN pipeline was reorganized from the original HPC workflow. Full-scale execution of the refactored pipeline was not repeated during repository preparation.

## Limitations and perspectives

Predicted protein domains and functional annotations do not independently establish biological function, pathogenicity or host-specific adaptation.

Differences in genome assembly quality, annotation completeness, proteome size and prediction methods must be considered when interpreting comparative functional profiles.

The absence of a Pfam hit does not necessarily indicate the absence of biological function.

Further investigations may include:

- Functional characterization of candidate lineage-associated proteins.
- Comparative analysis of pathogenicity-associated gene families.
- Investigation of DUF3435-containing proteins and their potential association with mobile genetic elements.
- Identification and characterization of Starship elements.
- Integration of functional, evolutionary and genomic evidence.
- Experimental validation of candidate biological functions.

## Research context

The initial functional genomic investigation was conducted during my MSc internship at INRAE, within the IGEPP research unit.

The computational workflows were subsequently reorganized and documented to improve reproducibility, methodological transparency and scientific communication.

This project complements the phylogenomic and comparative genomic investigations presented in Projects 01 and 02.

## Author

**Diana Franco**

MSc in Biology and Agricultural Sciences

Research interests: evolutionary genomics, comparative genomics, fungal plant pathogens, mobile genetic elements and genome plasticity.

[GitHub profile](https://github.com/diana-franco)
