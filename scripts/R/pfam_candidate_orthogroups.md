# Functional Annotation of Candidate Orthogroups
Diana Franco

- [Computational setup](#computational-setup)
  - [Etape 8- Lire tous les fichiers
    Pfam](#etape-8--lire-tous-les-fichiers-pfam)
- [Reproducibility check](#reproducibility-check)
- [Export of annotation results](#export-of-annotation-results)

## Computational setup

``` r
library(dplyr)
```

    Attaching package: 'dplyr'

    The following objects are masked from 'package:stats':

        filter, lag

    The following objects are masked from 'package:base':

        intersect, setdiff, setequal, union

``` r
library(purrr)
library(stringr)

pfam_dir <- "../../example_data/candidate_orthogroups/pfam"
output_dir <- "../../results/pfam"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
```

### Etape 8- Lire tous les fichiers Pfam

``` r
has_hit <- function(f) {
  x <- readLines(f, warn = FALSE)
  any(!grepl("^#", x) & nzchar(trimws(x)))
}

pfam_files <- list.files(
  pfam_dir,
  pattern = "_pfam\\.domtblout$",
  full.names = TRUE
)

length(pfam_files)
```

    [1] 36

``` r
pfam_with_hits <- pfam_files[sapply(pfam_files, has_hit)]

length(pfam_with_hits)
```

    [1] 6

Comment: 6 ortogroups have detected Pfam domains. 30 do not

#### Conclusion: Among the 36 orthogroups specific to the local isolates, only 6 showed detectable Pfam domains, while the majority (30/36) lacked known conserved domains, suggesting a prevalence of lineage-specific or rapidly evolving proteins.

We are now focusing only on the six informational OG

#### Etape 8.1 Les identifier

``` r
basename(pfam_with_hits)
```

    [1] "OG0023718_pfam.domtblout" "OG0023734_pfam.domtblout"
    [3] "OG0023743_pfam.domtblout" "OG0023752_pfam.domtblout"
    [5] "OG0030288_pfam.domtblout" "OG0030291_pfam.domtblout"

#### Etape 8.2 Inspecter un fichier avec read.table

``` r
test <- read.table(
  pfam_with_hits[1],
  header = FALSE,
  comment.char = "#",
  fill = TRUE,
  stringsAsFactors = FALSE
)

dim(test)
```

    [1] 12 31

``` r
head(test)
```

                V1         V2  V3                   V4 V5  V6      V7    V8  V9 V10
    1 tRNA-synt_1g PF09334.18 391 c23303msp2|gene20.t1  - 516 4.6e-83 279.7 0.1   1
    2  tRNA-synt_1 PF00133.29 414 c23303msp2|gene20.t1  - 516 5.0e-18  65.7 2.0   1
    3  tRNA-synt_1 PF00133.29 414 c23303msp2|gene20.t1  - 516 5.0e-18  65.7 2.0   2
    4 tRNA-synt_1e PF01406.26 301 c23303msp2|gene20.t1  - 516 2.2e-06  27.9 0.0   1
    5 tRNA-synt_1e PF01406.26 301 c23303msp2|gene20.t1  - 516 2.2e-06  27.9 0.0   2
    6  Anticodon_3  PF19303.6 152 c23303msp2|gene20.t1  - 516 8.9e-03  16.5 0.0   1
      V11     V12     V13   V14 V15 V16 V17 V18 V19 V20 V21  V22       V23
    1   1 1.7e-85 1.2e-81 275.1 0.1  23 390   2 347   1 348 0.92      tRNA
    2   2 2.5e-10 1.7e-06  27.7 0.7  47 244   2 202   1 211 0.82      tRNA
    3   2 3.0e-11 2.0e-07  30.7 0.0 301 403 211 312 205 322 0.79      tRNA
    4   2 1.3e-04 9.1e-01   9.4 0.0  32 141   2 111   1 150 0.75      tRNA
    5   2 1.0e-06 7.0e-03  16.4 0.0 234 292 265 324 239 332 0.80      tRNA
    6   1 2.5e-06 1.7e-02  15.6 0.0  16 122 381 492 368 497 0.76 Anticodon
              V24    V25 V26       V27       V28    V29 V30 V31
    1 synthetases  class   I       (M)                         
    2 synthetases  class   I       (I,        L,      M and  V)
    3 synthetases  class   I       (I,        L,      M and  V)
    4 synthetases  class   I       (C) catalytic domain        
    5 synthetases  class   I       (C) catalytic domain        
    6     binding domain  of methionyl      tRNA ligase        

#### Etape 8.2.1 Remplacer la fonction par celle-ci

``` r
parse_pfam <- function(file) {
  df <- read.table(
    file,
    header = FALSE,
    comment.char = "#",
    fill = TRUE,
    stringsAsFactors = FALSE
  )
  
  df <- as.data.frame(df)

  df %>%
    dplyr::mutate(
      OG = stringr::str_extract(basename(file), "OG[0-9]+")
    ) %>%
    dplyr::transmute(
      OG = OG,
      domain = V1,              # nom du domaine Pfam
      protein = V4,             # protéine requête
      evalue = as.numeric(V7)   # E-value full sequence
    )
}
```

Puis

``` r
pfam_results <- purrr::map_dfr(pfam_with_hits, parse_pfam)
```

#### Etape 9- Filtrer les hits fiables

``` r
pfam_filtered <- pfam_results %>%
  dplyr::filter(evalue < 1e-5)
```

#### Etape 10- Résumé par orthogroup

``` r
pfam_summary <- pfam_filtered %>%
  dplyr::group_by(OG) %>%
  dplyr::summarise(
    domains = paste(unique(domain), collapse = "; "),
    n_hits = dplyr::n(),
    .groups = "drop"
  )

pfam_summary
```

    # A tibble: 4 × 3
      OG        domains                                 n_hits
      <chr>     <chr>                                    <int>
    1 OG0023718 tRNA-synt_1g; tRNA-synt_1; tRNA-synt_1e     11
    2 OG0023734 Vps5; PX                                     6
    3 OG0023743 Ran-binding                                  2
    4 OG0023752 MMR_HSR1; YchF-GTPase_C                      3

#### Overall result: Out of 36 OG: 30 no known domains, 6 annotated, 4 genuinely informative (after filtering)

Among the orthogroups specific to the local isolates, only a small
subset exhibited conserved Pfam domains. These included proteins
involved in core cellular functions (e.g., translation), intracellular
trafficking (Vps5), nuclear transport (Ran-bindind proteins), and
regulatory GTPases. The mayority of orthogroups lacked detectable
domains, suggesting a predominance of lineage-specific or rapidly
evolving proteins”.

## Reproducibility check

``` r
qc_summary <- data.frame(
  category = c(
    "Candidate orthogroups",
    "Orthogroups without Pfam hits",
    "Orthogroups with Pfam hits",
    "Orthogroups retained after filtering"
  ),
  count = c(
    length(pfam_files),
    length(pfam_files) - length(pfam_with_hits),
    length(pfam_with_hits),
    dplyr::n_distinct(pfam_filtered$OG)
  )
)

qc_summary
```

                                  category count
    1                Candidate orthogroups    36
    2        Orthogroups without Pfam hits    30
    3           Orthogroups with Pfam hits     6
    4 Orthogroups retained after filtering     4

## Export of annotation results

``` r
output_dir <- "../../results/pfam"

dir.create(output_dir, recursive = TRUE,
           showWarnings = FALSE)

write.table(
  pfam_results,
  file.path(output_dir, "pfam_all_hits.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  pfam_filtered,
  file.path(output_dir, "pfam_filtered_hits.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  pfam_summary,
  file.path(output_dir, "pfam_orthogroup_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)

write.table(
  qc_summary,
  file.path(output_dir, "pfam_qc_summary.tsv"),
  sep = "\t", row.names = FALSE, quote = FALSE
)
```
