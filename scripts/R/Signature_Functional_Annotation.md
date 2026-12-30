# Comparative Functional Signatures
Diana Franco

- [Libraries](#libraries)
- [Chargement des fichiers](#chargement-des-fichiers)
  - [Créer la base depuis EffectorP](#créer-la-base-depuis-effectorp)
  - [Ajouter SignalP](#ajouter-signalp)
  - [Ajouter CAZymes](#ajouter-cazymes)
  - [Ajouter DUF3435](#ajouter-duf3435)
  - [Ajouter les transporteurs](#ajouter-les-transporteurs)
    - [Normaliser les variables avec le meme
      dénominateur](#normaliser-les-variables-avec-le-meme-dénominateur)
    - [Mise en correspondance génomes: Feuilles de
      l’arbre](#mise-en-correspondance-génomes-feuilles-de-larbre)
  - [Preparation de données longues](#preparation-de-données-longues)
- [Interprétation :](#interprétation-)
  - [Diversité de signature et des annotations
    foctionnelles](#diversité-de-signature-et-des-annotations-foctionnelles)
    - [Signature DUF34_35](#signature-duf34_35)
    - [Protèines sécrétées:](#protèines-sécrétées)
    - [Effecteurs](#effecteurs)
    - [Transporteurs](#transporteurs)
    - [CAZymes](#cazymes)
- [Synthèse générale](#synthèse-générale)
  - [exporter](#exporter)

# Libraries

``` r
library(readr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ape)
library(ggtree)
```

# Chargement des fichiers

``` r
data_dir <- "../../example_data/functional_signatures"

sig <- read_csv(file.path(data_dir, "signalp_summary_final.csv"))
```

    Rows: 63 Columns: 3
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: ","
    chr (1): sample
    dbl (2): total_proteins, secreted_proteins

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
eff <- read_csv(file.path(data_dir, "effectorp_summary_panel.csv"))
```

    Rows: 61 Columns: 4
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: ","
    chr (1): Genome
    dbl (3): Total_proteins, Effectors, Percent_effectors

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
caz <- read_csv(file.path(data_dir, "cazyme_summary_panel.csv"))
```

    Rows: 62 Columns: 8
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: ","
    chr (1): Genome
    dbl (7): GH, GT, CE, PL, AA, CBM, Total_CAZymes

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
trans <- read_csv(file.path(data_dir, "Transporteur.csv"))
```

    Rows: 63 Columns: 2
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: ","
    chr (1): sample
    dbl (1): transporters

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
duf <- read.table(
  file.path(data_dir, "duf3435_summary.txt"),
  header = TRUE,
  stringsAsFactors = FALSE
)

map <- read_csv(file.path(data_dir, "mapping_accession.csv"))
```

    Rows: 62 Columns: 2
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: ","
    chr (2): Accession, Taxon

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

``` r
tree <- read.tree(
  file.path(data_dir, "SpeciesTree_taxa_unique_clean.txt")
)
```

En vérifiant les valeurs des deux isolats locaux, j’ai constaté une
incohérence entre les nombres affichés dans la figure et les données
sources. L’examen des fichiers a montré que certaines variables étaient
normalisées avec des dénominateurs différents selon les outils. J’ai
donc reconstruit un tableau maître à partir des fichiers sources et
recalculé les variables normalisées afin d’obtenir une représentation
cohérente et biologiquement interprétable.

``` r
nrow(sig)
```

    [1] 63

``` r
nrow(eff)
```

    [1] 61

``` r
nrow(caz)
```

    [1] 62

``` r
nrow(duf)
```

    [1] 61

``` r
nrow(trans)
```

    [1] 63

``` r
colnames(sig)
```

    [1] "sample"            "total_proteins"    "secreted_proteins"

``` r
colnames(eff)
```

    [1] "Genome"            "Total_proteins"    "Effectors"        
    [4] "Percent_effectors"

``` r
colnames(caz)
```

    [1] "Genome"        "GH"            "GT"            "CE"           
    [5] "PL"            "AA"            "CBM"           "Total_CAZymes"

``` r
colnames(duf)
```

    [1] "Species"        "DUF3435_hits"   "Total_proteins"

``` r
colnames(trans)
```

    [1] "sample"       "transporters"

## Créer la base depuis EffectorP

``` r
master_clean <- eff %>%
  transmute(
    sample = Genome,
    total_proteins = Total_proteins,
    effectors = Effectors,
    percent_effectors = Percent_effectors
  )

nrow(master_clean)
```

    [1] 61

``` r
head(master_clean)
```

    # A tibble: 6 × 4
      sample          total_proteins effectors percent_effectors
      <chr>                    <dbl>     <dbl>             <dbl>
    1 GCA_000350065.2          39797      8441              21.2
    2 GCA_000446055.1          53447     14793              27.7
    3 GCA_001563115.1          44913     11958              26.6
    4 GCA_001563125.1          44808     12241              27.3
    5 GCA_001563135.1          42961     11447              26.6
    6 GCA_001625285.1          50377     14321              28.4

## Ajouter SignalP

``` r
master_clean <- master_clean %>%
  left_join(
    sig %>% select(sample, secreted_proteins),
    by = "sample"
  )

nrow(master_clean)
```

    [1] 61

``` r
sum(is.na(master_clean$secreted_proteins))
```

    [1] 0

``` r
master_clean %>%
  filter(is.na(secreted_proteins)) %>%
  select(sample)
```

    # A tibble: 0 × 1
    # ℹ 1 variable: sample <chr>

``` r
master_clean %>%
  filter(sample %in% c("c23303msp2", "c2466p11"))
```

    # A tibble: 2 × 5
      sample     total_proteins effectors percent_effectors secreted_proteins
      <chr>               <dbl>     <dbl>             <dbl>             <dbl>
    1 c23303msp2          63383     14482              22.8                19
    2 c2466p11            62276     12497              20.1                21

## Ajouter CAZymes

``` r
master_clean <- master_clean %>%
  left_join(
    caz %>% rename(sample = Genome),
    by = "sample"
  )

nrow(master_clean)
```

    [1] 61

``` r
sum(is.na(master_clean$Total_CAZymes))
```

    [1] 0

``` r
master_clean %>%
  filter(is.na(Total_CAZymes)) %>%
  select(sample)
```

    # A tibble: 0 × 1
    # ℹ 1 variable: sample <chr>

``` r
master_clean %>%
  filter(sample %in% c("c23303msp2", "c2466p11")) %>%
  select(sample, total_proteins, secreted_proteins, effectors, GH, GT, CE, PL, AA, CBM, Total_CAZymes)
```

    # A tibble: 2 × 11
      sample     total_proteins secreted_proteins effectors    GH    GT    CE    PL
      <chr>               <dbl>             <dbl>     <dbl> <dbl> <dbl> <dbl> <dbl>
    1 c23303msp2          63383                19     14482   214    77    44    26
    2 c2466p11            62276                21     12497   214    77    44    26
    # ℹ 3 more variables: AA <dbl>, CBM <dbl>, Total_CAZymes <dbl>

## Ajouter DUF3435

``` r
master_clean <- master_clean %>%
  left_join(
    duf %>% select(Species, DUF3435_hits),
    by = c("sample" = "Species")
  )

nrow(master_clean)
```

    [1] 61

``` r
sum(is.na(master_clean$DUF3435_hits))
```

    [1] 0

``` r
master_clean %>%
  filter(is.na(DUF3435_hits)) %>%
  select(sample)
```

    # A tibble: 0 × 1
    # ℹ 1 variable: sample <chr>

## Ajouter les transporteurs

``` r
master_clean <- master_clean %>%
  left_join(
    trans %>%
      select(sample, transporters),
    by = "sample"
  )
```

### Normaliser les variables avec le meme dénominateur

``` r
master_clean <- master_clean %>%
  mutate(
    secreted_per_1000 = secreted_proteins / total_proteins * 1000,
    effectors_per_1000 = effectors / total_proteins * 1000,
    transporters_per_1000 = transporters / total_proteins * 1000,
    DUF3435_per_1000 = DUF3435_hits / total_proteins * 1000
  )

master_clean %>%
  filter(sample %in% c("c23303msp2", "c2466p11")) %>%
  select(sample, total_proteins, secreted_per_1000,
         effectors_per_1000, transporters_per_1000, DUF3435_per_1000)
```

    # A tibble: 2 × 6
      sample     total_proteins secreted_per_1000 effectors_per_1000
      <chr>               <dbl>             <dbl>              <dbl>
    1 c23303msp2          63383             0.300               228.
    2 c2466p11            62276             0.337               201.
    # ℹ 2 more variables: transporters_per_1000 <dbl>, DUF3435_per_1000 <dbl>

### Mise en correspondance génomes: Feuilles de l’arbre

``` r
# 1) étiquette de base : accession -> taxon (+ 3 cas manuels)
master_lab <- master_clean %>%
  left_join(map, by = c("sample" = "Accession")) %>%
  mutate(base_label = case_when(
    sample == "c23303msp2"     ~ "C.sp_c23303msp2",
    sample == "c2466p11"       ~ "C.sp_c2466p11",
    sample == "C_higginsianum" ~ "C.higginsianum",
    TRUE                       ~ Taxon
  ))

# 2) normalisation déterministe vers l'orthographe des feuilles de l'arbre
norm_label <- function(x) {
  x <- sub("_+$", "", x)                                  # underscores finaux
  x <- gsub("C.higgisianum", "C.higginsianum", x, fixed = TRUE)
  x <- gsub("IMI349063",     "IMI_349063",     x, fixed = TRUE)
  x <- gsub("M1.001",        "M1001",          x, fixed = TRUE)
  x <- gsub("_PJ7",          " PJ7",           x, fixed = TRUE)
  x <- gsub("SAR1099",       "SAR 10 99",      x, fixed = TRUE)  # 1066/1075 déjà exacts
  x
}
master_lab <- master_lab %>% mutate(match_label = norm_label(base_label))
```

``` r
# 3) affectation à une feuille réelle de l'arbre.
#    Pour les grappes conspécifiques ambiguës on fournit l'ensemble des feuilles
#    candidates et on remplit gloutonnement (ordre déterministe).
assign_tip <- function(match_label, sample, tree_tips) {
  cand_sets <- list(
    "C.gloeosporioides"          = c("C.gloeosporioides_Cg-14", "C.gloeosporioides_Lc1"),
    "C.fioriniae PJ7"            = c("C.fioriniae PJ7", "C.fioriniae"),
    "C.higginsianum"             = c("C.higginsianum", "C.higginsianum_2", "C.higginsianum_3"),
    "C.higginsianum_IMI_349063"  = c("C.higginsianum", "C.higginsianum_2", "C.higginsianum_3")
  )
  out   <- rep(NA_character_, length(match_label))
  taken <- character(0)
  ord   <- order(match_label, sample)                     # déterministe
  for (i in ord) {
    ml    <- match_label[i]
    cands <- if (!is.null(cand_sets[[ml]])) cand_sets[[ml]] else ml
    free  <- setdiff(intersect(cands, tree_tips), taken)
    if (length(free) > 0) { out[i] <- free[1]; taken <- c(taken, free[1]) }
  }
  out
}

master_tree <- master_lab %>%
  mutate(tip = assign_tip(match_label, sample, tree$tip.label))

# diagnostic : ce qui n'a pas pu être placé / feuilles sans donnée
dropped   <- master_tree %>% filter(is.na(tip)) %>% pull(sample)
empty_tip <- setdiff(tree$tip.label, master_tree$tip)
cat("Génomes non placés :", if (length(dropped))   paste(dropped, collapse = ", ")   else "aucun", "\n")
```

    Génomes non placés : GCA_028654355.1, GCF_027942845.1 

``` r
cat("Feuilles sans donnée :", if (length(empty_tip)) paste(empty_tip, collapse = ", ") else "aucune", "\n")
```

    Feuilles sans donnée : C.fioriniaePJ7, C.higginsianum_3, C.sp_SAR1099 

``` r
# tableau final pour la figure : 1 ligne par feuille placée
master_plot <- master_tree %>% filter(!is.na(tip))

# on élague l'arbre aux feuilles effectivement présentes -> alignement 1:1 garanti
tree_plot <- ape::keep.tip(tree, master_plot$tip)

# ordre des feuilles (bas -> haut) tel que tracé par ggtree
tip_order <- ggtree(tree_plot)$data %>%
  filter(isTip) %>% arrange(y) %>% pull(label)

master_plot <- master_plot %>%
  mutate(tip = factor(tip, levels = tip_order))

nrow(master_plot)   # 62 feuilles alignées
```

    [1] 59

## Preparation de données longues

``` r
# Annotations simples (pour 1 000 protéines)
# Annotations simples (pour 1 000 protéines)
annot_long <- master_plot %>%
  select(tip, DUF3435_per_1000, secreted_per_1000,
         effectors_per_1000, transporters_per_1000) %>%
  pivot_longer(-tip, names_to = "annotation", values_to = "value") %>%
  mutate(annotation = dplyr::recode(annotation,
            DUF3435_per_1000      = "DUF3435",
            secreted_per_1000     = "Secreted proteins",
            effectors_per_1000    = "Effectors",
            transporters_per_1000 = "Transporters"),
         annotation = factor(annotation,
            levels = c("DUF3435", "Secreted proteins",
                       "Effectors", "Transporters")))

# CAZymes (comptes bruts, empilés par famille)
caz_long <- master_plot %>%
  select(tip, GH, GT, CE, PL, AA, CBM) %>%
  pivot_longer(c(GH, GT, CE, PL, AA, CBM),
               names_to = "CAZyme_family", values_to = "value") %>%
  mutate(CAZyme_family = factor(CAZyme_family,
            levels = c("GH", "GT", "CE", "PL", "AA", "CBM")))
```

#### Panneaux

``` r
# Couleurs = palette ggplot par défaut, fixées explicitement pour reproductibilité
col_annot <- c("DUF3435"             = "#F8766D",
               "Secreted proteins" = "#7CAE00",
               "Effectors"          = "#00BFC4",
               "Transporters"       = "#C77CFF")
col_caz   <- c(GH = "#F8766D", GT = "#B79F00", CE = "#00BA38",
               PL = "#00BFC4", AA = "#619CFF", CBM = "#F564E3")

# --- arbre ---
# hexpand() agrandit l'axe horizontal pour laisser la place aux noms de feuilles
p_tree <- ggtree(tree_plot) +
  geom_tiplab(size = 2) +
  theme_tree2() +
  ggtree::hexpand(0.4)

# --- annotations simples (4 facettes côte à côte) ---
p_annot <- ggplot(annot_long, aes(x = tip, y = value, fill = annotation)) +
  geom_col(width = 0.85, show.legend = FALSE) +
  coord_flip() +
  facet_wrap(~ annotation, nrow = 1, scales = "free_x") +
  scale_fill_manual(values = col_annot) +
  labs(x = NULL, y = "Count per 1,000 proteins") +
  theme_bw() +
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text   = element_text(face = "bold"))

# --- CAZymes (empilé) ---
p_cazy <- ggplot(caz_long, aes(x = tip, y = value, fill = CAZyme_family)) +
  geom_col(width = 0.85) +
  coord_flip() +
  facet_wrap(~ "CAZymes") +
  scale_fill_manual(values = col_caz) +
  labs(x = NULL, y = "Number of CAZymes", fill = "Family") +
  theme_bw() +
  theme(axis.text.y  = element_blank(),
        axis.ticks.y = element_blank(),
        strip.text   = element_text(face = "bold"),
        legend.position = "bottom")
```

#### Figure assemblée

``` r
p_final <- p_tree + p_annot + p_cazy +
  plot_layout(widths = c(3, 4, 1.4))

p_final
```

![](Signature_Functional_Annotation_files/figure-commonmark/unnamed-chunk-15-1.png)

# Interprétation :

## Diversité de signature et des annotations foctionnelles

Cette figure présente la distribution de plusieurs catégories
fonctionnelles dans les génomes du genre *Colletotrichum*. Afin de
comparer des génomes présentant des nombres de protéines prédits
différents, les protéines contenant le domaine DUF3435, les protéines
sécrétées, les effecteurs et les transporteurs ont été normalisés par le
nombre total de protéines prédites et exprimés pour 1 000 protéines. Les
CAZymes sont représentées en abondance totale et réparties selon leurs
principales familles enzymatiques.

### Signature DUF34_35

La première annotation correspond aux protéines contenant le domaine
DUF3435. Ce domaine est associé aux gènes « captain », considérés comme
les éléments moteurs des Starships, de grands éléments génétiques
mobiles récemment décrits chez les champignons. La détection de
protéines DUF3435 constitue donc un indicateur de la présence
potentielle de ces éléments dans les génomes.

Une variabilité importante est observée entre espèces. Les valeurs les
plus élevées atteignent environ 0,74 protéines DUF3435 pour 1 000
protéines prédites pour *C. destructivum* , alors que les deux isolats
locaux *c23303msp2 et c2466p11* présentent respectivement 0,17 et 0,18
protéines DUF3435 pour 1 000 protéines. Malgré leur appartenance au
complexe *destructivum*, ces deux isolats apparaissent donc relativement
pauvres en signatures potentielles de Starships. En revanche, *C.
destructivum* présente une densité plus élevée, suggérant une plus forte
représentation de ces éléments mobiles dans son génome.

### Protèines sécrétées:

Les protéines sécrétées regroupent l’ensemble des protéines exportées
hors de la cellule fongique. Elles jouent un rôle central dans les
interactions avec l’hôte, notamment dans la colonisation des tissus
végétaux et l’acquisition de nutriments. Les deux isolats locaux
présentent des valeurs faibles mais comparables, avec environ 0,29 et
0,33 protéines sécrétées pour 1 000 protéines. À l’inverse, *C.
destructivum* montre une proportion nettement plus élevée de 50.16.
Cette différence pourrait refléter une capacité potentiellement plus
importante à mobiliser des protéines impliquées dans les interactions
avec l’hôte, bien que cette hypothèse nécessiterait une analyse
fonctionnelle plus approfondie.

### Effecteurs

Les effecteurs constituent une sous-catégorie particulière de protéines
sécrétées capables de modifier les réponses de défense de la plante et
de favoriser l’infection. Les deux isolats locaux présentent
respectivement 228 et 201 effecteurs pour 1 000 protéines. Ces valeurs
restent inférieures à celles observées chez plusieurs espèces du genre
*Colletotrichum*, notamment *C. truncatum*, qui présente environ 259
effecteurs pour 1 000 protéines. Les valeurs observées chez les deux
isolats sont néanmoins proches de celles de *C. destructivum* avec 250
effecteurs pour 1 000 protéines. Ces résultats suggèrent que les génomes
du complexe *destructivum* possèdent un répertoire d’effecteurs
comparable à celui de nombreuses autres espèces du genre, sans
enrichissement particulièrement marqué. La diversité observée entre
espèces pourrait refléter des différences dans les stratégies
d’interaction avec leurs hôtes respectifs.

### Transporteurs

Les transporteurs membranaires assurent les échanges de molécules entre
la cellule fongique et son environnement. Ils interviennent notamment
dans l’acquisition de nutriments, la détoxification et l’adaptation aux
conditions environnementales. Les proportions observées montrent une
variabilité notable entre espèces. Les deux isolats locaux présentent
des valeurs relativement faibles, avec 5,06 et 5,20 transporteurs pour 1
000 protéines, alors que *C. destructivum* atteint environ 10,15
transporteurs pour 1 000 protéines. Cette différence suggère que les
espèces du complexe *destructivum* peuvent présenter des capacités
contrastées en matière de transport membranaire, bien que la
signification fonctionnelle de cette variation reste à préciser. Une
analyse détaillée des familles de transporteurs concernées serait
nécessaire pour déterminer si certaines fonctions particulières sont
enrichies ou réduites

### CAZymes

Les CAZymes (Carbohydrate-Active Enzymes) regroupent les enzymes
impliquées dans la synthèse, la modification ou la dégradation des
glucides. Chez les champignons phytopathogènes, elles jouent un rôle
majeur dans la dégradation des parois cellulaires végétales. Les deux
isolats locaux possèdent respectivement 447 et 449 CAZymes, des valeurs
nettement inférieures à celles observées chez *C. destructivum* (774
CAZymes). Malgré cette différence quantitative, la composition globale
des répertoires enzymatiques reste relativement conservée. Dans
l’ensemble des génomes étudiés, les glycoside hydrolases (GH)
constituent la famille dominante, suivies des glycosyltransférases (GT)
et des enzymes auxiliaires (AA). Cette conservation de la structure
fonctionnelle suggère que les principales capacités de dégradation et de
transformation des polysaccharides végétaux sont partagées au sein du
genre *Colletotrichum*, bien que leur ampleur puisse varier entre
espèces

# Synthèse générale

Dans l’ensemble, les deux isolats locaux présentent des profils
fonctionnels très proches l’un de l’autre, ce qui est cohérent avec leur
forte proximité phylogénomique et leur ANI de 99,8 %. Ils se distinguent
toutefois de *C. destructivum* par une plus faible abondance de
protéines contenant le domaine DUF3435 ainsi que par des répertoires
réduits en protéines sécrétées, transporteurs et CAZymes. Les
différences observées pour les effecteurs sont plus modérées, les deux
isolats conservant des proportions comparables à celles de *C.
destructivum* après normalisation.

Ces résultats suggèrent que, malgré leur proximité phylogénétique, les
deux isolats locaux possèdent une organisation fonctionnelle distincte
de celle observée chez *C. destructivum*. Les écarts les plus marqués
concernent les signatures associées aux Starships et plusieurs
catégories de protéines impliquées dans les interactions avec
l’environnement ou l’hôte. Cette observation est cohérente avec
l’hypothèse selon laquelle ces isolats pourraient représenter une lignée
génétiquement différenciée au sein du complexe *destructivum*, tout en
conservant les caractéristiques générales associées au mode de vie
phytopathogène du genre *Colletotrichum*.

## exporter

``` r
output_dir <- "../../results/functional_signatures/validation"

ggsave(
  file.path(output_dir,
            "Figure_signature_annotations_fonctionnelles.png"),
  plot = p_final,
  width = 18,
  height = 10,
  units = "in",
  dpi = 600
)

ggsave(
  file.path(output_dir,
            "Figure_signature_annotations_fonctionnelles.pdf"),
  plot = p_final,
  width = 18,
  height = 10,
  units = "in",
  dpi = 600
)
```

##### Regarder les deux isolats

``` r
master_plot %>%
  filter(sample %in% c("c23303msp2", "c2466p11")) %>%
  select(
    sample,
    total_proteins,
    secreted_proteins,
    effectors,
    transporters,
    Total_CAZymes,
    secreted_per_1000,
    effectors_per_1000,
    transporters_per_1000
  )
```

    # A tibble: 2 × 9
      sample   total_proteins secreted_proteins effectors transporters Total_CAZymes
      <chr>             <dbl>             <dbl>     <dbl>        <dbl>         <dbl>
    1 c23303m…          63383                19     14482          321           447
    2 c2466p11          62276                21     12497          324           449
    # ℹ 3 more variables: secreted_per_1000 <dbl>, effectors_per_1000 <dbl>,
    #   transporters_per_1000 <dbl>

``` r
master_clean %>%
  select(
    sample,
    total_proteins,
    DUF3435_hits,
    DUF3435_per_1000,
    secreted_proteins,
    secreted_per_1000,
    effectors,
    effectors_per_1000,
    transporters,
    transporters_per_1000,
    Total_CAZymes
  ) %>%
  arrange(desc(DUF3435_per_1000))
```

    # A tibble: 61 × 11
       sample         total_proteins DUF3435_hits DUF3435_per_1000 secreted_proteins
       <chr>                   <dbl>        <int>            <dbl>             <dbl>
     1 GCF_034447905…          36399           27            0.742              1826
     2 GCA_032988895…          56515           35            0.619              2111
     3 GCF_030913485…          46564           27            0.580              1771
     4 GCA_030867335…          41736           24            0.575              1606
     5 GCA_004367215…          45351           23            0.507              1591
     6 GCA_030867225…          40061           19            0.474              1400
     7 GCF_001672515…          31776           15            0.472              1704
     8 GCA_004920355…          32055           15            0.468              1649
     9 GCF_030869305…          45805           21            0.458              1933
    10 GCF_022836535…          43892           20            0.456              1241
    # ℹ 51 more rows
    # ℹ 6 more variables: secreted_per_1000 <dbl>, effectors <dbl>,
    #   effectors_per_1000 <dbl>, transporters <dbl>, transporters_per_1000 <dbl>,
    #   Total_CAZymes <dbl>

##### Table_Interpretation

``` r
table_interpretation <- master_clean %>%
  select(
    sample,
    DUF3435_hits,
    DUF3435_per_1000,
    secreted_per_1000,
    effectors_per_1000,
    transporters_per_1000,
    Total_CAZymes
  ) %>%
  arrange(desc(DUF3435_per_1000))

write.csv(
  table_interpretation,
  file.path(output_dir,
            "table_interpretation_annotations.csv"),
  row.names = FALSE
)
```
