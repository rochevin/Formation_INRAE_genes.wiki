
# Gene Enrichment Analysis with `ClusterProfiler`

## Librairies

``` r
require(tidyverse)
require(readxl)
require(clusterProfiler)
require(ReactomePA)
require(DOSE)
require(AnnotationHub)
require(BiocHubsShiny)
require(biomaRt)
require(ensembldb)
require(rbioapi)
require(enrichplot)
require(pathview)
require(patchwork)
```

## Pre-processing

### BioMart

### Check datasets availables

``` r
require(biomaRt)
listMarts()
```

                   biomart                version
    1 ENSEMBL_MART_ENSEMBL      Ensembl Genes 109
    2   ENSEMBL_MART_MOUSE      Mouse strains 109
    3     ENSEMBL_MART_SNP  Ensembl Variation 109
    4 ENSEMBL_MART_FUNCGEN Ensembl Regulation 109

``` r
mart <- biomaRt::useMart(biomart="ENSEMBL_MART_ENSEMBL")
listEnsembl(mart=mart)
```

            biomart                version
    1         genes      Ensembl Genes 109
    2 mouse_strains      Mouse strains 109
    3          snps  Ensembl Variation 109
    4    regulation Ensembl Regulation 109

``` r
ensembl <- useEnsembl(biomart = "genes")
listDatasets(ensembl) %>% head()
```

                           dataset                           description
    1 abrachyrhynchus_gene_ensembl Pink-footed goose genes (ASM259213v1)
    2     acalliptera_gene_ensembl      Eastern happy genes (fAstCal1.2)
    3   acarolinensis_gene_ensembl       Green anole genes (AnoCar2.0v2)
    4    acchrysaetos_gene_ensembl       Golden eagle genes (bAquChr1.2)
    5    acitrinellus_gene_ensembl        Midas cichlid genes (Midas_v5)
    6    amelanoleuca_gene_ensembl       Giant panda genes (ASM200744v2)
          version
    1 ASM259213v1
    2  fAstCal1.2
    3 AnoCar2.0v2
    4  bAquChr1.2
    5    Midas_v5
    6 ASM200744v2

``` r
ensembl <- useDataset(dataset = "sscrofa_gene_ensembl", mart = ensembl)
```

If the dataset is known in advance:

``` r
ensembl <- useEnsembl(biomart = "genes", dataset = "sscrofa_gene_ensembl")
```

### Query in `biomaRt`

The `getBM()` function is the primary query function in biomaRt.

It has four main arguments:

- `attributes`: is a vector of attributes that one wants to retrieve (=
  the output of the query).
- `filters`: is a vector of filters that one wil use as input to the
  query.
- `values`: a vector of values for the filters. In case multple filters
  are in use, the values argument requires a list of values where each
  position in the list corresponds to the position of the filters in the
  filters argument (see examples below).
- `mart`: is an object of class Mart, which is created by the
  `useEnsembl()` function.

### Retrieve attributes and filters to query `ensembl`:

``` r
filters = listFilters(ensembl)
filters %>% head()
```

                 name              description
    1 chromosome_name Chromosome/scaffold name
    2           start                    Start
    3             end                      End
    4          name_2                Name 2033
    5      qtl_region               Qtl region
    6          strand                   Strand

``` r
attributes = listAttributes(ensembl)
attributes %>% head()
```

                               name                  description         page
    1               ensembl_gene_id               Gene stable ID feature_page
    2       ensembl_gene_id_version       Gene stable ID version feature_page
    3         ensembl_transcript_id         Transcript stable ID feature_page
    4 ensembl_transcript_id_version Transcript stable ID version feature_page
    5            ensembl_peptide_id            Protein stable ID feature_page
    6    ensembl_peptide_id_version    Protein stable ID version feature_page

### Build my own background genes

We can load the dataset we have :

``` r
background.genes <- readxl::read_xlsx("data_rna/bgd.xlsm")
```

Or use the database directly to fetch the genes :

``` r
background.genes.2 <- getBM(attributes = c("ensembl_gene_id","ensembl_transcript_id","hgnc_symbol"),
      mart = ensembl)
```

Or using AnnotationHub

## AnnotationHub

### Get proper annotation for `AnnotationHub` using `BiocHubsShiny`:

The `BiocHubsShiny` package allows users to visually explore the
`AnnotationHub` and `ExperimentHub` resources via shiny. It provides a
tabular display of the available resources with the ability to filter
and search through the column fields.[^1]

``` r
BiocHubsShiny::BiocHubsShiny()
```

## AnnotationHub

Paste the code from `BiocHubsShiny` and get the `EnsemblDB` object

``` r
## Make sure BiocManager is installed
if (!require('BiocManager', quietly = TRUE))
    install.packages('BiocManager')

## Make sure AnnotationHub is installed
if (!require("AnnotationHub", quietly = TRUE))
    BiocManager::install("AnnotationHub")

## Use this code to download the resource
library("AnnotationHub")

hub <- AnnotationHub()
ens.db <- hub[['AH109459']]
```

    loading from cache

``` r
ens.db
```

    EnsDb for Ensembl:
    |Backend: SQLite
    |Db type: EnsDb
    |Type of Gene ID: Ensembl Gene ID
    |Supporting package: ensembldb
    |Db created by: ensembldb package from Bioconductor
    |script_version: 0.3.7
    |Creation time: Sun Oct 30 02:10:48 2022
    |ensembl_version: 108
    |ensembl_host: localhost
    |Organism: Sus scrofa
    |taxonomy_id: 9823
    |genome_build: Sscrofa11.1
    |DBSCHEMAVERSION: 2.2
    | No. of genes: 35670.
    | No. of transcripts: 60273.
    |Protein data available.

``` r
background.genes.3 <- transcripts(ens.db)
```

## Load datasets

``` r
files_names <- list.files("data_rna",pattern="xlsx",full.names = T)
files_prefix <- str_remove(basename(files_names),".xlsx")
datafiles <- files_names %>% map(read_xlsx) %>% 
  setNames(files_prefix)


#  comparaison entre l’expression  à 90 jours de gestation et 110 jours de gestation

gestation_data_reduced <- datafiles[["differential_transcript_for_gestation_model_FC_0.6"]]
gestation_data_full <- datafiles[["differential_transcript_for_gestation_model_FC"]]


# comparaison entre 2 races porcines : la race Large White et la race Meishan.

genotype_data_reduced <- datafiles[["DEG_for_mother_genotype_model_endometrium_FC_0.6"]]
genotype_data_full <- datafiles[["DEG_for_mother_genotype_model_endometrium_FC"]]

## 4 fichiers issus de transcrits en interaction avec les 2 facteurs et regroupés en cluster d’expression avec la fonction degPatterns

data_clusters <- datafiles[str_detect(files_prefix,"cluster")] %>% bind_rows(.id="Clusters") %>%
  mutate(Clusters = str_extract(Clusters,"cluster[0-9]+"))
```

We also need to load the whole dataset

``` r
full_dataset <- read_tsv("data_rna/FC_for__all_transcript_filtred.csv")
```

    Rows: 28939 Columns: 7
    ── Column specification ────────────────────────────────────────────────────────
    Delimiter: "\t"
    chr (4): transcript_id, gene_id, gene_biotype, gene_name_combine_biomart
    dbl (3): log2FC_gestation, log2FC_genotype, AveExpr

    ℹ Use `spec()` to retrieve the full column specification for this data.
    ℹ Specify the column types or set `show_col_types = FALSE` to quiet this message.

## `clusterProfiler`

We will take only one dataset but feel free to take the one you want:

``` r
de_genes <- gestation_data_reduced
```

And then we will build the `orgDB` object using annotationHub

``` r
hub <- AnnotationHub()

## Select rows in the table
org.db <- hub[['AH111577']]
```

    loading from cache

``` r
org.db
```

    OrgDb object:
    | DBSCHEMAVERSION: 2.1
    | Db type: OrgDb
    | Supporting package: AnnotationDbi
    | DBSCHEMA: PIG_DB
    | ORGANISM: Sus scrofa
    | SPECIES: Pig
    | EGSOURCEDATE: 2023-Mar05
    | EGSOURCENAME: Entrez Gene
    | EGSOURCEURL: ftp://ftp.ncbi.nlm.nih.gov/gene/DATA
    | CENTRALID: EG
    | TAXID: 9823
    | GOSOURCENAME: Gene Ontology
    | GOSOURCEURL: http://current.geneontology.org/ontology/go-basic.obo
    | GOSOURCEDATE: 2023-01-01
    | GOEGSOURCEDATE: 2023-Mar05
    | GOEGSOURCENAME: Entrez Gene
    | GOEGSOURCEURL: ftp://ftp.ncbi.nlm.nih.gov/gene/DATA
    | KEGGSOURCENAME: KEGG GENOME
    | KEGGSOURCEURL: ftp://ftp.genome.jp/pub/kegg/genomes
    | KEGGSOURCEDATE: 2011-Mar15
    | UNIPROTGOSOURCENAME: UNIPROTGO
    | UNIPROTGOSOURCEDATE: Mon Mar 13 17:07:04 2023
    | UNIPROTGOSOURCEURL: ftp://ftp.uniprot.org/pub/databases/uniprot/current_release/knowledgebase/idmapping/idmapping_selected.tab.gz


    Please see: help('select') for usage information

No `ENSEMBL` ids for this species ????

``` r
keytypes(org.db)
```

     [1] "ACCNUM"      "ALIAS"       "ENTREZID"    "ENZYME"      "EVIDENCE"   
     [6] "EVIDENCEALL" "GENENAME"    "GENETYPE"    "GO"          "GOALL"      
    [11] "ONTOLOGY"    "ONTOLOGYALL" "PATH"        "PMID"        "REFSEQ"     
    [16] "SYMBOL"      "UNIPROT"    

SO let’s convert:

``` r
conv1 <- select(ens.db, keys=de_genes$gene_id,columns=c("GENEID","ENTREZID"),keytype = "GENEID")

de_genes <- de_genes %>% left_join(conv1,by=c("gene_id"="GENEID")) %>% 
  mutate(ENTREZID = as.character(ENTREZID))
```

### Gene classification based on GO distribution at a specific level

``` r
ggo <- groupGO(gene     = de_genes$ENTREZID,
               OrgDb        = org.db,
               ont          = "BP",
               keyType = "ENTREZID",
               level    = 3,
               readable = TRUE)
ggo
```

    GO BP Profiles at level 3 of 227 Sus scrofa genes 

``` r
ggo %>% as_tibble()
```

    # A tibble: 523 × 5
       ID         Description                                 Count GeneRatio geneID
       <chr>      <chr>                                       <int> <chr>     <chr> 
     1 GO:0019953 sexual reproduction                             3 3/141     "FOLR…
     2 GO:0019954 asexual reproduction                            0 0/141     ""    
     3 GO:0022414 reproductive process                            7 7/141     "CYP1…
     4 GO:0032504 multicellular organism reproduction             2 2/141     "FOLR…
     5 GO:0032505 reproduction of a single-celled organism        0 0/141     ""    
     6 GO:0075325 spore dispersal                                 0 0/141     ""    
     7 GO:1990277 parasexual reproduction with cellular fusi…     0 0/141     ""    
     8 GO:0001776 leukocyte homeostasis                           2 2/141     "GPR1…
     9 GO:0002200 somatic diversification of immune receptors     0 0/141     ""    
    10 GO:0002252 immune effector process                         5 5/141     "C3/L…
    # ℹ 513 more rows

### GO over-representation analysis

``` r
bg.unique.ENTREZ <- select(ens.db, keys=background.genes$transcript_id,columns=c("TXID","ENTREZID"),keytype = "TXID") %>% drop_na() %>% pull(ENTREZID) %>% unique() %>% as.character()
```

The clusterProfiler package implements `enrichGO()` for gene ontology
over-representation test.

``` r
ego <- enrichGO(gene          = de_genes$ENTREZID,
                universe      = bg.unique.ENTREZ,
                OrgDb         = org.db,
                keyType = "ENTREZID",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 1,
                qvalueCutoff  = 1,
                readable      = TRUE)

ego %>% as_tibble()
```

    # A tibble: 1,422 × 9
       ID        Description GeneRatio BgRatio  pvalue p.adjust  qvalue geneID Count
       <chr>     <chr>       <chr>     <chr>     <dbl>    <dbl>   <dbl> <chr>  <int>
     1 GO:00082… glucocorti… 4/71      11/5689 6.88e-6  0.00979 0.00851 HSD11…     4
     2 GO:00082… steroid me… 7/71      88/5689 9.93e-5  0.0706  0.0614  HSD11…     7
     3 GO:00069… phagocytos… 3/71      11/5689 2.86e-4  0.120   0.105   AIF1/…     3
     4 GO:00060… alcohol me… 7/71      107/56… 3.38e-4  0.120   0.105   HSD11…     7
     5 GO:00071… cell adhes… 12/71     322/56… 5.48e-4  0.124   0.108   FOLR3…    12
     6 GO:00990… plasma mem… 3/71      14/5689 6.14e-4  0.124   0.108   AIF1/…     3
     7 GO:19016… organic hy… 8/71      158/56… 7.14e-4  0.124   0.108   HSD11…     8
     8 GO:00103… membrane i… 3/71      15/5689 7.61e-4  0.124   0.108   AIF1/…     3
     9 GO:00026… positive r… 6/71      89/5689 7.84e-4  0.124   0.108   IGF2/…     6
    10 GO:00508… positive r… 6/71      92/5689 9.34e-4  0.128   0.111   IGF2/…     6
    # ℹ 1,412 more rows

What happen if we use a different background gene list:

``` r
conv2 <- select(ens.db, keys=full_dataset$transcript_id,columns=c("TXID","ENTREZID"),keytype = "TXID")

full_dataset <- full_dataset %>% left_join(conv2,by=c("transcript_id"="TXID")) %>% 
  mutate(ENTREZID = as.character(ENTREZID))



other.bg.unique <- full_dataset %>% drop_na() %>% pull(ENTREZID) %>% unique() 

ego <- enrichGO(gene          = de_genes$ENTREZID,
                universe      = other.bg.unique,
                OrgDb         = org.db,
                keyType = "ENTREZID",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 1,
                qvalueCutoff  = 1,
                readable      = TRUE)

ego %>% as_tibble()
```

    # A tibble: 1,370 × 9
       ID         Description GeneRatio BgRatio  pvalue p.adjust qvalue geneID Count
       <chr>      <chr>       <chr>     <chr>     <dbl>    <dbl>  <dbl> <chr>  <int>
     1 GO:0008202 steroid me… 7/71      67/4770 5.13e-5   0.0702 0.0604 HSD11…     7
     2 GO:0044281 small mole… 17/71     458/47… 2.86e-4   0.129  0.111  NOS2/…    17
     3 GO:0006066 alcohol me… 7/71      92/4770 3.84e-4   0.129  0.111  HSD11…     7
     4 GO:0007155 cell adhes… 12/71     264/47… 4.38e-4   0.129  0.111  FOLR3…    12
     5 GO:1901615 organic hy… 8/71      128/47… 5.56e-4   0.129  0.111  HSD11…     8
     6 GO:0099024 plasma mem… 3/71      12/4770 6.32e-4   0.129  0.111  AIF1/…     3
     7 GO:0002696 positive r… 6/71      74/4770 7.33e-4   0.129  0.111  IGF2/…     6
     8 GO:0010324 membrane i… 3/71      13/4770 8.12e-4   0.129  0.111  AIF1/…     3
     9 GO:0050867 positive r… 6/71      76/4770 8.45e-4   0.129  0.111  IGF2/…     6
    10 GO:0006909 phagocytos… 5/71      54/4770 1.14e-3   0.143  0.123  LEP/A…     5
    # ℹ 1,360 more rows

### Drop specific GO terms or level

The `enrichGO()` function tests the whole GO corpus and enriched result
may contains very general terms. With `dropGO()` function, user can
remove specific GO terms or GO level from results obtained from
`enrichGO()`.

### Test GO at sepcific level

The `enrichGO()` doesn’t contain parameter to restrict the test at
specific GO level. Instead, we provide a function, `gofilter()`, to
restrict the result at specific GO level.

### And `gseGO()` for Gene Set Enrichment Analysis

First, we create the geneList and convert the IDs:

``` r
geneList.gestation <- full_dataset %>% dplyr::filter(!is.na(ENTREZID)) %>% 
  dplyr::select(ENTREZID,log2FC_gestation) %>% arrange(desc(log2FC_gestation))%>% deframe()


geneList.genotype <- full_dataset %>% dplyr::filter(!is.na(ENTREZID)) %>% 
  dplyr::select(ENTREZID,log2FC_genotype) %>% arrange(desc(log2FC_genotype))%>% deframe()
```

``` r
gsego <- gseGO(geneList     = geneList.gestation,
             OrgDb        = org.db,
             ont          = "BP",
             keyType = "ENTREZID",
             pvalueCutoff = 0.05,
             verbose      = FALSE)


gsego %>% as_tibble()
```

    # A tibble: 13 × 11
       ID         Description setSize enrichmentScore   NES  pvalue p.adjust  qvalue
       <chr>      <chr>         <int>           <dbl> <dbl>   <dbl>    <dbl>   <dbl>
     1 GO:0006396 RNA proces…     310           0.415  1.70 1.24e-7 0.000354 3.37e-4
     2 GO:0045184 establishm…     368           0.392  1.61 5.39e-7 0.000770 7.33e-4
     3 GO:0015031 protein tr…     347           0.391  1.60 8.09e-7 0.000771 7.33e-4
     4 GO:0006397 mRNA proce…     144           0.493  1.87 3.54e-6 0.00253  2.41e-3
     5 GO:0046907 intracellu…     388           0.360  1.49 9.36e-6 0.00535  5.09e-3
     6 GO:0008380 RNA splici…     134           0.487  1.82 2.26e-5 0.0105   1.00e-2
     7 GO:0006886 intracellu…     217           0.414  1.65 2.57e-5 0.0105   1.00e-2
     8 GO:0006368 transcript…      20           0.803  2.10 5.64e-5 0.0201   1.92e-2
     9 GO:0071705 nitrogen c…     451           0.327  1.39 1.05e-4 0.0334   3.18e-2
    10 GO:0097190 apoptotic …     140           0.437  1.65 1.44e-4 0.0410   3.91e-2
    11 GO:0022613 ribonucleo…     149           0.440  1.67 1.87e-4 0.0417   3.97e-2
    12 GO:0051649 establishm…     484           0.320  1.39 1.73e-4 0.0417   3.97e-2
    13 GO:0016310 phosphoryl…     500           0.311  1.36 1.89e-4 0.0417   3.97e-2
    # ℹ 3 more variables: rank <dbl>, leading_edge <chr>, core_enrichment <chr>

### Of course Gene IDs may be hard to understands

``` r
setReadable(gsego, OrgDb = org.db, keyType="ENTREZID") %>% as_tibble() %>% pull(core_enrichment)
```

     [1] "U2SURP/RCL1/RBFOX2/ESRP1/USP39/PNN/TRMT10A/CSTF2/DNAJC24/GPAT2/LEO1/LUC7L/RBM3/MBNL3/NSA2/ADAT1/BUD31/NUDT21/AFF2/PTBP3/PRPF19/AFF2/RPS7/RPRD1B/MBNL1/TSN/NHP2/POP4/TPRKB/TPRKB/AHCYL1/TRIT1/APOBEC1/WDR83/SON/THOC7/WTAP/LOC102162486/LSM2/POP7/DYRK1A/SLC38A2/RBM41/NPM3/RBM42/SNRPC/HSD17B10/RBFOX2/TRIT1/FTSJ1/SUGP2/PIK3R1/TXNL4A/USP39/THOC7/PQBP1/RBMX/PPIL3/FAM172A/MBNL1/SART3/RBM39/DDX52/RPL35/CMTR1/TPRKB/AHCYL1/TRMT10A/RPUSD3/LOC100519675/RPL35A/RBM25/RBFOX2/MBNL1/LOC100518848/RPS21/RPL26/RPUSD3/RPL35/RPS25/ESRP1/PRPF39/MRM1/HNRNPF/SNRPE/SNRNP27/MTFMT/LOC100524391/RPS6/FMR1/RRP36/RPL27/RBM26/DIMT1/TSNAX/SNRPE/SCAF11/INTS3/PRKRA/YJU2B/CDC40/SART3/RBM17/TSEN2/BMP4"                                                                                                                                                                                                                                                                                                                                                                                                                            
     [2] "SNX27/ZDHHC23/AP1B1/APPL1/PEX14/EMC9/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/AP4S1/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/IL-6/IL6/MLPH/APOD/RAB20/SNX27/VPS16/ADAM9/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/MYO6/CCN3/LOC100511343/KCNJ11/SNX2/INSIG1/EDNRB/RAB3C/SNX27/KCNB1/APOD/SNX9/RAB3B/RAB11A/RAB3B/CD74/SCAMP2/CD36/PPARG/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/PPARG/STX16/NOS2/NOS2"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                    
     [3] "SNX27/ZDHHC23/AP1B1/APPL1/PEX14/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/AP4S1/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/IL-6/IL6/MLPH/APOD/RAB20/SNX27/VPS16/ADAM9/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/MYO6/CCN3/LOC100511343/KCNJ11/SNX2/INSIG1/EDNRB/RAB3C/SNX27/KCNB1/APOD/SNX9/RAB3B/RAB11A/RAB3B/CD74/SCAMP2/CD36/PPARG/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/PPARG/STX16/NOS2/NOS2"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         
     [4] "RBFOX2/USP39/PNN/CSTF2/LEO1/LUC7L/RBM3/MBNL3/BUD31/NUDT21/PTBP3/PRPF19/RPRD1B/AHCYL1/APOBEC1/WDR83/SON/THOC7/WTAP/LOC102162486/LSM2/DYRK1A/RBM41/RBM42/SNRPC/RBFOX2/SUGP2/TXNL4A/USP39/THOC7/PQBP1/RBMX/FAM172A/RBM39/CMTR1/AHCYL1/RBM25/RBFOX2/PRPF39/SNRPE/SNRNP27/FMR1/RBM26/SNRPE/SCAF11/YJU2B/CDC40/RBM17/ZBTB7A/WTAP/THOC7/AHCYL1/SUGP2/METTL3/RBM5/PAN2/RBM5/CSTF2/LSM5/LOC102162486/ZRANB2/NOVA2/SF3B6/TRA2B/YJU2B/BUD31/CPSF3/RBM4/LSM1/PAPOLA/DDX39B/SON/STRAP/CSTF2/RBM5/SNRPD2/RBM41/RBM14/USP39/PPIL1/SRSF7/SNRPF/SF3B2/PRPF3/C1H9orf78/SMN1/TENT2"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                         
     [5] "SLC25A31/RAMP1/RAMP1/HSPA1L/VPS26A/AGK/FGF9/SEC22C/TMED6/SRPRA/AGK/RAB11FIP4/VIPAS39/ARL4D/PKIG/ZFAND2A/TICAM2/SNX32/HDAC6/SEC23A/STX7/STX19/AP4E1/KIF16B/TRIM23/NUP153/RAB9A/LMAN2/RAE1/SNX5/TMEM41B/INPP5K/HTATIP2/RAB9A/MYRIP/BICD1/CHMP3/OAZ3/CEP120/YIPF5/AP2B1/HHEX/AHCYL1/TRIM23/TRAPPC2/ERGIC3/RILPL1/NXT2/SRP19/BBS5/SLC1A1/PTPN11/CHMP5/APPL1/GOSR1/CHMP4C/STRADB/AP2B1/STX7/TMEM87A/TIMM22/TAMALIN/SLC25A4/NUP153/FAF2/RANBP1/YIPF6/AP3S2/DMTN/AP1S2/DMTN/HTATIP2/DENND2A/TMED1/SNX32/HSPA9/TXNIP/IFT74/CHMP2B/SNX10/SAR1B/CHTOP/SRP54/RINT1/PIK3R1/IPO8/PEX6/PREB/ZDHHC7/CDKN1B/SSR3/STX2/IPO8/HDAC6/CEP120/GOLGA7/STX6/RAB9A/AKIRIN2/PEX2/LOC100157391/IFT25/GOLGA7/NXT1/TRIM23/AHCYL1/STRADB/VPS29/RAB18/DERL3/CHCHD4/SCARB2/BICD1/TOMM40/HDAC6/SLC25A4"                                                                                                                                                                                                                                                                                                                                                   
     [6] "RBFOX2/ESRP1/USP39/PNN/LUC7L/RBM3/MBNL3/BUD31/AFF2/PTBP3/PRPF19/AFF2/MBNL1/WDR83/SON/WTAP/LOC102162486/LSM2/DYRK1A/SLC38A2/RBM41/RBM42/SNRPC/RBFOX2/SUGP2/PIK3R1/TXNL4A/USP39/PQBP1/RBMX/PPIL3/FAM172A/MBNL1/RBM39/RBM25/RBFOX2/MBNL1/ESRP1/PRPF39/HNRNPF/SNRPE/SNRNP27/FMR1/SNRPE/SCAF11/YJU2B/CDC40/RBM17/TSEN2/ZBTB8OS/ZBTB7A/MBNL1/WTAP/SUGP2/METTL3/RBM5/RBM5/LSM5/LOC102162486/ZRANB2/ESRP1/NOVA2/CLK1/SF3B6/TRA2B/YJU2B/BUD31/RBM4/DDX39B/SON/STRAP/TMBIM6/RBM5/SNRPD2/CLK4/RBM41/RBM14/USP39/PPIL1/SRSF7/SNRPF/SF3B2/PRPF3/C1H9orf78"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            
     [7] "RAMP1/RAMP1/HSPA1L/VPS26A/AGK/FGF9/TMED6/SRPRA/AGK/VIPAS39/ARL4D/PKIG/ZFAND2A/TICAM2/HDAC6/SEC23A/STX7/STX19/AP4E1/TRIM23/SNX5/INPP5K/MYRIP/OAZ3/AP2B1/AHCYL1/TRIM23/RILPL1/NXT2/SRP19/SLC1A1/PTPN11/APPL1/STRADB/AP2B1/STX7/TIMM22/TAMALIN/FAF2/AP3S2/DMTN/AP1S2/DMTN/TMED1/HSPA9/TXNIP/SNX10/SAR1B/SRP54/PIK3R1/IPO8/PEX6/PREB/ZDHHC7/SSR3/STX2/IPO8/HDAC6/GOLGA7/STX6/AKIRIN2/PEX2/LOC100157391/GOLGA7/NXT1/TRIM23/AHCYL1/STRADB/RAB18/DERL3/CHCHD4/SCARB2/TOMM40/HDAC6"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              
     [8] "ZMYND11/SKIC8/ELOA/LEO1"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                 
     [9] "SSTR1/SNX27/ZDHHC23/AP1B1/APPL1/PEX14/SFXN2/SLC44A1/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/LRRC8D/AP4S1/KCNJ10/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/RHCE/IL-6/IL6/SFXN2/MLPH/UPK3A/APOD/RAB20/SLC25A44/SNX27/VPS16/SFXN4/ADAM9/SLC1A5/ABCB9/HNRNPA2B1/SLC6A6/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/RHBG/SYT13/SYT17/MYO6/CCN3/SYT17/LOC100511343/RHCG/KCNJ11/SNX2/INSIG1/SLC7A2/EDNRB/SLC22A3/RAB3C/SNX27/KCNB1/SLC5A8/APOD/SNX9/RAB3B/SLC7A2/SLC43A2/RAB11A/RAB3B/EIF4A3/SLC6A6/CD74/SCAMP2/IGF2BP2/CD36/SLC28A2/SLC3A2/SLC6A2/SIDT1/PPARG/SLC7A10/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/KIF5C/PPARG/STX16/NOS2/SLC1A3/SLC1A3/SLC1A3/SLC1A3/IGF2BP1/NOS2"                                                                                                                                                                                                                                                                                                                                                                                                    
    [10] "SLC25A31/MAPK8IP1/ZMYND11/FGG/MCL1/SFRP1/THBS1/FGG/NFE2L2/P2RX7/S100A8/ATF3/TICAM1/RPS7/AR/RFFL/NR4A2/FAS/MAPK8IP1/SENP1/TOPORS/YBX3/CTSC/NR4A2/YBX3/SLC25A4/FAS/DDX3X/NFE2L2/FAM162A/NKX3-1/PLSCR3/PIK3R1/RIPK3/CTSH/MELK/PSMD10/SLC25A4/GGCT/PELI3/ING2/RPL26/SFRP2/BCL10/RFFL/CDKN2D/PARK7/TP53BP2/HYAL2/GSKIP/MDM2/SNAI2/EPHA2/PRKRA/FAM162A/BMP4/CHCHD10/SRPX/PYCARD"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                               
    [11] "RCL1/USP39/CINP/EIF4H/LUC7L/NSA2/PTGES3/RPS7/NHP2/LOC102162486/PTGES3/LSM2/POP7/DDX3X/NPM3/SNRPC/EBNA1BP2/SNU13/USP39/DDX52/RPL35/RPUSD3/LOC100519675/RPL35A/EIF3M/LOC100518848/RPS21/LOC100739087/RPL26/RPUSD3/RPL35/RPS25/PRPF39/CINP/SNRPE/RPLP0/CINP/PTGES3/RPS6/RRP36/RPL27/DIMT1/SNRPE/SCAF11/NOPCHAP1/NOPCHAP1/MTERF3"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                            
    [12] "PHETA2/ERGIC2/RAB35/TMEM14A/SCARB2/STX16/AP1G2/ROCK1/P2RY12/FYN/EML4/YIPF5/RAC2/CADPS2/ARF6/PEX19/AP4S1/SYTL1/VPS16/DDX19B/ARL4A/SNX16/SIRT7/ACAA2/RAB9A/DENND10/STX1A/PIP4K2A/SYN1/RGS14/KIF18A/TGFBRAP1/VPS16/NPC2/KIF22/KLHL20/CREB3L2/LAMTOR1/RHOBTB3/AP4S1/RAB9A/RAB9A/P2RX7/STARD4/ERGIC3/SLC66A2/TMEM230/STX16/HIP1R/UCHL1/LAMTOR1/RAB18/STXBP1/RAC2/LMNB1/SPRY1/SLC66A2/SLC25A6/CCNB1/CHTOP/SNX27/SLC66A2/ZDHHC23/RNF139/AP1B1/APPL1/PEX14/STXBP1/VPS16/SPDL1/HPS4/IL13RA2/VPS36/STX17/PLAA/VIPAS39/SNX16/UBXN2B/BBC3/RAP1B/AP4S1/KCNJ10/RAC2/TMEM201/BIRC5/ANKRD54/ZWINT/EML4/MLPH/APOD/MX1/RAB20/SNX27/VPS16/ATP6V1B2/TNPO3/ATP6V1H/LDLR/SEC61A2/APOD/MYO6/CFL1/MYO6/SLC17A7/DENND1C/RAB7B/RAC2/PLEKHF1/SNX2/PLD4/INSIG1/CYSLTR1/MX1/SLC22A3/ACTN4/RAB3C/SNX27/KCNB1/ACTN4/APOD/CLN5/SNX9/PLD1/ERGIC2/FES/SYN1/ATP6V0D2/RAB11A/RAB9A/KLHL20/ABCD3/TMEM201/CYSLTR1/CD74/ATP6V1H/PLEKHF1/KIF16B/SLC6A2/P2RY12/PPARG/COPA/SEC61A2/DNAJC6/VPS53/PLEKHF1/ADRA2A/CD84/DNAJC6/LEP/CITED1/PPARG/STX16"                                                                                                                 
    [13] "PIKFYVE/PFKM/KSR1/BMX/AKAP3/PRKG1/CDK20/CBL/ANG/CDK16/CDK7/GSK3B/RPS6KA3/CDK7/SEMA4D/ITPK1/HK3/TKFC/MELK/GCK/BMPR1B/IRAK1BP1/PIP4K2A/AKT3/PFKM/RGS14/FOXO1/DGKA/PTK2B/CDC25B/FMR1/HRC/NEDD9/GRK3/CDK7/DAZAP2/MAPK10/SOCS1/PEAK1/TLR2/NRP1/MAK/PRKCD/GRK3/CDC37/PIK3CD/NIBAN1/PI4KB/P2RX7/CHI3L1/PPIA/DSTYK/PDK1/NME4/HGF/ENO4/UCHL1/PTPN4/CBL/ROR2/PGAM1/GDF9/SPRY1/SLK/EIF2AK3/MAP4K4/CDK16/TELO2/AKT1/TAOK3/CCNB1/TRAF2/AKT3/RAD51/KSR1/STOX1/CDK20/BMPR1B/CCNB2/HGF/IL6R/PBK/SOCS5/CHEK1/TAF7/INPP5J/SPRY3/EIF2AK2/PIKFYVE/FCGR1A/FGFR4/KDR/PFKM/KDR/BMP7/IL15/AURKB/MORC3/SPHK1/GK/PTPN6/TP53RK/ARHGEF2/BIRC5/PLPP3/ANKRD54/SEMA4D/RASSF2/GK/RIPK4/MYLK4/ADK/IL6R/ADAM9/CD80/GBA1/SEMA4D/CAMK2N1/PLPP3/MAPK10/MORC3/CHI3L1/MT3/ALDOC/STK26/IL6R/PLK2/SCYL3/PI4KB/NRP1/CDK1/CDK16/PPP1R14C/GK/FN3K/VEGFD/IL7/RPS6KA3/MAPK6/KSR1/NR2F2/AURKB/STK26/IGF1/NEK6/STK26/NTF3/PLK2/PRKCZ/STK26/PIK3CG/CAMK2G/RPS6KA3/MAPK10/CDC25B/KSR1/NTRK3/NTF4/FES/FGF1/MAP2K6/CDC25B/EIF2AK2/NEK2/LIF/ULK3/MKNK1/PLPP3/NEURL1/DUSP10/BMP5/NEK1/JAK2/NEK2/KDR/IP6K3/FBP1/C3/IP6K3/IGF2/ADRA2A/C3/IGF2/IGF2/ACP4/EPHA7/CCNO/LEP/C3/MAP2K6"

### using `enricher`

#### ORA

``` r
go_list <- getBM(attributes=c("ensembl_transcript_id","go_id","name_1006"),
                 mart=ensembl, 
                 uniqueRows = FALSE)

TERM2GENE <- go_list %>% dplyr::select(go_id,ensembl_transcript_id)
TERM2NAME <- go_list %>% dplyr::select(go_id,name_1006)
enricher(de_genes$transcript_id, TERM2GENE = TERM2GENE,TERM2NAME=TERM2NAME,universe = background.genes$transcript_id) %>% as_tibble()
```

    # A tibble: 35 × 9
       ID        Description GeneRatio BgRatio  pvalue p.adjust  qvalue geneID Count
       <chr>     <chr>       <chr>     <chr>     <dbl>    <dbl>   <dbl> <chr>  <int>
     1 GO:00065… arginine b… 3/197     13/449… 2.29e-5  0.00711 0.00569 ENSSS…     3
     2 GO:00714… cellular r… 3/197     15/449… 3.62e-5  0.00711 0.00569 ENSSS…     3
     3 GO:00100… response t… 4/197     44/449… 4.22e-5  0.00711 0.00569 ENSSS…     4
     4 GO:00000… urea cycle  3/197     16/449… 4.44e-5  0.00711 0.00569 ENSSS…     3
     5 GO:00050… fibroblast… 3/197     17/449… 5.37e-5  0.00711 0.00569 ENSSS…     3
     6 GO:00082… heparin bi… 6/197     150/44… 5.53e-5  0.00711 0.00569 ENSSS…     6
     7 GO:00456… positive r… 4/197     53/449… 8.83e-5  0.00972 0.00778 ENSSS…     4
     8 GO:00163… basolatera… 6/197     175/44… 1.29e-4  0.0125  0.00998 ENSSS…     6
     9 GO:00082… positive r… 8/197     353/44… 1.79e-4  0.0153  0.0123  ENSSS…     8
    10 GO:00075… blood coag… 4/197     73/449… 3.06e-4  0.0236  0.0189  ENSSS…     4
    # ℹ 25 more rows

#### GSEA

``` r
geneList.gestation.ensembl <- full_dataset  %>% 
  dplyr::select(transcript_id,log2FC_gestation) %>% arrange(desc(log2FC_gestation))%>% deframe()


geneList.genotype.ensembl <- full_dataset %>% 
  dplyr::select(transcript_id,log2FC_genotype) %>% arrange(desc(log2FC_genotype))%>% deframe()

GSEA(geneList.gestation.ensembl, TERM2GENE = TERM2GENE,TERM2NAME=TERM2NAME,
             verbose      = FALSE) %>% as_tibble()
```

    Warning in preparePathwaysAndStats(pathways, stats, minSize, maxSize, gseaParam, : There are ties in the preranked stats (0.27% of the list).
    The order of those tied genes will be arbitrary, which may produce unexpected results.

    Warning in preparePathwaysAndStats(pathways, stats, minSize, maxSize,
    gseaParam, : There are duplicate gene names, fgsea may produce unexpected
    results.

    Warning in fgseaMultilevel(pathways = pathways, stats = stats, minSize =
    minSize, : For some of the pathways the P-values were likely overestimated. For
    such pathways log2err is set to NA.

    Warning in fgseaMultilevel(pathways = pathways, stats = stats, minSize =
    minSize, : For some pathways, in reality P-values are less than 1e-10. You can
    set the `eps` argument to zero for better estimation.

    # A tibble: 11 × 11
       ID        Description setSize enrichmentScore   NES   pvalue p.adjust  qvalue
       <chr>     <chr>         <int>           <dbl> <dbl>    <dbl>    <dbl>   <dbl>
     1 GO:00041… aspartic-t…      45          -0.876 -2.30 1   e-10  2.90e-7 2.80e-7
     2 GO:00986… anion tran…      37          -0.823 -2.09 8.30e- 8  1.20e-4 1.16e-4
     3 GO:00167… hydrolase …      88          -0.682 -1.98 2.50e- 7  1.81e-4 1.75e-4
     4 GO:00049… G protein-…     255          -0.557 -1.76 2.29e- 7  1.81e-4 1.75e-4
     5 GO:19024… L-alpha-am…      27          -0.841 -2.03 3.81e- 7  2.21e-4 2.14e-4
     6 GO:00059… carbohydra…     238          -0.535 -1.68 4.35e- 6  2.10e-3 2.03e-3
     7 GO:00071… G protein-…     355          -0.495 -1.58 5.72e- 6  2.37e-3 2.29e-3
     8 GO:00158… L-amino ac…      24          -0.839 -1.99 7.16e- 6  2.60e-3 2.51e-3
     9 GO:00048… transmembr…     149          -0.556 -1.69 5.30e- 5  1.71e-2 1.65e-2
    10 GO:00427… fibrinolys…      13           0.856  2.05 7.24e- 5  2.10e-2 2.03e-2
    11 GO:00426… ATPase-cou…      41          -0.714 -1.85 1.62e- 4  4.26e-2 4.12e-2
    # ℹ 3 more variables: rank <dbl>, leading_edge <chr>, core_enrichment <chr>

### Enrichment test for KEGG

### And then use `enrichKEGG()`

``` r
kk <- enrichKEGG(gene         = de_genes$ENTREZID,
                 organism     = 'ssc',
                   pvalueCutoff = 1,
                   qvalueCutoff = 1)

kk %>% as_tibble()
```

    # A tibble: 181 × 9
       ID       Description   GeneRatio BgRatio  pvalue p.adjust qvalue geneID Count
       <chr>    <chr>         <chr>     <chr>     <dbl>    <dbl>  <dbl> <chr>  <int>
     1 ssc00140 Steroid horm… 4/73      63/9046 0.00162    0.294  0.284 10014…     4
     2 ssc05219 Bladder canc… 3/73      39/9046 0.00374    0.335  0.324 49231…     3
     3 ssc04978 Mineral abso… 3/73      54/9046 0.00932    0.335  0.324 10015…     3
     4 ssc04350 TGF-beta sig… 4/73      104/90… 0.00978    0.335  0.324 11026…     4
     5 ssc04913 Ovarian ster… 3/73      56/9046 0.0103     0.335  0.324 40333…     3
     6 ssc00220 Arginine bio… 2/73      20/9046 0.0111     0.335  0.324 39685…     2
     7 ssc04020 Calcium sign… 6/73      256/90… 0.0170     0.437  0.422 39685…     6
     8 ssc05140 Leishmaniasis 3/73      73/9046 0.0210     0.437  0.422 39685…     3
     9 ssc05133 Pertussis     3/73      74/9046 0.0217     0.437  0.422 39685…     3
    10 ssc00630 Glyoxylate a… 2/73      31/9046 0.0257     0.438  0.423 39667…     2
    # ℹ 171 more rows

### Or with `enrichMKEGG()` for Modules

``` r
mkk <- enrichMKEGG(gene = de_genes$ENTREZID,
                   organism = 'ssc',
                   pvalueCutoff = 1,
                   qvalueCutoff = 1)
```

    Reading KEGG annotation online: "https://rest.kegg.jp/link/ssc/module"...

    Reading KEGG annotation online: "https://rest.kegg.jp/list/module"...

``` r
mkk %>% as_tibble()
```

    # A tibble: 6 × 9
      ID     Description       GeneRatio BgRatio pvalue p.adjust qvalue geneID Count
      <chr>  <chr>             <chr>     <chr>    <dbl>    <dbl>  <dbl> <chr>  <int>
    1 M00095 C5 isoprenoid bi… 1/12      10/837   0.135    0.277  0.277 10015…     1
    2 M00098 Acylglycerol deg… 1/12      11/837   0.148    0.277  0.277 10004…     1
    3 M00532 Photorespiration  1/12      12/837   0.160    0.277  0.277 396679     1
    4 M00075 N-glycan biosynt… 1/12      17/837   0.220    0.277  0.277 10051…     1
    5 M00158 F-type ATPase, e… 1/12      18/837   0.231    0.277  0.277 10015…     1
    6 M00056 O-glycan biosynt… 1/12      27/837   0.327    0.327  0.327 10052…     1

### GSEA for KEGG

### And then use `gseKEGG()`

``` r
kk2 <- gseKEGG(geneList     = geneList.gestation,
               organism     = 'ssc',
               pvalueCutoff = 1,
               verbose      = FALSE)

kk2 %>% as_tibble()
```

    # A tibble: 319 × 11
       ID       Description   setSize enrichmentScore   NES  pvalue p.adjust  qvalue
       <chr>    <chr>           <int>           <dbl> <dbl>   <dbl>    <dbl>   <dbl>
     1 ssc04141 Protein proc…     119           0.576  2.04 7.71e-8  2.46e-5 2.19e-5
     2 ssc03010 Ribosome           91           0.578  2.05 2.54e-6  4.06e-4 3.61e-4
     3 ssc03050 Proteasome         35           0.617  1.81 2.43e-3  8.45e-2 7.52e-2
     4 ssc05219 Bladder canc…      31           0.631  1.81 2.91e-3  8.45e-2 7.52e-2
     5 ssc03040 Spliceosome        92           0.470  1.66 2.65e-3  8.45e-2 7.52e-2
     6 ssc04657 IL-17 signal…      56           0.511  1.65 2.56e-3  8.45e-2 7.52e-2
     7 ssc04613 Neutrophil e…      82           0.472  1.62 2.72e-3  8.45e-2 7.52e-2
     8 ssc04611 Platelet act…      90           0.448  1.58 1.63e-3  8.45e-2 7.52e-2
     9 ssc05171 Coronavirus …     135           0.428  1.58 8.49e-4  8.45e-2 7.52e-2
    10 ssc05208 Chemical car…     157           0.395  1.48 2.13e-3  8.45e-2 7.52e-2
    # ℹ 309 more rows
    # ℹ 3 more variables: rank <dbl>, leading_edge <chr>, core_enrichment <chr>

## Vizualisation of `clusterProfiler`

### Dotplot

``` r
p.dotplot <- dotplot(ego,
        x = "GeneRatio",
        color="p.adjust",
        showCategory=10)
print(p.dotplot)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-30-1.png)

### Gene-Concept Network

``` r
y <- setReadable(ego, OrgDb = org.db, keyType="ENTREZID")
p1 <- cnetplot(y, foldChange=geneList.gestation, 
        showCategory = 3,
        color_category='firebrick', 
        color_gene='steelblue')
```

    Warning in cnetplot.enrichResult(x, ...): Use 'color.params = list(foldChange = your_value)' instead of 'foldChange'.
     The foldChange parameter will be removed in the next version.

    Warning in cnetplot.enrichResult(x, ...): Use 'color.params = list(category = your_value)' instead of 'color_category'.
     The color_category parameter will be removed in the next version.

    Warning in cnetplot.enrichResult(x, ...): Use 'color.params = list(gene = your_value)' instead of 'color_gene'.
     The color_gene parameter will be removed in the next version.

    Scale for size is already present.
    Adding another scale for size, which will replace the existing scale.

``` r
print(p1)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-31-1.png)

### UpSet plots

``` r
p.up <- upsetplot(ego)
print(p.up)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-32-1.png)

``` r
p.gsup <- upsetplot(gsego)
print(p.gsup)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-32-2.png)

### Heatmaps

``` r
p2 <- heatplot(y, foldChange=geneList.gestation, showCategory=5)
print(p2)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-33-1.png)

### Enrichment Map

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-34-1.png)

### Tree plot

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-35-1.png)

### KEGG: Visualise a pathway in a browser

``` r
browseKEGG(kk2, 'ssc04141')
```

### KEGG: Visualise a pathway as a file using `pathview`

``` r
library(pathview)

pathview(gene.data = geneList.gestation, 
         pathway.id = "ssc04141", 
         species = "ssc", 
         limit = list(gene=2, cpd=1))
```

<img src="ssc04141.pathview.png" data-fig-align="center" />

### Customization

Plots obtained are `ggplot2` objects so we can add layer and
informations :

``` r
p.dotplot +
  geom_segment(aes(x=0,xend=GeneRatio,y=Description,yend=Description),linetype="dashed",linewidth=0.5) +
  ggtitle("ORA for GO Biological Process using clusterProfiler") +
  scale_color_viridis_c()
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-38-1.png)

We can also take the table directly and make our own plot:

``` r
y <- arrange(gsego, abs(NES)) %>% 
        mutate(signES = sign(NES)) %>% 
        group_by(signES) %>% 
        dplyr::slice(1:20)


y %>% as_tibble() %>% ggplot(aes(NES, fct_reorder(Description, NES), fill=qvalue), showCategory=10) + 
    geom_col(orientation='y') + 
    scale_fill_continuous(low='red', high='blue', guide=guide_colorbar(reverse=TRUE)) + 
    theme_minimal() + ylab(NULL)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-39-1.png)

## Multiples dataset testing with `clusterProfiler`

``` r
conv_clusters <- select(ens.db, keys=data_clusters$transcript_id,columns=c("TXID","ENTREZID"),keytype = "TXID")

data_clusters.conv <- data_clusters %>% left_join(conv_clusters,by=c("transcript_id"="TXID")) %>% 
  mutate(ENTREZID = as.character(ENTREZID))


formula_res <- compareCluster(ENTREZID~Clusters, data=data_clusters.conv,
                fun="enrichGO",
                universe      = bg.unique.ENTREZ,
                OrgDb         = org.db,
                keyType = "ENTREZID",
                ont           = "BP",
                pAdjustMethod = "BH",
                pvalueCutoff  = 1,
                qvalueCutoff  = 1,
                readable      = TRUE)


dotplot(formula_res)
```

![](Gene-enrichment-analysis_files/figure-commonmark/unnamed-chunk-40-1.png)

## Some examples with `rbioapi`

### Using STRING

STRING let you perform two types of enrichments.

#### We need to map proteins first

``` r
proteins <- de_genes %>% dplyr::filter(gene_biotype=="protein_coding") %>% pull(gene_name_combine_biomart)
proteins_mapped <- rba_string_map_ids(ids = proteins,
                                      species = 9823)
```

    Mapping 210 Input Identifiers to STRING Identifiers.

``` r
proteins_mapped %>% as_tibble()
```

    # A tibble: 169 × 7
       queryIndex queryItem  stringId ncbiTaxonId taxonName preferredName annotation
            <int> <chr>      <chr>          <int> <chr>     <chr>         <chr>     
     1          0 BPI        9823.EN…        9823 Sus scro… BPI           Bacterici…
     2          1 CYP3A29    9823.EN…        9823 Sus scro… CYP3A29       Cytochrom…
     3          2 F11        9823.EN…        9823 Sus scro… F11R          Junctiona…
     4          3 C10orf90   9823.EN…        9823 Sus scro… C10orf90      Low quali…
     5          4 HAVCR1     9823.EN…        9823 Sus scro… HAVCR1        Uncharact…
     6          5 INSYN2B    9823.EN…        9823 Sus scro… FAM196B       Protein f…
     7          6 CYP19A1    9823.EN…        9823 Sus scro… CYP19A1       Aromatase…
     8          7 ENSSSCG00… 9823.EN…        9823 Sus scro… ENSSSCP00000… Peptidase…
     9          8 FOLR1      9823.EN…        9823 Sus scro… FOLR1         Membrane-…
    10          9 ABCB11     9823.EN…        9823 Sus scro… ABCB11        ATP-bindi…
    # ℹ 159 more rows

## Some examples with `rbioapi`

### Using STRING

#### Functional enrichment

Currently, STRING supports Gene Ontology, KEGG pathways, UniProt
Keywords, PubMed publications, Pfam domains, InterPro domains, and SMART
domains. (source).

``` r
enriched <- rba_string_enrichment(ids = proteins_mapped$stringId,
                                  species = 9823 )
```

    Performing functional enrichment of 169 Input Identifiers.

``` r
enriched %>% names()
```

    [1] "Function" "Keyword"  "Process" 

``` r
enriched
```

    $Function
       category       term number_of_genes number_of_genes_in_background
    10 Function GO:0015318              23                           937
    11 Function GO:0015075              23                          1002
    12 Function GO:0022857              25                          1239
    13 Function GO:0005215              26                          1373
    14 Function GO:0005216              14                           511
       ncbiTaxonId   inputGenes preferredNames  p_value    fdr
    10        9823 9823.ENS....   ANO6, CL.... 1.57e-06 0.0051
    11        9823 9823.ENS....   ANO6, CL.... 4.68e-06 0.0076
    12        9823 9823.ENS....   ANO6, CL.... 1.54e-05 0.0167
    13        9823 9823.ENS....   ANO6, CL.... 2.99e-05 0.0242
    14        9823 9823.ENS....   ANO6, CL.... 6.38e-05 0.0414
                                                         description
    10 Inorganic molecular entity transmembrane transporter activity
    11                        Ion transmembrane transporter activity
    12                            Transmembrane transporter activity
    13                                          Transporter activity
    14                                          Ion channel activity

    $Keyword
       category    term number_of_genes number_of_genes_in_background ncbiTaxonId
    15  Keyword KW-0472              62                          4545        9823
    16  Keyword KW-1133              57                          4213        9823
    17  Keyword KW-1015              24                          1190        9823
    18  Keyword KW-0732              34                          2253        9823
    19  Keyword KW-0809               5                            69        9823
         inputGenes preferredNames  p_value    fdr         description
    15 9823.ENS....   KIAA1467.... 2.50e-06 0.0011            Membrane
    16 9823.ENS....   KIAA1467.... 1.04e-05 0.0023 Transmembrane helix
    17 9823.ENS....   BMP5, FB.... 2.35e-05 0.0026      Disulfide bond
    18 9823.ENS....   ADAMTSL3.... 1.50e-04 0.0134              Signal
    19 9823.ENS....   ATP5A1, .... 2.80e-04 0.0207     Transit peptide

    $Process
      category       term number_of_genes number_of_genes_in_background ncbiTaxonId
    1  Process GO:0065008              55                          3666        9823
    2  Process GO:0001892               7                            74        9823
    3  Process GO:0006811              29                          1422        9823
    4  Process GO:0034220              24                          1099        9823
    5  Process GO:0032101              18                           706        9823
    6  Process GO:0045595              29                          1619        9823
    7  Process GO:0050920               9                           188        9823
    8  Process GO:0055085              26                          1381        9823
    9  Process GO:0051239              41                          2764        9823
        inputGenes preferredNames  p_value    fdr
    1 9823.ENS....   ZNF385A,.... 6.77e-07 0.0077
    2 9823.ENS....   BMP5, GC.... 3.22e-06 0.0135
    3 9823.ENS....   ANO6, CL.... 2.37e-06 0.0135
    4 9823.ENS....   ANO6, CL.... 6.50e-06 0.0185
    5 9823.ENS....   ANO6, AI.... 1.43e-05 0.0325
    6 9823.ENS....   ZNF385A,.... 2.69e-05 0.0462
    7 9823.ENS....   ANO6, AI.... 2.44e-05 0.0462
    8 9823.ENS....   ANO6, CL.... 3.29e-05 0.0468
    9 9823.ENS....   GLI1, AN.... 3.86e-05 0.0487
                                         description
    1               Regulation of biological quality
    2                 Embryonic placenta development
    3                                  Ion transport
    4                    Ion transmembrane transport
    5    Regulation of response to external stimulus
    6             Regulation of cell differentiation
    7                       Regulation of chemotaxis
    8                        Transmembrane transport
    9 Regulation of multicellular organismal process

## Some examples with `rbioapi`

### Using STRING

#### Get functional annotations

As you have seen above, STRING maps the proteins to multiple annotation
sources. You can obtain any annotation associated with your proteins
without performing enrichment analysis and retrieving just the
significant portion.

``` r
annotations <- rba_string_annotations(ids = "9823.ENSSSCP00000022740",
                                     species = 9823)
```

    Retrieving functional annotations of 1 Input Identifiers.

``` r
annotations$InterPro
```

       category      term number_of_genes ratio_in_set ncbiTaxonId inputGenes
    82 InterPro IPR001124               1            1        9823        BPI
    83 InterPro IPR017942               1            1        9823        BPI
    84 InterPro IPR017943               1            1        9823        BPI
    85 InterPro IPR030675               1            1        9823        BPI
    86 InterPro IPR032942               1            1        9823        BPI
    87 InterPro IPR030181               1            1        9823        BPI
       preferredNames
    82            BPI
    83            BPI
    84            BPI
    85            BPI
    86            BPI
    87            BPI
                                                                       description
    82                                Lipid-binding serum glycoprotein, C-terminal
    83                                Lipid-binding serum glycoprotein, N-terminal
    84 Bactericidal permeability-increasing protein, alpha/beta domain superfamily
    85                                               Lipid binding protein BPI/LBP
    86                                                        BPI/LBP/Plunc family
    87                                Bactericidal permeability-increasing protein

## Some examples with `rbioapi`

### Using STRING

#### Protein-protein interaction enrichment

Even without incorporating annotation data, STRING can calculate if your
proteins are functionally related. Briefly, STRING accomplishes this by
comparing the interactions’ distribution in your protein-set to the
interactions’ distribution in the proteome.

``` r
rba_string_enrichment_ppi(ids = proteins_mapped$stringId,
                          species = 9823)
```

    Performing PPI Enrichment of 169 Input Identifiers.

    $number_of_nodes
    [1] 169

    $number_of_edges
    [1] 75

    $average_node_degree
    [1] 0.89

    $local_clustering_coefficient
    [1] 0.331

    $expected_number_of_edges
    [1] 48

    $p_value
    [1] 0.00016

[^1]: From `BiocHubsShiny` vignette :
    https://bioconductor.org/packages/release/bioc/vignettes/BiocHubsShiny/inst/doc/BiocHubsShiny.html
