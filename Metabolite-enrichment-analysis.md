Metabolite-enrichment-analysis
================

# Metabolite Enrichment Analysis with `ClusterProfiler`

## Librairies

``` r
library(clusterProfiler)
library(tidyverse)
library(FELLA)
library(KEGGREST)
library(splitstackshape)
```

## Load datasets

### Input metabolites

``` r
# Pre-filtered metabolite inputs
geno.mother.raw = read.table("data_metab/ML_add_geno_mother11_05_2023.csv", sep = ";", header = T)
gestation.raw = read.table("data_metab/ML_add_gestation_stage_11_05_2023.csv", sep = ";", header = T)
head(geno.mother.raw)
```

                      Query           names_asics           Match        HMDB
    1      2-Deoxyadenosine      2-Deoxyadenosine  Deoxyadenosine HMDB0000101
    2           L-Glutamine           L-Glutamine     L-Glutamine HMDB0000641
    3 L-Glutathione-reduced L-Glutathione-reduced     Glutathione HMDB0062697
    4       L-Phenylalanine       L-Phenylalanine L-Phenylalanine HMDB0000159
    5                   ADP                   ADP             ADP HMDB0001341
    6               Citrate               Citrate     Citric acid HMDB0000094
      PubChem   KEGG
    1   13730 C00559
    2    5961 C00064
    3  124886 C00051
    4    6140 C00079
    5    6022 C00008
    6     311 C00158
                                                                           SMILES
    1                               C1[C@@H]([C@H](O[C@H]1N2C=NC3=C2N=CN=C3N)CO)O
    2                                                   C(CC(=O)N)[C@@H](C(=O)O)N
    3                                                                        <NA>
    4                                               C1=CC=C(C=C1)C[C@@H](C(=O)O)N
    5 C1=NC2=C(C(=N1)N)N=CN2[C@H]3[C@@H]([C@@H]([C@H](O3)COP(=O)(O)OP(=O)(O)O)O)O
    6                                                C(C(=O)O)C(CC(=O)O)(C(=O)O)O
      Comment ChEBI METLIN   selec_model  log2FC_mg
    1       1 17256   3382      additive  1.1974474
    2       1 18050   5614      additive  0.6131891
    3       0 57925     NA      additive -0.8852558
    4       1 17295     28      additive  0.2769224
    5       1 16761   6175 only_genotype -1.1156396
    6       1 30769    124 only_genotype -0.4889131

``` r
# Annotation database
annot.db = read.table("data_metab/ASICS_annotationID_2022_02.csv", sep = "\t", header = T)
```

### Background set

``` r
# Background set = all measurable metabolites
background_unfiltered = read.table("data_metab/metabolites_present_endometre.csv", sep = ";", header = T)
tail(background_unfiltered)
```

        Metabolite names_asics Match HMDB PubChem KEGG SMILES Comment ChEBI METLIN
    132                                        NA                  NA    NA     NA
    133                                        NA                  NA    NA     NA
    134                                        NA                  NA    NA     NA
    135                                        NA                  NA    NA     NA
    136                                        NA                  NA    NA     NA
    137                                        NA                  NA    NA     NA
         X X.1 X.2 X.3 X.4 X.5 X.6 X.7 X.8 X.9 X.10 X.11 X.12 X.13 X.14 X.15 X.16
    132 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA
    133 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA
    134 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA
    135 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA
    136 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA
    137 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA   NA   NA   NA   NA

``` r
background = read.table("data_metab/metabolites_present_endometre.csv", sep = ";", header = T) %>% 
  filter(!if_any(PubChem, is.na))  # filter out rows that contain NA in column PubChem
tail(background)
```

          Metabolite  names_asics                       Match        HMDB  PubChem
    40 Saccaric acid SaccaricAcid               Glucaric acid HMDB0000663    33037
    41     Succinate    Succinate               Succinic acid HMDB0000254     1110
    42       Taurine      Taurine                     Taurine HMDB0000251     1123
    43          TMAO         TMAO      Trimethylamine N-oxide HMDB0000925     1145
    44          UDPG         UDPG Uridine diphosphate glucose HMDB0000286 53477679
    45 Vanillic acid VanillicAcid               Vanillic acid HMDB0000484     8468
         KEGG
    40 C00818
    41 C00042
    42 C00245
    43 C01104
    44 C00029
    45 C06672
                                                                                                              SMILES
    40                                                              [C@H]([C@@H]([C@@H](C(=O)O)O)O)([C@H](C(=O)O)O)O
    41                                                                                              C(CC(=O)O)C(=O)O
    42                                                                                               C(CS(=O)(=O)O)N
    43                                                                                               C[N+](C)(C)[O-]
    44 C1=CN(C(=O)NC1=O)[C@@H]2[C@H]([C@H]([C@@H](O2)COP(=O)(O)OP(=O)(O)OC3[C@H]([C@@H]([C@H]([C@@H](O3)CO)O)O)O)O)O
    45                                                                                      COC1=C(C=CC(=C1)C(=O)O)O
       Comment ChEBI METLIN  X X.1 X.2 X.3 X.4 X.5 X.6 X.7 X.8 X.9 X.10 X.11 X.12
    40       1 16002   5633 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
    41       1 15741    114 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
    42       1 15891     31 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
    43       1 15724   5876 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
    44       1 46229   5278 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
    45       1 30816   5471 NA  NA  NA  NA  NA  NA  NA  NA  NA  NA   NA   NA   NA
       X.13 X.14 X.15 X.16
    40   NA   NA   NA   NA
    41   NA   NA   NA   NA
    42   NA   NA   NA   NA
    43   NA   NA   NA   NA
    44   NA   NA   NA   NA
    45   NA   NA   NA   NA

``` r
# Join by metabolite names to get all fold changes with the ID columns (ChEBI, KEGG..)
all.fc.file = read.table("data_metab/log2_FC_endometrium_metabolites_present.csv", sep = ";", header = T) 
head(all.fc.file)
```

       metabolites fc_D110vsD90   fc_LWvsMS
    1      Lactate   0.20843228  0.07893974
    2 Myo-Inositol   0.10919475 -0.20458874
    3    L-Glycine   0.04401215 -0.22991271
    4      Taurine  -0.07949751 -0.08002337
    5    L-Alanine   0.12676021  0.07203598
    6     Methanol   0.09152747 -0.21221730

``` r
all.fc = read.table("data_metab/log2_FC_endometrium_metabolites_present.csv", sep = ";", header = T) %>% 
  left_join(., background %>% select(names_asics, KEGG), 
            by = c("metabolites" = "names_asics")) %>% 
  rename("gestation" = fc_D110vsD90, "geno.mother" = fc_LWvsMS)
head(all.fc)
```

       metabolites   gestation geno.mother   KEGG
    1      Lactate  0.20843228  0.07893974 C00186
    2 Myo-Inositol  0.10919475 -0.20458874   <NA>
    3    L-Glycine  0.04401215 -0.22991271 C00037
    4      Taurine -0.07949751 -0.08002337 C00245
    5    L-Alanine  0.12676021  0.07203598 C00041
    6     Methanol  0.09152747 -0.21221730 C00132

## Pathway sets

### KEGG

``` r
# Pig KEGG pathways
pig.pathways = keggList("pathway", "ssc") %>% 
  enframe() %>% 
  mutate(name = str_remove(name,"^ssc"), 
         value = str_remove(value, " \\- Sus scrofa \\(pig\\)")) 
head(pig.pathways)
```

    # A tibble: 6 × 2
      name  value                          
      <chr> <chr>                          
    1 01100 Metabolic pathways             
    2 01200 Carbon metabolism              
    3 01210 2-Oxocarboxylic acid metabolism
    4 01212 Fatty acid metabolism          
    5 01230 Biosynthesis of amino acids    
    6 01232 Nucleotide metabolism          

``` r
# Compounds per pathways
pathway.compounds = keggLink("cpd", "pathway") %>% 
  enframe() %>% 
  mutate(name = str_remove(name,"^path:map"), 
         value = str_remove(value, "^cpd:"))

# Join the pathways we want to use with the compounds, filter out non metabolic pathways
kegg.pathways = pig.pathways %>% 
  left_join(., pathway.compounds, by = "name") %>% 
  filter(str_starts(name, "01|00"), 
         name != "01100")
head(kegg.pathways)
```

    # A tibble: 6 × 3
      name  value.x           value.y
      <chr> <chr>             <chr>  
    1 01200 Carbon metabolism C00011 
    2 01200 Carbon metabolism C00014 
    3 01200 Carbon metabolism C00022 
    4 01200 Carbon metabolism C00024 
    5 01200 Carbon metabolism C00025 
    6 01200 Carbon metabolism C00026 

Other organisms, and a table to convert IDs:

``` r
# Human KEGG pathways
human.pathways = keggList("pathway", "hsa") %>% 
  enframe() %>% 
  mutate(name = str_remove(name,"^hsa"), 
         value = str_remove(value, " \\- Homo sapiens \\(human\\)"))

# All KEGG pathways
all.pathways = keggList("pathway") %>% 
  enframe() %>% 
  mutate(name = str_remove(name,"^map"))

# We can also use the KEGG API to extract the ChEBI IDs for compounds
chebi.to.kegg = keggConv("cpd", "chebi") %>% 
  enframe() %>% 
  mutate(name = str_remove(name,"^chebi:"), 
         value = str_remove(value, "^cpd:")) %>%
  rename("ChEBI" = "name", "KEGG" = "value") %>% 
  unique()
head(chebi.to.kegg)
```

    # A tibble: 6 × 2
      ChEBI KEGG  
      <chr> <chr> 
    1 16042 C00462
    2 17051 C00742
    3 28741 C08142
    4 17996 C00698
    5 6636  C07755
    6 31206 C12538

### Reactome

Reactome pathways can be downloaded
[here](https://reactome.org/download-data), in
`Physical Entity (PE) Identifier mapping files` \> `ChEBI to pathways`.

``` r
# Create colnames
reactome.colnames = c("ChEBI", "RID", "URL", "PathwayName", "EvidenceCode", "Species")

# Lowest level pathways
reactome.pathways = read.table("data_metab/ChEBI2Reactome_Pathway.txt", sep = "\t",comment.char = "", quote="", col.names = reactome.colnames) %>% 
  filter(Species == "Sus scrofa") %>% # Filter only pig pathways
  select(ChEBI, PathwayName)%>% # Select relevant columns
  relocate(PathwayName) %>% # Reorder
  mutate(ChEBI = as.character(ChEBI)) %>% # Fix ChEBI IDs being read as numbers
  left_join(., chebi.to.kegg, by = "ChEBI") %>% # Join with ChEBI to KEGG df to get KEGG IDs
  select(-ChEBI) %>% # Remove ChEBI column
  na.omit()
head(reactome.pathways)
```

                                                           PathwayName   KEGG
    1                                          Metabolism of vitamin K C01541
    2                                                    Adrenoceptors C11775
    3                                    G alpha (i) signalling events C09256
    4           Class C/3 (Metabotropic glutamate/pheromone receptors) C09256
    5 Sensory perception of sweet, bitter, and umami (glutamate) taste C09256
    6                                              Histamine receptors C07568

``` r
# All level pathways
reactome.all.pathways = read.table("data_metab/ChEBI2Reactome_All_Levels.txt", sep = "\t",comment.char = "", quote="", col.names = reactome.colnames) %>% 
  filter(Species == "Sus scrofa") %>% # Filter only pig pathways
  select(ChEBI, PathwayName)%>% # Select relevant columns
  relocate(PathwayName) %>% # Reorder
  mutate(ChEBI = as.character(ChEBI)) %>% # Fix ChEBI IDs being read as numbers
  left_join(., chebi.to.kegg, by = "ChEBI") %>% # Join with ChEBI to KEGG df to get KEGG IDs
  select(-ChEBI) %>% # Remove ChEBI column
  na.omit()
```

### Metabolic network

``` r
# Metabolites have network-specific IDs, this is a mapped ID to KEGG and ChEBI table
metab.network.ids = read.table("data_metab/metabolite_ids.tsv", sep = "\t", header = T, quote = "")
# The original file contains nan instead of NA, so replace them:
metab.network.ids$kegg[metab.network.ids$kegg == "nan"] = NA
metab.network.ids$chebi[metab.network.ids$chebi == "nan"] = NA

# Create a filter to filter out irrelevant pathways (specific to flux simulation)
metab.network.filter = c("Artificial reactions", "Isolated", "Miscellaneous", "Pool reactions", "Exchange/demand reactions", "Transport reactions")

# Read in the pathway data, map to KEGG and ChEBI, and filter
metab.network.pathways = read.table("data_metab/metabolite_pathways.tsv", sep = "\t", header = T) %>% 
  unique() %>%
  left_join(., metab.network.ids, by = "metabolite") %>% 
  filter(!(subsystem %in% metab.network.filter))
head(metab.network.pathways)
```

      metabolite                                      subsystem
    1   MAM00001                         Xenobiotics metabolism
    2   MAM00002                         Xenobiotics metabolism
    3   MAM00003              Fatty acid activation (cytosolic)
    4   MAM00003                            Acyl-CoA hydrolysis
    5   MAM00003 Formation and hydrolysis of cholesterol esters
    6   MAM00003  Fatty acid activation (endoplasmic reticular)
                          name   kegg       chebi
    1        (-)-trans-carveol C00964 CHEBI:15389
    2         (+)-alpha-pinene C09880 CHEBI:36740
    3 (10Z)-heptadecenoic acid   <NA> CHEBI:78990
    4 (10Z)-heptadecenoic acid   <NA> CHEBI:78990
    5 (10Z)-heptadecenoic acid   <NA> CHEBI:78990
    6 (10Z)-heptadecenoic acid   <NA> CHEBI:78990

### CPDB

The database can be downloaded from <http://cpdb.molgen.mpg.de/>: \>
“Biological pathways (as defined by source databases) with their
metabolites identified with KEGG / ChEBI / Pubchem-compound accession
numbers”

``` r
cpdb = read.table("data_metab/CPDB_pathways_metabolites.tab", sep = "\t", comment.char = "", header = T) %>%
  cSplit("metabolites", ",",direction = "long") %>% 
  unique() %>% 
  mutate(metabolites = str_remove(metabolites, "^kegg:"),
         pathway = str_remove(pathway, " - Homo sapiens \\(human\\)$"))
head(cpdb)
```

                                           pathway source metabolites
    1: Alanine, aspartate and glutamate metabolism   KEGG      C00158
    2: Alanine, aspartate and glutamate metabolism   KEGG      C03406
    3: Alanine, aspartate and glutamate metabolism   KEGG      C00014
    4: Alanine, aspartate and glutamate metabolism   KEGG      C00402
    5: Alanine, aspartate and glutamate metabolism   KEGG      C00152
    6: Alanine, aspartate and glutamate metabolism   KEGG      C00036

## `clusterProfiler`

### ORA

``` r
ora.geno.mother.kegg = enricher(geno.mother.raw$KEGG , TERM2GENE = kegg.pathways %>% select(-name))
```

#### Using a background set

``` r
# Using the background set
ora.geno.mother.kegg = enricher(geno.mother.raw$KEGG , TERM2GENE = kegg.pathways %>% select(-name),
                                universe = background %>% pull(KEGG))
```

#### Different pathway database

``` r
ora.geno.mother.metnet = enricher(geno.mother.raw$KEGG , TERM2GENE = metab.network.pathways %>% 
                                    select(subsystem, kegg) %>% na.omit(), 
                                  universe = annot.db %>% pull(KEGG))
```

``` r
ora.gestation.reactome = enricher(gestation.raw$KEGG , TERM2GENE = reactome.pathways)
```

#### Different input metabolites

``` r
gestation.filtered = all.fc %>% select(-geno.mother) %>%
  filter(abs(gestation) > 1)
ora.gestation.filtered.kegg = enricher(gestation.filtered$KEGG , TERM2GENE = kegg.pathways %>% select(-name))
```

#### Changing `minGSSize`

``` r
ora.gestation.filtered.kegg = enricher(geno.mother.raw$KEGG , 
                                       TERM2GENE = kegg.pathways %>% select(-name), 
                                       minGSSize = 3, 
                                       universe = annot.db %>% pull(KEGG))
```

#### Changing p-value cutoff

``` r
ora.gestation.filtered.kegg = enricher(geno.mother.raw$KEGG , 
                                       TERM2GENE = kegg.pathways %>% select(-name), 
                                       minGSSize = 3, 
                                       universe =  annot.db %>% pull(KEGG), pvalueCutoff = 0.05)
```

#### Splitting up and down regulated

``` r
geno.mother.raw.up = geno.mother.raw %>% filter(log2FC_mg > 0)
geno.mother.raw.down = geno.mother.raw %>% filter(log2FC_mg < 0)
```

``` r
ora.geno.mother.kegg.up = enricher(geno.mother.raw.up$KEGG , TERM2GENE = kegg.pathways %>% select(-name),
                                universe = annot.db %>% pull(KEGG), pvalueCutoff = 0.2, minGSSize = 3)
```

``` r
ora.geno.mother.kegg.down = enricher(geno.mother.raw.down$KEGG , TERM2GENE = kegg.pathways %>% select(-name),
                                universe = annot.db %>% pull(KEGG), pvalueCutoff = 0.1, minGSSize = 3)
```

### GSEA

#### Input data

Raw fold changes:

``` r
gsea.input.gestation = all.fc %>% 
  arrange(desc(gestation)) %>% 
  na.omit() %>%
  pull(gestation,KEGG) 

gsea.gestation.kegg = GSEA(gsea.input.gestation, 
                           TERM2GENE = kegg.pathways %>% select(-name),
                           minGSSize = 3, pvalueCutoff = 1,
                           pAdjustMethod = "none")
```

    preparing geneSet collections...

    GSEA analysis...

    leading edge analysis...

    done...

``` r
tibble(gsea.gestation.kegg@result)
```

    # A tibble: 27 × 11
       ID     Description setSize enrichmentScore   NES pvalue p.adjust qvalue  rank
       <chr>  <chr>         <int>           <dbl> <dbl>  <dbl>    <dbl>  <dbl> <dbl>
     1 Purin… Purine met…       7          -0.731 -1.30  0.155    0.155  0.974     9
     2 Nucle… Nucleotide…       6          -0.740 -1.28  0.168    0.168  0.974     9
     3 Cyste… Cysteine a…       5           0.652  1.24  0.238    0.238  0.974     1
     4 Pheny… Phenylalan…       4           0.670  1.20  0.306    0.306  0.974    10
     5 Tyros… Tyrosine m…       3           0.726  1.18  0.310    0.310  0.974     6
     6 Sulfu… Sulfur met…       4           0.632  1.13  0.379    0.379  0.974     6
     7 2-Oxo… 2-Oxocarbo…       8           0.467  1.04  0.380    0.380  0.974    11
     8 Argin… Arginine b…       3          -0.732 -1.11  0.395    0.395  0.974    15
     9 Valin… Valine, le…       3           0.683  1.11  0.408    0.408  0.974    16
    10 Valin… Valine, le…       3           0.683  1.11  0.408    0.408  0.974    16
    # ℹ 17 more rows
    # ℹ 2 more variables: leading_edge <chr>, core_enrichment <chr>

Absolute fold changes:

``` r
gsea.input.gestation = all.fc %>%
  mutate(gestation = abs(gestation)) %>% 
  arrange(desc(gestation)) %>% 
  na.omit() %>%
  pull(gestation,KEGG) 
```

#### Different pathway set

``` r
gsea.gestation.network = GSEA(gsea.input.gestation, 
                      TERM2GENE = metab.network.pathways %>% select(subsystem, kegg) %>% na.omit(),
                      minGSSize = 3, pvalueCutoff = 0.1, pAdjustMethod = "none")
```

    preparing geneSet collections...

    GSEA analysis...

    Warning in preparePathwaysAndStats(pathways, stats, minSize, maxSize,
    gseaParam, : All values in the stats vector are greater than zero and scoreType
    is "std", maybe you should switch to scoreType = "pos".

    leading edge analysis...

    done...

``` r
tibble(gsea.gestation.network@result)
```

    # A tibble: 1 × 11
      ID      Description setSize enrichmentScore   NES pvalue p.adjust qvalue  rank
      <chr>   <chr>         <int>           <dbl> <dbl>  <dbl>    <dbl>  <dbl> <int>
    1 Purine… Purine met…      11           0.709  1.31 0.0924   0.0924  0.956    11
    # ℹ 2 more variables: leading_edge <chr>, core_enrichment <chr>
