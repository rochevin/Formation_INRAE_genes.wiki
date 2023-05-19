
# Gene Enrichment Analysis with `ClusterProfiler`

## Librairies

``` r
require(tidyverse)
```

    Loading required package: tidyverse

    ── Attaching core tidyverse packages ──────────────────────── tidyverse 2.0.0 ──
    ✔ dplyr     1.1.2     ✔ readr     2.1.4
    ✔ forcats   1.0.0     ✔ stringr   1.5.0
    ✔ ggplot2   3.4.2     ✔ tibble    3.2.1
    ✔ lubridate 1.9.2     ✔ tidyr     1.3.0
    ✔ purrr     1.0.1     
    ── Conflicts ────────────────────────────────────────── tidyverse_conflicts() ──
    ✖ dplyr::filter() masks stats::filter()
    ✖ dplyr::lag()    masks stats::lag()
    ℹ Use the conflicted package (<http://conflicted.r-lib.org/>) to force all conflicts to become errors

``` r
require(readxl)
```

    Loading required package: readxl

``` r
require(clusterProfiler)
```

    Loading required package: clusterProfiler

    clusterProfiler v4.8.1  For help: https://yulab-smu.top/biomedical-knowledge-mining-book/

    If you use clusterProfiler in published research, please cite:
    T Wu, E Hu, S Xu, M Chen, P Guo, Z Dai, T Feng, L Zhou, W Tang, L Zhan, X Fu, S Liu, X Bo, and G Yu. clusterProfiler 4.0: A universal enrichment tool for interpreting omics data. The Innovation. 2021, 2(3):100141

    Attaching package: 'clusterProfiler'

    The following object is masked from 'package:purrr':

        simplify

    The following object is masked from 'package:stats':

        filter

``` r
require(ReactomePA)
```

    Loading required package: ReactomePA
    ReactomePA v1.44.0  For help: https://yulab-smu.top/biomedical-knowledge-mining-book/

    If you use ReactomePA in published research, please cite:
    Guangchuang Yu, Qing-Yu He. ReactomePA: an R/Bioconductor package for reactome pathway analysis and visualization. Molecular BioSystems 2016, 12(2):477-479

``` r
require(DOSE)
```

    Loading required package: DOSE
    DOSE v3.26.1  For help: https://yulab-smu.top/biomedical-knowledge-mining-book/

    If you use DOSE in published research, please cite:
    Guangchuang Yu, Li-Gen Wang, Guang-Rong Yan, Qing-Yu He. DOSE: an R/Bioconductor package for Disease Ontology Semantic and Enrichment analysis. Bioinformatics 2015, 31(4):608-609

``` r
require(AnnotationHub)
```

    Loading required package: AnnotationHub
    Loading required package: BiocGenerics

    Attaching package: 'BiocGenerics'

    The following objects are masked from 'package:lubridate':

        intersect, setdiff, union

    The following objects are masked from 'package:dplyr':

        combine, intersect, setdiff, union

    The following objects are masked from 'package:stats':

        IQR, mad, sd, var, xtabs

    The following objects are masked from 'package:base':

        anyDuplicated, aperm, append, as.data.frame, basename, cbind,
        colnames, dirname, do.call, duplicated, eval, evalq, Filter, Find,
        get, grep, grepl, intersect, is.unsorted, lapply, Map, mapply,
        match, mget, order, paste, pmax, pmax.int, pmin, pmin.int,
        Position, rank, rbind, Reduce, rownames, sapply, setdiff, sort,
        table, tapply, union, unique, unsplit, which.max, which.min

    Loading required package: BiocFileCache
    Loading required package: dbplyr

    Attaching package: 'dbplyr'

    The following objects are masked from 'package:dplyr':

        ident, sql

``` r
require(BiocHubsShiny)
```

    Loading required package: BiocHubsShiny
    Loading required package: shiny

``` r
require(biomaRt)
```

    Loading required package: biomaRt

``` r
require(ensembldb)
```

    Loading required package: ensembldb
    Loading required package: GenomicRanges
    Loading required package: stats4
    Loading required package: S4Vectors

    Attaching package: 'S4Vectors'

    The following object is masked from 'package:clusterProfiler':

        rename

    The following objects are masked from 'package:lubridate':

        second, second<-

    The following objects are masked from 'package:dplyr':

        first, rename

    The following object is masked from 'package:tidyr':

        expand

    The following object is masked from 'package:utils':

        findMatches

    The following objects are masked from 'package:base':

        expand.grid, I, unname

    Loading required package: IRanges

    Attaching package: 'IRanges'

    The following object is masked from 'package:clusterProfiler':

        slice

    The following object is masked from 'package:lubridate':

        %within%

    The following objects are masked from 'package:dplyr':

        collapse, desc, slice

    The following object is masked from 'package:purrr':

        reduce

    Loading required package: GenomeInfoDb
    Loading required package: GenomicFeatures
    Loading required package: AnnotationDbi
    Loading required package: Biobase
    Welcome to Bioconductor

        Vignettes contain introductory material; view with
        'browseVignettes()'. To cite Bioconductor, see
        'citation("Biobase")', and for packages 'citation("pkgname")'.


    Attaching package: 'Biobase'

    The following object is masked from 'package:AnnotationHub':

        cache


    Attaching package: 'AnnotationDbi'

    The following object is masked from 'package:clusterProfiler':

        select

    The following object is masked from 'package:dplyr':

        select

    Loading required package: AnnotationFilter

    Attaching package: 'ensembldb'

    The following object is masked from 'package:clusterProfiler':

        filter

    The following object is masked from 'package:dplyr':

        filter

    The following object is masked from 'package:stats':

        filter

``` r
require(rbioapi)
```

    Loading required package: rbioapi

## Pre-processing

### BioMart

### Check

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

Check datasets availables

``` r
ensembl <- useEnsembl(biomart = "genes")
listDatasets(ensembl)
```

                               dataset
    1     abrachyrhynchus_gene_ensembl
    2         acalliptera_gene_ensembl
    3       acarolinensis_gene_ensembl
    4        acchrysaetos_gene_ensembl
    5        acitrinellus_gene_ensembl
    6        amelanoleuca_gene_ensembl
    7          amexicanus_gene_ensembl
    8          anancymaae_gene_ensembl
    9          aocellaris_gene_ensembl
    10           apercula_gene_ensembl
    11     aplatyrhynchos_gene_ensembl
    12      apolyacanthus_gene_ensembl
    13    applatyrhynchos_gene_ensembl
    14       atestudineus_gene_ensembl
    15            bbbison_gene_ensembl
    16         bgrunniens_gene_ensembl
    17           bihybrid_gene_ensembl
    18          bmusculus_gene_ensembl
    19             bmutus_gene_ensembl
    20         bsplendens_gene_ensembl
    21            btaurus_gene_ensembl
    22        cabingdonii_gene_ensembl
    23              catys_gene_ensembl
    24           cauratus_gene_ensembl
    25           cccarpio_gene_ensembl
    26       cdromedarius_gene_ensembl
    27           celegans_gene_ensembl
    28        cgchok1gshd_gene_ensembl
    29             cgobio_gene_ensembl
    30          charengus_gene_ensembl
    31            chircus_gene_ensembl
    32         choffmanni_gene_ensembl
    33     chyarkandensis_gene_ensembl
    34      cintestinalis_gene_ensembl
    35           cjacchus_gene_ensembl
    36          cjaponica_gene_ensembl
    37          clanigera_gene_ensembl
    38            cldingo_gene_ensembl
    39       clfamiliaris_gene_ensembl
    40            clumpus_gene_ensembl
    41             cmilii_gene_ensembl
    42           cpbellii_gene_ensembl
    43         cporcellus_gene_ensembl
    44           cporosus_gene_ensembl
    45           csabaeus_gene_ensembl
    46          csavignyi_gene_ensembl
    47        csemilaevis_gene_ensembl
    48          csyrichta_gene_ensembl
    49        cvariegatus_gene_ensembl
    50           cwagneri_gene_ensembl
    51        dclupeoides_gene_ensembl
    52            dlabrax_gene_ensembl
    53            dleucas_gene_ensembl
    54      dmelanogaster_gene_ensembl
    55      dnovemcinctus_gene_ensembl
    56             dordii_gene_ensembl
    57             drerio_gene_ensembl
    58            easinus_gene_ensembl
    59           eburgeri_gene_ensembl
    60          ecaballus_gene_ensembl
    61       ecalabaricus_gene_ensembl
    62        eelectricus_gene_ensembl
    63         eeuropaeus_gene_ensembl
    64            elucius_gene_ensembl
    65          etelfairi_gene_ensembl
    66        falbicollis_gene_ensembl
    67             fcatus_gene_ensembl
    68      fheteroclitus_gene_ensembl
    69         gaculeatus_gene_ensembl
    70          gevgoodei_gene_ensembl
    71            gfortis_gene_ensembl
    72            ggallus_gene_ensembl
    73           ggorilla_gene_ensembl
    74            gmorhua_gene_ensembl
    75           hburtoni_gene_ensembl
    76             hcomes_gene_ensembl
    77           hgfemale_gene_ensembl
    78             hhucho_gene_ensembl
    79           hsapiens_gene_ensembl
    80         ipunctatus_gene_ensembl
    81  itridecemlineatus_gene_ensembl
    82           jjaculus_gene_ensembl
    83        kmarmoratus_gene_ensembl
    84          lafricana_gene_ensembl
    85          lbergylta_gene_ensembl
    86        lcalcarifer_gene_ensembl
    87         lchalumnae_gene_ensembl
    88            lcrocea_gene_ensembl
    89       llaticaudata_gene_ensembl
    90       lleishanense_gene_ensembl
    91          loculatus_gene_ensembl
    92           marmatus_gene_ensembl
    93           mauratus_gene_ensembl
    94            mcaroli_gene_ensembl
    95         mdomestica_gene_ensembl
    96      mfascicularis_gene_ensembl
    97         mgallopavo_gene_ensembl
    98       mleucophaeus_gene_ensembl
    99         mlucifugus_gene_ensembl
    100         mmmarmota_gene_ensembl
    101        mmonoceros_gene_ensembl
    102      mmoschiferus_gene_ensembl
    103          mmulatta_gene_ensembl
    104          mmurdjan_gene_ensembl
    105          mmurinus_gene_ensembl
    106         mmusculus_gene_ensembl
    107       mnemestrina_gene_ensembl
    108      mochrogaster_gene_ensembl
    109           mpahari_gene_ensembl
    110            mpfuro_gene_ensembl
    111       mspicilegus_gene_ensembl
    112          mspretus_gene_ensembl
    113            mzebra_gene_ensembl
    114        nbrichardi_gene_ensembl
    115          neugenii_gene_ensembl
    116          nfurzeri_gene_ensembl
    117           ngalili_gene_ensembl
    118       nleucogenys_gene_ensembl
    119             nnaja_gene_ensembl
    120         nscutatus_gene_ensembl
    121            nvison_gene_ensembl
    122         oanatinus_gene_ensembl
    123     oarambouillet_gene_ensembl
    124            oaries_gene_ensembl
    125        ocuniculus_gene_ensembl
    126            odegus_gene_ensembl
    127        ogarnettii_gene_ensembl
    128        ojavanicus_gene_ensembl
    129          okisutch_gene_ensembl
    130          olatipes_gene_ensembl
    131       omelastigma_gene_ensembl
    132           omykiss_gene_ensembl
    133        oniloticus_gene_ensembl
    134         oprinceps_gene_ensembl
    135         osinensis_gene_ensembl
    136      otshawytscha_gene_ensembl
    137           pabelii_gene_ensembl
    138           panubis_gene_ensembl
    139         pcapensis_gene_ensembl
    140          pcatodon_gene_ensembl
    141         pcinereus_gene_ensembl
    142        pcoquereli_gene_ensembl
    143          pformosa_gene_ensembl
    144       pkingsleyae_gene_ensembl
    145        platipinna_gene_ensembl
    146              pleo_gene_ensembl
    147            pmajor_gene_ensembl
    148          pmarinus_gene_ensembl
    149         pmbairdii_gene_ensembl
    150          pmuralis_gene_ensembl
    151        pnattereri_gene_ensembl
    152         pnyererei_gene_ensembl
    153         ppaniscus_gene_ensembl
    154           ppardus_gene_ensembl
    155       preticulata_gene_ensembl
    156            psimus_gene_ensembl
    157         psinensis_gene_ensembl
    158            psinus_gene_ensembl
    159         ptaltaica_gene_ensembl
    160         ptextilis_gene_ensembl
    161      ptroglodytes_gene_ensembl
    162         pvampyrus_gene_ensembl
    163            rbieti_gene_ensembl
    164    rferrumequinum_gene_ensembl
    165       rnorvegicus_gene_ensembl
    166        rroxellana_gene_ensembl
    167          saraneus_gene_ensembl
    168           saurata_gene_ensembl
    169     sbboliviensis_gene_ensembl
    170          scanaria_gene_ensembl
    171       scaustralis_gene_ensembl
    172       scerevisiae_gene_ensembl
    173         sdumerili_gene_ensembl
    174         sformosus_gene_ensembl
    175          sgrahami_gene_ensembl
    176       shabroptila_gene_ensembl
    177         sharrisii_gene_ensembl
    178        sldorsalis_gene_ensembl
    179       slucioperca_gene_ensembl
    180          smaximus_gene_ensembl
    181         smerianae_gene_ensembl
    182         spartitus_gene_ensembl
    183        spunctatus_gene_ensembl
    184            ssalar_gene_ensembl
    185           ssbamei_gene_ensembl
    186       ssberkshire_gene_ensembl
    187           sscrofa_gene_ensembl
    188       sshampshire_gene_ensembl
    189          ssjinhua_gene_ensembl
    190        sslandrace_gene_ensembl
    191      sslargewhite_gene_ensembl
    192         ssmeishan_gene_ensembl
    193        sspietrain_gene_ensembl
    194       ssrongchang_gene_ensembl
    195         sstibetan_gene_ensembl
    196          ssusmarc_gene_ensembl
    197       sswuzhishan_gene_ensembl
    198           strutta_gene_ensembl
    199         svulgaris_gene_ensembl
    200        tbelangeri_gene_ensembl
    201       tctriunguis_gene_ensembl
    202          tguttata_gene_ensembl
    203     tnigroviridis_gene_ensembl
    204         trubripes_gene_ensembl
    205        ttruncatus_gene_ensembl
    206       uamericanus_gene_ensembl
    207        umaritimus_gene_ensembl
    208          uparryii_gene_ensembl
    209            vpacos_gene_ensembl
    210          vursinus_gene_ensembl
    211           vvulpes_gene_ensembl
    212        xmaculatus_gene_ensembl
    213       xtropicalis_gene_ensembl
                                                         description
    1                          Pink-footed goose genes (ASM259213v1)
    2                               Eastern happy genes (fAstCal1.2)
    3                                Green anole genes (AnoCar2.0v2)
    4                                Golden eagle genes (bAquChr1.2)
    5                                 Midas cichlid genes (Midas_v5)
    6                                Giant panda genes (ASM200744v2)
    7                   Mexican tetra genes (Astyanax_mexicanus-2.0)
    8                             Ma's night monkey genes (Anan_2.0)
    9                            Clown anemonefish genes (AmpOce1.0)
    10                              Orange clownfish genes (Nemo_v1)
    11                                   Mallard genes (ASM874695v1)
    12                             Spiny chromis genes (ASM210954v1)
    13                                      Duck genes (CAU_duck1.0)
    14                             Climbing perch genes (fAnaTes1.2)
    15                           American bison genes (Bison_UMD1.0)
    16                           Domestic yak genes (LU_Bosgru_v3.0)
    17                    Hybrid - Bos Indicus genes (UOA_Brahman_1)
    18                                Blue whale genes (mBalMus1.v2)
    19                                  Wild yak genes (BosGru_v2.0)
    20                      Siamese fighting fish genes (fBetSpl5.2)
    21                                        Cow genes (ARS-UCD1.2)
    22            Abingdon island giant tortoise genes (ASM359739v1)
    23                               Sooty mangabey genes (Caty_1.0)
    24                                  Goldfish genes (ASM336829v1)
    25                            Common carp genes (Cypcar_WagV4.0)
    26                                 Arabian camel genes (CamDro2)
    27          Caenorhabditis elegans (PRJNA13758) genes (WBcel235)
    28                  Chinese hamster CHOK1GS genes (CHOK1GS_HDv1)
    29                        Channel bull blenny genes (fCotGob3.1)
    30                            Atlantic herring genes (Ch_v2.0.2)
    31                                             Goat genes (ARS1)
    32                                         Sloth genes (choHof1)
    33                                   Yarkand deer genes (CEY_v1)
    34                                     C.intestinalis genes (KH)
    35              White-tufted-ear marmoset genes (mCalJac1.pat.X)
    36                  Japanese quail genes (Coturnix_japonica_2.0)
    37                      Long-tailed chinchilla genes (ChiLan1.0)
    38                                     Dingo genes (ASM325472v1)
    39                                      Dog genes (ROS_Cfam_1.0)
    40                                 Lumpfish genes (fCycLum1.pri)
    41              Elephant shark genes (Callorhinchus_milii-6.1.3)
    42           Painted turtle genes (Chrysemys_picta_bellii-3.0.3)
    43                                  Guinea Pig genes (Cavpor3.0)
    44           Australian saltwater crocodile genes (CroPor_comp1)
    45                                  Vervet-AGM genes (ChlSab1.1)
    46                                   C.savignyi genes (CSAV 2.0)
    47                                  Tongue sole genes (Cse_v1.0)
    48                        Tarsier genes (Tarsius_syrichta-2.0.1)
    49                    Sheepshead minnow genes (C_variegatus-1.0)
    50                    Chacoan peccary genes (CatWag_v2_BIUU_UCD)
    51                           Denticle herring genes (fDenClu1.1)
    52                          European seabass genes (dlabrax2021)
    53                              Beluga whale genes (ASM228892v3)
    54                      Drosophila melanogaster genes (BDGP6.32)
    55                                   Armadillo genes (Dasnov3.0)
    56                                 Kangaroo rat genes (Dord_2.0)
    57                                      Zebrafish genes (GRCz11)
    58                                   Donkey genes (ASM1607732v2)
    59                                  Hagfish genes (Eburgeri_3.2)
    60                                       Horse genes (EquCab3.0)
    61                                   Reedfish genes (fErpCal1.1)
    62                      Electric eel genes (Ee_SOAP_WITH_SSPACE)
    63                                      Hedgehog genes (eriEur1)
    64                                 Northern pike genes (Eluc_v4)
    65                         Lesser hedgehog tenrec genes (TENREC)
    66                         Collared flycatcher genes (FicAlb1.5)
    67                                   Cat genes (Felis_catus_9.0)
    68                 Mummichog genes (Fundulus_heteroclitus-3.0.2)
    69                                  Stickleback genes (BROAD S1)
    70              Goodes thornscrub tortoise genes (rGopEvg1_v1.p)
    71                        Medium ground-finch genes (GeoFor_1.0)
    72                   Chicken genes (bGalGal1.mat.broiler.GRCg7b)
    73                                       Gorilla genes (gorGor4)
    74                                Atlantic cod genes (gadMor3.0)
    75                       Burton's mouthbrooder genes (AstBur1.0)
    76                    Tiger tail seahorse genes (H_comes_QL1_v1)
    77               Naked mole-rat female genes (HetGla_female_1.0)
    78                                    Huchen genes (ASM331708v1)
    79                                      Human genes (GRCh38.p13)
    80                            Channel catfish genes (IpCoco_1.2)
    81                                    Squirrel genes (SpeTri2.0)
    82                      Lesser Egyptian jerboa genes (JacJac1.0)
    83                          Mangrove rivulus genes (ASM164957v1)
    84                                    Elephant genes (Loxafr3.0)
    85                              Ballan wrasse genes (BallGen_V1)
    86                  Barramundi perch genes (ASB_HGAPassembly_v1)
    87                                    Coelacanth genes (LatCha1)
    88                     Large yellow croaker genes (L_crocea_2.0)
    89                      Blue-ringed sea krait genes (latLat_1.0)
    90                        Leishan spiny toad genes (ASM966780v1)
    91                                   Spotted gar genes (LepOcu1)
    92                                Zig-zag eel genes (fMasArm1.2)
    93                              Golden Hamster genes (MesAur1.0)
    94                          Ryukyu mouse genes (CAROLI_EIJ_v1.1)
    95                                      Opossum genes (ASM229v1)
    96           Crab-eating macaque genes (Macaca_fascicularis_6.0)
    97                                     Turkey genes (Turkey_5.1)
    98                                     Drill genes (Mleu.le_1.0)
    99                                    Microbat genes (Myoluc2.0)
    100                              Alpine marmot genes (marMar2.1)
    101                                Narwhal genes (NGI_Narwhal_1)
    102                Siberian musk deer genes (MosMos_v2_BIUU_UCD)
    103                                      Macaque genes (Mmul_10)
    104                      Pinecone soldierfish genes (fMyrMur1.1)
    105                                 Mouse Lemur genes (Mmur_3.0)
    106                                         Mouse genes (GRCm39)
    107                          Pig-tailed macaque genes (Mnem_1.0)
    108                               Prairie vole genes (MicOch1.0)
    109                          Shrew mouse genes (PAHARI_EIJ_v1.1)
    110                                  Ferret genes (MusPutFur1.0)
    111                                 Steppe mouse genes (MUSP714)
    112                          Algerian mouse genes (SPRET_EiJ_v1)
    113                            Zebra mbuna genes (M_zebra_UMD2a)
    114                           Lyretail cichlid genes (NeoBri1.0)
    115                                     Wallaby genes (Meug_1.0)
    116                     Turquoise killifish genes (Nfu_20140520)
    117 Upper Galilee mountains blind mole rat genes (S.galili_v1.0)
    118                                      Gibbon genes (Nleu_3.0)
    119                                 Indian cobra genes (Nana_v5)
    120                     Mainland tiger snake genes (TS10Xv2-PRI)
    121                              American mink genes (NNQGG.v01)
    122                               Platypus genes (mOrnAna1.p.v1)
    123                           Sheep genes (Oar_rambouillet_v1.0)
    124                               Sheep (texel) genes (Oar_v3.1)
    125                                     Rabbit genes (OryCun2.0)
    126                                       Degu genes (OctDeg1.0)
    127                                     Bushbaby genes (OtoGar3)
    128                           Javanese ricefish genes (OJAV_1.1)
    129                                  Coho salmon genes (Okis_V2)
    130                     Japanese medaka HdrR genes (ASM223467v1)
    131                           Indian medaka genes (Om_v0.7.RACA)
    132                         Rainbow trout genes (USDA_OmykA_1.1)
    133                    Nile tilapia genes (O_niloticus_UMD_NMBU)
    134                                   Pika genes (OchPri2.0-Ens)
    135                           Chinese medaka genes (ASM858656v1)
    136                             Chinook salmon genes (Otsh_v1.0)
    137                       Sumatran orangutan genes (Susie_PABv2)
    138                              Olive baboon genes (Panubis1.0)
    139                                        Hyrax genes (proCap1)
    140                              Sperm whale genes (ASM283717v2)
    141                               Koala genes (phaCin_unsw_v4.1)
    142                           Coquerel's sifaka genes (Pcoq_1.0)
    143                  Amazon molly genes (Poecilia_formosa-5.1.2)
    144                  Paramormyrops kingsleyae genes (PKINGS_0.1)
    145                        Sailfin molly genes (P_latipinna-1.0)
    146                                       Lion genes (PanLeo1.0)
    147                             Great Tit genes (Parus_major1.1)
    148                                 Lamprey genes (Pmarinus_7.0)
    149             Northern American deer mouse genes (HU_Pman_2.1)
    150                        Common wall lizard genes (PodMur_1.0)
    151      Red-bellied piranha genes (Pygocentrus_nattereri-1.0.2)
    152                      Makobe Island cichlid genes (PunNye1.0)
    153                                     Bonobo genes (panpan1.1)
    154                                    Leopard genes (PanPar1.0)
    155                            Guppy genes (Guppy_female_1.0_MT)
    156                      Greater bamboo lemur genes (Prosim_1.0)
    157                  Chinese softshell turtle genes (PelSin_1.0)
    158                                 Vaquita genes (mPhoSin1.pri)
    159                                      Tiger genes (PanTig1.0)
    160                     Eastern brown snake genes (EBS10Xv2-PRI)
    161                               Chimpanzee genes (Pan_tro_3.0)
    162                                      Megabat genes (pteVam1)
    163                  Black snub-nosed monkey genes (ASM169854v1)
    164                  Greater horseshoe bat genes (mRhiFer1_v1.p)
    165                                        Rat genes (mRatBN7.2)
    166                     Golden snub-nosed monkey genes (Rrox_v1)
    167                                        Shrew genes (sorAra1)
    168                         Gilthead seabream genes (fSpaAur1.1)
    169                   Bolivian squirrel monkey genes (SaiBol1.0)
    170                                   Common canary genes (SCA1)
    171                           African ostrich genes (ASM69896v1)
    172                     Saccharomyces cerevisiae genes (R64-1-1)
    173                            Greater amberjack genes (Sdu_1.0)
    174                          Asian bonytongue genes (fSclFor1.1)
    175             Golden-line barbel genes (SAMN03320097.WGS_v1.1)
    176                                 Kakapo genes (bStrHab1_v1.p)
    177                          Tasmanian devil genes (mSarHar1.11)
    178                          Yellowtail amberjack genes (Sedor1)
    179                                Pike-perch genes (SLUC_FBN_1)
    180                                  Turbot genes (ASM1334776v1)
    181             Argentine black and white tegu genes (HLtupMer3)
    182          Bicolor damselfish genes (Stegastes_partitus-1.0.2)
    183                                  Tuatara genes (ASM311381v1)
    184                            Atlantic salmon genes (Ssal_v3.1)
    185                             Pig - Bamei genes (Bamei_pig_v1)
    186                     Pig - Berkshire genes (Berkshire_pig_v1)
    187                                      Pig genes (Sscrofa11.1)
    188                     Pig - Hampshire genes (Hampshire_pig_v1)
    189                           Pig - Jinhua genes (Jinhua_pig_v1)
    190                       Pig - Landrace genes (Landrace_pig_v1)
    191                      Pig - Largewhite genes (Large_White_v1)
    192                         Pig - Meishan genes (Meishan_pig_v1)
    193                       Pig - Pietrain genes (Pietrain_pig_v1)
    194                     Pig - Rongchang genes (Rongchang_pig_v1)
    195                         Pig - Tibetan genes (Tibetan_Pig_v2)
    196                                Pig USMARC genes (USMARCv1.0)
    197                         Pig - Wuzhishan genes (minipig_v1.0)
    198                               Brown trout genes (fSalTru1.1)
    199                     Eurasian red squirrel genes (mSciVul1.1)
    200                                   Tree Shrew genes (tupBel1)
    201              Three-toed box turtle genes (T_m_triunguis-2.0)
    202                            Zebra finch genes (bTaeGut1_v1.p)
    203                              Tetraodon genes (TETRAODON 8.0)
    204                                      Fugu genes (fTakRub1.2)
    205                                      Dolphin genes (turTru1)
    206                      American black bear genes (ASM334442v1)
    207                                Polar bear genes (UrsMar_1.0)
    208                   Arctic ground squirrel genes (ASM342692v1)
    209                                       Alpaca genes (vicPac1)
    210      Common wombat genes (bare-nosed_wombat_genome_assembly)
    211                                    Red fox genes (VulVul2.2)
    212                       Platyfish genes (X_maculatus-5.0-male)
    213                   Tropical clawed frog genes (UCB_Xtro_10.0)
                                  version
    1                         ASM259213v1
    2                          fAstCal1.2
    3                         AnoCar2.0v2
    4                          bAquChr1.2
    5                            Midas_v5
    6                         ASM200744v2
    7              Astyanax_mexicanus-2.0
    8                            Anan_2.0
    9                           AmpOce1.0
    10                            Nemo_v1
    11                        ASM874695v1
    12                        ASM210954v1
    13                        CAU_duck1.0
    14                         fAnaTes1.2
    15                       Bison_UMD1.0
    16                     LU_Bosgru_v3.0
    17                      UOA_Brahman_1
    18                        mBalMus1.v2
    19                        BosGru_v2.0
    20                         fBetSpl5.2
    21                         ARS-UCD1.2
    22                        ASM359739v1
    23                           Caty_1.0
    24                        ASM336829v1
    25                     Cypcar_WagV4.0
    26                            CamDro2
    27                           WBcel235
    28                       CHOK1GS_HDv1
    29                         fCotGob3.1
    30                          Ch_v2.0.2
    31                               ARS1
    32                            choHof1
    33                             CEY_v1
    34                                 KH
    35                     mCalJac1.pat.X
    36              Coturnix_japonica_2.0
    37                          ChiLan1.0
    38                        ASM325472v1
    39                       ROS_Cfam_1.0
    40                       fCycLum1.pri
    41          Callorhinchus_milii-6.1.3
    42       Chrysemys_picta_bellii-3.0.3
    43                          Cavpor3.0
    44                       CroPor_comp1
    45                          ChlSab1.1
    46                           CSAV 2.0
    47                           Cse_v1.0
    48             Tarsius_syrichta-2.0.1
    49                   C_variegatus-1.0
    50                 CatWag_v2_BIUU_UCD
    51                         fDenClu1.1
    52                        dlabrax2021
    53                        ASM228892v3
    54                           BDGP6.32
    55                          Dasnov3.0
    56                           Dord_2.0
    57                             GRCz11
    58                       ASM1607732v2
    59                       Eburgeri_3.2
    60                          EquCab3.0
    61                         fErpCal1.1
    62                Ee_SOAP_WITH_SSPACE
    63                            eriEur1
    64                            Eluc_v4
    65                             TENREC
    66                          FicAlb1.5
    67                    Felis_catus_9.0
    68        Fundulus_heteroclitus-3.0.2
    69                           BROAD S1
    70                      rGopEvg1_v1.p
    71                         GeoFor_1.0
    72        bGalGal1.mat.broiler.GRCg7b
    73                            gorGor4
    74                          gadMor3.0
    75                          AstBur1.0
    76                     H_comes_QL1_v1
    77                  HetGla_female_1.0
    78                        ASM331708v1
    79                         GRCh38.p13
    80                         IpCoco_1.2
    81                          SpeTri2.0
    82                          JacJac1.0
    83                        ASM164957v1
    84                          Loxafr3.0
    85                         BallGen_V1
    86                ASB_HGAPassembly_v1
    87                            LatCha1
    88                       L_crocea_2.0
    89                         latLat_1.0
    90                        ASM966780v1
    91                            LepOcu1
    92                         fMasArm1.2
    93                          MesAur1.0
    94                    CAROLI_EIJ_v1.1
    95                           ASM229v1
    96            Macaca_fascicularis_6.0
    97                         Turkey_5.1
    98                        Mleu.le_1.0
    99                          Myoluc2.0
    100                         marMar2.1
    101                     NGI_Narwhal_1
    102                MosMos_v2_BIUU_UCD
    103                           Mmul_10
    104                        fMyrMur1.1
    105                          Mmur_3.0
    106                            GRCm39
    107                          Mnem_1.0
    108                         MicOch1.0
    109                   PAHARI_EIJ_v1.1
    110                      MusPutFur1.0
    111                           MUSP714
    112                      SPRET_EiJ_v1
    113                     M_zebra_UMD2a
    114                         NeoBri1.0
    115                          Meug_1.0
    116                      Nfu_20140520
    117                     S.galili_v1.0
    118                          Nleu_3.0
    119                           Nana_v5
    120                       TS10Xv2-PRI
    121                         NNQGG.v01
    122                     mOrnAna1.p.v1
    123              Oar_rambouillet_v1.0
    124                          Oar_v3.1
    125                         OryCun2.0
    126                         OctDeg1.0
    127                           OtoGar3
    128                          OJAV_1.1
    129                           Okis_V2
    130                       ASM223467v1
    131                      Om_v0.7.RACA
    132                    USDA_OmykA_1.1
    133              O_niloticus_UMD_NMBU
    134                     OchPri2.0-Ens
    135                       ASM858656v1
    136                         Otsh_v1.0
    137                       Susie_PABv2
    138                        Panubis1.0
    139                           proCap1
    140                       ASM283717v2
    141                  phaCin_unsw_v4.1
    142                          Pcoq_1.0
    143            Poecilia_formosa-5.1.2
    144                        PKINGS_0.1
    145                   P_latipinna-1.0
    146                         PanLeo1.0
    147                    Parus_major1.1
    148                      Pmarinus_7.0
    149                       HU_Pman_2.1
    150                        PodMur_1.0
    151       Pygocentrus_nattereri-1.0.2
    152                         PunNye1.0
    153                         panpan1.1
    154                         PanPar1.0
    155               Guppy_female_1.0_MT
    156                        Prosim_1.0
    157                        PelSin_1.0
    158                      mPhoSin1.pri
    159                         PanTig1.0
    160                      EBS10Xv2-PRI
    161                       Pan_tro_3.0
    162                           pteVam1
    163                       ASM169854v1
    164                     mRhiFer1_v1.p
    165                         mRatBN7.2
    166                           Rrox_v1
    167                           sorAra1
    168                        fSpaAur1.1
    169                         SaiBol1.0
    170                              SCA1
    171                        ASM69896v1
    172                           R64-1-1
    173                           Sdu_1.0
    174                        fSclFor1.1
    175             SAMN03320097.WGS_v1.1
    176                     bStrHab1_v1.p
    177                       mSarHar1.11
    178                            Sedor1
    179                        SLUC_FBN_1
    180                      ASM1334776v1
    181                         HLtupMer3
    182          Stegastes_partitus-1.0.2
    183                       ASM311381v1
    184                         Ssal_v3.1
    185                      Bamei_pig_v1
    186                  Berkshire_pig_v1
    187                       Sscrofa11.1
    188                  Hampshire_pig_v1
    189                     Jinhua_pig_v1
    190                   Landrace_pig_v1
    191                    Large_White_v1
    192                    Meishan_pig_v1
    193                   Pietrain_pig_v1
    194                  Rongchang_pig_v1
    195                    Tibetan_Pig_v2
    196                        USMARCv1.0
    197                      minipig_v1.0
    198                        fSalTru1.1
    199                        mSciVul1.1
    200                           tupBel1
    201                 T_m_triunguis-2.0
    202                     bTaeGut1_v1.p
    203                     TETRAODON 8.0
    204                        fTakRub1.2
    205                           turTru1
    206                       ASM334442v1
    207                        UrsMar_1.0
    208                       ASM342692v1
    209                           vicPac1
    210 bare-nosed_wombat_genome_assembly
    211                         VulVul2.2
    212              X_maculatus-5.0-male
    213                     UCB_Xtro_10.0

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
filters
```

                                  name
    1                  chromosome_name
    2                            start
    3                              end
    4                           name_2
    5                       qtl_region
    6                           strand
    7               chromosomal_region
    8                     with_biogrid
    9                      with_chembl
    10      with_entrezgene_trans_name
    11                       with_embl
    12               with_arrayexpress
    13                         with_go
    14                 with_goslim_goa
    15                       with_hgnc
    16                 with_protein_id
    17                     with_merops
    18                    with_mirbase
    19         with_mirbase_trans_name
    20                 with_entrezgene
    21                        with_pdb
    22                   with_reactome
    23              with_reactome_gene
    24        with_reactome_transcript
    25                with_refseq_mrna
    26      with_refseq_mrna_predicted
    27               with_refseq_ncrna
    28     with_refseq_ncrna_predicted
    29             with_refseq_peptide
    30   with_refseq_peptide_predicted
    31                       with_rfam
    32            with_rfam_trans_name
    33                 with_rnacentral
    34            with_hgnc_trans_name
    35                    with_uniparc
    36                 with_uniprot_gn
    37            with_uniprot_isoform
    38           with_uniprotswissprot
    39            with_uniprotsptrembl
    40                       with_vgnc
    41                   with_wikigene
    42                 ensembl_gene_id
    43         ensembl_gene_id_version
    44           ensembl_transcript_id
    45   ensembl_transcript_id_version
    46              ensembl_peptide_id
    47      ensembl_peptide_id_version
    48                 ensembl_exon_id
    49              external_gene_name
    50        external_transcript_name
    51                external_synonym
    52                         biogrid
    53                          chembl
    54           entrezgene_trans_name
    55                            embl
    56                    arrayexpress
    57                              go
    58                      goslim_goa
    59                         hgnc_id
    60                     hgnc_symbol
    61                      protein_id
    62                          merops
    63               mirbase_accession
    64                      mirbase_id
    65              mirbase_trans_name
    66            entrezgene_accession
    67                   entrezgene_id
    68                             pdb
    69                        reactome
    70                   reactome_gene
    71             reactome_transcript
    72                     refseq_mrna
    73           refseq_mrna_predicted
    74                    refseq_ncrna
    75          refseq_ncrna_predicted
    76                  refseq_peptide
    77        refseq_peptide_predicted
    78                            rfam
    79                 rfam_trans_name
    80                      rnacentral
    81                 hgnc_trans_name
    82                         uniparc
    83               uniprot_gn_symbol
    84                   uniprot_gn_id
    85                 uniprot_isoform
    86                uniprotswissprot
    87                 uniprotsptrembl
    88                            vgnc
    89                   wikigene_name
    90                     wikigene_id
    91               with_affy_porcine
    92                    affy_porcine
    93   transcript_count_greater_than
    94      transcript_count_less_than
    95                         biotype
    96              transcript_biotype
    97                          source
    98               transcript_source
    99               transcript_appris
    100        transcript_is_canonical
    101          phenotype_description
    102               phenotype_source
    103                 go_parent_term
    104                 go_parent_name
    105               go_evidence_code
    106           with_sscrofa_paralog
    107       with_cabingdonii_homolog
    108       with_scaustralis_homolog
    109          with_mspretus_homolog
    110            with_vpacos_homolog
    111         with_mmmarmota_homolog
    112          with_pformosa_homolog
    113           with_bbbison_homolog
    114       with_uamericanus_homolog
    115            with_nvison_homolog
    116      with_cdromedarius_homolog
    117          with_uparryii_homolog
    118         with_smerianae_homolog
    119     with_dnovemcinctus_homolog
    120         with_sformosus_homolog
    121           with_gmorhua_homolog
    122         with_charengus_homolog
    123            with_ssalar_homolog
    124          with_cporosus_homolog
    125         with_lbergylta_homolog
    126       with_lcalcarifer_homolog
    127           with_dleucas_homolog
    128         with_spartitus_homolog
    129            with_rbieti_homolog
    130         with_bmusculus_homolog
    131      with_llaticaudata_homolog
    132     with_sbboliviensis_homolog
    133         with_ppaniscus_homolog
    134           with_strutta_homolog
    135          with_hburtoni_homolog
    136        with_ogarnettii_homolog
    137     with_cintestinalis_homolog
    138         with_csavignyi_homolog
    139          with_celegans_homolog
    140            with_fcatus_homolog
    141          with_cwagneri_homolog
    142            with_cgobio_homolog
    143        with_ipunctatus_homolog
    144           with_ggallus_homolog
    145      with_ptroglodytes_homolog
    146       with_cgchok1gshd_homolog
    147         with_osinensis_homolog
    148         with_psinensis_homolog
    149      with_otshawytscha_homolog
    150      with_atestudineus_homolog
    151        with_aocellaris_homolog
    152        with_lchalumnae_homolog
    153          with_okisutch_homolog
    154       with_falbicollis_homolog
    155          with_scanaria_homolog
    156          with_cccarpio_homolog
    157          with_pmuralis_homolog
    158          with_vursinus_homolog
    159        with_pcoquereli_homolog
    160           with_btaurus_homolog
    161     with_mfascicularis_homolog
    162            with_odegus_homolog
    163       with_dclupeoides_homolog
    164           with_cldingo_homolog
    165      with_clfamiliaris_homolog
    166        with_ttruncatus_homolog
    167        with_bgrunniens_homolog
    168           with_easinus_homolog
    169      with_mleucophaeus_homolog
    170     with_dmelanogaster_homolog
    171   with_applatyrhynchos_homolog
    172         with_ptextilis_homolog
    173       with_acalliptera_homolog
    174       with_eelectricus_homolog
    175         with_lafricana_homolog
    176            with_cmilii_homolog
    177         with_svulgaris_homolog
    178           with_dlabrax_homolog
    179            with_mpfuro_homolog
    180         with_trubripes_homolog
    181      with_amelanoleuca_homolog
    182       with_nleucogenys_homolog
    183           with_saurata_homolog
    184           with_chircus_homolog
    185          with_mauratus_homolog
    186      with_acchrysaetos_homolog
    187        with_rroxellana_homolog
    188          with_sgrahami_homolog
    189          with_cauratus_homolog
    190         with_gevgoodei_homolog
    191          with_ggorilla_homolog
    192            with_pmajor_homolog
    193         with_sdumerili_homolog
    194            with_psimus_homolog
    195    with_rferrumequinum_homolog
    196     with_acarolinensis_homolog
    197        with_cporcellus_homolog
    198       with_preticulata_homolog
    199          with_eburgeri_homolog
    200        with_eeuropaeus_homolog
    201         with_ecaballus_homolog
    202            with_hhucho_homolog
    203          with_hsapiens_homolog
    204          with_bihybrid_homolog
    205         with_pcapensis_homolog
    206             with_nnaja_homolog
    207       with_omelastigma_homolog
    208          with_olatipes_homolog
    209         with_cjaponica_homolog
    210        with_ojavanicus_homolog
    211       with_shabroptila_homolog
    212            with_dordii_homolog
    213         with_pcinereus_homolog
    214          with_pmarinus_homolog
    215           with_lcrocea_homolog
    216      with_lleishanense_homolog
    217           with_ppardus_homolog
    218          with_jjaculus_homolog
    219         with_etelfairi_homolog
    220              with_pleo_homolog
    221         with_clanigera_homolog
    222           with_clumpus_homolog
    223        with_nbrichardi_homolog
    224        with_anancymaae_homolog
    225          with_mmulatta_homolog
    226         with_nscutatus_homolog
    227         with_pnyererei_homolog
    228       with_kmarmoratus_homolog
    229           with_gfortis_homolog
    230         with_pvampyrus_homolog
    231        with_amexicanus_homolog
    232        with_mlucifugus_homolog
    233      with_acitrinellus_homolog
    234         with_mmusculus_homolog
    235          with_mmurinus_homolog
    236     with_fheteroclitus_homolog
    237          with_hgfemale_homolog
    238        with_mmonoceros_homolog
    239        with_oniloticus_homolog
    240         with_pmbairdii_homolog
    241           with_elucius_homolog
    242           with_panubis_homolog
    243        with_mdomestica_homolog
    244          with_apercula_homolog
    245          with_cpbellii_homolog
    246       with_pkingsleyae_homolog
    247           with_ssbamei_homolog
    248       with_ssberkshire_homolog
    249       with_sshampshire_homolog
    250          with_ssjinhua_homolog
    251        with_sslandrace_homolog
    252      with_sslargewhite_homolog
    253         with_ssmeishan_homolog
    254        with_sspietrain_homolog
    255       with_ssrongchang_homolog
    256         with_sstibetan_homolog
    257       with_sswuzhishan_homolog
    258          with_ssusmarc_homolog
    259       with_mnemestrina_homolog
    260         with_oprinceps_homolog
    261       with_slucioperca_homolog
    262          with_mmurdjan_homolog
    263   with_abrachyrhynchus_homolog
    264        with_xmaculatus_homolog
    265         with_oanatinus_homolog
    266        with_umaritimus_homolog
    267      with_mochrogaster_homolog
    268        with_ocuniculus_homolog
    269           with_omykiss_homolog
    270       with_rnorvegicus_homolog
    271           with_vvulpes_homolog
    272        with_pnattereri_homolog
    273      with_ecalabaricus_homolog
    274           with_mcaroli_homolog
    275       with_scerevisiae_homolog
    276        with_platipinna_homolog
    277     with_oarambouillet_homolog
    278       with_cvariegatus_homolog
    279          with_saraneus_homolog
    280           with_mpahari_homolog
    281        with_bsplendens_homolog
    282      with_mmoschiferus_homolog
    283        with_choffmanni_homolog
    284             with_catys_homolog
    285          with_pcatodon_homolog
    286     with_apolyacanthus_homolog
    287         with_loculatus_homolog
    288 with_itridecemlineatus_homolog
    289       with_mspicilegus_homolog
    290        with_gaculeatus_homolog
    291           with_pabelii_homolog
    292         with_csyrichta_homolog
    293         with_sharrisii_homolog
    294     with_tnigroviridis_homolog
    295       with_tctriunguis_homolog
    296         with_ptaltaica_homolog
    297            with_hcomes_homolog
    298       with_csemilaevis_homolog
    299        with_tbelangeri_homolog
    300       with_xtropicalis_homolog
    301        with_spunctatus_homolog
    302          with_smaximus_homolog
    303        with_mgallopavo_homolog
    304          with_nfurzeri_homolog
    305           with_ngalili_homolog
    306            with_psinus_homolog
    307          with_csabaeus_homolog
    308          with_neugenii_homolog
    309          with_cjacchus_homolog
    310            with_bmutus_homolog
    311    with_chyarkandensis_homolog
    312        with_sldorsalis_homolog
    313          with_tguttata_homolog
    314            with_mzebra_homolog
    315            with_drerio_homolog
    316          with_marmatus_homolog
    317                  with_interpro
    318                       with_cdd
    319                    with_gene3d
    320                     with_hamap
    321                with_mobidblite
    322                    with_ncoils
    323                with_hmmpanther
    324                      with_pfam
    325                     with_pirsf
    326                    with_prints
    327               with_scanprosite
    328                    with_pfscan
    329                       with_seg
    330                      with_sfld
    331                   with_signalp
    332                     with_smart
    333               with_superfamily
    334                   with_tigrfam
    335                     with_tmhmm
    336                       interpro
    337                            cdd
    338                         gene3d
    339                          hamap
    340                     hmmpanther
    341                           pfam
    342                          pirsf
    343                         prints
    344                    scanprosite
    345                         pfscan
    346                           sfld
    347                          smart
    348                    superfamily
    349                        tigrfam
                                                                                           description
    1                                                                         Chromosome/scaffold name
    2                                                                                            Start
    3                                                                                              End
    4                                                                                        Name 2033
    5                                                                                       Qtl region
    6                                                                                           Strand
    7                                                           e.g. 1:100:10000:-1, 1:100000:200000:1
    8             With BioGRID Interaction data, The General Repository for Interaction Datasets ID(s)
    9                                                                                With ChEMBL ID(s)
    10                                                           With EntrezGene transcript name ID(s)
    11                                                          With European Nucleotide Archive ID(s)
    12                                                                     With Expression Atlas ID(s)
    13                                                                                   With GO ID(s)
    14                                                                           With GOSlim GOA ID(s)
    15                                                                          With HGNC Symbol ID(s)
    16                                                                     With INSDC protein ID ID(s)
    17                                                      With MEROPS - the Peptidase Database ID(s)
    18                                                                              With miRBase ID(s)
    19                                                              With miRBase transcript name ID(s)
    20                                                      With NCBI gene (formerly Entrezgene) ID(s)
    21                                                                                  With PDB ID(s)
    22                                                                             With Reactome ID(s)
    23                                                                        With Reactome gene ID(s)
    24                                                                  With Reactome transcript ID(s)
    25                                                                          With RefSeq mRNA ID(s)
    26                                                                With RefSeq mRNA predicted ID(s)
    27                                                                         With RefSeq ncRNA ID(s)
    28                                                               With RefSeq ncRNA predicted ID(s)
    29                                                                       With RefSeq peptide ID(s)
    30                                                             With RefSeq peptide predicted ID(s)
    31                                                                                 With RFAM ID(s)
    32                                                                 With RFAM transcript name ID(s)
    33                                                                           With RNAcentral ID(s)
    34                                                                      With Transcript name ID(s)
    35                                                                              With UniParc ID(s)
    36                                                                  With UniProtKB Gene Name ID(s)
    37                                                                    With UniProtKB isoform ID(s)
    38                                                                 With UniProtKB/Swiss-Prot ID(s)
    39                                                                     With UniProtKB/TrEMBL ID(s)
    40                                                                          With VGNC Symbol ID(s)
    41                                                                             With WikiGene ID(s)
    42                                                     Gene stable ID(s) [e.g. ENSSSCG00000000002]
    43                                      Gene stable ID(s) with version [e.g. ENSSSCG00000000002.4]
    44                                               Transcript stable ID(s) [e.g. ENSSSCT00000000003]
    45                                Transcript stable ID(s) with version [e.g. ENSSSCT00000000003.4]
    46                                                  Protein stable ID(s) [e.g. ENSSSCP00000000003]
    47                                   Protein stable ID(s) with version [e.g. ENSSSCP00000000003.4]
    48                                                            Exon ID(s) [e.g. ENSSSCE00000000002]
    49                                                                         Gene Name(s) [e.g. ND1]
    50                                                               Transcript Name(s) [e.g. ND1-201]
    51                                                                Gene Synonym(s) [e.g. 1-Cys PRX]
    52  BioGRID Interaction data, The General Repository for Interaction Datasets ID(s) [e.g. 1148792]
    53                                                               ChEMBL ID(s) [e.g. CHEMBL1926490]
    54                                               EntrezGene transcript name ID(s) [e.g. ABCA1-201]
    55                                               European Nucleotide Archive ID(s) [e.g. AB000786]
    56                                                Expression Atlas ID(s) [e.g. ENSSSCG00000000002]
    57                                                                      GO ID(s) [e.g. GO:0000002]
    58                                                              GOSlim GOA ID(s) [e.g. GO:0000228]
    59                                                                      HGNC ID(s) [e.g. HGNC:100]
    60                                                                      HGNC symbol(s) [e.g. A1CF]
    61                                                             INSDC protein ID(s) [e.g. AAA02584]
    62                                            MEROPS - the Peptidase Database ID(s) [e.g. A01.001]
    63                                                           miRBase accession(s) [e.g. MI0002410]
    64                                                               miRBase ID(s) [e.g. ssc-let-7a-1]
    65                                         miRBase transcript name ID(s) [e.g. ssc-let-7a-1.1-201]
    66                                        NCBI gene (formerly Entrezgene) accession(s) [e.g. A1CF]
    67                                          NCBI gene (formerly Entrezgene) ID(s) [e.g. 100034246]
    68                                                                           PDB ID(s) [e.g. 1AJR]
    69                                                              Reactome ID(s) [e.g. R-SSC-109581]
    70                                                         Reactome gene ID(s) [e.g. R-SSC-109581]
    71                                                   Reactome transcript ID(s) [e.g. R-SSC-109581]
    72                                                           RefSeq mRNA ID(s) [e.g. NM_001001258]
    73                                                 RefSeq mRNA predicted ID(s) [e.g. XM_001924178]
    74                                                             RefSeq ncRNA ID(s) [e.g. NR_029391]
    75                                                RefSeq ncRNA predicted ID(s) [e.g. XR_001297665]
    76                                                        RefSeq peptide ID(s) [e.g. NP_001001258]
    77                                              RefSeq peptide predicted ID(s) [e.g. XP_001924213]
    78                                                                       RFAM ID(s) [e.g. RF00001]
    79                                                 RFAM transcript name ID(s) [e.g. 5S_rRNA.1-201]
    80                                                           RNAcentral ID(s) [e.g. URS0000013967]
    81                                                           Transcript name ID(s) [e.g. A1CF-201]
    82                                                              UniParc ID(s) [e.g. UPI000000003C]
    83                                                     UniProtKB Gene Name symbol(s) [e.g. A-FABP]
    84                                                     UniProtKB Gene Name ID(s) [e.g. A0A024BTL2]
    85                                                         UniProtKB isoform ID(s) [e.g. A5GFW5-2]
    86                                                    UniProtKB/Swiss-Prot ID(s) [e.g. A0A1S6M251]
    87                                                        UniProtKB/TrEMBL ID(s) [e.g. A0A024BTL2]
    88                                                                   VGNC ID(s) [e.g. VGNC:100165]
    89                                                                    WikiGene name(s) [e.g. A1CF]
    90                                                                 WikiGene ID(s) [e.g. 100034246]
    91                                                                   With AFFY Porcine probe ID(s)
    92                                              AFFY Porcine probe ID(s) [e.g. SscAffx.30.1.S1_at]
    93                                                                             Transcript count >=
    94                                                                             Transcript count <=
    95                                                                                            Type
    96                                                                                 Transcript Type
    97                                                                                   Source (gene)
    98                                                                             Source (transcript)
    99                                                                               APPRIS annotation
    100                                                                              Ensembl Canonical
    101                                                                          Phenotype description
    102                                                                               Phenotype source
    103                                                                          Parent term accession
    104                                                                               Parent term name
    105                                                                               GO Evidence code
    106                                                                           Paralogous Pig Genes
    107                                               Orthologous Abingdon island giant tortoise Genes
    108                                                              Orthologous African ostrich Genes
    109                                                               Orthologous Algerian mouse Genes
    110                                                                       Orthologous Alpaca Genes
    111                                                                Orthologous Alpine marmot Genes
    112                                                                 Orthologous Amazon molly Genes
    113                                                               Orthologous American bison Genes
    114                                                          Orthologous American black bear Genes
    115                                                                Orthologous American mink Genes
    116                                                                Orthologous Arabian camel Genes
    117                                                       Orthologous Arctic ground squirrel Genes
    118                                               Orthologous Argentine black and white tegu Genes
    119                                                                    Orthologous Armadillo Genes
    120                                                             Orthologous Asian bonytongue Genes
    121                                                                 Orthologous Atlantic cod Genes
    122                                                             Orthologous Atlantic herring Genes
    123                                                              Orthologous Atlantic salmon Genes
    124                                               Orthologous Australian saltwater crocodile Genes
    125                                                                Orthologous Ballan wrasse Genes
    126                                                             Orthologous Barramundi perch Genes
    127                                                                 Orthologous Beluga whale Genes
    128                                                           Orthologous Bicolor damselfish Genes
    129                                                      Orthologous Black snub-nosed monkey Genes
    130                                                                   Orthologous Blue whale Genes
    131                                                        Orthologous Blue-ringed sea krait Genes
    132                                                     Orthologous Bolivian squirrel monkey Genes
    133                                                                       Orthologous Bonobo Genes
    134                                                                  Orthologous Brown trout Genes
    135                                                        Orthologous Burton's mouthbrooder Genes
    136                                                                     Orthologous Bushbaby Genes
    137                                                               Orthologous C.intestinalis Genes
    138                                                                   Orthologous C.savignyi Genes
    139                                          Orthologous Caenorhabditis elegans (PRJNA13758) Genes
    140                                                                          Orthologous Cat Genes
    141                                                              Orthologous Chacoan peccary Genes
    142                                                          Orthologous Channel bull blenny Genes
    143                                                              Orthologous Channel catfish Genes
    144                                                                      Orthologous Chicken Genes
    145                                                                   Orthologous Chimpanzee Genes
    146                                                      Orthologous Chinese hamster CHOK1GS Genes
    147                                                               Orthologous Chinese medaka Genes
    148                                                     Orthologous Chinese softshell turtle Genes
    149                                                               Orthologous Chinook salmon Genes
    150                                                               Orthologous Climbing perch Genes
    151                                                            Orthologous Clown anemonefish Genes
    152                                                                   Orthologous Coelacanth Genes
    153                                                                  Orthologous Coho salmon Genes
    154                                                          Orthologous Collared flycatcher Genes
    155                                                                Orthologous Common canary Genes
    156                                                                  Orthologous Common carp Genes
    157                                                           Orthologous Common wall lizard Genes
    158                                                                Orthologous Common wombat Genes
    159                                                            Orthologous Coquerel's sifaka Genes
    160                                                                          Orthologous Cow Genes
    161                                                          Orthologous Crab-eating macaque Genes
    162                                                                         Orthologous Degu Genes
    163                                                             Orthologous Denticle herring Genes
    164                                                                        Orthologous Dingo Genes
    165                                                                          Orthologous Dog Genes
    166                                                                      Orthologous Dolphin Genes
    167                                                                 Orthologous Domestic yak Genes
    168                                                                       Orthologous Donkey Genes
    169                                                                        Orthologous Drill Genes
    170                                                      Orthologous Drosophila melanogaster Genes
    171                                                                         Orthologous Duck Genes
    172                                                          Orthologous Eastern brown snake Genes
    173                                                                Orthologous Eastern happy Genes
    174                                                                 Orthologous Electric eel Genes
    175                                                                     Orthologous Elephant Genes
    176                                                               Orthologous Elephant shark Genes
    177                                                        Orthologous Eurasian red squirrel Genes
    178                                                             Orthologous European seabass Genes
    179                                                                       Orthologous Ferret Genes
    180                                                                         Orthologous Fugu Genes
    181                                                                  Orthologous Giant panda Genes
    182                                                                       Orthologous Gibbon Genes
    183                                                            Orthologous Gilthead seabream Genes
    184                                                                         Orthologous Goat Genes
    185                                                               Orthologous Golden Hamster Genes
    186                                                                 Orthologous Golden eagle Genes
    187                                                     Orthologous Golden snub-nosed monkey Genes
    188                                                           Orthologous Golden-line barbel Genes
    189                                                                     Orthologous Goldfish Genes
    190                                                   Orthologous Goodes thornscrub tortoise Genes
    191                                                                      Orthologous Gorilla Genes
    192                                                                    Orthologous Great Tit Genes
    193                                                            Orthologous Greater amberjack Genes
    194                                                         Orthologous Greater bamboo lemur Genes
    195                                                        Orthologous Greater horseshoe bat Genes
    196                                                                  Orthologous Green anole Genes
    197                                                                   Orthologous Guinea Pig Genes
    198                                                                        Orthologous Guppy Genes
    199                                                                      Orthologous Hagfish Genes
    200                                                                     Orthologous Hedgehog Genes
    201                                                                        Orthologous Horse Genes
    202                                                                       Orthologous Huchen Genes
    203                                                                        Orthologous Human Genes
    204                                                         Orthologous Hybrid - Bos Indicus Genes
    205                                                                        Orthologous Hyrax Genes
    206                                                                 Orthologous Indian cobra Genes
    207                                                                Orthologous Indian medaka Genes
    208                                                         Orthologous Japanese medaka HdrR Genes
    209                                                               Orthologous Japanese quail Genes
    210                                                            Orthologous Javanese ricefish Genes
    211                                                                       Orthologous Kakapo Genes
    212                                                                 Orthologous Kangaroo rat Genes
    213                                                                        Orthologous Koala Genes
    214                                                                      Orthologous Lamprey Genes
    215                                                         Orthologous Large yellow croaker Genes
    216                                                           Orthologous Leishan spiny toad Genes
    217                                                                      Orthologous Leopard Genes
    218                                                       Orthologous Lesser Egyptian jerboa Genes
    219                                                       Orthologous Lesser hedgehog tenrec Genes
    220                                                                         Orthologous Lion Genes
    221                                                       Orthologous Long-tailed chinchilla Genes
    222                                                                     Orthologous Lumpfish Genes
    223                                                             Orthologous Lyretail cichlid Genes
    224                                                            Orthologous Ma's night monkey Genes
    225                                                                      Orthologous Macaque Genes
    226                                                         Orthologous Mainland tiger snake Genes
    227                                                        Orthologous Makobe Island cichlid Genes
    228                                                             Orthologous Mangrove rivulus Genes
    229                                                          Orthologous Medium ground-finch Genes
    230                                                                      Orthologous Megabat Genes
    231                                                                Orthologous Mexican tetra Genes
    232                                                                     Orthologous Microbat Genes
    233                                                                Orthologous Midas cichlid Genes
    234                                                                        Orthologous Mouse Genes
    235                                                                  Orthologous Mouse Lemur Genes
    236                                                                    Orthologous Mummichog Genes
    237                                                        Orthologous Naked mole-rat female Genes
    238                                                                      Orthologous Narwhal Genes
    239                                                                 Orthologous Nile tilapia Genes
    240                                                 Orthologous Northern American deer mouse Genes
    241                                                                Orthologous Northern pike Genes
    242                                                                 Orthologous Olive baboon Genes
    243                                                                      Orthologous Opossum Genes
    244                                                             Orthologous Orange clownfish Genes
    245                                                               Orthologous Painted turtle Genes
    246                                                     Orthologous Paramormyrops kingsleyae Genes
    247                                                                  Orthologous Pig - Bamei Genes
    248                                                              Orthologous Pig - Berkshire Genes
    249                                                              Orthologous Pig - Hampshire Genes
    250                                                                 Orthologous Pig - Jinhua Genes
    251                                                               Orthologous Pig - Landrace Genes
    252                                                             Orthologous Pig - Largewhite Genes
    253                                                                Orthologous Pig - Meishan Genes
    254                                                               Orthologous Pig - Pietrain Genes
    255                                                              Orthologous Pig - Rongchang Genes
    256                                                                Orthologous Pig - Tibetan Genes
    257                                                              Orthologous Pig - Wuzhishan Genes
    258                                                                   Orthologous Pig USMARC Genes
    259                                                           Orthologous Pig-tailed macaque Genes
    260                                                                         Orthologous Pika Genes
    261                                                                   Orthologous Pike-perch Genes
    262                                                         Orthologous Pinecone soldierfish Genes
    263                                                            Orthologous Pink-footed goose Genes
    264                                                                    Orthologous Platyfish Genes
    265                                                                     Orthologous Platypus Genes
    266                                                                   Orthologous Polar bear Genes
    267                                                                 Orthologous Prairie vole Genes
    268                                                                       Orthologous Rabbit Genes
    269                                                                Orthologous Rainbow trout Genes
    270                                                                          Orthologous Rat Genes
    271                                                                      Orthologous Red fox Genes
    272                                                          Orthologous Red-bellied piranha Genes
    273                                                                     Orthologous Reedfish Genes
    274                                                                 Orthologous Ryukyu mouse Genes
    275                                                     Orthologous Saccharomyces cerevisiae Genes
    276                                                                Orthologous Sailfin molly Genes
    277                                                                        Orthologous Sheep Genes
    278                                                            Orthologous Sheepshead minnow Genes
    279                                                                        Orthologous Shrew Genes
    280                                                                  Orthologous Shrew mouse Genes
    281                                                        Orthologous Siamese fighting fish Genes
    282                                                           Orthologous Siberian musk deer Genes
    283                                                                        Orthologous Sloth Genes
    284                                                               Orthologous Sooty mangabey Genes
    285                                                                  Orthologous Sperm whale Genes
    286                                                                Orthologous Spiny chromis Genes
    287                                                                  Orthologous Spotted gar Genes
    288                                                                     Orthologous Squirrel Genes
    289                                                                 Orthologous Steppe mouse Genes
    290                                                                  Orthologous Stickleback Genes
    291                                                           Orthologous Sumatran orangutan Genes
    292                                                                      Orthologous Tarsier Genes
    293                                                              Orthologous Tasmanian devil Genes
    294                                                                    Orthologous Tetraodon Genes
    295                                                        Orthologous Three-toed box turtle Genes
    296                                                                        Orthologous Tiger Genes
    297                                                          Orthologous Tiger tail seahorse Genes
    298                                                                  Orthologous Tongue sole Genes
    299                                                                   Orthologous Tree Shrew Genes
    300                                                         Orthologous Tropical clawed frog Genes
    301                                                                      Orthologous Tuatara Genes
    302                                                                       Orthologous Turbot Genes
    303                                                                       Orthologous Turkey Genes
    304                                                          Orthologous Turquoise killifish Genes
    305                                       Orthologous Upper Galilee mountains blind mole rat Genes
    306                                                                      Orthologous Vaquita Genes
    307                                                                   Orthologous Vervet-AGM Genes
    308                                                                      Orthologous Wallaby Genes
    309                                                    Orthologous White-tufted-ear marmoset Genes
    310                                                                     Orthologous Wild yak Genes
    311                                                                 Orthologous Yarkand deer Genes
    312                                                         Orthologous Yellowtail amberjack Genes
    313                                                                  Orthologous Zebra finch Genes
    314                                                                  Orthologous Zebra mbuna Genes
    315                                                                    Orthologous Zebrafish Genes
    316                                                                  Orthologous Zig-zag eel Genes
    317                                                                            With Interpro ID(s)
    318                                                                                 With CDD ID(s)
    319                                                                              With Gene3D ID(s)
    320                                                                               With HAMAP ID(s)
    321                                                                               With MobiDB lite
    322                                                                     With Coiled-coils (Ncoils)
    323                                                                             With PANTHER ID(s)
    324                                                                                With Pfam ID(s)
    325                                                                               With PIRSF ID(s)
    326                                                                              With Prints ID(s)
    327                                                                    With PROSITE patterns ID(s)
    328                                                                    With PROSITE profiles ID(s)
    329                                                                      With Low complexity (Seg)
    330                                                                                With SFLD ID(s)
    331                                                                   With Cleavage site (Signalp)
    332                                                                               With SMART ID(s)
    333                                                                         With Superfamily ID(s)
    334                                                                             With TIGRFAM ID(s)
    335                                                                     With Transmembrane helices
    336                                                                Interpro ID(s) [e.g. IPR000001]
    337                                                                       CDD ID(s) [e.g. cd00009]
    338                                                                 Gene3D ID(s) [e.g. 1.10.10.10]
    339                                                                    HAMAP ID(s) [e.g. MF_00001]
    340                                                                 PANTHER ID(s) [e.g. PTHR10003]
    341                                                                      Pfam ID(s) [e.g. PF00001]
    342                                                                 PIRSF ID(s) [e.g. PIRSF000019]
    343                                                                    Prints ID(s) [e.g. PR00001]
    344                                                          PROSITE patterns ID(s) [e.g. PS00010]
    345                                                          PROSITE profiles ID(s) [e.g. PS01031]
    346                                                                   SFLD ID(s) [e.g. SFLDF00002]
    347                                                                     SMART ID(s) [e.g. SM00002]
    348                                                             Superfamily ID(s) [e.g. SSF100879]
    349                                                                 TIGRFAM ID(s) [e.g. TIGR00003]

``` r
attributes = listAttributes(ensembl)
attributes
```

                                                           name
    1                                           ensembl_gene_id
    2                                   ensembl_gene_id_version
    3                                     ensembl_transcript_id
    4                             ensembl_transcript_id_version
    5                                        ensembl_peptide_id
    6                                ensembl_peptide_id_version
    7                                           ensembl_exon_id
    8                                               description
    9                                           chromosome_name
    10                                           start_position
    11                                             end_position
    12                                                   strand
    13                                                     band
    14                                         transcript_start
    15                                           transcript_end
    16                                 transcription_start_site
    17                                        transcript_length
    18                                        transcript_appris
    19                                  transcript_is_canonical
    20                                       external_gene_name
    21                                     external_gene_source
    22                                 external_transcript_name
    23                          external_transcript_source_name
    24                                         transcript_count
    25                               percentage_gene_gc_content
    26                                             gene_biotype
    27                                       transcript_biotype
    28                                                   source
    29                                        transcript_source
    30                                                  version
    31                                       transcript_version
    32                                          peptide_version
    33                                         external_synonym
    34                                    phenotype_description
    35                                              source_name
    36                                        study_external_id
    37                                              strain_name
    38                                            strain_gender
    39                                                  p_value
    40                                                    go_id
    41                                                name_1006
    42                                          definition_1006
    43                                          go_linkage_type
    44                                           namespace_1003
    45                                     goslim_goa_accession
    46                                   goslim_goa_description
    47                                                  biogrid
    48                                                   chembl
    49                                    entrezgene_trans_name
    50                                                     embl
    51                                             arrayexpress
    52                                                  hgnc_id
    53                                              hgnc_symbol
    54                                               protein_id
    55                                                   merops
    56                                        mirbase_accession
    57                                               mirbase_id
    58                                       mirbase_trans_name
    59                                   entrezgene_description
    60                                     entrezgene_accession
    61                                            entrezgene_id
    62                                                      pdb
    63                                                 reactome
    64                                            reactome_gene
    65                                      reactome_transcript
    66                                              refseq_mrna
    67                                    refseq_mrna_predicted
    68                                             refseq_ncrna
    69                                   refseq_ncrna_predicted
    70                                           refseq_peptide
    71                                 refseq_peptide_predicted
    72                                                     rfam
    73                                          rfam_trans_name
    74                                               rnacentral
    75                                          hgnc_trans_name
    76                                                  uniparc
    77                                        uniprot_gn_symbol
    78                                            uniprot_gn_id
    79                                          uniprot_isoform
    80                                         uniprotswissprot
    81                                          uniprotsptrembl
    82                                                     vgnc
    83                                     wikigene_description
    84                                            wikigene_name
    85                                              wikigene_id
    86                                             affy_porcine
    87                                                      cdd
    88                                                cdd_start
    89                                                  cdd_end
    90                                                   gene3d
    91                                             gene3d_start
    92                                               gene3d_end
    93                                                    hamap
    94                                              hamap_start
    95                                                hamap_end
    96                                               hmmpanther
    97                                         hmmpanther_start
    98                                           hmmpanther_end
    99                                                     pfam
    100                                              pfam_start
    101                                                pfam_end
    102                                                   pirsf
    103                                             pirsf_start
    104                                               pirsf_end
    105                                                  prints
    106                                            prints_start
    107                                              prints_end
    108                                             scanprosite
    109                                       scanprosite_start
    110                                         scanprosite_end
    111                                                  pfscan
    112                                            pfscan_start
    113                                              pfscan_end
    114                                                    sfld
    115                                              sfld_start
    116                                                sfld_end
    117                                                   smart
    118                                             smart_start
    119                                               smart_end
    120                                             superfamily
    121                                       superfamily_start
    122                                         superfamily_end
    123                                                 tigrfam
    124                                           tigrfam_start
    125                                             tigrfam_end
    126                                                interpro
    127                              interpro_short_description
    128                                    interpro_description
    129                                          interpro_start
    130                                            interpro_end
    131                                              mobidblite
    132                                        mobidblite_start
    133                                          mobidblite_end
    134                                                  ncoils
    135                                            ncoils_start
    136                                              ncoils_end
    137                                                     seg
    138                                               seg_start
    139                                                 seg_end
    140                                                 signalp
    141                                           signalp_start
    142                                             signalp_end
    143                                                   tmhmm
    144                                             tmhmm_start
    145                                               tmhmm_end
    146                                         ensembl_gene_id
    147                                 ensembl_gene_id_version
    148                                                 version
    149                                   ensembl_transcript_id
    150                           ensembl_transcript_id_version
    151                                      transcript_version
    152                                      ensembl_peptide_id
    153                              ensembl_peptide_id_version
    154                                         peptide_version
    155                                         chromosome_name
    156                                          start_position
    157                                            end_position
    158                                        transcript_start
    159                                          transcript_end
    160                                transcription_start_site
    161                                       transcript_length
    162                                                  strand
    163                                      external_gene_name
    164                                    external_gene_source
    165                                             5_utr_start
    166                                               5_utr_end
    167                                             3_utr_start
    168                                               3_utr_end
    169                                              cds_length
    170                                        transcript_count
    171                                             description
    172                                            gene_biotype
    173                                        exon_chrom_start
    174                                          exon_chrom_end
    175                                         is_constitutive
    176                                                    rank
    177                                                   phase
    178                                               end_phase
    179                                       cdna_coding_start
    180                                         cdna_coding_end
    181                                    genomic_coding_start
    182                                      genomic_coding_end
    183                                         ensembl_exon_id
    184                                               cds_start
    185                                                 cds_end
    186                                         ensembl_gene_id
    187                                 ensembl_gene_id_version
    188                                                 version
    189                                   ensembl_transcript_id
    190                           ensembl_transcript_id_version
    191                                      transcript_version
    192                                      ensembl_peptide_id
    193                              ensembl_peptide_id_version
    194                                         peptide_version
    195                                         chromosome_name
    196                                          start_position
    197                                            end_position
    198                                                  strand
    199                                                    band
    200                                      external_gene_name
    201                                    external_gene_source
    202                                        transcript_count
    203                              percentage_gene_gc_content
    204                                             description
    205                        cabingdonii_homolog_ensembl_gene
    206                cabingdonii_homolog_associated_gene_name
    207                     cabingdonii_homolog_ensembl_peptide
    208                          cabingdonii_homolog_chromosome
    209                         cabingdonii_homolog_chrom_start
    210                           cabingdonii_homolog_chrom_end
    211        cabingdonii_homolog_canonical_transcript_protein
    212                             cabingdonii_homolog_subtype
    213                      cabingdonii_homolog_orthology_type
    214                             cabingdonii_homolog_perc_id
    215                          cabingdonii_homolog_perc_id_r1
    216                           cabingdonii_homolog_goc_score
    217                cabingdonii_homolog_orthology_confidence
    218                        scaustralis_homolog_ensembl_gene
    219                scaustralis_homolog_associated_gene_name
    220                     scaustralis_homolog_ensembl_peptide
    221                          scaustralis_homolog_chromosome
    222                         scaustralis_homolog_chrom_start
    223                           scaustralis_homolog_chrom_end
    224        scaustralis_homolog_canonical_transcript_protein
    225                             scaustralis_homolog_subtype
    226                      scaustralis_homolog_orthology_type
    227                             scaustralis_homolog_perc_id
    228                          scaustralis_homolog_perc_id_r1
    229                           scaustralis_homolog_goc_score
    230                scaustralis_homolog_orthology_confidence
    231                           mspretus_homolog_ensembl_gene
    232                   mspretus_homolog_associated_gene_name
    233                        mspretus_homolog_ensembl_peptide
    234                             mspretus_homolog_chromosome
    235                            mspretus_homolog_chrom_start
    236                              mspretus_homolog_chrom_end
    237           mspretus_homolog_canonical_transcript_protein
    238                                mspretus_homolog_subtype
    239                         mspretus_homolog_orthology_type
    240                                mspretus_homolog_perc_id
    241                             mspretus_homolog_perc_id_r1
    242                              mspretus_homolog_goc_score
    243                           mspretus_homolog_wga_coverage
    244                   mspretus_homolog_orthology_confidence
    245                             vpacos_homolog_ensembl_gene
    246                     vpacos_homolog_associated_gene_name
    247                          vpacos_homolog_ensembl_peptide
    248                               vpacos_homolog_chromosome
    249                              vpacos_homolog_chrom_start
    250                                vpacos_homolog_chrom_end
    251             vpacos_homolog_canonical_transcript_protein
    252                                  vpacos_homolog_subtype
    253                           vpacos_homolog_orthology_type
    254                                  vpacos_homolog_perc_id
    255                               vpacos_homolog_perc_id_r1
    256                                vpacos_homolog_goc_score
    257                     vpacos_homolog_orthology_confidence
    258                          mmmarmota_homolog_ensembl_gene
    259                  mmmarmota_homolog_associated_gene_name
    260                       mmmarmota_homolog_ensembl_peptide
    261                            mmmarmota_homolog_chromosome
    262                           mmmarmota_homolog_chrom_start
    263                             mmmarmota_homolog_chrom_end
    264          mmmarmota_homolog_canonical_transcript_protein
    265                               mmmarmota_homolog_subtype
    266                        mmmarmota_homolog_orthology_type
    267                               mmmarmota_homolog_perc_id
    268                            mmmarmota_homolog_perc_id_r1
    269                             mmmarmota_homolog_goc_score
    270                          mmmarmota_homolog_wga_coverage
    271                  mmmarmota_homolog_orthology_confidence
    272                           pformosa_homolog_ensembl_gene
    273                   pformosa_homolog_associated_gene_name
    274                        pformosa_homolog_ensembl_peptide
    275                             pformosa_homolog_chromosome
    276                            pformosa_homolog_chrom_start
    277                              pformosa_homolog_chrom_end
    278           pformosa_homolog_canonical_transcript_protein
    279                                pformosa_homolog_subtype
    280                         pformosa_homolog_orthology_type
    281                                pformosa_homolog_perc_id
    282                             pformosa_homolog_perc_id_r1
    283                              pformosa_homolog_goc_score
    284                   pformosa_homolog_orthology_confidence
    285                            bbbison_homolog_ensembl_gene
    286                    bbbison_homolog_associated_gene_name
    287                         bbbison_homolog_ensembl_peptide
    288                              bbbison_homolog_chromosome
    289                             bbbison_homolog_chrom_start
    290                               bbbison_homolog_chrom_end
    291            bbbison_homolog_canonical_transcript_protein
    292                                 bbbison_homolog_subtype
    293                          bbbison_homolog_orthology_type
    294                                 bbbison_homolog_perc_id
    295                              bbbison_homolog_perc_id_r1
    296                               bbbison_homolog_goc_score
    297                    bbbison_homolog_orthology_confidence
    298                        uamericanus_homolog_ensembl_gene
    299                uamericanus_homolog_associated_gene_name
    300                     uamericanus_homolog_ensembl_peptide
    301                          uamericanus_homolog_chromosome
    302                         uamericanus_homolog_chrom_start
    303                           uamericanus_homolog_chrom_end
    304        uamericanus_homolog_canonical_transcript_protein
    305                             uamericanus_homolog_subtype
    306                      uamericanus_homolog_orthology_type
    307                             uamericanus_homolog_perc_id
    308                          uamericanus_homolog_perc_id_r1
    309                           uamericanus_homolog_goc_score
    310                uamericanus_homolog_orthology_confidence
    311                             nvison_homolog_ensembl_gene
    312                     nvison_homolog_associated_gene_name
    313                          nvison_homolog_ensembl_peptide
    314                               nvison_homolog_chromosome
    315                              nvison_homolog_chrom_start
    316                                nvison_homolog_chrom_end
    317             nvison_homolog_canonical_transcript_protein
    318                                  nvison_homolog_subtype
    319                           nvison_homolog_orthology_type
    320                                  nvison_homolog_perc_id
    321                               nvison_homolog_perc_id_r1
    322                                nvison_homolog_goc_score
    323                     nvison_homolog_orthology_confidence
    324                       cdromedarius_homolog_ensembl_gene
    325               cdromedarius_homolog_associated_gene_name
    326                    cdromedarius_homolog_ensembl_peptide
    327                         cdromedarius_homolog_chromosome
    328                        cdromedarius_homolog_chrom_start
    329                          cdromedarius_homolog_chrom_end
    330       cdromedarius_homolog_canonical_transcript_protein
    331                            cdromedarius_homolog_subtype
    332                     cdromedarius_homolog_orthology_type
    333                            cdromedarius_homolog_perc_id
    334                         cdromedarius_homolog_perc_id_r1
    335                          cdromedarius_homolog_goc_score
    336                       cdromedarius_homolog_wga_coverage
    337               cdromedarius_homolog_orthology_confidence
    338                           uparryii_homolog_ensembl_gene
    339                   uparryii_homolog_associated_gene_name
    340                        uparryii_homolog_ensembl_peptide
    341                             uparryii_homolog_chromosome
    342                            uparryii_homolog_chrom_start
    343                              uparryii_homolog_chrom_end
    344           uparryii_homolog_canonical_transcript_protein
    345                                uparryii_homolog_subtype
    346                         uparryii_homolog_orthology_type
    347                                uparryii_homolog_perc_id
    348                             uparryii_homolog_perc_id_r1
    349                              uparryii_homolog_goc_score
    350                   uparryii_homolog_orthology_confidence
    351                          smerianae_homolog_ensembl_gene
    352                  smerianae_homolog_associated_gene_name
    353                       smerianae_homolog_ensembl_peptide
    354                            smerianae_homolog_chromosome
    355                           smerianae_homolog_chrom_start
    356                             smerianae_homolog_chrom_end
    357          smerianae_homolog_canonical_transcript_protein
    358                               smerianae_homolog_subtype
    359                        smerianae_homolog_orthology_type
    360                               smerianae_homolog_perc_id
    361                            smerianae_homolog_perc_id_r1
    362                             smerianae_homolog_goc_score
    363                  smerianae_homolog_orthology_confidence
    364                      dnovemcinctus_homolog_ensembl_gene
    365              dnovemcinctus_homolog_associated_gene_name
    366                   dnovemcinctus_homolog_ensembl_peptide
    367                        dnovemcinctus_homolog_chromosome
    368                       dnovemcinctus_homolog_chrom_start
    369                         dnovemcinctus_homolog_chrom_end
    370      dnovemcinctus_homolog_canonical_transcript_protein
    371                           dnovemcinctus_homolog_subtype
    372                    dnovemcinctus_homolog_orthology_type
    373                           dnovemcinctus_homolog_perc_id
    374                        dnovemcinctus_homolog_perc_id_r1
    375                         dnovemcinctus_homolog_goc_score
    376              dnovemcinctus_homolog_orthology_confidence
    377                          sformosus_homolog_ensembl_gene
    378                  sformosus_homolog_associated_gene_name
    379                       sformosus_homolog_ensembl_peptide
    380                            sformosus_homolog_chromosome
    381                           sformosus_homolog_chrom_start
    382                             sformosus_homolog_chrom_end
    383          sformosus_homolog_canonical_transcript_protein
    384                               sformosus_homolog_subtype
    385                        sformosus_homolog_orthology_type
    386                               sformosus_homolog_perc_id
    387                            sformosus_homolog_perc_id_r1
    388                             sformosus_homolog_goc_score
    389                  sformosus_homolog_orthology_confidence
    390                            gmorhua_homolog_ensembl_gene
    391                    gmorhua_homolog_associated_gene_name
    392                         gmorhua_homolog_ensembl_peptide
    393                              gmorhua_homolog_chromosome
    394                             gmorhua_homolog_chrom_start
    395                               gmorhua_homolog_chrom_end
    396            gmorhua_homolog_canonical_transcript_protein
    397                                 gmorhua_homolog_subtype
    398                          gmorhua_homolog_orthology_type
    399                                 gmorhua_homolog_perc_id
    400                              gmorhua_homolog_perc_id_r1
    401                               gmorhua_homolog_goc_score
    402                    gmorhua_homolog_orthology_confidence
    403                          charengus_homolog_ensembl_gene
    404                  charengus_homolog_associated_gene_name
    405                       charengus_homolog_ensembl_peptide
    406                            charengus_homolog_chromosome
    407                           charengus_homolog_chrom_start
    408                             charengus_homolog_chrom_end
    409          charengus_homolog_canonical_transcript_protein
    410                               charengus_homolog_subtype
    411                        charengus_homolog_orthology_type
    412                               charengus_homolog_perc_id
    413                            charengus_homolog_perc_id_r1
    414                             charengus_homolog_goc_score
    415                  charengus_homolog_orthology_confidence
    416                             ssalar_homolog_ensembl_gene
    417                     ssalar_homolog_associated_gene_name
    418                          ssalar_homolog_ensembl_peptide
    419                               ssalar_homolog_chromosome
    420                              ssalar_homolog_chrom_start
    421                                ssalar_homolog_chrom_end
    422             ssalar_homolog_canonical_transcript_protein
    423                                  ssalar_homolog_subtype
    424                           ssalar_homolog_orthology_type
    425                                  ssalar_homolog_perc_id
    426                               ssalar_homolog_perc_id_r1
    427                                ssalar_homolog_goc_score
    428                     ssalar_homolog_orthology_confidence
    429                           cporosus_homolog_ensembl_gene
    430                   cporosus_homolog_associated_gene_name
    431                        cporosus_homolog_ensembl_peptide
    432                             cporosus_homolog_chromosome
    433                            cporosus_homolog_chrom_start
    434                              cporosus_homolog_chrom_end
    435           cporosus_homolog_canonical_transcript_protein
    436                                cporosus_homolog_subtype
    437                         cporosus_homolog_orthology_type
    438                                cporosus_homolog_perc_id
    439                             cporosus_homolog_perc_id_r1
    440                              cporosus_homolog_goc_score
    441                   cporosus_homolog_orthology_confidence
    442                          lbergylta_homolog_ensembl_gene
    443                  lbergylta_homolog_associated_gene_name
    444                       lbergylta_homolog_ensembl_peptide
    445                            lbergylta_homolog_chromosome
    446                           lbergylta_homolog_chrom_start
    447                             lbergylta_homolog_chrom_end
    448          lbergylta_homolog_canonical_transcript_protein
    449                               lbergylta_homolog_subtype
    450                        lbergylta_homolog_orthology_type
    451                               lbergylta_homolog_perc_id
    452                            lbergylta_homolog_perc_id_r1
    453                             lbergylta_homolog_goc_score
    454                  lbergylta_homolog_orthology_confidence
    455                        lcalcarifer_homolog_ensembl_gene
    456                lcalcarifer_homolog_associated_gene_name
    457                     lcalcarifer_homolog_ensembl_peptide
    458                          lcalcarifer_homolog_chromosome
    459                         lcalcarifer_homolog_chrom_start
    460                           lcalcarifer_homolog_chrom_end
    461        lcalcarifer_homolog_canonical_transcript_protein
    462                             lcalcarifer_homolog_subtype
    463                      lcalcarifer_homolog_orthology_type
    464                             lcalcarifer_homolog_perc_id
    465                          lcalcarifer_homolog_perc_id_r1
    466                           lcalcarifer_homolog_goc_score
    467                lcalcarifer_homolog_orthology_confidence
    468                            dleucas_homolog_ensembl_gene
    469                    dleucas_homolog_associated_gene_name
    470                         dleucas_homolog_ensembl_peptide
    471                              dleucas_homolog_chromosome
    472                             dleucas_homolog_chrom_start
    473                               dleucas_homolog_chrom_end
    474            dleucas_homolog_canonical_transcript_protein
    475                                 dleucas_homolog_subtype
    476                          dleucas_homolog_orthology_type
    477                                 dleucas_homolog_perc_id
    478                              dleucas_homolog_perc_id_r1
    479                               dleucas_homolog_goc_score
    480                            dleucas_homolog_wga_coverage
    481                    dleucas_homolog_orthology_confidence
    482                          spartitus_homolog_ensembl_gene
    483                  spartitus_homolog_associated_gene_name
    484                       spartitus_homolog_ensembl_peptide
    485                            spartitus_homolog_chromosome
    486                           spartitus_homolog_chrom_start
    487                             spartitus_homolog_chrom_end
    488          spartitus_homolog_canonical_transcript_protein
    489                               spartitus_homolog_subtype
    490                        spartitus_homolog_orthology_type
    491                               spartitus_homolog_perc_id
    492                            spartitus_homolog_perc_id_r1
    493                             spartitus_homolog_goc_score
    494                  spartitus_homolog_orthology_confidence
    495                             rbieti_homolog_ensembl_gene
    496                     rbieti_homolog_associated_gene_name
    497                          rbieti_homolog_ensembl_peptide
    498                               rbieti_homolog_chromosome
    499                              rbieti_homolog_chrom_start
    500                                rbieti_homolog_chrom_end
    501             rbieti_homolog_canonical_transcript_protein
    502                                  rbieti_homolog_subtype
    503                           rbieti_homolog_orthology_type
    504                                  rbieti_homolog_perc_id
    505                               rbieti_homolog_perc_id_r1
    506                                rbieti_homolog_goc_score
    507                     rbieti_homolog_orthology_confidence
    508                          bmusculus_homolog_ensembl_gene
    509                  bmusculus_homolog_associated_gene_name
    510                       bmusculus_homolog_ensembl_peptide
    511                            bmusculus_homolog_chromosome
    512                           bmusculus_homolog_chrom_start
    513                             bmusculus_homolog_chrom_end
    514          bmusculus_homolog_canonical_transcript_protein
    515                               bmusculus_homolog_subtype
    516                        bmusculus_homolog_orthology_type
    517                               bmusculus_homolog_perc_id
    518                            bmusculus_homolog_perc_id_r1
    519                             bmusculus_homolog_goc_score
    520                          bmusculus_homolog_wga_coverage
    521                  bmusculus_homolog_orthology_confidence
    522                       llaticaudata_homolog_ensembl_gene
    523               llaticaudata_homolog_associated_gene_name
    524                    llaticaudata_homolog_ensembl_peptide
    525                         llaticaudata_homolog_chromosome
    526                        llaticaudata_homolog_chrom_start
    527                          llaticaudata_homolog_chrom_end
    528       llaticaudata_homolog_canonical_transcript_protein
    529                            llaticaudata_homolog_subtype
    530                     llaticaudata_homolog_orthology_type
    531                            llaticaudata_homolog_perc_id
    532                         llaticaudata_homolog_perc_id_r1
    533                          llaticaudata_homolog_goc_score
    534               llaticaudata_homolog_orthology_confidence
    535                      sbboliviensis_homolog_ensembl_gene
    536              sbboliviensis_homolog_associated_gene_name
    537                   sbboliviensis_homolog_ensembl_peptide
    538                        sbboliviensis_homolog_chromosome
    539                       sbboliviensis_homolog_chrom_start
    540                         sbboliviensis_homolog_chrom_end
    541      sbboliviensis_homolog_canonical_transcript_protein
    542                           sbboliviensis_homolog_subtype
    543                    sbboliviensis_homolog_orthology_type
    544                           sbboliviensis_homolog_perc_id
    545                        sbboliviensis_homolog_perc_id_r1
    546                         sbboliviensis_homolog_goc_score
    547              sbboliviensis_homolog_orthology_confidence
    548                          ppaniscus_homolog_ensembl_gene
    549                  ppaniscus_homolog_associated_gene_name
    550                       ppaniscus_homolog_ensembl_peptide
    551                            ppaniscus_homolog_chromosome
    552                           ppaniscus_homolog_chrom_start
    553                             ppaniscus_homolog_chrom_end
    554          ppaniscus_homolog_canonical_transcript_protein
    555                               ppaniscus_homolog_subtype
    556                        ppaniscus_homolog_orthology_type
    557                               ppaniscus_homolog_perc_id
    558                            ppaniscus_homolog_perc_id_r1
    559                             ppaniscus_homolog_goc_score
    560                          ppaniscus_homolog_wga_coverage
    561                  ppaniscus_homolog_orthology_confidence
    562                            strutta_homolog_ensembl_gene
    563                    strutta_homolog_associated_gene_name
    564                         strutta_homolog_ensembl_peptide
    565                              strutta_homolog_chromosome
    566                             strutta_homolog_chrom_start
    567                               strutta_homolog_chrom_end
    568            strutta_homolog_canonical_transcript_protein
    569                                 strutta_homolog_subtype
    570                          strutta_homolog_orthology_type
    571                                 strutta_homolog_perc_id
    572                              strutta_homolog_perc_id_r1
    573                               strutta_homolog_goc_score
    574                    strutta_homolog_orthology_confidence
    575                           hburtoni_homolog_ensembl_gene
    576                   hburtoni_homolog_associated_gene_name
    577                        hburtoni_homolog_ensembl_peptide
    578                             hburtoni_homolog_chromosome
    579                            hburtoni_homolog_chrom_start
    580                              hburtoni_homolog_chrom_end
    581           hburtoni_homolog_canonical_transcript_protein
    582                                hburtoni_homolog_subtype
    583                         hburtoni_homolog_orthology_type
    584                                hburtoni_homolog_perc_id
    585                             hburtoni_homolog_perc_id_r1
    586                              hburtoni_homolog_goc_score
    587                   hburtoni_homolog_orthology_confidence
    588                         ogarnettii_homolog_ensembl_gene
    589                 ogarnettii_homolog_associated_gene_name
    590                      ogarnettii_homolog_ensembl_peptide
    591                           ogarnettii_homolog_chromosome
    592                          ogarnettii_homolog_chrom_start
    593                            ogarnettii_homolog_chrom_end
    594         ogarnettii_homolog_canonical_transcript_protein
    595                              ogarnettii_homolog_subtype
    596                       ogarnettii_homolog_orthology_type
    597                              ogarnettii_homolog_perc_id
    598                           ogarnettii_homolog_perc_id_r1
    599                            ogarnettii_homolog_goc_score
    600                 ogarnettii_homolog_orthology_confidence
    601                      cintestinalis_homolog_ensembl_gene
    602              cintestinalis_homolog_associated_gene_name
    603                   cintestinalis_homolog_ensembl_peptide
    604                        cintestinalis_homolog_chromosome
    605                       cintestinalis_homolog_chrom_start
    606                         cintestinalis_homolog_chrom_end
    607      cintestinalis_homolog_canonical_transcript_protein
    608                           cintestinalis_homolog_subtype
    609                    cintestinalis_homolog_orthology_type
    610                           cintestinalis_homolog_perc_id
    611                        cintestinalis_homolog_perc_id_r1
    612              cintestinalis_homolog_orthology_confidence
    613                          csavignyi_homolog_ensembl_gene
    614                  csavignyi_homolog_associated_gene_name
    615                       csavignyi_homolog_ensembl_peptide
    616                            csavignyi_homolog_chromosome
    617                           csavignyi_homolog_chrom_start
    618                             csavignyi_homolog_chrom_end
    619          csavignyi_homolog_canonical_transcript_protein
    620                               csavignyi_homolog_subtype
    621                        csavignyi_homolog_orthology_type
    622                               csavignyi_homolog_perc_id
    623                            csavignyi_homolog_perc_id_r1
    624                  csavignyi_homolog_orthology_confidence
    625                           celegans_homolog_ensembl_gene
    626                   celegans_homolog_associated_gene_name
    627                        celegans_homolog_ensembl_peptide
    628                             celegans_homolog_chromosome
    629                            celegans_homolog_chrom_start
    630                              celegans_homolog_chrom_end
    631           celegans_homolog_canonical_transcript_protein
    632                                celegans_homolog_subtype
    633                         celegans_homolog_orthology_type
    634                                celegans_homolog_perc_id
    635                             celegans_homolog_perc_id_r1
    636                   celegans_homolog_orthology_confidence
    637                             fcatus_homolog_ensembl_gene
    638                     fcatus_homolog_associated_gene_name
    639                          fcatus_homolog_ensembl_peptide
    640                               fcatus_homolog_chromosome
    641                              fcatus_homolog_chrom_start
    642                                fcatus_homolog_chrom_end
    643             fcatus_homolog_canonical_transcript_protein
    644                                  fcatus_homolog_subtype
    645                           fcatus_homolog_orthology_type
    646                                  fcatus_homolog_perc_id
    647                               fcatus_homolog_perc_id_r1
    648                                fcatus_homolog_goc_score
    649                             fcatus_homolog_wga_coverage
    650                     fcatus_homolog_orthology_confidence
    651                           cwagneri_homolog_ensembl_gene
    652                   cwagneri_homolog_associated_gene_name
    653                        cwagneri_homolog_ensembl_peptide
    654                             cwagneri_homolog_chromosome
    655                            cwagneri_homolog_chrom_start
    656                              cwagneri_homolog_chrom_end
    657           cwagneri_homolog_canonical_transcript_protein
    658                                cwagneri_homolog_subtype
    659                         cwagneri_homolog_orthology_type
    660                                cwagneri_homolog_perc_id
    661                             cwagneri_homolog_perc_id_r1
    662                              cwagneri_homolog_goc_score
    663                           cwagneri_homolog_wga_coverage
    664                   cwagneri_homolog_orthology_confidence
    665                             cgobio_homolog_ensembl_gene
    666                     cgobio_homolog_associated_gene_name
    667                          cgobio_homolog_ensembl_peptide
    668                               cgobio_homolog_chromosome
    669                              cgobio_homolog_chrom_start
    670                                cgobio_homolog_chrom_end
    671             cgobio_homolog_canonical_transcript_protein
    672                                  cgobio_homolog_subtype
    673                           cgobio_homolog_orthology_type
    674                                  cgobio_homolog_perc_id
    675                               cgobio_homolog_perc_id_r1
    676                                cgobio_homolog_goc_score
    677                     cgobio_homolog_orthology_confidence
    678                         ipunctatus_homolog_ensembl_gene
    679                 ipunctatus_homolog_associated_gene_name
    680                      ipunctatus_homolog_ensembl_peptide
    681                           ipunctatus_homolog_chromosome
    682                          ipunctatus_homolog_chrom_start
    683                            ipunctatus_homolog_chrom_end
    684         ipunctatus_homolog_canonical_transcript_protein
    685                              ipunctatus_homolog_subtype
    686                       ipunctatus_homolog_orthology_type
    687                              ipunctatus_homolog_perc_id
    688                           ipunctatus_homolog_perc_id_r1
    689                            ipunctatus_homolog_goc_score
    690                 ipunctatus_homolog_orthology_confidence
    691                            ggallus_homolog_ensembl_gene
    692                    ggallus_homolog_associated_gene_name
    693                         ggallus_homolog_ensembl_peptide
    694                              ggallus_homolog_chromosome
    695                             ggallus_homolog_chrom_start
    696                               ggallus_homolog_chrom_end
    697            ggallus_homolog_canonical_transcript_protein
    698                                 ggallus_homolog_subtype
    699                          ggallus_homolog_orthology_type
    700                                 ggallus_homolog_perc_id
    701                              ggallus_homolog_perc_id_r1
    702                               ggallus_homolog_goc_score
    703                    ggallus_homolog_orthology_confidence
    704                       ptroglodytes_homolog_ensembl_gene
    705               ptroglodytes_homolog_associated_gene_name
    706                    ptroglodytes_homolog_ensembl_peptide
    707                         ptroglodytes_homolog_chromosome
    708                        ptroglodytes_homolog_chrom_start
    709                          ptroglodytes_homolog_chrom_end
    710       ptroglodytes_homolog_canonical_transcript_protein
    711                            ptroglodytes_homolog_subtype
    712                     ptroglodytes_homolog_orthology_type
    713                            ptroglodytes_homolog_perc_id
    714                         ptroglodytes_homolog_perc_id_r1
    715                          ptroglodytes_homolog_goc_score
    716                       ptroglodytes_homolog_wga_coverage
    717               ptroglodytes_homolog_orthology_confidence
    718                        cgchok1gshd_homolog_ensembl_gene
    719                cgchok1gshd_homolog_associated_gene_name
    720                     cgchok1gshd_homolog_ensembl_peptide
    721                          cgchok1gshd_homolog_chromosome
    722                         cgchok1gshd_homolog_chrom_start
    723                           cgchok1gshd_homolog_chrom_end
    724        cgchok1gshd_homolog_canonical_transcript_protein
    725                             cgchok1gshd_homolog_subtype
    726                      cgchok1gshd_homolog_orthology_type
    727                             cgchok1gshd_homolog_perc_id
    728                          cgchok1gshd_homolog_perc_id_r1
    729                           cgchok1gshd_homolog_goc_score
    730                        cgchok1gshd_homolog_wga_coverage
    731                cgchok1gshd_homolog_orthology_confidence
    732                          osinensis_homolog_ensembl_gene
    733                  osinensis_homolog_associated_gene_name
    734                       osinensis_homolog_ensembl_peptide
    735                            osinensis_homolog_chromosome
    736                           osinensis_homolog_chrom_start
    737                             osinensis_homolog_chrom_end
    738          osinensis_homolog_canonical_transcript_protein
    739                               osinensis_homolog_subtype
    740                        osinensis_homolog_orthology_type
    741                               osinensis_homolog_perc_id
    742                            osinensis_homolog_perc_id_r1
    743                             osinensis_homolog_goc_score
    744                  osinensis_homolog_orthology_confidence
    745                          psinensis_homolog_ensembl_gene
    746                  psinensis_homolog_associated_gene_name
    747                       psinensis_homolog_ensembl_peptide
    748                            psinensis_homolog_chromosome
    749                           psinensis_homolog_chrom_start
    750                             psinensis_homolog_chrom_end
    751          psinensis_homolog_canonical_transcript_protein
    752                               psinensis_homolog_subtype
    753                        psinensis_homolog_orthology_type
    754                               psinensis_homolog_perc_id
    755                            psinensis_homolog_perc_id_r1
    756                             psinensis_homolog_goc_score
    757                  psinensis_homolog_orthology_confidence
    758                       otshawytscha_homolog_ensembl_gene
    759               otshawytscha_homolog_associated_gene_name
    760                    otshawytscha_homolog_ensembl_peptide
    761                         otshawytscha_homolog_chromosome
    762                        otshawytscha_homolog_chrom_start
    763                          otshawytscha_homolog_chrom_end
    764       otshawytscha_homolog_canonical_transcript_protein
    765                            otshawytscha_homolog_subtype
    766                     otshawytscha_homolog_orthology_type
    767                            otshawytscha_homolog_perc_id
    768                         otshawytscha_homolog_perc_id_r1
    769                          otshawytscha_homolog_goc_score
    770               otshawytscha_homolog_orthology_confidence
    771                       atestudineus_homolog_ensembl_gene
    772               atestudineus_homolog_associated_gene_name
    773                    atestudineus_homolog_ensembl_peptide
    774                         atestudineus_homolog_chromosome
    775                        atestudineus_homolog_chrom_start
    776                          atestudineus_homolog_chrom_end
    777       atestudineus_homolog_canonical_transcript_protein
    778                            atestudineus_homolog_subtype
    779                     atestudineus_homolog_orthology_type
    780                            atestudineus_homolog_perc_id
    781                         atestudineus_homolog_perc_id_r1
    782                          atestudineus_homolog_goc_score
    783               atestudineus_homolog_orthology_confidence
    784                         aocellaris_homolog_ensembl_gene
    785                 aocellaris_homolog_associated_gene_name
    786                      aocellaris_homolog_ensembl_peptide
    787                           aocellaris_homolog_chromosome
    788                          aocellaris_homolog_chrom_start
    789                            aocellaris_homolog_chrom_end
    790         aocellaris_homolog_canonical_transcript_protein
    791                              aocellaris_homolog_subtype
    792                       aocellaris_homolog_orthology_type
    793                              aocellaris_homolog_perc_id
    794                           aocellaris_homolog_perc_id_r1
    795                            aocellaris_homolog_goc_score
    796                 aocellaris_homolog_orthology_confidence
    797                         lchalumnae_homolog_ensembl_gene
    798                 lchalumnae_homolog_associated_gene_name
    799                      lchalumnae_homolog_ensembl_peptide
    800                           lchalumnae_homolog_chromosome
    801                          lchalumnae_homolog_chrom_start
    802                            lchalumnae_homolog_chrom_end
    803         lchalumnae_homolog_canonical_transcript_protein
    804                              lchalumnae_homolog_subtype
    805                       lchalumnae_homolog_orthology_type
    806                              lchalumnae_homolog_perc_id
    807                           lchalumnae_homolog_perc_id_r1
    808                            lchalumnae_homolog_goc_score
    809                 lchalumnae_homolog_orthology_confidence
    810                           okisutch_homolog_ensembl_gene
    811                   okisutch_homolog_associated_gene_name
    812                        okisutch_homolog_ensembl_peptide
    813                             okisutch_homolog_chromosome
    814                            okisutch_homolog_chrom_start
    815                              okisutch_homolog_chrom_end
    816           okisutch_homolog_canonical_transcript_protein
    817                                okisutch_homolog_subtype
    818                         okisutch_homolog_orthology_type
    819                                okisutch_homolog_perc_id
    820                             okisutch_homolog_perc_id_r1
    821                              okisutch_homolog_goc_score
    822                   okisutch_homolog_orthology_confidence
    823                        falbicollis_homolog_ensembl_gene
    824                falbicollis_homolog_associated_gene_name
    825                     falbicollis_homolog_ensembl_peptide
    826                          falbicollis_homolog_chromosome
    827                         falbicollis_homolog_chrom_start
    828                           falbicollis_homolog_chrom_end
    829        falbicollis_homolog_canonical_transcript_protein
    830                             falbicollis_homolog_subtype
    831                      falbicollis_homolog_orthology_type
    832                             falbicollis_homolog_perc_id
    833                          falbicollis_homolog_perc_id_r1
    834                           falbicollis_homolog_goc_score
    835                falbicollis_homolog_orthology_confidence
    836                           scanaria_homolog_ensembl_gene
    837                   scanaria_homolog_associated_gene_name
    838                        scanaria_homolog_ensembl_peptide
    839                             scanaria_homolog_chromosome
    840                            scanaria_homolog_chrom_start
    841                              scanaria_homolog_chrom_end
    842           scanaria_homolog_canonical_transcript_protein
    843                                scanaria_homolog_subtype
    844                         scanaria_homolog_orthology_type
    845                                scanaria_homolog_perc_id
    846                             scanaria_homolog_perc_id_r1
    847                              scanaria_homolog_goc_score
    848                   scanaria_homolog_orthology_confidence
    849                           cccarpio_homolog_ensembl_gene
    850                   cccarpio_homolog_associated_gene_name
    851                        cccarpio_homolog_ensembl_peptide
    852                             cccarpio_homolog_chromosome
    853                            cccarpio_homolog_chrom_start
    854                              cccarpio_homolog_chrom_end
    855           cccarpio_homolog_canonical_transcript_protein
    856                                cccarpio_homolog_subtype
    857                         cccarpio_homolog_orthology_type
    858                                cccarpio_homolog_perc_id
    859                             cccarpio_homolog_perc_id_r1
    860                              cccarpio_homolog_goc_score
    861                   cccarpio_homolog_orthology_confidence
    862                           pmuralis_homolog_ensembl_gene
    863                   pmuralis_homolog_associated_gene_name
    864                        pmuralis_homolog_ensembl_peptide
    865                             pmuralis_homolog_chromosome
    866                            pmuralis_homolog_chrom_start
    867                              pmuralis_homolog_chrom_end
    868           pmuralis_homolog_canonical_transcript_protein
    869                                pmuralis_homolog_subtype
    870                         pmuralis_homolog_orthology_type
    871                                pmuralis_homolog_perc_id
    872                             pmuralis_homolog_perc_id_r1
    873                              pmuralis_homolog_goc_score
    874                   pmuralis_homolog_orthology_confidence
    875                           vursinus_homolog_ensembl_gene
    876                   vursinus_homolog_associated_gene_name
    877                        vursinus_homolog_ensembl_peptide
    878                             vursinus_homolog_chromosome
    879                            vursinus_homolog_chrom_start
    880                              vursinus_homolog_chrom_end
    881           vursinus_homolog_canonical_transcript_protein
    882                                vursinus_homolog_subtype
    883                         vursinus_homolog_orthology_type
    884                                vursinus_homolog_perc_id
    885                             vursinus_homolog_perc_id_r1
    886                              vursinus_homolog_goc_score
    887                   vursinus_homolog_orthology_confidence
    888                         pcoquereli_homolog_ensembl_gene
    889                 pcoquereli_homolog_associated_gene_name
    890                      pcoquereli_homolog_ensembl_peptide
    891                           pcoquereli_homolog_chromosome
    892                          pcoquereli_homolog_chrom_start
    893                            pcoquereli_homolog_chrom_end
    894         pcoquereli_homolog_canonical_transcript_protein
    895                              pcoquereli_homolog_subtype
    896                       pcoquereli_homolog_orthology_type
    897                              pcoquereli_homolog_perc_id
    898                           pcoquereli_homolog_perc_id_r1
    899                            pcoquereli_homolog_goc_score
    900                 pcoquereli_homolog_orthology_confidence
    901                            btaurus_homolog_ensembl_gene
    902                    btaurus_homolog_associated_gene_name
    903                         btaurus_homolog_ensembl_peptide
    904                              btaurus_homolog_chromosome
    905                             btaurus_homolog_chrom_start
    906                               btaurus_homolog_chrom_end
    907            btaurus_homolog_canonical_transcript_protein
    908                                 btaurus_homolog_subtype
    909                          btaurus_homolog_orthology_type
    910                                 btaurus_homolog_perc_id
    911                              btaurus_homolog_perc_id_r1
    912                               btaurus_homolog_goc_score
    913                            btaurus_homolog_wga_coverage
    914                    btaurus_homolog_orthology_confidence
    915                      mfascicularis_homolog_ensembl_gene
    916              mfascicularis_homolog_associated_gene_name
    917                   mfascicularis_homolog_ensembl_peptide
    918                        mfascicularis_homolog_chromosome
    919                       mfascicularis_homolog_chrom_start
    920                         mfascicularis_homolog_chrom_end
    921      mfascicularis_homolog_canonical_transcript_protein
    922                           mfascicularis_homolog_subtype
    923                    mfascicularis_homolog_orthology_type
    924                           mfascicularis_homolog_perc_id
    925                        mfascicularis_homolog_perc_id_r1
    926                         mfascicularis_homolog_goc_score
    927                      mfascicularis_homolog_wga_coverage
    928              mfascicularis_homolog_orthology_confidence
    929                             odegus_homolog_ensembl_gene
    930                     odegus_homolog_associated_gene_name
    931                          odegus_homolog_ensembl_peptide
    932                               odegus_homolog_chromosome
    933                              odegus_homolog_chrom_start
    934                                odegus_homolog_chrom_end
    935             odegus_homolog_canonical_transcript_protein
    936                                  odegus_homolog_subtype
    937                           odegus_homolog_orthology_type
    938                                  odegus_homolog_perc_id
    939                               odegus_homolog_perc_id_r1
    940                                odegus_homolog_goc_score
    941                     odegus_homolog_orthology_confidence
    942                        dclupeoides_homolog_ensembl_gene
    943                dclupeoides_homolog_associated_gene_name
    944                     dclupeoides_homolog_ensembl_peptide
    945                          dclupeoides_homolog_chromosome
    946                         dclupeoides_homolog_chrom_start
    947                           dclupeoides_homolog_chrom_end
    948        dclupeoides_homolog_canonical_transcript_protein
    949                             dclupeoides_homolog_subtype
    950                      dclupeoides_homolog_orthology_type
    951                             dclupeoides_homolog_perc_id
    952                          dclupeoides_homolog_perc_id_r1
    953                           dclupeoides_homolog_goc_score
    954                dclupeoides_homolog_orthology_confidence
    955                            cldingo_homolog_ensembl_gene
    956                    cldingo_homolog_associated_gene_name
    957                         cldingo_homolog_ensembl_peptide
    958                              cldingo_homolog_chromosome
    959                             cldingo_homolog_chrom_start
    960                               cldingo_homolog_chrom_end
    961            cldingo_homolog_canonical_transcript_protein
    962                                 cldingo_homolog_subtype
    963                          cldingo_homolog_orthology_type
    964                                 cldingo_homolog_perc_id
    965                              cldingo_homolog_perc_id_r1
    966                               cldingo_homolog_goc_score
    967                            cldingo_homolog_wga_coverage
    968                    cldingo_homolog_orthology_confidence
    969                       clfamiliaris_homolog_ensembl_gene
    970               clfamiliaris_homolog_associated_gene_name
    971                    clfamiliaris_homolog_ensembl_peptide
    972                         clfamiliaris_homolog_chromosome
    973                        clfamiliaris_homolog_chrom_start
    974                          clfamiliaris_homolog_chrom_end
    975       clfamiliaris_homolog_canonical_transcript_protein
    976                            clfamiliaris_homolog_subtype
    977                     clfamiliaris_homolog_orthology_type
    978                            clfamiliaris_homolog_perc_id
    979                         clfamiliaris_homolog_perc_id_r1
    980                          clfamiliaris_homolog_goc_score
    981                       clfamiliaris_homolog_wga_coverage
    982               clfamiliaris_homolog_orthology_confidence
    983                         ttruncatus_homolog_ensembl_gene
    984                 ttruncatus_homolog_associated_gene_name
    985                      ttruncatus_homolog_ensembl_peptide
    986                           ttruncatus_homolog_chromosome
    987                          ttruncatus_homolog_chrom_start
    988                            ttruncatus_homolog_chrom_end
    989         ttruncatus_homolog_canonical_transcript_protein
    990                              ttruncatus_homolog_subtype
    991                       ttruncatus_homolog_orthology_type
    992                              ttruncatus_homolog_perc_id
    993                           ttruncatus_homolog_perc_id_r1
    994                            ttruncatus_homolog_goc_score
    995                 ttruncatus_homolog_orthology_confidence
    996                         bgrunniens_homolog_ensembl_gene
    997                 bgrunniens_homolog_associated_gene_name
    998                      bgrunniens_homolog_ensembl_peptide
    999                           bgrunniens_homolog_chromosome
    1000                         bgrunniens_homolog_chrom_start
    1001                           bgrunniens_homolog_chrom_end
    1002        bgrunniens_homolog_canonical_transcript_protein
    1003                             bgrunniens_homolog_subtype
    1004                      bgrunniens_homolog_orthology_type
    1005                             bgrunniens_homolog_perc_id
    1006                          bgrunniens_homolog_perc_id_r1
    1007                           bgrunniens_homolog_goc_score
    1008                        bgrunniens_homolog_wga_coverage
    1009                bgrunniens_homolog_orthology_confidence
    1010                           easinus_homolog_ensembl_gene
    1011                   easinus_homolog_associated_gene_name
    1012                        easinus_homolog_ensembl_peptide
    1013                             easinus_homolog_chromosome
    1014                            easinus_homolog_chrom_start
    1015                              easinus_homolog_chrom_end
    1016           easinus_homolog_canonical_transcript_protein
    1017                                easinus_homolog_subtype
    1018                         easinus_homolog_orthology_type
    1019                                easinus_homolog_perc_id
    1020                             easinus_homolog_perc_id_r1
    1021                              easinus_homolog_goc_score
    1022                   easinus_homolog_orthology_confidence
    1023                      mleucophaeus_homolog_ensembl_gene
    1024              mleucophaeus_homolog_associated_gene_name
    1025                   mleucophaeus_homolog_ensembl_peptide
    1026                        mleucophaeus_homolog_chromosome
    1027                       mleucophaeus_homolog_chrom_start
    1028                         mleucophaeus_homolog_chrom_end
    1029      mleucophaeus_homolog_canonical_transcript_protein
    1030                           mleucophaeus_homolog_subtype
    1031                    mleucophaeus_homolog_orthology_type
    1032                           mleucophaeus_homolog_perc_id
    1033                        mleucophaeus_homolog_perc_id_r1
    1034                         mleucophaeus_homolog_goc_score
    1035              mleucophaeus_homolog_orthology_confidence
    1036                     dmelanogaster_homolog_ensembl_gene
    1037             dmelanogaster_homolog_associated_gene_name
    1038                  dmelanogaster_homolog_ensembl_peptide
    1039                       dmelanogaster_homolog_chromosome
    1040                      dmelanogaster_homolog_chrom_start
    1041                        dmelanogaster_homolog_chrom_end
    1042     dmelanogaster_homolog_canonical_transcript_protein
    1043                          dmelanogaster_homolog_subtype
    1044                   dmelanogaster_homolog_orthology_type
    1045                          dmelanogaster_homolog_perc_id
    1046                       dmelanogaster_homolog_perc_id_r1
    1047             dmelanogaster_homolog_orthology_confidence
    1048                   applatyrhynchos_homolog_ensembl_gene
    1049           applatyrhynchos_homolog_associated_gene_name
    1050                applatyrhynchos_homolog_ensembl_peptide
    1051                     applatyrhynchos_homolog_chromosome
    1052                    applatyrhynchos_homolog_chrom_start
    1053                      applatyrhynchos_homolog_chrom_end
    1054   applatyrhynchos_homolog_canonical_transcript_protein
    1055                        applatyrhynchos_homolog_subtype
    1056                 applatyrhynchos_homolog_orthology_type
    1057                        applatyrhynchos_homolog_perc_id
    1058                     applatyrhynchos_homolog_perc_id_r1
    1059                      applatyrhynchos_homolog_goc_score
    1060           applatyrhynchos_homolog_orthology_confidence
    1061                         ptextilis_homolog_ensembl_gene
    1062                 ptextilis_homolog_associated_gene_name
    1063                      ptextilis_homolog_ensembl_peptide
    1064                           ptextilis_homolog_chromosome
    1065                          ptextilis_homolog_chrom_start
    1066                            ptextilis_homolog_chrom_end
    1067         ptextilis_homolog_canonical_transcript_protein
    1068                              ptextilis_homolog_subtype
    1069                       ptextilis_homolog_orthology_type
    1070                              ptextilis_homolog_perc_id
    1071                           ptextilis_homolog_perc_id_r1
    1072                            ptextilis_homolog_goc_score
    1073                 ptextilis_homolog_orthology_confidence
    1074                       acalliptera_homolog_ensembl_gene
    1075               acalliptera_homolog_associated_gene_name
    1076                    acalliptera_homolog_ensembl_peptide
    1077                         acalliptera_homolog_chromosome
    1078                        acalliptera_homolog_chrom_start
    1079                          acalliptera_homolog_chrom_end
    1080       acalliptera_homolog_canonical_transcript_protein
    1081                            acalliptera_homolog_subtype
    1082                     acalliptera_homolog_orthology_type
    1083                            acalliptera_homolog_perc_id
    1084                         acalliptera_homolog_perc_id_r1
    1085                          acalliptera_homolog_goc_score
    1086               acalliptera_homolog_orthology_confidence
    1087                       eelectricus_homolog_ensembl_gene
    1088               eelectricus_homolog_associated_gene_name
    1089                    eelectricus_homolog_ensembl_peptide
    1090                         eelectricus_homolog_chromosome
    1091                        eelectricus_homolog_chrom_start
    1092                          eelectricus_homolog_chrom_end
    1093       eelectricus_homolog_canonical_transcript_protein
    1094                            eelectricus_homolog_subtype
    1095                     eelectricus_homolog_orthology_type
    1096                            eelectricus_homolog_perc_id
    1097                         eelectricus_homolog_perc_id_r1
    1098                          eelectricus_homolog_goc_score
    1099               eelectricus_homolog_orthology_confidence
    1100                         lafricana_homolog_ensembl_gene
    1101                 lafricana_homolog_associated_gene_name
    1102                      lafricana_homolog_ensembl_peptide
    1103                           lafricana_homolog_chromosome
    1104                          lafricana_homolog_chrom_start
    1105                            lafricana_homolog_chrom_end
    1106         lafricana_homolog_canonical_transcript_protein
    1107                              lafricana_homolog_subtype
    1108                       lafricana_homolog_orthology_type
    1109                              lafricana_homolog_perc_id
    1110                           lafricana_homolog_perc_id_r1
    1111                            lafricana_homolog_goc_score
    1112                         lafricana_homolog_wga_coverage
    1113                 lafricana_homolog_orthology_confidence
    1114                            cmilii_homolog_ensembl_gene
    1115                    cmilii_homolog_associated_gene_name
    1116                         cmilii_homolog_ensembl_peptide
    1117                              cmilii_homolog_chromosome
    1118                             cmilii_homolog_chrom_start
    1119                               cmilii_homolog_chrom_end
    1120            cmilii_homolog_canonical_transcript_protein
    1121                                 cmilii_homolog_subtype
    1122                          cmilii_homolog_orthology_type
    1123                                 cmilii_homolog_perc_id
    1124                              cmilii_homolog_perc_id_r1
    1125                    cmilii_homolog_orthology_confidence
    1126                         svulgaris_homolog_ensembl_gene
    1127                 svulgaris_homolog_associated_gene_name
    1128                      svulgaris_homolog_ensembl_peptide
    1129                           svulgaris_homolog_chromosome
    1130                          svulgaris_homolog_chrom_start
    1131                            svulgaris_homolog_chrom_end
    1132         svulgaris_homolog_canonical_transcript_protein
    1133                              svulgaris_homolog_subtype
    1134                       svulgaris_homolog_orthology_type
    1135                              svulgaris_homolog_perc_id
    1136                           svulgaris_homolog_perc_id_r1
    1137                            svulgaris_homolog_goc_score
    1138                         svulgaris_homolog_wga_coverage
    1139                 svulgaris_homolog_orthology_confidence
    1140                           dlabrax_homolog_ensembl_gene
    1141                   dlabrax_homolog_associated_gene_name
    1142                        dlabrax_homolog_ensembl_peptide
    1143                             dlabrax_homolog_chromosome
    1144                            dlabrax_homolog_chrom_start
    1145                              dlabrax_homolog_chrom_end
    1146           dlabrax_homolog_canonical_transcript_protein
    1147                                dlabrax_homolog_subtype
    1148                         dlabrax_homolog_orthology_type
    1149                                dlabrax_homolog_perc_id
    1150                             dlabrax_homolog_perc_id_r1
    1151                              dlabrax_homolog_goc_score
    1152                   dlabrax_homolog_orthology_confidence
    1153                            mpfuro_homolog_ensembl_gene
    1154                    mpfuro_homolog_associated_gene_name
    1155                         mpfuro_homolog_ensembl_peptide
    1156                              mpfuro_homolog_chromosome
    1157                             mpfuro_homolog_chrom_start
    1158                               mpfuro_homolog_chrom_end
    1159            mpfuro_homolog_canonical_transcript_protein
    1160                                 mpfuro_homolog_subtype
    1161                          mpfuro_homolog_orthology_type
    1162                                 mpfuro_homolog_perc_id
    1163                              mpfuro_homolog_perc_id_r1
    1164                               mpfuro_homolog_goc_score
    1165                    mpfuro_homolog_orthology_confidence
    1166                         trubripes_homolog_ensembl_gene
    1167                 trubripes_homolog_associated_gene_name
    1168                      trubripes_homolog_ensembl_peptide
    1169                           trubripes_homolog_chromosome
    1170                          trubripes_homolog_chrom_start
    1171                            trubripes_homolog_chrom_end
    1172         trubripes_homolog_canonical_transcript_protein
    1173                              trubripes_homolog_subtype
    1174                       trubripes_homolog_orthology_type
    1175                              trubripes_homolog_perc_id
    1176                           trubripes_homolog_perc_id_r1
    1177                            trubripes_homolog_goc_score
    1178                 trubripes_homolog_orthology_confidence
    1179                      amelanoleuca_homolog_ensembl_gene
    1180              amelanoleuca_homolog_associated_gene_name
    1181                   amelanoleuca_homolog_ensembl_peptide
    1182                        amelanoleuca_homolog_chromosome
    1183                       amelanoleuca_homolog_chrom_start
    1184                         amelanoleuca_homolog_chrom_end
    1185      amelanoleuca_homolog_canonical_transcript_protein
    1186                           amelanoleuca_homolog_subtype
    1187                    amelanoleuca_homolog_orthology_type
    1188                           amelanoleuca_homolog_perc_id
    1189                        amelanoleuca_homolog_perc_id_r1
    1190                         amelanoleuca_homolog_goc_score
    1191              amelanoleuca_homolog_orthology_confidence
    1192                       nleucogenys_homolog_ensembl_gene
    1193               nleucogenys_homolog_associated_gene_name
    1194                    nleucogenys_homolog_ensembl_peptide
    1195                         nleucogenys_homolog_chromosome
    1196                        nleucogenys_homolog_chrom_start
    1197                          nleucogenys_homolog_chrom_end
    1198       nleucogenys_homolog_canonical_transcript_protein
    1199                            nleucogenys_homolog_subtype
    1200                     nleucogenys_homolog_orthology_type
    1201                            nleucogenys_homolog_perc_id
    1202                         nleucogenys_homolog_perc_id_r1
    1203                          nleucogenys_homolog_goc_score
    1204                       nleucogenys_homolog_wga_coverage
    1205               nleucogenys_homolog_orthology_confidence
    1206                           saurata_homolog_ensembl_gene
    1207                   saurata_homolog_associated_gene_name
    1208                        saurata_homolog_ensembl_peptide
    1209                             saurata_homolog_chromosome
    1210                            saurata_homolog_chrom_start
    1211                              saurata_homolog_chrom_end
    1212           saurata_homolog_canonical_transcript_protein
    1213                                saurata_homolog_subtype
    1214                         saurata_homolog_orthology_type
    1215                                saurata_homolog_perc_id
    1216                             saurata_homolog_perc_id_r1
    1217                              saurata_homolog_goc_score
    1218                   saurata_homolog_orthology_confidence
    1219                           chircus_homolog_ensembl_gene
    1220                   chircus_homolog_associated_gene_name
    1221                        chircus_homolog_ensembl_peptide
    1222                             chircus_homolog_chromosome
    1223                            chircus_homolog_chrom_start
    1224                              chircus_homolog_chrom_end
    1225           chircus_homolog_canonical_transcript_protein
    1226                                chircus_homolog_subtype
    1227                         chircus_homolog_orthology_type
    1228                                chircus_homolog_perc_id
    1229                             chircus_homolog_perc_id_r1
    1230                              chircus_homolog_goc_score
    1231                           chircus_homolog_wga_coverage
    1232                   chircus_homolog_orthology_confidence
    1233                          mauratus_homolog_ensembl_gene
    1234                  mauratus_homolog_associated_gene_name
    1235                       mauratus_homolog_ensembl_peptide
    1236                            mauratus_homolog_chromosome
    1237                           mauratus_homolog_chrom_start
    1238                             mauratus_homolog_chrom_end
    1239          mauratus_homolog_canonical_transcript_protein
    1240                               mauratus_homolog_subtype
    1241                        mauratus_homolog_orthology_type
    1242                               mauratus_homolog_perc_id
    1243                            mauratus_homolog_perc_id_r1
    1244                             mauratus_homolog_goc_score
    1245                  mauratus_homolog_orthology_confidence
    1246                      acchrysaetos_homolog_ensembl_gene
    1247              acchrysaetos_homolog_associated_gene_name
    1248                   acchrysaetos_homolog_ensembl_peptide
    1249                        acchrysaetos_homolog_chromosome
    1250                       acchrysaetos_homolog_chrom_start
    1251                         acchrysaetos_homolog_chrom_end
    1252      acchrysaetos_homolog_canonical_transcript_protein
    1253                           acchrysaetos_homolog_subtype
    1254                    acchrysaetos_homolog_orthology_type
    1255                           acchrysaetos_homolog_perc_id
    1256                        acchrysaetos_homolog_perc_id_r1
    1257                         acchrysaetos_homolog_goc_score
    1258              acchrysaetos_homolog_orthology_confidence
    1259                        rroxellana_homolog_ensembl_gene
    1260                rroxellana_homolog_associated_gene_name
    1261                     rroxellana_homolog_ensembl_peptide
    1262                          rroxellana_homolog_chromosome
    1263                         rroxellana_homolog_chrom_start
    1264                           rroxellana_homolog_chrom_end
    1265        rroxellana_homolog_canonical_transcript_protein
    1266                             rroxellana_homolog_subtype
    1267                      rroxellana_homolog_orthology_type
    1268                             rroxellana_homolog_perc_id
    1269                          rroxellana_homolog_perc_id_r1
    1270                           rroxellana_homolog_goc_score
    1271                rroxellana_homolog_orthology_confidence
    1272                          sgrahami_homolog_ensembl_gene
    1273                  sgrahami_homolog_associated_gene_name
    1274                       sgrahami_homolog_ensembl_peptide
    1275                            sgrahami_homolog_chromosome
    1276                           sgrahami_homolog_chrom_start
    1277                             sgrahami_homolog_chrom_end
    1278          sgrahami_homolog_canonical_transcript_protein
    1279                               sgrahami_homolog_subtype
    1280                        sgrahami_homolog_orthology_type
    1281                               sgrahami_homolog_perc_id
    1282                            sgrahami_homolog_perc_id_r1
    1283                             sgrahami_homolog_goc_score
    1284                  sgrahami_homolog_orthology_confidence
    1285                          cauratus_homolog_ensembl_gene
    1286                  cauratus_homolog_associated_gene_name
    1287                       cauratus_homolog_ensembl_peptide
    1288                            cauratus_homolog_chromosome
    1289                           cauratus_homolog_chrom_start
    1290                             cauratus_homolog_chrom_end
    1291          cauratus_homolog_canonical_transcript_protein
    1292                               cauratus_homolog_subtype
    1293                        cauratus_homolog_orthology_type
    1294                               cauratus_homolog_perc_id
    1295                            cauratus_homolog_perc_id_r1
    1296                             cauratus_homolog_goc_score
    1297                  cauratus_homolog_orthology_confidence
    1298                         gevgoodei_homolog_ensembl_gene
    1299                 gevgoodei_homolog_associated_gene_name
    1300                      gevgoodei_homolog_ensembl_peptide
    1301                           gevgoodei_homolog_chromosome
    1302                          gevgoodei_homolog_chrom_start
    1303                            gevgoodei_homolog_chrom_end
    1304         gevgoodei_homolog_canonical_transcript_protein
    1305                              gevgoodei_homolog_subtype
    1306                       gevgoodei_homolog_orthology_type
    1307                              gevgoodei_homolog_perc_id
    1308                           gevgoodei_homolog_perc_id_r1
    1309                            gevgoodei_homolog_goc_score
    1310                 gevgoodei_homolog_orthology_confidence
    1311                          ggorilla_homolog_ensembl_gene
    1312                  ggorilla_homolog_associated_gene_name
    1313                       ggorilla_homolog_ensembl_peptide
    1314                            ggorilla_homolog_chromosome
    1315                           ggorilla_homolog_chrom_start
    1316                             ggorilla_homolog_chrom_end
    1317          ggorilla_homolog_canonical_transcript_protein
    1318                               ggorilla_homolog_subtype
    1319                        ggorilla_homolog_orthology_type
    1320                               ggorilla_homolog_perc_id
    1321                            ggorilla_homolog_perc_id_r1
    1322                             ggorilla_homolog_goc_score
    1323                          ggorilla_homolog_wga_coverage
    1324                  ggorilla_homolog_orthology_confidence
    1325                            pmajor_homolog_ensembl_gene
    1326                    pmajor_homolog_associated_gene_name
    1327                         pmajor_homolog_ensembl_peptide
    1328                              pmajor_homolog_chromosome
    1329                             pmajor_homolog_chrom_start
    1330                               pmajor_homolog_chrom_end
    1331            pmajor_homolog_canonical_transcript_protein
    1332                                 pmajor_homolog_subtype
    1333                          pmajor_homolog_orthology_type
    1334                                 pmajor_homolog_perc_id
    1335                              pmajor_homolog_perc_id_r1
    1336                               pmajor_homolog_goc_score
    1337                    pmajor_homolog_orthology_confidence
    1338                         sdumerili_homolog_ensembl_gene
    1339                 sdumerili_homolog_associated_gene_name
    1340                      sdumerili_homolog_ensembl_peptide
    1341                           sdumerili_homolog_chromosome
    1342                          sdumerili_homolog_chrom_start
    1343                            sdumerili_homolog_chrom_end
    1344         sdumerili_homolog_canonical_transcript_protein
    1345                              sdumerili_homolog_subtype
    1346                       sdumerili_homolog_orthology_type
    1347                              sdumerili_homolog_perc_id
    1348                           sdumerili_homolog_perc_id_r1
    1349                            sdumerili_homolog_goc_score
    1350                 sdumerili_homolog_orthology_confidence
    1351                            psimus_homolog_ensembl_gene
    1352                    psimus_homolog_associated_gene_name
    1353                         psimus_homolog_ensembl_peptide
    1354                              psimus_homolog_chromosome
    1355                             psimus_homolog_chrom_start
    1356                               psimus_homolog_chrom_end
    1357            psimus_homolog_canonical_transcript_protein
    1358                                 psimus_homolog_subtype
    1359                          psimus_homolog_orthology_type
    1360                                 psimus_homolog_perc_id
    1361                              psimus_homolog_perc_id_r1
    1362                               psimus_homolog_goc_score
    1363                    psimus_homolog_orthology_confidence
    1364                    rferrumequinum_homolog_ensembl_gene
    1365            rferrumequinum_homolog_associated_gene_name
    1366                 rferrumequinum_homolog_ensembl_peptide
    1367                      rferrumequinum_homolog_chromosome
    1368                     rferrumequinum_homolog_chrom_start
    1369                       rferrumequinum_homolog_chrom_end
    1370    rferrumequinum_homolog_canonical_transcript_protein
    1371                         rferrumequinum_homolog_subtype
    1372                  rferrumequinum_homolog_orthology_type
    1373                         rferrumequinum_homolog_perc_id
    1374                      rferrumequinum_homolog_perc_id_r1
    1375                       rferrumequinum_homolog_goc_score
    1376                    rferrumequinum_homolog_wga_coverage
    1377            rferrumequinum_homolog_orthology_confidence
    1378                     acarolinensis_homolog_ensembl_gene
    1379             acarolinensis_homolog_associated_gene_name
    1380                  acarolinensis_homolog_ensembl_peptide
    1381                       acarolinensis_homolog_chromosome
    1382                      acarolinensis_homolog_chrom_start
    1383                        acarolinensis_homolog_chrom_end
    1384     acarolinensis_homolog_canonical_transcript_protein
    1385                          acarolinensis_homolog_subtype
    1386                   acarolinensis_homolog_orthology_type
    1387                          acarolinensis_homolog_perc_id
    1388                       acarolinensis_homolog_perc_id_r1
    1389                        acarolinensis_homolog_goc_score
    1390             acarolinensis_homolog_orthology_confidence
    1391                        cporcellus_homolog_ensembl_gene
    1392                cporcellus_homolog_associated_gene_name
    1393                     cporcellus_homolog_ensembl_peptide
    1394                          cporcellus_homolog_chromosome
    1395                         cporcellus_homolog_chrom_start
    1396                           cporcellus_homolog_chrom_end
    1397        cporcellus_homolog_canonical_transcript_protein
    1398                             cporcellus_homolog_subtype
    1399                      cporcellus_homolog_orthology_type
    1400                             cporcellus_homolog_perc_id
    1401                          cporcellus_homolog_perc_id_r1
    1402                           cporcellus_homolog_goc_score
    1403                        cporcellus_homolog_wga_coverage
    1404                cporcellus_homolog_orthology_confidence
    1405                       preticulata_homolog_ensembl_gene
    1406               preticulata_homolog_associated_gene_name
    1407                    preticulata_homolog_ensembl_peptide
    1408                         preticulata_homolog_chromosome
    1409                        preticulata_homolog_chrom_start
    1410                          preticulata_homolog_chrom_end
    1411       preticulata_homolog_canonical_transcript_protein
    1412                            preticulata_homolog_subtype
    1413                     preticulata_homolog_orthology_type
    1414                            preticulata_homolog_perc_id
    1415                         preticulata_homolog_perc_id_r1
    1416                          preticulata_homolog_goc_score
    1417               preticulata_homolog_orthology_confidence
    1418                          eburgeri_homolog_ensembl_gene
    1419                  eburgeri_homolog_associated_gene_name
    1420                       eburgeri_homolog_ensembl_peptide
    1421                            eburgeri_homolog_chromosome
    1422                           eburgeri_homolog_chrom_start
    1423                             eburgeri_homolog_chrom_end
    1424          eburgeri_homolog_canonical_transcript_protein
    1425                               eburgeri_homolog_subtype
    1426                        eburgeri_homolog_orthology_type
    1427                               eburgeri_homolog_perc_id
    1428                            eburgeri_homolog_perc_id_r1
    1429                  eburgeri_homolog_orthology_confidence
    1430                        eeuropaeus_homolog_ensembl_gene
    1431                eeuropaeus_homolog_associated_gene_name
    1432                     eeuropaeus_homolog_ensembl_peptide
    1433                          eeuropaeus_homolog_chromosome
    1434                         eeuropaeus_homolog_chrom_start
    1435                           eeuropaeus_homolog_chrom_end
    1436        eeuropaeus_homolog_canonical_transcript_protein
    1437                             eeuropaeus_homolog_subtype
    1438                      eeuropaeus_homolog_orthology_type
    1439                             eeuropaeus_homolog_perc_id
    1440                          eeuropaeus_homolog_perc_id_r1
    1441                           eeuropaeus_homolog_goc_score
    1442                eeuropaeus_homolog_orthology_confidence
    1443                         ecaballus_homolog_ensembl_gene
    1444                 ecaballus_homolog_associated_gene_name
    1445                      ecaballus_homolog_ensembl_peptide
    1446                           ecaballus_homolog_chromosome
    1447                          ecaballus_homolog_chrom_start
    1448                            ecaballus_homolog_chrom_end
    1449         ecaballus_homolog_canonical_transcript_protein
    1450                              ecaballus_homolog_subtype
    1451                       ecaballus_homolog_orthology_type
    1452                              ecaballus_homolog_perc_id
    1453                           ecaballus_homolog_perc_id_r1
    1454                            ecaballus_homolog_goc_score
    1455                         ecaballus_homolog_wga_coverage
    1456                 ecaballus_homolog_orthology_confidence
    1457                            hhucho_homolog_ensembl_gene
    1458                    hhucho_homolog_associated_gene_name
    1459                         hhucho_homolog_ensembl_peptide
    1460                              hhucho_homolog_chromosome
    1461                             hhucho_homolog_chrom_start
    1462                               hhucho_homolog_chrom_end
    1463            hhucho_homolog_canonical_transcript_protein
    1464                                 hhucho_homolog_subtype
    1465                          hhucho_homolog_orthology_type
    1466                                 hhucho_homolog_perc_id
    1467                              hhucho_homolog_perc_id_r1
    1468                               hhucho_homolog_goc_score
    1469                    hhucho_homolog_orthology_confidence
    1470                          hsapiens_homolog_ensembl_gene
    1471                  hsapiens_homolog_associated_gene_name
    1472                       hsapiens_homolog_ensembl_peptide
    1473                            hsapiens_homolog_chromosome
    1474                           hsapiens_homolog_chrom_start
    1475                             hsapiens_homolog_chrom_end
    1476          hsapiens_homolog_canonical_transcript_protein
    1477                               hsapiens_homolog_subtype
    1478                        hsapiens_homolog_orthology_type
    1479                               hsapiens_homolog_perc_id
    1480                            hsapiens_homolog_perc_id_r1
    1481                             hsapiens_homolog_goc_score
    1482                          hsapiens_homolog_wga_coverage
    1483                  hsapiens_homolog_orthology_confidence
    1484                          bihybrid_homolog_ensembl_gene
    1485                  bihybrid_homolog_associated_gene_name
    1486                       bihybrid_homolog_ensembl_peptide
    1487                            bihybrid_homolog_chromosome
    1488                           bihybrid_homolog_chrom_start
    1489                             bihybrid_homolog_chrom_end
    1490          bihybrid_homolog_canonical_transcript_protein
    1491                               bihybrid_homolog_subtype
    1492                        bihybrid_homolog_orthology_type
    1493                               bihybrid_homolog_perc_id
    1494                            bihybrid_homolog_perc_id_r1
    1495                             bihybrid_homolog_goc_score
    1496                          bihybrid_homolog_wga_coverage
    1497                  bihybrid_homolog_orthology_confidence
    1498                         pcapensis_homolog_ensembl_gene
    1499                 pcapensis_homolog_associated_gene_name
    1500                      pcapensis_homolog_ensembl_peptide
    1501                           pcapensis_homolog_chromosome
    1502                          pcapensis_homolog_chrom_start
    1503                            pcapensis_homolog_chrom_end
    1504         pcapensis_homolog_canonical_transcript_protein
    1505                              pcapensis_homolog_subtype
    1506                       pcapensis_homolog_orthology_type
    1507                              pcapensis_homolog_perc_id
    1508                           pcapensis_homolog_perc_id_r1
    1509                            pcapensis_homolog_goc_score
    1510                 pcapensis_homolog_orthology_confidence
    1511                             nnaja_homolog_ensembl_gene
    1512                     nnaja_homolog_associated_gene_name
    1513                          nnaja_homolog_ensembl_peptide
    1514                               nnaja_homolog_chromosome
    1515                              nnaja_homolog_chrom_start
    1516                                nnaja_homolog_chrom_end
    1517             nnaja_homolog_canonical_transcript_protein
    1518                                  nnaja_homolog_subtype
    1519                           nnaja_homolog_orthology_type
    1520                                  nnaja_homolog_perc_id
    1521                               nnaja_homolog_perc_id_r1
    1522                                nnaja_homolog_goc_score
    1523                     nnaja_homolog_orthology_confidence
    1524                       omelastigma_homolog_ensembl_gene
    1525               omelastigma_homolog_associated_gene_name
    1526                    omelastigma_homolog_ensembl_peptide
    1527                         omelastigma_homolog_chromosome
    1528                        omelastigma_homolog_chrom_start
    1529                          omelastigma_homolog_chrom_end
    1530       omelastigma_homolog_canonical_transcript_protein
    1531                            omelastigma_homolog_subtype
    1532                     omelastigma_homolog_orthology_type
    1533                            omelastigma_homolog_perc_id
    1534                         omelastigma_homolog_perc_id_r1
    1535                          omelastigma_homolog_goc_score
    1536               omelastigma_homolog_orthology_confidence
    1537                          olatipes_homolog_ensembl_gene
    1538                  olatipes_homolog_associated_gene_name
    1539                       olatipes_homolog_ensembl_peptide
    1540                            olatipes_homolog_chromosome
    1541                           olatipes_homolog_chrom_start
    1542                             olatipes_homolog_chrom_end
    1543          olatipes_homolog_canonical_transcript_protein
    1544                               olatipes_homolog_subtype
    1545                        olatipes_homolog_orthology_type
    1546                               olatipes_homolog_perc_id
    1547                            olatipes_homolog_perc_id_r1
    1548                             olatipes_homolog_goc_score
    1549                  olatipes_homolog_orthology_confidence
    1550                         cjaponica_homolog_ensembl_gene
    1551                 cjaponica_homolog_associated_gene_name
    1552                      cjaponica_homolog_ensembl_peptide
    1553                           cjaponica_homolog_chromosome
    1554                          cjaponica_homolog_chrom_start
    1555                            cjaponica_homolog_chrom_end
    1556         cjaponica_homolog_canonical_transcript_protein
    1557                              cjaponica_homolog_subtype
    1558                       cjaponica_homolog_orthology_type
    1559                              cjaponica_homolog_perc_id
    1560                           cjaponica_homolog_perc_id_r1
    1561                            cjaponica_homolog_goc_score
    1562                 cjaponica_homolog_orthology_confidence
    1563                        ojavanicus_homolog_ensembl_gene
    1564                ojavanicus_homolog_associated_gene_name
    1565                     ojavanicus_homolog_ensembl_peptide
    1566                          ojavanicus_homolog_chromosome
    1567                         ojavanicus_homolog_chrom_start
    1568                           ojavanicus_homolog_chrom_end
    1569        ojavanicus_homolog_canonical_transcript_protein
    1570                             ojavanicus_homolog_subtype
    1571                      ojavanicus_homolog_orthology_type
    1572                             ojavanicus_homolog_perc_id
    1573                          ojavanicus_homolog_perc_id_r1
    1574                           ojavanicus_homolog_goc_score
    1575                ojavanicus_homolog_orthology_confidence
    1576                       shabroptila_homolog_ensembl_gene
    1577               shabroptila_homolog_associated_gene_name
    1578                    shabroptila_homolog_ensembl_peptide
    1579                         shabroptila_homolog_chromosome
    1580                        shabroptila_homolog_chrom_start
    1581                          shabroptila_homolog_chrom_end
    1582       shabroptila_homolog_canonical_transcript_protein
    1583                            shabroptila_homolog_subtype
    1584                     shabroptila_homolog_orthology_type
    1585                            shabroptila_homolog_perc_id
    1586                         shabroptila_homolog_perc_id_r1
    1587                          shabroptila_homolog_goc_score
    1588               shabroptila_homolog_orthology_confidence
    1589                            dordii_homolog_ensembl_gene
    1590                    dordii_homolog_associated_gene_name
    1591                         dordii_homolog_ensembl_peptide
    1592                              dordii_homolog_chromosome
    1593                             dordii_homolog_chrom_start
    1594                               dordii_homolog_chrom_end
    1595            dordii_homolog_canonical_transcript_protein
    1596                                 dordii_homolog_subtype
    1597                          dordii_homolog_orthology_type
    1598                                 dordii_homolog_perc_id
    1599                              dordii_homolog_perc_id_r1
    1600                               dordii_homolog_goc_score
    1601                            dordii_homolog_wga_coverage
    1602                    dordii_homolog_orthology_confidence
    1603                         pcinereus_homolog_ensembl_gene
    1604                 pcinereus_homolog_associated_gene_name
    1605                      pcinereus_homolog_ensembl_peptide
    1606                           pcinereus_homolog_chromosome
    1607                          pcinereus_homolog_chrom_start
    1608                            pcinereus_homolog_chrom_end
    1609         pcinereus_homolog_canonical_transcript_protein
    1610                              pcinereus_homolog_subtype
    1611                       pcinereus_homolog_orthology_type
    1612                              pcinereus_homolog_perc_id
    1613                           pcinereus_homolog_perc_id_r1
    1614                            pcinereus_homolog_goc_score
    1615                 pcinereus_homolog_orthology_confidence
    1616                          pmarinus_homolog_ensembl_gene
    1617                  pmarinus_homolog_associated_gene_name
    1618                       pmarinus_homolog_ensembl_peptide
    1619                            pmarinus_homolog_chromosome
    1620                           pmarinus_homolog_chrom_start
    1621                             pmarinus_homolog_chrom_end
    1622          pmarinus_homolog_canonical_transcript_protein
    1623                               pmarinus_homolog_subtype
    1624                        pmarinus_homolog_orthology_type
    1625                               pmarinus_homolog_perc_id
    1626                            pmarinus_homolog_perc_id_r1
    1627                  pmarinus_homolog_orthology_confidence
    1628                           lcrocea_homolog_ensembl_gene
    1629                   lcrocea_homolog_associated_gene_name
    1630                        lcrocea_homolog_ensembl_peptide
    1631                             lcrocea_homolog_chromosome
    1632                            lcrocea_homolog_chrom_start
    1633                              lcrocea_homolog_chrom_end
    1634           lcrocea_homolog_canonical_transcript_protein
    1635                                lcrocea_homolog_subtype
    1636                         lcrocea_homolog_orthology_type
    1637                                lcrocea_homolog_perc_id
    1638                             lcrocea_homolog_perc_id_r1
    1639                              lcrocea_homolog_goc_score
    1640                   lcrocea_homolog_orthology_confidence
    1641                      lleishanense_homolog_ensembl_gene
    1642              lleishanense_homolog_associated_gene_name
    1643                   lleishanense_homolog_ensembl_peptide
    1644                        lleishanense_homolog_chromosome
    1645                       lleishanense_homolog_chrom_start
    1646                         lleishanense_homolog_chrom_end
    1647      lleishanense_homolog_canonical_transcript_protein
    1648                           lleishanense_homolog_subtype
    1649                    lleishanense_homolog_orthology_type
    1650                           lleishanense_homolog_perc_id
    1651                        lleishanense_homolog_perc_id_r1
    1652                         lleishanense_homolog_goc_score
    1653              lleishanense_homolog_orthology_confidence
    1654                           ppardus_homolog_ensembl_gene
    1655                   ppardus_homolog_associated_gene_name
    1656                        ppardus_homolog_ensembl_peptide
    1657                             ppardus_homolog_chromosome
    1658                            ppardus_homolog_chrom_start
    1659                              ppardus_homolog_chrom_end
    1660           ppardus_homolog_canonical_transcript_protein
    1661                                ppardus_homolog_subtype
    1662                         ppardus_homolog_orthology_type
    1663                                ppardus_homolog_perc_id
    1664                             ppardus_homolog_perc_id_r1
    1665                              ppardus_homolog_goc_score
    1666                           ppardus_homolog_wga_coverage
    1667                   ppardus_homolog_orthology_confidence
    1668                          jjaculus_homolog_ensembl_gene
    1669                  jjaculus_homolog_associated_gene_name
    1670                       jjaculus_homolog_ensembl_peptide
    1671                            jjaculus_homolog_chromosome
    1672                           jjaculus_homolog_chrom_start
    1673                             jjaculus_homolog_chrom_end
    1674          jjaculus_homolog_canonical_transcript_protein
    1675                               jjaculus_homolog_subtype
    1676                        jjaculus_homolog_orthology_type
    1677                               jjaculus_homolog_perc_id
    1678                            jjaculus_homolog_perc_id_r1
    1679                             jjaculus_homolog_goc_score
    1680                  jjaculus_homolog_orthology_confidence
    1681                         etelfairi_homolog_ensembl_gene
    1682                 etelfairi_homolog_associated_gene_name
    1683                      etelfairi_homolog_ensembl_peptide
    1684                           etelfairi_homolog_chromosome
    1685                          etelfairi_homolog_chrom_start
    1686                            etelfairi_homolog_chrom_end
    1687         etelfairi_homolog_canonical_transcript_protein
    1688                              etelfairi_homolog_subtype
    1689                       etelfairi_homolog_orthology_type
    1690                              etelfairi_homolog_perc_id
    1691                           etelfairi_homolog_perc_id_r1
    1692                            etelfairi_homolog_goc_score
    1693                 etelfairi_homolog_orthology_confidence
    1694                              pleo_homolog_ensembl_gene
    1695                      pleo_homolog_associated_gene_name
    1696                           pleo_homolog_ensembl_peptide
    1697                                pleo_homolog_chromosome
    1698                               pleo_homolog_chrom_start
    1699                                 pleo_homolog_chrom_end
    1700              pleo_homolog_canonical_transcript_protein
    1701                                   pleo_homolog_subtype
    1702                            pleo_homolog_orthology_type
    1703                                   pleo_homolog_perc_id
    1704                                pleo_homolog_perc_id_r1
    1705                                 pleo_homolog_goc_score
    1706                              pleo_homolog_wga_coverage
    1707                      pleo_homolog_orthology_confidence
    1708                         clanigera_homolog_ensembl_gene
    1709                 clanigera_homolog_associated_gene_name
    1710                      clanigera_homolog_ensembl_peptide
    1711                           clanigera_homolog_chromosome
    1712                          clanigera_homolog_chrom_start
    1713                            clanigera_homolog_chrom_end
    1714         clanigera_homolog_canonical_transcript_protein
    1715                              clanigera_homolog_subtype
    1716                       clanigera_homolog_orthology_type
    1717                              clanigera_homolog_perc_id
    1718                           clanigera_homolog_perc_id_r1
    1719                            clanigera_homolog_goc_score
    1720                 clanigera_homolog_orthology_confidence
    1721                           clumpus_homolog_ensembl_gene
    1722                   clumpus_homolog_associated_gene_name
    1723                        clumpus_homolog_ensembl_peptide
    1724                             clumpus_homolog_chromosome
    1725                            clumpus_homolog_chrom_start
    1726                              clumpus_homolog_chrom_end
    1727           clumpus_homolog_canonical_transcript_protein
    1728                                clumpus_homolog_subtype
    1729                         clumpus_homolog_orthology_type
    1730                                clumpus_homolog_perc_id
    1731                             clumpus_homolog_perc_id_r1
    1732                              clumpus_homolog_goc_score
    1733                   clumpus_homolog_orthology_confidence
    1734                        nbrichardi_homolog_ensembl_gene
    1735                nbrichardi_homolog_associated_gene_name
    1736                     nbrichardi_homolog_ensembl_peptide
    1737                          nbrichardi_homolog_chromosome
    1738                         nbrichardi_homolog_chrom_start
    1739                           nbrichardi_homolog_chrom_end
    1740        nbrichardi_homolog_canonical_transcript_protein
    1741                             nbrichardi_homolog_subtype
    1742                      nbrichardi_homolog_orthology_type
    1743                             nbrichardi_homolog_perc_id
    1744                          nbrichardi_homolog_perc_id_r1
    1745                           nbrichardi_homolog_goc_score
    1746                nbrichardi_homolog_orthology_confidence
    1747                        anancymaae_homolog_ensembl_gene
    1748                anancymaae_homolog_associated_gene_name
    1749                     anancymaae_homolog_ensembl_peptide
    1750                          anancymaae_homolog_chromosome
    1751                         anancymaae_homolog_chrom_start
    1752                           anancymaae_homolog_chrom_end
    1753        anancymaae_homolog_canonical_transcript_protein
    1754                             anancymaae_homolog_subtype
    1755                      anancymaae_homolog_orthology_type
    1756                             anancymaae_homolog_perc_id
    1757                          anancymaae_homolog_perc_id_r1
    1758                           anancymaae_homolog_goc_score
    1759                anancymaae_homolog_orthology_confidence
    1760                          mmulatta_homolog_ensembl_gene
    1761                  mmulatta_homolog_associated_gene_name
    1762                       mmulatta_homolog_ensembl_peptide
    1763                            mmulatta_homolog_chromosome
    1764                           mmulatta_homolog_chrom_start
    1765                             mmulatta_homolog_chrom_end
    1766          mmulatta_homolog_canonical_transcript_protein
    1767                               mmulatta_homolog_subtype
    1768                        mmulatta_homolog_orthology_type
    1769                               mmulatta_homolog_perc_id
    1770                            mmulatta_homolog_perc_id_r1
    1771                             mmulatta_homolog_goc_score
    1772                          mmulatta_homolog_wga_coverage
    1773                  mmulatta_homolog_orthology_confidence
    1774                         nscutatus_homolog_ensembl_gene
    1775                 nscutatus_homolog_associated_gene_name
    1776                      nscutatus_homolog_ensembl_peptide
    1777                           nscutatus_homolog_chromosome
    1778                          nscutatus_homolog_chrom_start
    1779                            nscutatus_homolog_chrom_end
    1780         nscutatus_homolog_canonical_transcript_protein
    1781                              nscutatus_homolog_subtype
    1782                       nscutatus_homolog_orthology_type
    1783                              nscutatus_homolog_perc_id
    1784                           nscutatus_homolog_perc_id_r1
    1785                            nscutatus_homolog_goc_score
    1786                 nscutatus_homolog_orthology_confidence
    1787                         pnyererei_homolog_ensembl_gene
    1788                 pnyererei_homolog_associated_gene_name
    1789                      pnyererei_homolog_ensembl_peptide
    1790                           pnyererei_homolog_chromosome
    1791                          pnyererei_homolog_chrom_start
    1792                            pnyererei_homolog_chrom_end
    1793         pnyererei_homolog_canonical_transcript_protein
    1794                              pnyererei_homolog_subtype
    1795                       pnyererei_homolog_orthology_type
    1796                              pnyererei_homolog_perc_id
    1797                           pnyererei_homolog_perc_id_r1
    1798                            pnyererei_homolog_goc_score
    1799                 pnyererei_homolog_orthology_confidence
    1800                       kmarmoratus_homolog_ensembl_gene
    1801               kmarmoratus_homolog_associated_gene_name
    1802                    kmarmoratus_homolog_ensembl_peptide
    1803                         kmarmoratus_homolog_chromosome
    1804                        kmarmoratus_homolog_chrom_start
    1805                          kmarmoratus_homolog_chrom_end
    1806       kmarmoratus_homolog_canonical_transcript_protein
    1807                            kmarmoratus_homolog_subtype
    1808                     kmarmoratus_homolog_orthology_type
    1809                            kmarmoratus_homolog_perc_id
    1810                         kmarmoratus_homolog_perc_id_r1
    1811                          kmarmoratus_homolog_goc_score
    1812               kmarmoratus_homolog_orthology_confidence
    1813                           gfortis_homolog_ensembl_gene
    1814                   gfortis_homolog_associated_gene_name
    1815                        gfortis_homolog_ensembl_peptide
    1816                             gfortis_homolog_chromosome
    1817                            gfortis_homolog_chrom_start
    1818                              gfortis_homolog_chrom_end
    1819           gfortis_homolog_canonical_transcript_protein
    1820                                gfortis_homolog_subtype
    1821                         gfortis_homolog_orthology_type
    1822                                gfortis_homolog_perc_id
    1823                             gfortis_homolog_perc_id_r1
    1824                              gfortis_homolog_goc_score
    1825                   gfortis_homolog_orthology_confidence
    1826                         pvampyrus_homolog_ensembl_gene
    1827                 pvampyrus_homolog_associated_gene_name
    1828                      pvampyrus_homolog_ensembl_peptide
    1829                           pvampyrus_homolog_chromosome
    1830                          pvampyrus_homolog_chrom_start
    1831                            pvampyrus_homolog_chrom_end
    1832         pvampyrus_homolog_canonical_transcript_protein
    1833                              pvampyrus_homolog_subtype
    1834                       pvampyrus_homolog_orthology_type
    1835                              pvampyrus_homolog_perc_id
    1836                           pvampyrus_homolog_perc_id_r1
    1837                            pvampyrus_homolog_goc_score
    1838                 pvampyrus_homolog_orthology_confidence
    1839                        amexicanus_homolog_ensembl_gene
    1840                amexicanus_homolog_associated_gene_name
    1841                     amexicanus_homolog_ensembl_peptide
    1842                          amexicanus_homolog_chromosome
    1843                         amexicanus_homolog_chrom_start
    1844                           amexicanus_homolog_chrom_end
    1845        amexicanus_homolog_canonical_transcript_protein
    1846                             amexicanus_homolog_subtype
    1847                      amexicanus_homolog_orthology_type
    1848                             amexicanus_homolog_perc_id
    1849                          amexicanus_homolog_perc_id_r1
    1850                           amexicanus_homolog_goc_score
    1851                amexicanus_homolog_orthology_confidence
    1852                        mlucifugus_homolog_ensembl_gene
    1853                mlucifugus_homolog_associated_gene_name
    1854                     mlucifugus_homolog_ensembl_peptide
    1855                          mlucifugus_homolog_chromosome
    1856                         mlucifugus_homolog_chrom_start
    1857                           mlucifugus_homolog_chrom_end
    1858        mlucifugus_homolog_canonical_transcript_protein
    1859                             mlucifugus_homolog_subtype
    1860                      mlucifugus_homolog_orthology_type
    1861                             mlucifugus_homolog_perc_id
    1862                          mlucifugus_homolog_perc_id_r1
    1863                           mlucifugus_homolog_goc_score
    1864                mlucifugus_homolog_orthology_confidence
    1865                      acitrinellus_homolog_ensembl_gene
    1866              acitrinellus_homolog_associated_gene_name
    1867                   acitrinellus_homolog_ensembl_peptide
    1868                        acitrinellus_homolog_chromosome
    1869                       acitrinellus_homolog_chrom_start
    1870                         acitrinellus_homolog_chrom_end
    1871      acitrinellus_homolog_canonical_transcript_protein
    1872                           acitrinellus_homolog_subtype
    1873                    acitrinellus_homolog_orthology_type
    1874                           acitrinellus_homolog_perc_id
    1875                        acitrinellus_homolog_perc_id_r1
    1876                         acitrinellus_homolog_goc_score
    1877              acitrinellus_homolog_orthology_confidence
    1878                         mmusculus_homolog_ensembl_gene
    1879                 mmusculus_homolog_associated_gene_name
    1880                      mmusculus_homolog_ensembl_peptide
    1881                           mmusculus_homolog_chromosome
    1882                          mmusculus_homolog_chrom_start
    1883                            mmusculus_homolog_chrom_end
    1884         mmusculus_homolog_canonical_transcript_protein
    1885                              mmusculus_homolog_subtype
    1886                       mmusculus_homolog_orthology_type
    1887                              mmusculus_homolog_perc_id
    1888                           mmusculus_homolog_perc_id_r1
    1889                            mmusculus_homolog_goc_score
    1890                         mmusculus_homolog_wga_coverage
    1891                 mmusculus_homolog_orthology_confidence
    1892                          mmurinus_homolog_ensembl_gene
    1893                  mmurinus_homolog_associated_gene_name
    1894                       mmurinus_homolog_ensembl_peptide
    1895                            mmurinus_homolog_chromosome
    1896                           mmurinus_homolog_chrom_start
    1897                             mmurinus_homolog_chrom_end
    1898          mmurinus_homolog_canonical_transcript_protein
    1899                               mmurinus_homolog_subtype
    1900                        mmurinus_homolog_orthology_type
    1901                               mmurinus_homolog_perc_id
    1902                            mmurinus_homolog_perc_id_r1
    1903                             mmurinus_homolog_goc_score
    1904                          mmurinus_homolog_wga_coverage
    1905                  mmurinus_homolog_orthology_confidence
    1906                     fheteroclitus_homolog_ensembl_gene
    1907             fheteroclitus_homolog_associated_gene_name
    1908                  fheteroclitus_homolog_ensembl_peptide
    1909                       fheteroclitus_homolog_chromosome
    1910                      fheteroclitus_homolog_chrom_start
    1911                        fheteroclitus_homolog_chrom_end
    1912     fheteroclitus_homolog_canonical_transcript_protein
    1913                          fheteroclitus_homolog_subtype
    1914                   fheteroclitus_homolog_orthology_type
    1915                          fheteroclitus_homolog_perc_id
    1916                       fheteroclitus_homolog_perc_id_r1
    1917                        fheteroclitus_homolog_goc_score
    1918             fheteroclitus_homolog_orthology_confidence
    1919                          hgfemale_homolog_ensembl_gene
    1920                  hgfemale_homolog_associated_gene_name
    1921                       hgfemale_homolog_ensembl_peptide
    1922                            hgfemale_homolog_chromosome
    1923                           hgfemale_homolog_chrom_start
    1924                             hgfemale_homolog_chrom_end
    1925          hgfemale_homolog_canonical_transcript_protein
    1926                               hgfemale_homolog_subtype
    1927                        hgfemale_homolog_orthology_type
    1928                               hgfemale_homolog_perc_id
    1929                            hgfemale_homolog_perc_id_r1
    1930                             hgfemale_homolog_goc_score
    1931                  hgfemale_homolog_orthology_confidence
    1932                        mmonoceros_homolog_ensembl_gene
    1933                mmonoceros_homolog_associated_gene_name
    1934                     mmonoceros_homolog_ensembl_peptide
    1935                          mmonoceros_homolog_chromosome
    1936                         mmonoceros_homolog_chrom_start
    1937                           mmonoceros_homolog_chrom_end
    1938        mmonoceros_homolog_canonical_transcript_protein
    1939                             mmonoceros_homolog_subtype
    1940                      mmonoceros_homolog_orthology_type
    1941                             mmonoceros_homolog_perc_id
    1942                          mmonoceros_homolog_perc_id_r1
    1943                           mmonoceros_homolog_goc_score
    1944                        mmonoceros_homolog_wga_coverage
    1945                mmonoceros_homolog_orthology_confidence
    1946                        oniloticus_homolog_ensembl_gene
    1947                oniloticus_homolog_associated_gene_name
    1948                     oniloticus_homolog_ensembl_peptide
    1949                          oniloticus_homolog_chromosome
    1950                         oniloticus_homolog_chrom_start
    1951                           oniloticus_homolog_chrom_end
    1952        oniloticus_homolog_canonical_transcript_protein
    1953                             oniloticus_homolog_subtype
    1954                      oniloticus_homolog_orthology_type
    1955                             oniloticus_homolog_perc_id
    1956                          oniloticus_homolog_perc_id_r1
    1957                           oniloticus_homolog_goc_score
    1958                oniloticus_homolog_orthology_confidence
    1959                         pmbairdii_homolog_ensembl_gene
    1960                 pmbairdii_homolog_associated_gene_name
    1961                      pmbairdii_homolog_ensembl_peptide
    1962                           pmbairdii_homolog_chromosome
    1963                          pmbairdii_homolog_chrom_start
    1964                            pmbairdii_homolog_chrom_end
    1965         pmbairdii_homolog_canonical_transcript_protein
    1966                              pmbairdii_homolog_subtype
    1967                       pmbairdii_homolog_orthology_type
    1968                              pmbairdii_homolog_perc_id
    1969                           pmbairdii_homolog_perc_id_r1
    1970                            pmbairdii_homolog_goc_score
    1971                         pmbairdii_homolog_wga_coverage
    1972                 pmbairdii_homolog_orthology_confidence
    1973                           elucius_homolog_ensembl_gene
    1974                   elucius_homolog_associated_gene_name
    1975                        elucius_homolog_ensembl_peptide
    1976                             elucius_homolog_chromosome
    1977                            elucius_homolog_chrom_start
    1978                              elucius_homolog_chrom_end
    1979           elucius_homolog_canonical_transcript_protein
    1980                                elucius_homolog_subtype
    1981                         elucius_homolog_orthology_type
    1982                                elucius_homolog_perc_id
    1983                             elucius_homolog_perc_id_r1
    1984                              elucius_homolog_goc_score
    1985                   elucius_homolog_orthology_confidence
    1986                           panubis_homolog_ensembl_gene
    1987                   panubis_homolog_associated_gene_name
    1988                        panubis_homolog_ensembl_peptide
    1989                             panubis_homolog_chromosome
    1990                            panubis_homolog_chrom_start
    1991                              panubis_homolog_chrom_end
    1992           panubis_homolog_canonical_transcript_protein
    1993                                panubis_homolog_subtype
    1994                         panubis_homolog_orthology_type
    1995                                panubis_homolog_perc_id
    1996                             panubis_homolog_perc_id_r1
    1997                              panubis_homolog_goc_score
    1998                   panubis_homolog_orthology_confidence
    1999                        mdomestica_homolog_ensembl_gene
    2000                mdomestica_homolog_associated_gene_name
    2001                     mdomestica_homolog_ensembl_peptide
    2002                          mdomestica_homolog_chromosome
    2003                         mdomestica_homolog_chrom_start
    2004                           mdomestica_homolog_chrom_end
    2005        mdomestica_homolog_canonical_transcript_protein
    2006                             mdomestica_homolog_subtype
    2007                      mdomestica_homolog_orthology_type
    2008                             mdomestica_homolog_perc_id
    2009                          mdomestica_homolog_perc_id_r1
    2010                           mdomestica_homolog_goc_score
    2011                mdomestica_homolog_orthology_confidence
    2012                          apercula_homolog_ensembl_gene
    2013                  apercula_homolog_associated_gene_name
    2014                       apercula_homolog_ensembl_peptide
    2015                            apercula_homolog_chromosome
    2016                           apercula_homolog_chrom_start
    2017                             apercula_homolog_chrom_end
    2018          apercula_homolog_canonical_transcript_protein
    2019                               apercula_homolog_subtype
    2020                        apercula_homolog_orthology_type
    2021                               apercula_homolog_perc_id
    2022                            apercula_homolog_perc_id_r1
    2023                             apercula_homolog_goc_score
    2024                  apercula_homolog_orthology_confidence
    2025                          cpbellii_homolog_ensembl_gene
    2026                  cpbellii_homolog_associated_gene_name
    2027                       cpbellii_homolog_ensembl_peptide
    2028                            cpbellii_homolog_chromosome
    2029                           cpbellii_homolog_chrom_start
    2030                             cpbellii_homolog_chrom_end
    2031          cpbellii_homolog_canonical_transcript_protein
    2032                               cpbellii_homolog_subtype
    2033                        cpbellii_homolog_orthology_type
    2034                               cpbellii_homolog_perc_id
    2035                            cpbellii_homolog_perc_id_r1
    2036                             cpbellii_homolog_goc_score
    2037                  cpbellii_homolog_orthology_confidence
    2038                       pkingsleyae_homolog_ensembl_gene
    2039               pkingsleyae_homolog_associated_gene_name
    2040                    pkingsleyae_homolog_ensembl_peptide
    2041                         pkingsleyae_homolog_chromosome
    2042                        pkingsleyae_homolog_chrom_start
    2043                          pkingsleyae_homolog_chrom_end
    2044       pkingsleyae_homolog_canonical_transcript_protein
    2045                            pkingsleyae_homolog_subtype
    2046                     pkingsleyae_homolog_orthology_type
    2047                            pkingsleyae_homolog_perc_id
    2048                         pkingsleyae_homolog_perc_id_r1
    2049                          pkingsleyae_homolog_goc_score
    2050               pkingsleyae_homolog_orthology_confidence
    2051                           ssbamei_homolog_ensembl_gene
    2052                   ssbamei_homolog_associated_gene_name
    2053                        ssbamei_homolog_ensembl_peptide
    2054                             ssbamei_homolog_chromosome
    2055                            ssbamei_homolog_chrom_start
    2056                              ssbamei_homolog_chrom_end
    2057           ssbamei_homolog_canonical_transcript_protein
    2058                                ssbamei_homolog_subtype
    2059                         ssbamei_homolog_orthology_type
    2060                                ssbamei_homolog_perc_id
    2061                             ssbamei_homolog_perc_id_r1
    2062                              ssbamei_homolog_goc_score
    2063                           ssbamei_homolog_wga_coverage
    2064                   ssbamei_homolog_orthology_confidence
    2065                       ssberkshire_homolog_ensembl_gene
    2066               ssberkshire_homolog_associated_gene_name
    2067                    ssberkshire_homolog_ensembl_peptide
    2068                         ssberkshire_homolog_chromosome
    2069                        ssberkshire_homolog_chrom_start
    2070                          ssberkshire_homolog_chrom_end
    2071       ssberkshire_homolog_canonical_transcript_protein
    2072                            ssberkshire_homolog_subtype
    2073                     ssberkshire_homolog_orthology_type
    2074                            ssberkshire_homolog_perc_id
    2075                         ssberkshire_homolog_perc_id_r1
    2076                          ssberkshire_homolog_goc_score
    2077                       ssberkshire_homolog_wga_coverage
    2078               ssberkshire_homolog_orthology_confidence
    2079                       sshampshire_homolog_ensembl_gene
    2080               sshampshire_homolog_associated_gene_name
    2081                    sshampshire_homolog_ensembl_peptide
    2082                         sshampshire_homolog_chromosome
    2083                        sshampshire_homolog_chrom_start
    2084                          sshampshire_homolog_chrom_end
    2085       sshampshire_homolog_canonical_transcript_protein
    2086                            sshampshire_homolog_subtype
    2087                     sshampshire_homolog_orthology_type
    2088                            sshampshire_homolog_perc_id
    2089                         sshampshire_homolog_perc_id_r1
    2090                          sshampshire_homolog_goc_score
    2091                       sshampshire_homolog_wga_coverage
    2092               sshampshire_homolog_orthology_confidence
    2093                          ssjinhua_homolog_ensembl_gene
    2094                  ssjinhua_homolog_associated_gene_name
    2095                       ssjinhua_homolog_ensembl_peptide
    2096                            ssjinhua_homolog_chromosome
    2097                           ssjinhua_homolog_chrom_start
    2098                             ssjinhua_homolog_chrom_end
    2099          ssjinhua_homolog_canonical_transcript_protein
    2100                               ssjinhua_homolog_subtype
    2101                        ssjinhua_homolog_orthology_type
    2102                               ssjinhua_homolog_perc_id
    2103                            ssjinhua_homolog_perc_id_r1
    2104                             ssjinhua_homolog_goc_score
    2105                          ssjinhua_homolog_wga_coverage
    2106                  ssjinhua_homolog_orthology_confidence
    2107                        sslandrace_homolog_ensembl_gene
    2108                sslandrace_homolog_associated_gene_name
    2109                     sslandrace_homolog_ensembl_peptide
    2110                          sslandrace_homolog_chromosome
    2111                         sslandrace_homolog_chrom_start
    2112                           sslandrace_homolog_chrom_end
    2113        sslandrace_homolog_canonical_transcript_protein
    2114                             sslandrace_homolog_subtype
    2115                      sslandrace_homolog_orthology_type
    2116                             sslandrace_homolog_perc_id
    2117                          sslandrace_homolog_perc_id_r1
    2118                           sslandrace_homolog_goc_score
    2119                        sslandrace_homolog_wga_coverage
    2120                sslandrace_homolog_orthology_confidence
    2121                      sslargewhite_homolog_ensembl_gene
    2122              sslargewhite_homolog_associated_gene_name
    2123                   sslargewhite_homolog_ensembl_peptide
    2124                        sslargewhite_homolog_chromosome
    2125                       sslargewhite_homolog_chrom_start
    2126                         sslargewhite_homolog_chrom_end
    2127      sslargewhite_homolog_canonical_transcript_protein
    2128                           sslargewhite_homolog_subtype
    2129                    sslargewhite_homolog_orthology_type
    2130                           sslargewhite_homolog_perc_id
    2131                        sslargewhite_homolog_perc_id_r1
    2132                         sslargewhite_homolog_goc_score
    2133                      sslargewhite_homolog_wga_coverage
    2134              sslargewhite_homolog_orthology_confidence
    2135                         ssmeishan_homolog_ensembl_gene
    2136                 ssmeishan_homolog_associated_gene_name
    2137                      ssmeishan_homolog_ensembl_peptide
    2138                           ssmeishan_homolog_chromosome
    2139                          ssmeishan_homolog_chrom_start
    2140                            ssmeishan_homolog_chrom_end
    2141         ssmeishan_homolog_canonical_transcript_protein
    2142                              ssmeishan_homolog_subtype
    2143                       ssmeishan_homolog_orthology_type
    2144                              ssmeishan_homolog_perc_id
    2145                           ssmeishan_homolog_perc_id_r1
    2146                            ssmeishan_homolog_goc_score
    2147                         ssmeishan_homolog_wga_coverage
    2148                 ssmeishan_homolog_orthology_confidence
    2149                        sspietrain_homolog_ensembl_gene
    2150                sspietrain_homolog_associated_gene_name
    2151                     sspietrain_homolog_ensembl_peptide
    2152                          sspietrain_homolog_chromosome
    2153                         sspietrain_homolog_chrom_start
    2154                           sspietrain_homolog_chrom_end
    2155        sspietrain_homolog_canonical_transcript_protein
    2156                             sspietrain_homolog_subtype
    2157                      sspietrain_homolog_orthology_type
    2158                             sspietrain_homolog_perc_id
    2159                          sspietrain_homolog_perc_id_r1
    2160                           sspietrain_homolog_goc_score
    2161                        sspietrain_homolog_wga_coverage
    2162                sspietrain_homolog_orthology_confidence
    2163                       ssrongchang_homolog_ensembl_gene
    2164               ssrongchang_homolog_associated_gene_name
    2165                    ssrongchang_homolog_ensembl_peptide
    2166                         ssrongchang_homolog_chromosome
    2167                        ssrongchang_homolog_chrom_start
    2168                          ssrongchang_homolog_chrom_end
    2169       ssrongchang_homolog_canonical_transcript_protein
    2170                            ssrongchang_homolog_subtype
    2171                     ssrongchang_homolog_orthology_type
    2172                            ssrongchang_homolog_perc_id
    2173                         ssrongchang_homolog_perc_id_r1
    2174                          ssrongchang_homolog_goc_score
    2175                       ssrongchang_homolog_wga_coverage
    2176               ssrongchang_homolog_orthology_confidence
    2177                         sstibetan_homolog_ensembl_gene
    2178                 sstibetan_homolog_associated_gene_name
    2179                      sstibetan_homolog_ensembl_peptide
    2180                           sstibetan_homolog_chromosome
    2181                          sstibetan_homolog_chrom_start
    2182                            sstibetan_homolog_chrom_end
    2183         sstibetan_homolog_canonical_transcript_protein
    2184                              sstibetan_homolog_subtype
    2185                       sstibetan_homolog_orthology_type
    2186                              sstibetan_homolog_perc_id
    2187                           sstibetan_homolog_perc_id_r1
    2188                            sstibetan_homolog_goc_score
    2189                         sstibetan_homolog_wga_coverage
    2190                 sstibetan_homolog_orthology_confidence
    2191                       sswuzhishan_homolog_ensembl_gene
    2192               sswuzhishan_homolog_associated_gene_name
    2193                    sswuzhishan_homolog_ensembl_peptide
    2194                         sswuzhishan_homolog_chromosome
    2195                        sswuzhishan_homolog_chrom_start
    2196                          sswuzhishan_homolog_chrom_end
    2197       sswuzhishan_homolog_canonical_transcript_protein
    2198                            sswuzhishan_homolog_subtype
    2199                     sswuzhishan_homolog_orthology_type
    2200                            sswuzhishan_homolog_perc_id
    2201                         sswuzhishan_homolog_perc_id_r1
    2202                          sswuzhishan_homolog_goc_score
    2203                       sswuzhishan_homolog_wga_coverage
    2204               sswuzhishan_homolog_orthology_confidence
    2205                          ssusmarc_homolog_ensembl_gene
    2206                  ssusmarc_homolog_associated_gene_name
    2207                       ssusmarc_homolog_ensembl_peptide
    2208                            ssusmarc_homolog_chromosome
    2209                           ssusmarc_homolog_chrom_start
    2210                             ssusmarc_homolog_chrom_end
    2211          ssusmarc_homolog_canonical_transcript_protein
    2212                               ssusmarc_homolog_subtype
    2213                        ssusmarc_homolog_orthology_type
    2214                               ssusmarc_homolog_perc_id
    2215                            ssusmarc_homolog_perc_id_r1
    2216                             ssusmarc_homolog_goc_score
    2217                          ssusmarc_homolog_wga_coverage
    2218                  ssusmarc_homolog_orthology_confidence
    2219                       mnemestrina_homolog_ensembl_gene
    2220               mnemestrina_homolog_associated_gene_name
    2221                    mnemestrina_homolog_ensembl_peptide
    2222                         mnemestrina_homolog_chromosome
    2223                        mnemestrina_homolog_chrom_start
    2224                          mnemestrina_homolog_chrom_end
    2225       mnemestrina_homolog_canonical_transcript_protein
    2226                            mnemestrina_homolog_subtype
    2227                     mnemestrina_homolog_orthology_type
    2228                            mnemestrina_homolog_perc_id
    2229                         mnemestrina_homolog_perc_id_r1
    2230                          mnemestrina_homolog_goc_score
    2231               mnemestrina_homolog_orthology_confidence
    2232                         oprinceps_homolog_ensembl_gene
    2233                 oprinceps_homolog_associated_gene_name
    2234                      oprinceps_homolog_ensembl_peptide
    2235                           oprinceps_homolog_chromosome
    2236                          oprinceps_homolog_chrom_start
    2237                            oprinceps_homolog_chrom_end
    2238         oprinceps_homolog_canonical_transcript_protein
    2239                              oprinceps_homolog_subtype
    2240                       oprinceps_homolog_orthology_type
    2241                              oprinceps_homolog_perc_id
    2242                           oprinceps_homolog_perc_id_r1
    2243                            oprinceps_homolog_goc_score
    2244                 oprinceps_homolog_orthology_confidence
    2245                       slucioperca_homolog_ensembl_gene
    2246               slucioperca_homolog_associated_gene_name
    2247                    slucioperca_homolog_ensembl_peptide
    2248                         slucioperca_homolog_chromosome
    2249                        slucioperca_homolog_chrom_start
    2250                          slucioperca_homolog_chrom_end
    2251       slucioperca_homolog_canonical_transcript_protein
    2252                            slucioperca_homolog_subtype
    2253                     slucioperca_homolog_orthology_type
    2254                            slucioperca_homolog_perc_id
    2255                         slucioperca_homolog_perc_id_r1
    2256                          slucioperca_homolog_goc_score
    2257               slucioperca_homolog_orthology_confidence
    2258                          mmurdjan_homolog_ensembl_gene
    2259                  mmurdjan_homolog_associated_gene_name
    2260                       mmurdjan_homolog_ensembl_peptide
    2261                            mmurdjan_homolog_chromosome
    2262                           mmurdjan_homolog_chrom_start
    2263                             mmurdjan_homolog_chrom_end
    2264          mmurdjan_homolog_canonical_transcript_protein
    2265                               mmurdjan_homolog_subtype
    2266                        mmurdjan_homolog_orthology_type
    2267                               mmurdjan_homolog_perc_id
    2268                            mmurdjan_homolog_perc_id_r1
    2269                             mmurdjan_homolog_goc_score
    2270                  mmurdjan_homolog_orthology_confidence
    2271                   abrachyrhynchus_homolog_ensembl_gene
    2272           abrachyrhynchus_homolog_associated_gene_name
    2273                abrachyrhynchus_homolog_ensembl_peptide
    2274                     abrachyrhynchus_homolog_chromosome
    2275                    abrachyrhynchus_homolog_chrom_start
    2276                      abrachyrhynchus_homolog_chrom_end
    2277   abrachyrhynchus_homolog_canonical_transcript_protein
    2278                        abrachyrhynchus_homolog_subtype
    2279                 abrachyrhynchus_homolog_orthology_type
    2280                        abrachyrhynchus_homolog_perc_id
    2281                     abrachyrhynchus_homolog_perc_id_r1
    2282                      abrachyrhynchus_homolog_goc_score
    2283           abrachyrhynchus_homolog_orthology_confidence
    2284                        xmaculatus_homolog_ensembl_gene
    2285                xmaculatus_homolog_associated_gene_name
    2286                     xmaculatus_homolog_ensembl_peptide
    2287                          xmaculatus_homolog_chromosome
    2288                         xmaculatus_homolog_chrom_start
    2289                           xmaculatus_homolog_chrom_end
    2290        xmaculatus_homolog_canonical_transcript_protein
    2291                             xmaculatus_homolog_subtype
    2292                      xmaculatus_homolog_orthology_type
    2293                             xmaculatus_homolog_perc_id
    2294                          xmaculatus_homolog_perc_id_r1
    2295                           xmaculatus_homolog_goc_score
    2296                xmaculatus_homolog_orthology_confidence
    2297                         oanatinus_homolog_ensembl_gene
    2298                 oanatinus_homolog_associated_gene_name
    2299                      oanatinus_homolog_ensembl_peptide
    2300                           oanatinus_homolog_chromosome
    2301                          oanatinus_homolog_chrom_start
    2302                            oanatinus_homolog_chrom_end
    2303         oanatinus_homolog_canonical_transcript_protein
    2304                              oanatinus_homolog_subtype
    2305                       oanatinus_homolog_orthology_type
    2306                              oanatinus_homolog_perc_id
    2307                           oanatinus_homolog_perc_id_r1
    2308                            oanatinus_homolog_goc_score
    2309                 oanatinus_homolog_orthology_confidence
    2310                        umaritimus_homolog_ensembl_gene
    2311                umaritimus_homolog_associated_gene_name
    2312                     umaritimus_homolog_ensembl_peptide
    2313                          umaritimus_homolog_chromosome
    2314                         umaritimus_homolog_chrom_start
    2315                           umaritimus_homolog_chrom_end
    2316        umaritimus_homolog_canonical_transcript_protein
    2317                             umaritimus_homolog_subtype
    2318                      umaritimus_homolog_orthology_type
    2319                             umaritimus_homolog_perc_id
    2320                          umaritimus_homolog_perc_id_r1
    2321                           umaritimus_homolog_goc_score
    2322                umaritimus_homolog_orthology_confidence
    2323                      mochrogaster_homolog_ensembl_gene
    2324              mochrogaster_homolog_associated_gene_name
    2325                   mochrogaster_homolog_ensembl_peptide
    2326                        mochrogaster_homolog_chromosome
    2327                       mochrogaster_homolog_chrom_start
    2328                         mochrogaster_homolog_chrom_end
    2329      mochrogaster_homolog_canonical_transcript_protein
    2330                           mochrogaster_homolog_subtype
    2331                    mochrogaster_homolog_orthology_type
    2332                           mochrogaster_homolog_perc_id
    2333                        mochrogaster_homolog_perc_id_r1
    2334                         mochrogaster_homolog_goc_score
    2335                      mochrogaster_homolog_wga_coverage
    2336              mochrogaster_homolog_orthology_confidence
    2337                        ocuniculus_homolog_ensembl_gene
    2338                ocuniculus_homolog_associated_gene_name
    2339                     ocuniculus_homolog_ensembl_peptide
    2340                          ocuniculus_homolog_chromosome
    2341                         ocuniculus_homolog_chrom_start
    2342                           ocuniculus_homolog_chrom_end
    2343        ocuniculus_homolog_canonical_transcript_protein
    2344                             ocuniculus_homolog_subtype
    2345                      ocuniculus_homolog_orthology_type
    2346                             ocuniculus_homolog_perc_id
    2347                          ocuniculus_homolog_perc_id_r1
    2348                           ocuniculus_homolog_goc_score
    2349                        ocuniculus_homolog_wga_coverage
    2350                ocuniculus_homolog_orthology_confidence
    2351                           omykiss_homolog_ensembl_gene
    2352                   omykiss_homolog_associated_gene_name
    2353                        omykiss_homolog_ensembl_peptide
    2354                             omykiss_homolog_chromosome
    2355                            omykiss_homolog_chrom_start
    2356                              omykiss_homolog_chrom_end
    2357           omykiss_homolog_canonical_transcript_protein
    2358                                omykiss_homolog_subtype
    2359                         omykiss_homolog_orthology_type
    2360                                omykiss_homolog_perc_id
    2361                             omykiss_homolog_perc_id_r1
    2362                              omykiss_homolog_goc_score
    2363                   omykiss_homolog_orthology_confidence
    2364                       rnorvegicus_homolog_ensembl_gene
    2365               rnorvegicus_homolog_associated_gene_name
    2366                    rnorvegicus_homolog_ensembl_peptide
    2367                         rnorvegicus_homolog_chromosome
    2368                        rnorvegicus_homolog_chrom_start
    2369                          rnorvegicus_homolog_chrom_end
    2370       rnorvegicus_homolog_canonical_transcript_protein
    2371                            rnorvegicus_homolog_subtype
    2372                     rnorvegicus_homolog_orthology_type
    2373                            rnorvegicus_homolog_perc_id
    2374                         rnorvegicus_homolog_perc_id_r1
    2375                          rnorvegicus_homolog_goc_score
    2376                       rnorvegicus_homolog_wga_coverage
    2377               rnorvegicus_homolog_orthology_confidence
    2378                           vvulpes_homolog_ensembl_gene
    2379                   vvulpes_homolog_associated_gene_name
    2380                        vvulpes_homolog_ensembl_peptide
    2381                             vvulpes_homolog_chromosome
    2382                            vvulpes_homolog_chrom_start
    2383                              vvulpes_homolog_chrom_end
    2384           vvulpes_homolog_canonical_transcript_protein
    2385                                vvulpes_homolog_subtype
    2386                         vvulpes_homolog_orthology_type
    2387                                vvulpes_homolog_perc_id
    2388                             vvulpes_homolog_perc_id_r1
    2389                              vvulpes_homolog_goc_score
    2390                           vvulpes_homolog_wga_coverage
    2391                   vvulpes_homolog_orthology_confidence
    2392                        pnattereri_homolog_ensembl_gene
    2393                pnattereri_homolog_associated_gene_name
    2394                     pnattereri_homolog_ensembl_peptide
    2395                          pnattereri_homolog_chromosome
    2396                         pnattereri_homolog_chrom_start
    2397                           pnattereri_homolog_chrom_end
    2398        pnattereri_homolog_canonical_transcript_protein
    2399                             pnattereri_homolog_subtype
    2400                      pnattereri_homolog_orthology_type
    2401                             pnattereri_homolog_perc_id
    2402                          pnattereri_homolog_perc_id_r1
    2403                           pnattereri_homolog_goc_score
    2404                pnattereri_homolog_orthology_confidence
    2405                      ecalabaricus_homolog_ensembl_gene
    2406              ecalabaricus_homolog_associated_gene_name
    2407                   ecalabaricus_homolog_ensembl_peptide
    2408                        ecalabaricus_homolog_chromosome
    2409                       ecalabaricus_homolog_chrom_start
    2410                         ecalabaricus_homolog_chrom_end
    2411      ecalabaricus_homolog_canonical_transcript_protein
    2412                           ecalabaricus_homolog_subtype
    2413                    ecalabaricus_homolog_orthology_type
    2414                           ecalabaricus_homolog_perc_id
    2415                        ecalabaricus_homolog_perc_id_r1
    2416                         ecalabaricus_homolog_goc_score
    2417              ecalabaricus_homolog_orthology_confidence
    2418                           mcaroli_homolog_ensembl_gene
    2419                   mcaroli_homolog_associated_gene_name
    2420                        mcaroli_homolog_ensembl_peptide
    2421                             mcaroli_homolog_chromosome
    2422                            mcaroli_homolog_chrom_start
    2423                              mcaroli_homolog_chrom_end
    2424           mcaroli_homolog_canonical_transcript_protein
    2425                                mcaroli_homolog_subtype
    2426                         mcaroli_homolog_orthology_type
    2427                                mcaroli_homolog_perc_id
    2428                             mcaroli_homolog_perc_id_r1
    2429                              mcaroli_homolog_goc_score
    2430                           mcaroli_homolog_wga_coverage
    2431                   mcaroli_homolog_orthology_confidence
    2432                       scerevisiae_homolog_ensembl_gene
    2433               scerevisiae_homolog_associated_gene_name
    2434                    scerevisiae_homolog_ensembl_peptide
    2435                         scerevisiae_homolog_chromosome
    2436                        scerevisiae_homolog_chrom_start
    2437                          scerevisiae_homolog_chrom_end
    2438       scerevisiae_homolog_canonical_transcript_protein
    2439                            scerevisiae_homolog_subtype
    2440                     scerevisiae_homolog_orthology_type
    2441                            scerevisiae_homolog_perc_id
    2442                         scerevisiae_homolog_perc_id_r1
    2443               scerevisiae_homolog_orthology_confidence
    2444                        platipinna_homolog_ensembl_gene
    2445                platipinna_homolog_associated_gene_name
    2446                     platipinna_homolog_ensembl_peptide
    2447                          platipinna_homolog_chromosome
    2448                         platipinna_homolog_chrom_start
    2449                           platipinna_homolog_chrom_end
    2450        platipinna_homolog_canonical_transcript_protein
    2451                             platipinna_homolog_subtype
    2452                      platipinna_homolog_orthology_type
    2453                             platipinna_homolog_perc_id
    2454                          platipinna_homolog_perc_id_r1
    2455                           platipinna_homolog_goc_score
    2456                platipinna_homolog_orthology_confidence
    2457                     oarambouillet_homolog_ensembl_gene
    2458             oarambouillet_homolog_associated_gene_name
    2459                  oarambouillet_homolog_ensembl_peptide
    2460                       oarambouillet_homolog_chromosome
    2461                      oarambouillet_homolog_chrom_start
    2462                        oarambouillet_homolog_chrom_end
    2463     oarambouillet_homolog_canonical_transcript_protein
    2464                          oarambouillet_homolog_subtype
    2465                   oarambouillet_homolog_orthology_type
    2466                          oarambouillet_homolog_perc_id
    2467                       oarambouillet_homolog_perc_id_r1
    2468                        oarambouillet_homolog_goc_score
    2469                     oarambouillet_homolog_wga_coverage
    2470             oarambouillet_homolog_orthology_confidence
    2471                       cvariegatus_homolog_ensembl_gene
    2472               cvariegatus_homolog_associated_gene_name
    2473                    cvariegatus_homolog_ensembl_peptide
    2474                         cvariegatus_homolog_chromosome
    2475                        cvariegatus_homolog_chrom_start
    2476                          cvariegatus_homolog_chrom_end
    2477       cvariegatus_homolog_canonical_transcript_protein
    2478                            cvariegatus_homolog_subtype
    2479                     cvariegatus_homolog_orthology_type
    2480                            cvariegatus_homolog_perc_id
    2481                         cvariegatus_homolog_perc_id_r1
    2482                          cvariegatus_homolog_goc_score
    2483               cvariegatus_homolog_orthology_confidence
    2484                          saraneus_homolog_ensembl_gene
    2485                  saraneus_homolog_associated_gene_name
    2486                       saraneus_homolog_ensembl_peptide
    2487                            saraneus_homolog_chromosome
    2488                           saraneus_homolog_chrom_start
    2489                             saraneus_homolog_chrom_end
    2490          saraneus_homolog_canonical_transcript_protein
    2491                               saraneus_homolog_subtype
    2492                        saraneus_homolog_orthology_type
    2493                               saraneus_homolog_perc_id
    2494                            saraneus_homolog_perc_id_r1
    2495                             saraneus_homolog_goc_score
    2496                  saraneus_homolog_orthology_confidence
    2497                           mpahari_homolog_ensembl_gene
    2498                   mpahari_homolog_associated_gene_name
    2499                        mpahari_homolog_ensembl_peptide
    2500                             mpahari_homolog_chromosome
    2501                            mpahari_homolog_chrom_start
    2502                              mpahari_homolog_chrom_end
    2503           mpahari_homolog_canonical_transcript_protein
    2504                                mpahari_homolog_subtype
    2505                         mpahari_homolog_orthology_type
    2506                                mpahari_homolog_perc_id
    2507                             mpahari_homolog_perc_id_r1
    2508                              mpahari_homolog_goc_score
    2509                           mpahari_homolog_wga_coverage
    2510                   mpahari_homolog_orthology_confidence
    2511                        bsplendens_homolog_ensembl_gene
    2512                bsplendens_homolog_associated_gene_name
    2513                     bsplendens_homolog_ensembl_peptide
    2514                          bsplendens_homolog_chromosome
    2515                         bsplendens_homolog_chrom_start
    2516                           bsplendens_homolog_chrom_end
    2517        bsplendens_homolog_canonical_transcript_protein
    2518                             bsplendens_homolog_subtype
    2519                      bsplendens_homolog_orthology_type
    2520                             bsplendens_homolog_perc_id
    2521                          bsplendens_homolog_perc_id_r1
    2522                           bsplendens_homolog_goc_score
    2523                bsplendens_homolog_orthology_confidence
    2524                      mmoschiferus_homolog_ensembl_gene
    2525              mmoschiferus_homolog_associated_gene_name
    2526                   mmoschiferus_homolog_ensembl_peptide
    2527                        mmoschiferus_homolog_chromosome
    2528                       mmoschiferus_homolog_chrom_start
    2529                         mmoschiferus_homolog_chrom_end
    2530      mmoschiferus_homolog_canonical_transcript_protein
    2531                           mmoschiferus_homolog_subtype
    2532                    mmoschiferus_homolog_orthology_type
    2533                           mmoschiferus_homolog_perc_id
    2534                        mmoschiferus_homolog_perc_id_r1
    2535                         mmoschiferus_homolog_goc_score
    2536              mmoschiferus_homolog_orthology_confidence
    2537                        choffmanni_homolog_ensembl_gene
    2538                choffmanni_homolog_associated_gene_name
    2539                     choffmanni_homolog_ensembl_peptide
    2540                          choffmanni_homolog_chromosome
    2541                         choffmanni_homolog_chrom_start
    2542                           choffmanni_homolog_chrom_end
    2543        choffmanni_homolog_canonical_transcript_protein
    2544                             choffmanni_homolog_subtype
    2545                      choffmanni_homolog_orthology_type
    2546                             choffmanni_homolog_perc_id
    2547                          choffmanni_homolog_perc_id_r1
    2548                           choffmanni_homolog_goc_score
    2549                choffmanni_homolog_orthology_confidence
    2550                             catys_homolog_ensembl_gene
    2551                     catys_homolog_associated_gene_name
    2552                          catys_homolog_ensembl_peptide
    2553                               catys_homolog_chromosome
    2554                              catys_homolog_chrom_start
    2555                                catys_homolog_chrom_end
    2556             catys_homolog_canonical_transcript_protein
    2557                                  catys_homolog_subtype
    2558                           catys_homolog_orthology_type
    2559                                  catys_homolog_perc_id
    2560                               catys_homolog_perc_id_r1
    2561                                catys_homolog_goc_score
    2562                     catys_homolog_orthology_confidence
    2563                          pcatodon_homolog_ensembl_gene
    2564                  pcatodon_homolog_associated_gene_name
    2565                       pcatodon_homolog_ensembl_peptide
    2566                            pcatodon_homolog_chromosome
    2567                           pcatodon_homolog_chrom_start
    2568                             pcatodon_homolog_chrom_end
    2569          pcatodon_homolog_canonical_transcript_protein
    2570                               pcatodon_homolog_subtype
    2571                        pcatodon_homolog_orthology_type
    2572                               pcatodon_homolog_perc_id
    2573                            pcatodon_homolog_perc_id_r1
    2574                             pcatodon_homolog_goc_score
    2575                          pcatodon_homolog_wga_coverage
    2576                  pcatodon_homolog_orthology_confidence
    2577                     apolyacanthus_homolog_ensembl_gene
    2578             apolyacanthus_homolog_associated_gene_name
    2579                  apolyacanthus_homolog_ensembl_peptide
    2580                       apolyacanthus_homolog_chromosome
    2581                      apolyacanthus_homolog_chrom_start
    2582                        apolyacanthus_homolog_chrom_end
    2583     apolyacanthus_homolog_canonical_transcript_protein
    2584                          apolyacanthus_homolog_subtype
    2585                   apolyacanthus_homolog_orthology_type
    2586                          apolyacanthus_homolog_perc_id
    2587                       apolyacanthus_homolog_perc_id_r1
    2588                        apolyacanthus_homolog_goc_score
    2589             apolyacanthus_homolog_orthology_confidence
    2590                         loculatus_homolog_ensembl_gene
    2591                 loculatus_homolog_associated_gene_name
    2592                      loculatus_homolog_ensembl_peptide
    2593                           loculatus_homolog_chromosome
    2594                          loculatus_homolog_chrom_start
    2595                            loculatus_homolog_chrom_end
    2596         loculatus_homolog_canonical_transcript_protein
    2597                              loculatus_homolog_subtype
    2598                       loculatus_homolog_orthology_type
    2599                              loculatus_homolog_perc_id
    2600                           loculatus_homolog_perc_id_r1
    2601                            loculatus_homolog_goc_score
    2602                 loculatus_homolog_orthology_confidence
    2603                 itridecemlineatus_homolog_ensembl_gene
    2604         itridecemlineatus_homolog_associated_gene_name
    2605              itridecemlineatus_homolog_ensembl_peptide
    2606                   itridecemlineatus_homolog_chromosome
    2607                  itridecemlineatus_homolog_chrom_start
    2608                    itridecemlineatus_homolog_chrom_end
    2609 itridecemlineatus_homolog_canonical_transcript_protein
    2610                      itridecemlineatus_homolog_subtype
    2611               itridecemlineatus_homolog_orthology_type
    2612                      itridecemlineatus_homolog_perc_id
    2613                   itridecemlineatus_homolog_perc_id_r1
    2614                    itridecemlineatus_homolog_goc_score
    2615         itridecemlineatus_homolog_orthology_confidence
    2616                       mspicilegus_homolog_ensembl_gene
    2617               mspicilegus_homolog_associated_gene_name
    2618                    mspicilegus_homolog_ensembl_peptide
    2619                         mspicilegus_homolog_chromosome
    2620                        mspicilegus_homolog_chrom_start
    2621                          mspicilegus_homolog_chrom_end
    2622       mspicilegus_homolog_canonical_transcript_protein
    2623                            mspicilegus_homolog_subtype
    2624                     mspicilegus_homolog_orthology_type
    2625                            mspicilegus_homolog_perc_id
    2626                         mspicilegus_homolog_perc_id_r1
    2627                          mspicilegus_homolog_goc_score
    2628               mspicilegus_homolog_orthology_confidence
    2629                        gaculeatus_homolog_ensembl_gene
    2630                gaculeatus_homolog_associated_gene_name
    2631                     gaculeatus_homolog_ensembl_peptide
    2632                          gaculeatus_homolog_chromosome
    2633                         gaculeatus_homolog_chrom_start
    2634                           gaculeatus_homolog_chrom_end
    2635        gaculeatus_homolog_canonical_transcript_protein
    2636                             gaculeatus_homolog_subtype
    2637                      gaculeatus_homolog_orthology_type
    2638                             gaculeatus_homolog_perc_id
    2639                          gaculeatus_homolog_perc_id_r1
    2640                           gaculeatus_homolog_goc_score
    2641                gaculeatus_homolog_orthology_confidence
    2642                           pabelii_homolog_ensembl_gene
    2643                   pabelii_homolog_associated_gene_name
    2644                        pabelii_homolog_ensembl_peptide
    2645                             pabelii_homolog_chromosome
    2646                            pabelii_homolog_chrom_start
    2647                              pabelii_homolog_chrom_end
    2648           pabelii_homolog_canonical_transcript_protein
    2649                                pabelii_homolog_subtype
    2650                         pabelii_homolog_orthology_type
    2651                                pabelii_homolog_perc_id
    2652                             pabelii_homolog_perc_id_r1
    2653                              pabelii_homolog_goc_score
    2654                   pabelii_homolog_orthology_confidence
    2655                         csyrichta_homolog_ensembl_gene
    2656                 csyrichta_homolog_associated_gene_name
    2657                      csyrichta_homolog_ensembl_peptide
    2658                           csyrichta_homolog_chromosome
    2659                          csyrichta_homolog_chrom_start
    2660                            csyrichta_homolog_chrom_end
    2661         csyrichta_homolog_canonical_transcript_protein
    2662                              csyrichta_homolog_subtype
    2663                       csyrichta_homolog_orthology_type
    2664                              csyrichta_homolog_perc_id
    2665                           csyrichta_homolog_perc_id_r1
    2666                            csyrichta_homolog_goc_score
    2667                 csyrichta_homolog_orthology_confidence
    2668                         sharrisii_homolog_ensembl_gene
    2669                 sharrisii_homolog_associated_gene_name
    2670                      sharrisii_homolog_ensembl_peptide
    2671                           sharrisii_homolog_chromosome
    2672                          sharrisii_homolog_chrom_start
    2673                            sharrisii_homolog_chrom_end
    2674         sharrisii_homolog_canonical_transcript_protein
    2675                              sharrisii_homolog_subtype
    2676                       sharrisii_homolog_orthology_type
    2677                              sharrisii_homolog_perc_id
    2678                           sharrisii_homolog_perc_id_r1
    2679                            sharrisii_homolog_goc_score
    2680                 sharrisii_homolog_orthology_confidence
    2681                     tnigroviridis_homolog_ensembl_gene
    2682             tnigroviridis_homolog_associated_gene_name
    2683                  tnigroviridis_homolog_ensembl_peptide
    2684                       tnigroviridis_homolog_chromosome
    2685                      tnigroviridis_homolog_chrom_start
    2686                        tnigroviridis_homolog_chrom_end
    2687     tnigroviridis_homolog_canonical_transcript_protein
    2688                          tnigroviridis_homolog_subtype
    2689                   tnigroviridis_homolog_orthology_type
    2690                          tnigroviridis_homolog_perc_id
    2691                       tnigroviridis_homolog_perc_id_r1
    2692                        tnigroviridis_homolog_goc_score
    2693             tnigroviridis_homolog_orthology_confidence
    2694                       tctriunguis_homolog_ensembl_gene
    2695               tctriunguis_homolog_associated_gene_name
    2696                    tctriunguis_homolog_ensembl_peptide
    2697                         tctriunguis_homolog_chromosome
    2698                        tctriunguis_homolog_chrom_start
    2699                          tctriunguis_homolog_chrom_end
    2700       tctriunguis_homolog_canonical_transcript_protein
    2701                            tctriunguis_homolog_subtype
    2702                     tctriunguis_homolog_orthology_type
    2703                            tctriunguis_homolog_perc_id
    2704                         tctriunguis_homolog_perc_id_r1
    2705                          tctriunguis_homolog_goc_score
    2706               tctriunguis_homolog_orthology_confidence
    2707                         ptaltaica_homolog_ensembl_gene
    2708                 ptaltaica_homolog_associated_gene_name
    2709                      ptaltaica_homolog_ensembl_peptide
    2710                           ptaltaica_homolog_chromosome
    2711                          ptaltaica_homolog_chrom_start
    2712                            ptaltaica_homolog_chrom_end
    2713         ptaltaica_homolog_canonical_transcript_protein
    2714                              ptaltaica_homolog_subtype
    2715                       ptaltaica_homolog_orthology_type
    2716                              ptaltaica_homolog_perc_id
    2717                           ptaltaica_homolog_perc_id_r1
    2718                            ptaltaica_homolog_goc_score
    2719                 ptaltaica_homolog_orthology_confidence
    2720                            hcomes_homolog_ensembl_gene
    2721                    hcomes_homolog_associated_gene_name
    2722                         hcomes_homolog_ensembl_peptide
    2723                              hcomes_homolog_chromosome
    2724                             hcomes_homolog_chrom_start
    2725                               hcomes_homolog_chrom_end
    2726            hcomes_homolog_canonical_transcript_protein
    2727                                 hcomes_homolog_subtype
    2728                          hcomes_homolog_orthology_type
    2729                                 hcomes_homolog_perc_id
    2730                              hcomes_homolog_perc_id_r1
    2731                               hcomes_homolog_goc_score
    2732                    hcomes_homolog_orthology_confidence
    2733                       csemilaevis_homolog_ensembl_gene
    2734               csemilaevis_homolog_associated_gene_name
    2735                    csemilaevis_homolog_ensembl_peptide
    2736                         csemilaevis_homolog_chromosome
    2737                        csemilaevis_homolog_chrom_start
    2738                          csemilaevis_homolog_chrom_end
    2739       csemilaevis_homolog_canonical_transcript_protein
    2740                            csemilaevis_homolog_subtype
    2741                     csemilaevis_homolog_orthology_type
    2742                            csemilaevis_homolog_perc_id
    2743                         csemilaevis_homolog_perc_id_r1
    2744                          csemilaevis_homolog_goc_score
    2745               csemilaevis_homolog_orthology_confidence
    2746                        tbelangeri_homolog_ensembl_gene
    2747                tbelangeri_homolog_associated_gene_name
    2748                     tbelangeri_homolog_ensembl_peptide
    2749                          tbelangeri_homolog_chromosome
    2750                         tbelangeri_homolog_chrom_start
    2751                           tbelangeri_homolog_chrom_end
    2752        tbelangeri_homolog_canonical_transcript_protein
    2753                             tbelangeri_homolog_subtype
    2754                      tbelangeri_homolog_orthology_type
    2755                             tbelangeri_homolog_perc_id
    2756                          tbelangeri_homolog_perc_id_r1
    2757                           tbelangeri_homolog_goc_score
    2758                tbelangeri_homolog_orthology_confidence
    2759                       xtropicalis_homolog_ensembl_gene
    2760               xtropicalis_homolog_associated_gene_name
    2761                    xtropicalis_homolog_ensembl_peptide
    2762                         xtropicalis_homolog_chromosome
    2763                        xtropicalis_homolog_chrom_start
    2764                          xtropicalis_homolog_chrom_end
    2765       xtropicalis_homolog_canonical_transcript_protein
    2766                            xtropicalis_homolog_subtype
    2767                     xtropicalis_homolog_orthology_type
    2768                            xtropicalis_homolog_perc_id
    2769                         xtropicalis_homolog_perc_id_r1
    2770                          xtropicalis_homolog_goc_score
    2771               xtropicalis_homolog_orthology_confidence
    2772                        spunctatus_homolog_ensembl_gene
    2773                spunctatus_homolog_associated_gene_name
    2774                     spunctatus_homolog_ensembl_peptide
    2775                          spunctatus_homolog_chromosome
    2776                         spunctatus_homolog_chrom_start
    2777                           spunctatus_homolog_chrom_end
    2778        spunctatus_homolog_canonical_transcript_protein
    2779                             spunctatus_homolog_subtype
    2780                      spunctatus_homolog_orthology_type
    2781                             spunctatus_homolog_perc_id
    2782                          spunctatus_homolog_perc_id_r1
    2783                           spunctatus_homolog_goc_score
    2784                spunctatus_homolog_orthology_confidence
    2785                          smaximus_homolog_ensembl_gene
    2786                  smaximus_homolog_associated_gene_name
    2787                       smaximus_homolog_ensembl_peptide
    2788                            smaximus_homolog_chromosome
    2789                           smaximus_homolog_chrom_start
    2790                             smaximus_homolog_chrom_end
    2791          smaximus_homolog_canonical_transcript_protein
    2792                               smaximus_homolog_subtype
    2793                        smaximus_homolog_orthology_type
    2794                               smaximus_homolog_perc_id
    2795                            smaximus_homolog_perc_id_r1
    2796                             smaximus_homolog_goc_score
    2797                  smaximus_homolog_orthology_confidence
    2798                        mgallopavo_homolog_ensembl_gene
    2799                mgallopavo_homolog_associated_gene_name
    2800                     mgallopavo_homolog_ensembl_peptide
    2801                          mgallopavo_homolog_chromosome
    2802                         mgallopavo_homolog_chrom_start
    2803                           mgallopavo_homolog_chrom_end
    2804        mgallopavo_homolog_canonical_transcript_protein
    2805                             mgallopavo_homolog_subtype
    2806                      mgallopavo_homolog_orthology_type
    2807                             mgallopavo_homolog_perc_id
    2808                          mgallopavo_homolog_perc_id_r1
    2809                           mgallopavo_homolog_goc_score
    2810                mgallopavo_homolog_orthology_confidence
    2811                          nfurzeri_homolog_ensembl_gene
    2812                  nfurzeri_homolog_associated_gene_name
    2813                       nfurzeri_homolog_ensembl_peptide
    2814                            nfurzeri_homolog_chromosome
    2815                           nfurzeri_homolog_chrom_start
    2816                             nfurzeri_homolog_chrom_end
    2817          nfurzeri_homolog_canonical_transcript_protein
    2818                               nfurzeri_homolog_subtype
    2819                        nfurzeri_homolog_orthology_type
    2820                               nfurzeri_homolog_perc_id
    2821                            nfurzeri_homolog_perc_id_r1
    2822                             nfurzeri_homolog_goc_score
    2823                  nfurzeri_homolog_orthology_confidence
    2824                           ngalili_homolog_ensembl_gene
    2825                   ngalili_homolog_associated_gene_name
    2826                        ngalili_homolog_ensembl_peptide
    2827                             ngalili_homolog_chromosome
    2828                            ngalili_homolog_chrom_start
    2829                              ngalili_homolog_chrom_end
    2830           ngalili_homolog_canonical_transcript_protein
    2831                                ngalili_homolog_subtype
    2832                         ngalili_homolog_orthology_type
    2833                                ngalili_homolog_perc_id
    2834                             ngalili_homolog_perc_id_r1
    2835                              ngalili_homolog_goc_score
    2836                   ngalili_homolog_orthology_confidence
    2837                            psinus_homolog_ensembl_gene
    2838                    psinus_homolog_associated_gene_name
    2839                         psinus_homolog_ensembl_peptide
    2840                              psinus_homolog_chromosome
    2841                             psinus_homolog_chrom_start
    2842                               psinus_homolog_chrom_end
    2843            psinus_homolog_canonical_transcript_protein
    2844                                 psinus_homolog_subtype
    2845                          psinus_homolog_orthology_type
    2846                                 psinus_homolog_perc_id
    2847                              psinus_homolog_perc_id_r1
    2848                               psinus_homolog_goc_score
    2849                            psinus_homolog_wga_coverage
    2850                    psinus_homolog_orthology_confidence
    2851                          csabaeus_homolog_ensembl_gene
    2852                  csabaeus_homolog_associated_gene_name
    2853                       csabaeus_homolog_ensembl_peptide
    2854                            csabaeus_homolog_chromosome
    2855                           csabaeus_homolog_chrom_start
    2856                             csabaeus_homolog_chrom_end
    2857          csabaeus_homolog_canonical_transcript_protein
    2858                               csabaeus_homolog_subtype
    2859                        csabaeus_homolog_orthology_type
    2860                               csabaeus_homolog_perc_id
    2861                            csabaeus_homolog_perc_id_r1
    2862                             csabaeus_homolog_goc_score
    2863                          csabaeus_homolog_wga_coverage
    2864                  csabaeus_homolog_orthology_confidence
    2865                          neugenii_homolog_ensembl_gene
    2866                  neugenii_homolog_associated_gene_name
    2867                       neugenii_homolog_ensembl_peptide
    2868                            neugenii_homolog_chromosome
    2869                           neugenii_homolog_chrom_start
    2870                             neugenii_homolog_chrom_end
    2871          neugenii_homolog_canonical_transcript_protein
    2872                               neugenii_homolog_subtype
    2873                        neugenii_homolog_orthology_type
    2874                               neugenii_homolog_perc_id
    2875                            neugenii_homolog_perc_id_r1
    2876                             neugenii_homolog_goc_score
    2877                  neugenii_homolog_orthology_confidence
    2878                          cjacchus_homolog_ensembl_gene
    2879                  cjacchus_homolog_associated_gene_name
    2880                       cjacchus_homolog_ensembl_peptide
    2881                            cjacchus_homolog_chromosome
    2882                           cjacchus_homolog_chrom_start
    2883                             cjacchus_homolog_chrom_end
    2884          cjacchus_homolog_canonical_transcript_protein
    2885                               cjacchus_homolog_subtype
    2886                        cjacchus_homolog_orthology_type
    2887                               cjacchus_homolog_perc_id
    2888                            cjacchus_homolog_perc_id_r1
    2889                             cjacchus_homolog_goc_score
    2890                  cjacchus_homolog_orthology_confidence
    2891                            bmutus_homolog_ensembl_gene
    2892                    bmutus_homolog_associated_gene_name
    2893                         bmutus_homolog_ensembl_peptide
    2894                              bmutus_homolog_chromosome
    2895                             bmutus_homolog_chrom_start
    2896                               bmutus_homolog_chrom_end
    2897            bmutus_homolog_canonical_transcript_protein
    2898                                 bmutus_homolog_subtype
    2899                          bmutus_homolog_orthology_type
    2900                                 bmutus_homolog_perc_id
    2901                              bmutus_homolog_perc_id_r1
    2902                               bmutus_homolog_goc_score
    2903                    bmutus_homolog_orthology_confidence
    2904                    chyarkandensis_homolog_ensembl_gene
    2905            chyarkandensis_homolog_associated_gene_name
    2906                 chyarkandensis_homolog_ensembl_peptide
    2907                      chyarkandensis_homolog_chromosome
    2908                     chyarkandensis_homolog_chrom_start
    2909                       chyarkandensis_homolog_chrom_end
    2910    chyarkandensis_homolog_canonical_transcript_protein
    2911                         chyarkandensis_homolog_subtype
    2912                  chyarkandensis_homolog_orthology_type
    2913                         chyarkandensis_homolog_perc_id
    2914                      chyarkandensis_homolog_perc_id_r1
    2915                       chyarkandensis_homolog_goc_score
    2916                    chyarkandensis_homolog_wga_coverage
    2917            chyarkandensis_homolog_orthology_confidence
    2918                        sldorsalis_homolog_ensembl_gene
    2919                sldorsalis_homolog_associated_gene_name
    2920                     sldorsalis_homolog_ensembl_peptide
    2921                          sldorsalis_homolog_chromosome
    2922                         sldorsalis_homolog_chrom_start
    2923                           sldorsalis_homolog_chrom_end
    2924        sldorsalis_homolog_canonical_transcript_protein
    2925                             sldorsalis_homolog_subtype
    2926                      sldorsalis_homolog_orthology_type
    2927                             sldorsalis_homolog_perc_id
    2928                          sldorsalis_homolog_perc_id_r1
    2929                           sldorsalis_homolog_goc_score
    2930                sldorsalis_homolog_orthology_confidence
    2931                          tguttata_homolog_ensembl_gene
    2932                  tguttata_homolog_associated_gene_name
    2933                       tguttata_homolog_ensembl_peptide
    2934                            tguttata_homolog_chromosome
    2935                           tguttata_homolog_chrom_start
    2936                             tguttata_homolog_chrom_end
    2937          tguttata_homolog_canonical_transcript_protein
    2938                               tguttata_homolog_subtype
    2939                        tguttata_homolog_orthology_type
    2940                               tguttata_homolog_perc_id
    2941                            tguttata_homolog_perc_id_r1
    2942                             tguttata_homolog_goc_score
    2943                  tguttata_homolog_orthology_confidence
    2944                            mzebra_homolog_ensembl_gene
    2945                    mzebra_homolog_associated_gene_name
    2946                         mzebra_homolog_ensembl_peptide
    2947                              mzebra_homolog_chromosome
    2948                             mzebra_homolog_chrom_start
    2949                               mzebra_homolog_chrom_end
    2950            mzebra_homolog_canonical_transcript_protein
    2951                                 mzebra_homolog_subtype
    2952                          mzebra_homolog_orthology_type
    2953                                 mzebra_homolog_perc_id
    2954                              mzebra_homolog_perc_id_r1
    2955                               mzebra_homolog_goc_score
    2956                    mzebra_homolog_orthology_confidence
    2957                            drerio_homolog_ensembl_gene
    2958                    drerio_homolog_associated_gene_name
    2959                         drerio_homolog_ensembl_peptide
    2960                              drerio_homolog_chromosome
    2961                             drerio_homolog_chrom_start
    2962                               drerio_homolog_chrom_end
    2963            drerio_homolog_canonical_transcript_protein
    2964                                 drerio_homolog_subtype
    2965                          drerio_homolog_orthology_type
    2966                                 drerio_homolog_perc_id
    2967                              drerio_homolog_perc_id_r1
    2968                               drerio_homolog_goc_score
    2969                    drerio_homolog_orthology_confidence
    2970                          marmatus_homolog_ensembl_gene
    2971                  marmatus_homolog_associated_gene_name
    2972                       marmatus_homolog_ensembl_peptide
    2973                            marmatus_homolog_chromosome
    2974                           marmatus_homolog_chrom_start
    2975                             marmatus_homolog_chrom_end
    2976          marmatus_homolog_canonical_transcript_protein
    2977                               marmatus_homolog_subtype
    2978                        marmatus_homolog_orthology_type
    2979                               marmatus_homolog_perc_id
    2980                            marmatus_homolog_perc_id_r1
    2981                             marmatus_homolog_goc_score
    2982                  marmatus_homolog_orthology_confidence
    2983                           sscrofa_paralog_ensembl_gene
    2984                   sscrofa_paralog_associated_gene_name
    2985                        sscrofa_paralog_ensembl_peptide
    2986                             sscrofa_paralog_chromosome
    2987                            sscrofa_paralog_chrom_start
    2988                              sscrofa_paralog_chrom_end
    2989           sscrofa_paralog_canonical_transcript_protein
    2990                                sscrofa_paralog_subtype
    2991                         sscrofa_paralog_orthology_type
    2992                                sscrofa_paralog_perc_id
    2993                             sscrofa_paralog_perc_id_r1
    2994                                 transcript_exon_intron
    2995                                       gene_exon_intron
    2996                                       transcript_flank
    2997                                             gene_flank
    2998                                coding_transcript_flank
    2999                                      coding_gene_flank
    3000                                                   5utr
    3001                                                   3utr
    3002                                              gene_exon
    3003                                                   cdna
    3004                                                 coding
    3005                                                peptide
    3006                                         upstream_flank
    3007                                       downstream_flank
    3008                                        ensembl_gene_id
    3009                                ensembl_gene_id_version
    3010                                            description
    3011                                     external_gene_name
    3012                                   external_gene_source
    3013                                        chromosome_name
    3014                                         start_position
    3015                                           end_position
    3016                                           gene_biotype
    3017                                                version
    3018                                                uniparc
    3019                                       uniprotswissprot
    3020                                        uniprotsptrembl
    3021                                      cdna_coding_start
    3022                                        cdna_coding_end
    3023                                            5_utr_start
    3024                                              5_utr_end
    3025                                            3_utr_start
    3026                                              3_utr_end
    3027                                  ensembl_transcript_id
    3028                          ensembl_transcript_id_version
    3029                                     ensembl_peptide_id
    3030                             ensembl_peptide_id_version
    3031                                     transcript_biotype
    3032                                     transcript_version
    3033                                        peptide_version
    3034                                                 strand
    3035                                       transcript_start
    3036                                         transcript_end
    3037                               transcription_start_site
    3038                                      transcript_length
    3039                                             cds_length
    3040                                              cds_start
    3041                                                cds_end
    3042                                        ensembl_exon_id
    3043                                       exon_chrom_start
    3044                                         exon_chrom_end
    3045                                                 strand
    3046                                                   rank
    3047                                                  phase
    3048                                              end_phase
    3049                                      cdna_coding_start
    3050                                        cdna_coding_end
    3051                                   genomic_coding_start
    3052                                     genomic_coding_end
    3053                                        is_constitutive
                                                                             description
    1                                                                     Gene stable ID
    2                                                             Gene stable ID version
    3                                                               Transcript stable ID
    4                                                       Transcript stable ID version
    5                                                                  Protein stable ID
    6                                                          Protein stable ID version
    7                                                                     Exon stable ID
    8                                                                   Gene description
    9                                                           Chromosome/scaffold name
    10                                                                   Gene start (bp)
    11                                                                     Gene end (bp)
    12                                                                            Strand
    13                                                                    Karyotype band
    14                                                             Transcript start (bp)
    15                                                               Transcript end (bp)
    16                                                    Transcription start site (TSS)
    17                                        Transcript length (including UTRs and CDS)
    18                                                                 APPRIS annotation
    19                                                                 Ensembl Canonical
    20                                                                         Gene name
    21                                                               Source of gene name
    22                                                                   Transcript name
    23                                                         Source of transcript name
    24                                                                  Transcript count
    25                                                                 Gene % GC content
    26                                                                         Gene type
    27                                                                   Transcript type
    28                                                                     Source (gene)
    29                                                               Source (transcript)
    30                                                                    Version (gene)
    31                                                              Version (transcript)
    32                                                                 Version (protein)
    33                                                                      Gene Synonym
    34                                                             Phenotype description
    35                                                                       Source name
    36                                                          Study external reference
    37                                                                       Strain name
    38                                                                     Strain gender
    39                                                                           P value
    40                                                                 GO term accession
    41                                                                      GO term name
    42                                                                GO term definition
    43                                                             GO term evidence code
    44                                                                         GO domain
    45                                                           GOSlim GOA Accession(s)
    46                                                            GOSlim GOA Description
    47      BioGRID Interaction data, The General Repository for Interaction Datasets ID
    48                                                                         ChEMBL ID
    49                                                     EntrezGene transcript name ID
    50                                                    European Nucleotide Archive ID
    51                                                               Expression Atlas ID
    52                                                                           HGNC ID
    53                                                                       HGNC symbol
    54                                                                  INSDC protein ID
    55                                                MEROPS - the Peptidase Database ID
    56                                                                 miRBase accession
    57                                                                        miRBase ID
    58                                                        miRBase transcript name ID
    59                                       NCBI gene (formerly Entrezgene) description
    60                                         NCBI gene (formerly Entrezgene) accession
    61                                                NCBI gene (formerly Entrezgene) ID
    62                                                                            PDB ID
    63                                                                       Reactome ID
    64                                                                  Reactome gene ID
    65                                                            Reactome transcript ID
    66                                                                    RefSeq mRNA ID
    67                                                          RefSeq mRNA predicted ID
    68                                                                   RefSeq ncRNA ID
    69                                                         RefSeq ncRNA predicted ID
    70                                                                 RefSeq peptide ID
    71                                                       RefSeq peptide predicted ID
    72                                                                           RFAM ID
    73                                                           RFAM transcript name ID
    74                                                                     RNAcentral ID
    75                                                                Transcript name ID
    76                                                                        UniParc ID
    77                                                        UniProtKB Gene Name symbol
    78                                                            UniProtKB Gene Name ID
    79                                                              UniProtKB isoform ID
    80                                                           UniProtKB/Swiss-Prot ID
    81                                                               UniProtKB/TrEMBL ID
    82                                                                           VGNC ID
    83                                                              WikiGene description
    84                                                                     WikiGene name
    85                                                                       WikiGene ID
    86                                                                AFFY Porcine probe
    87                                                                            CDD ID
    88                                                                         CDD start
    89                                                                           CDD end
    90                                                                         Gene3D ID
    91                                                                      Gene3D start
    92                                                                        Gene3D end
    93                                                                          HAMAP ID
    94                                                                       HAMAP start
    95                                                                         HAMAP end
    96                                                                        PANTHER ID
    97                                                                     PANTHER start
    98                                                                       PANTHER end
    99                                                                           Pfam ID
    100                                                                       Pfam start
    101                                                                         Pfam end
    102                                                                         PIRSF ID
    103                                                                      PIRSF start
    104                                                                        PIRSF end
    105                                                                        Prints ID
    106                                                                     Prints start
    107                                                                       Prints end
    108                                                              PROSITE patterns ID
    109                                                           PROSITE patterns start
    110                                                             PROSITE patterns end
    111                                                              PROSITE profiles ID
    112                                                           PROSITE profiles start
    113                                                             PROSITE profiles end
    114                                                                          SFLD ID
    115                                                                       SFLD start
    116                                                                         SFLD end
    117                                                                         SMART ID
    118                                                                      SMART start
    119                                                                        SMART end
    120                                                                   Superfamily ID
    121                                                                Superfamily start
    122                                                                  Superfamily end
    123                                                                       TIGRFAM ID
    124                                                                    TIGRFAM start
    125                                                                      TIGRFAM end
    126                                                                      Interpro ID
    127                                                       Interpro Short Description
    128                                                             Interpro Description
    129                                                                   Interpro start
    130                                                                     Interpro end
    131                                                                      MobiDB lite
    132                                                                MobiDB lite start
    133                                                                  MobiDB lite end
    134                                                            Coiled-coils (Ncoils)
    135                                                      Coiled-coils (Ncoils) start
    136                                                        Coiled-coils (Ncoils) end
    137                                                             Low complexity (Seg)
    138                                                       Low complexity (Seg) start
    139                                                         Low complexity (Seg) end
    140                                                          Cleavage site (Signalp)
    141                                                    Cleavage site (Signalp) start
    142                                                      Cleavage site (Signalp) end
    143                                                            Transmembrane helices
    144                                                      Transmembrane helices start
    145                                                        Transmembrane helices end
    146                                                                   Gene stable ID
    147                                                           Gene stable ID version
    148                                                                   Version (gene)
    149                                                             Transcript stable ID
    150                                                     Transcript stable ID version
    151                                                             Version (transcript)
    152                                                                Protein stable ID
    153                                                        Protein stable ID version
    154                                                                Version (protein)
    155                                                         Chromosome/scaffold name
    156                                                                  Gene start (bp)
    157                                                                    Gene end (bp)
    158                                                            Transcript start (bp)
    159                                                              Transcript end (bp)
    160                                                   Transcription start site (TSS)
    161                                       Transcript length (including UTRs and CDS)
    162                                                                           Strand
    163                                                                        Gene name
    164                                                              Source of gene name
    165                                                                     5' UTR start
    166                                                                       5' UTR end
    167                                                                     3' UTR start
    168                                                                       3' UTR end
    169                                                                       CDS Length
    170                                                                 Transcript count
    171                                                                 Gene description
    172                                                                        Gene type
    173                                                           Exon region start (bp)
    174                                                             Exon region end (bp)
    175                                                                Constitutive exon
    176                                                          Exon rank in transcript
    177                                                                      Start phase
    178                                                                        End phase
    179                                                                cDNA coding start
    180                                                                  cDNA coding end
    181                                                             Genomic coding start
    182                                                               Genomic coding end
    183                                                                   Exon stable ID
    184                                                                        CDS start
    185                                                                          CDS end
    186                                                                   Gene stable ID
    187                                                           Gene stable ID version
    188                                                                   Version (gene)
    189                                                             Transcript stable ID
    190                                                     Transcript stable ID version
    191                                                             Version (transcript)
    192                                                                Protein stable ID
    193                                                        Protein stable ID version
    194                                                                Version (protein)
    195                                                         Chromosome/scaffold name
    196                                                                  Gene start (bp)
    197                                                                    Gene end (bp)
    198                                                                           Strand
    199                                                                   Karyotype band
    200                                                                        Gene name
    201                                                              Source of gene name
    202                                                                 Transcript count
    203                                                                Gene % GC content
    204                                                                 Gene description
    205                                    Abingdon island giant tortoise gene stable ID
    206                                         Abingdon island giant tortoise gene name
    207                   Abingdon island giant tortoise protein or transcript stable ID
    208                          Abingdon island giant tortoise chromosome/scaffold name
    209                    Abingdon island giant tortoise chromosome/scaffold start (bp)
    210                      Abingdon island giant tortoise chromosome/scaffold end (bp)
    211                                                   Query protein or transcript ID
    212                         Last common ancestor with Abingdon island giant tortoise
    213                                     Abingdon island giant tortoise homology type
    214          %id. target Abingdon island giant tortoise gene identical to query gene
    215          %id. query gene identical to target Abingdon island giant tortoise gene
    216                     Abingdon island giant tortoise Gene-order conservation score
    217              Abingdon island giant tortoise orthology confidence [0 low, 1 high]
    218                                                   African ostrich gene stable ID
    219                                                        African ostrich gene name
    220                                  African ostrich protein or transcript stable ID
    221                                         African ostrich chromosome/scaffold name
    222                                   African ostrich chromosome/scaffold start (bp)
    223                                     African ostrich chromosome/scaffold end (bp)
    224                                                   Query protein or transcript ID
    225                                        Last common ancestor with African ostrich
    226                                                    African ostrich homology type
    227                         %id. target African ostrich gene identical to query gene
    228                         %id. query gene identical to target African ostrich gene
    229                                    African ostrich Gene-order conservation score
    230                             African ostrich orthology confidence [0 low, 1 high]
    231                                                    Algerian mouse gene stable ID
    232                                                         Algerian mouse gene name
    233                                   Algerian mouse protein or transcript stable ID
    234                                          Algerian mouse chromosome/scaffold name
    235                                    Algerian mouse chromosome/scaffold start (bp)
    236                                      Algerian mouse chromosome/scaffold end (bp)
    237                                                   Query protein or transcript ID
    238                                         Last common ancestor with Algerian mouse
    239                                                     Algerian mouse homology type
    240                          %id. target Algerian mouse gene identical to query gene
    241                          %id. query gene identical to target Algerian mouse gene
    242                                     Algerian mouse Gene-order conservation score
    243                                   Algerian mouse Whole-genome alignment coverage
    244                              Algerian mouse orthology confidence [0 low, 1 high]
    245                                                            Alpaca gene stable ID
    246                                                                 Alpaca gene name
    247                                           Alpaca protein or transcript stable ID
    248                                                  Alpaca chromosome/scaffold name
    249                                            Alpaca chromosome/scaffold start (bp)
    250                                              Alpaca chromosome/scaffold end (bp)
    251                                                   Query protein or transcript ID
    252                                                 Last common ancestor with Alpaca
    253                                                             Alpaca homology type
    254                                  %id. target Alpaca gene identical to query gene
    255                                  %id. query gene identical to target Alpaca gene
    256                                             Alpaca Gene-order conservation score
    257                                      Alpaca orthology confidence [0 low, 1 high]
    258                                                     Alpine marmot gene stable ID
    259                                                          Alpine marmot gene name
    260                                    Alpine marmot protein or transcript stable ID
    261                                           Alpine marmot chromosome/scaffold name
    262                                     Alpine marmot chromosome/scaffold start (bp)
    263                                       Alpine marmot chromosome/scaffold end (bp)
    264                                                   Query protein or transcript ID
    265                                          Last common ancestor with Alpine marmot
    266                                                      Alpine marmot homology type
    267                           %id. target Alpine marmot gene identical to query gene
    268                           %id. query gene identical to target Alpine marmot gene
    269                                      Alpine marmot Gene-order conservation score
    270                                    Alpine marmot Whole-genome alignment coverage
    271                               Alpine marmot orthology confidence [0 low, 1 high]
    272                                                      Amazon molly gene stable ID
    273                                                           Amazon molly gene name
    274                                     Amazon molly protein or transcript stable ID
    275                                            Amazon molly chromosome/scaffold name
    276                                      Amazon molly chromosome/scaffold start (bp)
    277                                        Amazon molly chromosome/scaffold end (bp)
    278                                                   Query protein or transcript ID
    279                                           Last common ancestor with Amazon molly
    280                                                       Amazon molly homology type
    281                            %id. target Amazon molly gene identical to query gene
    282                            %id. query gene identical to target Amazon molly gene
    283                                       Amazon molly Gene-order conservation score
    284                                Amazon molly orthology confidence [0 low, 1 high]
    285                                                    American bison gene stable ID
    286                                                         American bison gene name
    287                                   American bison protein or transcript stable ID
    288                                          American bison chromosome/scaffold name
    289                                    American bison chromosome/scaffold start (bp)
    290                                      American bison chromosome/scaffold end (bp)
    291                                                   Query protein or transcript ID
    292                                         Last common ancestor with American bison
    293                                                     American bison homology type
    294                          %id. target American bison gene identical to query gene
    295                          %id. query gene identical to target American bison gene
    296                                     American bison Gene-order conservation score
    297                              American bison orthology confidence [0 low, 1 high]
    298                                               American black bear gene stable ID
    299                                                    American black bear gene name
    300                              American black bear protein or transcript stable ID
    301                                     American black bear chromosome/scaffold name
    302                               American black bear chromosome/scaffold start (bp)
    303                                 American black bear chromosome/scaffold end (bp)
    304                                                   Query protein or transcript ID
    305                                    Last common ancestor with American black bear
    306                                                American black bear homology type
    307                     %id. target American black bear gene identical to query gene
    308                     %id. query gene identical to target American black bear gene
    309                                American black bear Gene-order conservation score
    310                         American black bear orthology confidence [0 low, 1 high]
    311                                                     American mink gene stable ID
    312                                                          American mink gene name
    313                                    American mink protein or transcript stable ID
    314                                           American mink chromosome/scaffold name
    315                                     American mink chromosome/scaffold start (bp)
    316                                       American mink chromosome/scaffold end (bp)
    317                                                   Query protein or transcript ID
    318                                          Last common ancestor with American mink
    319                                                      American mink homology type
    320                           %id. target American mink gene identical to query gene
    321                           %id. query gene identical to target American mink gene
    322                                      American mink Gene-order conservation score
    323                               American mink orthology confidence [0 low, 1 high]
    324                                                     Arabian camel gene stable ID
    325                                                          Arabian camel gene name
    326                                    Arabian camel protein or transcript stable ID
    327                                           Arabian camel chromosome/scaffold name
    328                                     Arabian camel chromosome/scaffold start (bp)
    329                                       Arabian camel chromosome/scaffold end (bp)
    330                                                   Query protein or transcript ID
    331                                          Last common ancestor with Arabian camel
    332                                                      Arabian camel homology type
    333                           %id. target Arabian camel gene identical to query gene
    334                           %id. query gene identical to target Arabian camel gene
    335                                      Arabian camel Gene-order conservation score
    336                                    Arabian camel Whole-genome alignment coverage
    337                               Arabian camel orthology confidence [0 low, 1 high]
    338                                            Arctic ground squirrel gene stable ID
    339                                                 Arctic ground squirrel gene name
    340                           Arctic ground squirrel protein or transcript stable ID
    341                                  Arctic ground squirrel chromosome/scaffold name
    342                            Arctic ground squirrel chromosome/scaffold start (bp)
    343                              Arctic ground squirrel chromosome/scaffold end (bp)
    344                                                   Query protein or transcript ID
    345                                 Last common ancestor with Arctic ground squirrel
    346                                             Arctic ground squirrel homology type
    347                  %id. target Arctic ground squirrel gene identical to query gene
    348                  %id. query gene identical to target Arctic ground squirrel gene
    349                             Arctic ground squirrel Gene-order conservation score
    350                      Arctic ground squirrel orthology confidence [0 low, 1 high]
    351                                    Argentine black and white tegu gene stable ID
    352                                         Argentine black and white tegu gene name
    353                   Argentine black and white tegu protein or transcript stable ID
    354                          Argentine black and white tegu chromosome/scaffold name
    355                    Argentine black and white tegu chromosome/scaffold start (bp)
    356                      Argentine black and white tegu chromosome/scaffold end (bp)
    357                                                   Query protein or transcript ID
    358                         Last common ancestor with Argentine black and white tegu
    359                                     Argentine black and white tegu homology type
    360          %id. target Argentine black and white tegu gene identical to query gene
    361          %id. query gene identical to target Argentine black and white tegu gene
    362                     Argentine black and white tegu Gene-order conservation score
    363              Argentine black and white tegu orthology confidence [0 low, 1 high]
    364                                                         Armadillo gene stable ID
    365                                                              Armadillo gene name
    366                                        Armadillo protein or transcript stable ID
    367                                               Armadillo chromosome/scaffold name
    368                                         Armadillo chromosome/scaffold start (bp)
    369                                           Armadillo chromosome/scaffold end (bp)
    370                                                   Query protein or transcript ID
    371                                              Last common ancestor with Armadillo
    372                                                          Armadillo homology type
    373                               %id. target Armadillo gene identical to query gene
    374                               %id. query gene identical to target Armadillo gene
    375                                          Armadillo Gene-order conservation score
    376                                   Armadillo orthology confidence [0 low, 1 high]
    377                                                  Asian bonytongue gene stable ID
    378                                                       Asian bonytongue gene name
    379                                 Asian bonytongue protein or transcript stable ID
    380                                        Asian bonytongue chromosome/scaffold name
    381                                  Asian bonytongue chromosome/scaffold start (bp)
    382                                    Asian bonytongue chromosome/scaffold end (bp)
    383                                                   Query protein or transcript ID
    384                                       Last common ancestor with Asian bonytongue
    385                                                   Asian bonytongue homology type
    386                        %id. target Asian bonytongue gene identical to query gene
    387                        %id. query gene identical to target Asian bonytongue gene
    388                                   Asian bonytongue Gene-order conservation score
    389                            Asian bonytongue orthology confidence [0 low, 1 high]
    390                                                      Atlantic cod gene stable ID
    391                                                           Atlantic cod gene name
    392                                     Atlantic cod protein or transcript stable ID
    393                                            Atlantic cod chromosome/scaffold name
    394                                      Atlantic cod chromosome/scaffold start (bp)
    395                                        Atlantic cod chromosome/scaffold end (bp)
    396                                                   Query protein or transcript ID
    397                                           Last common ancestor with Atlantic cod
    398                                                       Atlantic cod homology type
    399                            %id. target Atlantic cod gene identical to query gene
    400                            %id. query gene identical to target Atlantic cod gene
    401                                       Atlantic cod Gene-order conservation score
    402                                Atlantic cod orthology confidence [0 low, 1 high]
    403                                                  Atlantic herring gene stable ID
    404                                                       Atlantic herring gene name
    405                                 Atlantic herring protein or transcript stable ID
    406                                        Atlantic herring chromosome/scaffold name
    407                                  Atlantic herring chromosome/scaffold start (bp)
    408                                    Atlantic herring chromosome/scaffold end (bp)
    409                                                   Query protein or transcript ID
    410                                       Last common ancestor with Atlantic herring
    411                                                   Atlantic herring homology type
    412                        %id. target Atlantic herring gene identical to query gene
    413                        %id. query gene identical to target Atlantic herring gene
    414                                   Atlantic herring Gene-order conservation score
    415                            Atlantic herring orthology confidence [0 low, 1 high]
    416                                                   Atlantic salmon gene stable ID
    417                                                        Atlantic salmon gene name
    418                                  Atlantic salmon protein or transcript stable ID
    419                                         Atlantic salmon chromosome/scaffold name
    420                                   Atlantic salmon chromosome/scaffold start (bp)
    421                                     Atlantic salmon chromosome/scaffold end (bp)
    422                                                   Query protein or transcript ID
    423                                        Last common ancestor with Atlantic salmon
    424                                                    Atlantic salmon homology type
    425                         %id. target Atlantic salmon gene identical to query gene
    426                         %id. query gene identical to target Atlantic salmon gene
    427                                    Atlantic salmon Gene-order conservation score
    428                             Atlantic salmon orthology confidence [0 low, 1 high]
    429                                    Australian saltwater crocodile gene stable ID
    430                                         Australian saltwater crocodile gene name
    431                   Australian saltwater crocodile protein or transcript stable ID
    432                          Australian saltwater crocodile chromosome/scaffold name
    433                    Australian saltwater crocodile chromosome/scaffold start (bp)
    434                      Australian saltwater crocodile chromosome/scaffold end (bp)
    435                                                   Query protein or transcript ID
    436                         Last common ancestor with Australian saltwater crocodile
    437                                     Australian saltwater crocodile homology type
    438          %id. target Australian saltwater crocodile gene identical to query gene
    439          %id. query gene identical to target Australian saltwater crocodile gene
    440                     Australian saltwater crocodile Gene-order conservation score
    441              Australian saltwater crocodile orthology confidence [0 low, 1 high]
    442                                                     Ballan wrasse gene stable ID
    443                                                          Ballan wrasse gene name
    444                                    Ballan wrasse protein or transcript stable ID
    445                                           Ballan wrasse chromosome/scaffold name
    446                                     Ballan wrasse chromosome/scaffold start (bp)
    447                                       Ballan wrasse chromosome/scaffold end (bp)
    448                                                   Query protein or transcript ID
    449                                          Last common ancestor with Ballan wrasse
    450                                                      Ballan wrasse homology type
    451                           %id. target Ballan wrasse gene identical to query gene
    452                           %id. query gene identical to target Ballan wrasse gene
    453                                      Ballan wrasse Gene-order conservation score
    454                               Ballan wrasse orthology confidence [0 low, 1 high]
    455                                                  Barramundi perch gene stable ID
    456                                                       Barramundi perch gene name
    457                                 Barramundi perch protein or transcript stable ID
    458                                        Barramundi perch chromosome/scaffold name
    459                                  Barramundi perch chromosome/scaffold start (bp)
    460                                    Barramundi perch chromosome/scaffold end (bp)
    461                                                   Query protein or transcript ID
    462                                       Last common ancestor with Barramundi perch
    463                                                   Barramundi perch homology type
    464                        %id. target Barramundi perch gene identical to query gene
    465                        %id. query gene identical to target Barramundi perch gene
    466                                   Barramundi perch Gene-order conservation score
    467                            Barramundi perch orthology confidence [0 low, 1 high]
    468                                                      Beluga whale gene stable ID
    469                                                           Beluga whale gene name
    470                                     Beluga whale protein or transcript stable ID
    471                                            Beluga whale chromosome/scaffold name
    472                                      Beluga whale chromosome/scaffold start (bp)
    473                                        Beluga whale chromosome/scaffold end (bp)
    474                                                   Query protein or transcript ID
    475                                           Last common ancestor with Beluga whale
    476                                                       Beluga whale homology type
    477                            %id. target Beluga whale gene identical to query gene
    478                            %id. query gene identical to target Beluga whale gene
    479                                       Beluga whale Gene-order conservation score
    480                                     Beluga whale Whole-genome alignment coverage
    481                                Beluga whale orthology confidence [0 low, 1 high]
    482                                                Bicolor damselfish gene stable ID
    483                                                     Bicolor damselfish gene name
    484                               Bicolor damselfish protein or transcript stable ID
    485                                      Bicolor damselfish chromosome/scaffold name
    486                                Bicolor damselfish chromosome/scaffold start (bp)
    487                                  Bicolor damselfish chromosome/scaffold end (bp)
    488                                                   Query protein or transcript ID
    489                                     Last common ancestor with Bicolor damselfish
    490                                                 Bicolor damselfish homology type
    491                      %id. target Bicolor damselfish gene identical to query gene
    492                      %id. query gene identical to target Bicolor damselfish gene
    493                                 Bicolor damselfish Gene-order conservation score
    494                          Bicolor damselfish orthology confidence [0 low, 1 high]
    495                                           Black snub-nosed monkey gene stable ID
    496                                                Black snub-nosed monkey gene name
    497                          Black snub-nosed monkey protein or transcript stable ID
    498                                 Black snub-nosed monkey chromosome/scaffold name
    499                           Black snub-nosed monkey chromosome/scaffold start (bp)
    500                             Black snub-nosed monkey chromosome/scaffold end (bp)
    501                                                   Query protein or transcript ID
    502                                Last common ancestor with Black snub-nosed monkey
    503                                            Black snub-nosed monkey homology type
    504                 %id. target Black snub-nosed monkey gene identical to query gene
    505                 %id. query gene identical to target Black snub-nosed monkey gene
    506                            Black snub-nosed monkey Gene-order conservation score
    507                     Black snub-nosed monkey orthology confidence [0 low, 1 high]
    508                                                        Blue whale gene stable ID
    509                                                             Blue whale gene name
    510                                       Blue whale protein or transcript stable ID
    511                                              Blue whale chromosome/scaffold name
    512                                        Blue whale chromosome/scaffold start (bp)
    513                                          Blue whale chromosome/scaffold end (bp)
    514                                                   Query protein or transcript ID
    515                                             Last common ancestor with Blue whale
    516                                                         Blue whale homology type
    517                              %id. target Blue whale gene identical to query gene
    518                              %id. query gene identical to target Blue whale gene
    519                                         Blue whale Gene-order conservation score
    520                                       Blue whale Whole-genome alignment coverage
    521                                  Blue whale orthology confidence [0 low, 1 high]
    522                                             Blue-ringed sea krait gene stable ID
    523                                                  Blue-ringed sea krait gene name
    524                            Blue-ringed sea krait protein or transcript stable ID
    525                                   Blue-ringed sea krait chromosome/scaffold name
    526                             Blue-ringed sea krait chromosome/scaffold start (bp)
    527                               Blue-ringed sea krait chromosome/scaffold end (bp)
    528                                                   Query protein or transcript ID
    529                                  Last common ancestor with Blue-ringed sea krait
    530                                              Blue-ringed sea krait homology type
    531                   %id. target Blue-ringed sea krait gene identical to query gene
    532                   %id. query gene identical to target Blue-ringed sea krait gene
    533                              Blue-ringed sea krait Gene-order conservation score
    534                       Blue-ringed sea krait orthology confidence [0 low, 1 high]
    535                                          Bolivian squirrel monkey gene stable ID
    536                                               Bolivian squirrel monkey gene name
    537                         Bolivian squirrel monkey protein or transcript stable ID
    538                                Bolivian squirrel monkey chromosome/scaffold name
    539                          Bolivian squirrel monkey chromosome/scaffold start (bp)
    540                            Bolivian squirrel monkey chromosome/scaffold end (bp)
    541                                                   Query protein or transcript ID
    542                               Last common ancestor with Bolivian squirrel monkey
    543                                           Bolivian squirrel monkey homology type
    544                %id. target Bolivian squirrel monkey gene identical to query gene
    545                %id. query gene identical to target Bolivian squirrel monkey gene
    546                           Bolivian squirrel monkey Gene-order conservation score
    547                    Bolivian squirrel monkey orthology confidence [0 low, 1 high]
    548                                                            Bonobo gene stable ID
    549                                                                 Bonobo gene name
    550                                           Bonobo protein or transcript stable ID
    551                                                  Bonobo chromosome/scaffold name
    552                                            Bonobo chromosome/scaffold start (bp)
    553                                              Bonobo chromosome/scaffold end (bp)
    554                                                   Query protein or transcript ID
    555                                                 Last common ancestor with Bonobo
    556                                                             Bonobo homology type
    557                                  %id. target Bonobo gene identical to query gene
    558                                  %id. query gene identical to target Bonobo gene
    559                                             Bonobo Gene-order conservation score
    560                                           Bonobo Whole-genome alignment coverage
    561                                      Bonobo orthology confidence [0 low, 1 high]
    562                                                       Brown trout gene stable ID
    563                                                            Brown trout gene name
    564                                      Brown trout protein or transcript stable ID
    565                                             Brown trout chromosome/scaffold name
    566                                       Brown trout chromosome/scaffold start (bp)
    567                                         Brown trout chromosome/scaffold end (bp)
    568                                                   Query protein or transcript ID
    569                                            Last common ancestor with Brown trout
    570                                                        Brown trout homology type
    571                             %id. target Brown trout gene identical to query gene
    572                             %id. query gene identical to target Brown trout gene
    573                                        Brown trout Gene-order conservation score
    574                                 Brown trout orthology confidence [0 low, 1 high]
    575                                             Burton's mouthbrooder gene stable ID
    576                                                  Burton's mouthbrooder gene name
    577                            Burton's mouthbrooder protein or transcript stable ID
    578                                   Burton's mouthbrooder chromosome/scaffold name
    579                             Burton's mouthbrooder chromosome/scaffold start (bp)
    580                               Burton's mouthbrooder chromosome/scaffold end (bp)
    581                                                   Query protein or transcript ID
    582                                  Last common ancestor with Burton's mouthbrooder
    583                                              Burton's mouthbrooder homology type
    584                   %id. target Burton's mouthbrooder gene identical to query gene
    585                   %id. query gene identical to target Burton's mouthbrooder gene
    586                              Burton's mouthbrooder Gene-order conservation score
    587                       Burton's mouthbrooder orthology confidence [0 low, 1 high]
    588                                                          Bushbaby gene stable ID
    589                                                               Bushbaby gene name
    590                                         Bushbaby protein or transcript stable ID
    591                                                Bushbaby chromosome/scaffold name
    592                                          Bushbaby chromosome/scaffold start (bp)
    593                                            Bushbaby chromosome/scaffold end (bp)
    594                                                   Query protein or transcript ID
    595                                               Last common ancestor with Bushbaby
    596                                                           Bushbaby homology type
    597                                %id. target Bushbaby gene identical to query gene
    598                                %id. query gene identical to target Bushbaby gene
    599                                           Bushbaby Gene-order conservation score
    600                                    Bushbaby orthology confidence [0 low, 1 high]
    601                                                    C.intestinalis gene stable ID
    602                                                         C.intestinalis gene name
    603                                   C.intestinalis protein or transcript stable ID
    604                                          C.intestinalis chromosome/scaffold name
    605                                    C.intestinalis chromosome/scaffold start (bp)
    606                                      C.intestinalis chromosome/scaffold end (bp)
    607                                                   Query protein or transcript ID
    608                                         Last common ancestor with C.intestinalis
    609                                                     C.intestinalis homology type
    610                          %id. target C.intestinalis gene identical to query gene
    611                          %id. query gene identical to target C.intestinalis gene
    612                              C.intestinalis orthology confidence [0 low, 1 high]
    613                                                        C.savignyi gene stable ID
    614                                                             C.savignyi gene name
    615                                       C.savignyi protein or transcript stable ID
    616                                              C.savignyi chromosome/scaffold name
    617                                        C.savignyi chromosome/scaffold start (bp)
    618                                          C.savignyi chromosome/scaffold end (bp)
    619                                                   Query protein or transcript ID
    620                                             Last common ancestor with C.savignyi
    621                                                         C.savignyi homology type
    622                              %id. target C.savignyi gene identical to query gene
    623                              %id. query gene identical to target C.savignyi gene
    624                                  C.savignyi orthology confidence [0 low, 1 high]
    625                               Caenorhabditis elegans (PRJNA13758) gene stable ID
    626                                    Caenorhabditis elegans (PRJNA13758) gene name
    627              Caenorhabditis elegans (PRJNA13758) protein or transcript stable ID
    628                     Caenorhabditis elegans (PRJNA13758) chromosome/scaffold name
    629               Caenorhabditis elegans (PRJNA13758) chromosome/scaffold start (bp)
    630                 Caenorhabditis elegans (PRJNA13758) chromosome/scaffold end (bp)
    631                                                   Query protein or transcript ID
    632                    Last common ancestor with Caenorhabditis elegans (PRJNA13758)
    633                                Caenorhabditis elegans (PRJNA13758) homology type
    634     %id. target Caenorhabditis elegans (PRJNA13758) gene identical to query gene
    635     %id. query gene identical to target Caenorhabditis elegans (PRJNA13758) gene
    636         Caenorhabditis elegans (PRJNA13758) orthology confidence [0 low, 1 high]
    637                                                               Cat gene stable ID
    638                                                                    Cat gene name
    639                                              Cat protein or transcript stable ID
    640                                                     Cat chromosome/scaffold name
    641                                               Cat chromosome/scaffold start (bp)
    642                                                 Cat chromosome/scaffold end (bp)
    643                                                   Query protein or transcript ID
    644                                                    Last common ancestor with Cat
    645                                                                Cat homology type
    646                                     %id. target Cat gene identical to query gene
    647                                     %id. query gene identical to target Cat gene
    648                                                Cat Gene-order conservation score
    649                                              Cat Whole-genome alignment coverage
    650                                         Cat orthology confidence [0 low, 1 high]
    651                                                   Chacoan peccary gene stable ID
    652                                                        Chacoan peccary gene name
    653                                  Chacoan peccary protein or transcript stable ID
    654                                         Chacoan peccary chromosome/scaffold name
    655                                   Chacoan peccary chromosome/scaffold start (bp)
    656                                     Chacoan peccary chromosome/scaffold end (bp)
    657                                                   Query protein or transcript ID
    658                                        Last common ancestor with Chacoan peccary
    659                                                    Chacoan peccary homology type
    660                         %id. target Chacoan peccary gene identical to query gene
    661                         %id. query gene identical to target Chacoan peccary gene
    662                                    Chacoan peccary Gene-order conservation score
    663                                  Chacoan peccary Whole-genome alignment coverage
    664                             Chacoan peccary orthology confidence [0 low, 1 high]
    665                                               Channel bull blenny gene stable ID
    666                                                    Channel bull blenny gene name
    667                              Channel bull blenny protein or transcript stable ID
    668                                     Channel bull blenny chromosome/scaffold name
    669                               Channel bull blenny chromosome/scaffold start (bp)
    670                                 Channel bull blenny chromosome/scaffold end (bp)
    671                                                   Query protein or transcript ID
    672                                    Last common ancestor with Channel bull blenny
    673                                                Channel bull blenny homology type
    674                     %id. target Channel bull blenny gene identical to query gene
    675                     %id. query gene identical to target Channel bull blenny gene
    676                                Channel bull blenny Gene-order conservation score
    677                         Channel bull blenny orthology confidence [0 low, 1 high]
    678                                                   Channel catfish gene stable ID
    679                                                        Channel catfish gene name
    680                                  Channel catfish protein or transcript stable ID
    681                                         Channel catfish chromosome/scaffold name
    682                                   Channel catfish chromosome/scaffold start (bp)
    683                                     Channel catfish chromosome/scaffold end (bp)
    684                                                   Query protein or transcript ID
    685                                        Last common ancestor with Channel catfish
    686                                                    Channel catfish homology type
    687                         %id. target Channel catfish gene identical to query gene
    688                         %id. query gene identical to target Channel catfish gene
    689                                    Channel catfish Gene-order conservation score
    690                             Channel catfish orthology confidence [0 low, 1 high]
    691                                                           Chicken gene stable ID
    692                                                                Chicken gene name
    693                                          Chicken protein or transcript stable ID
    694                                                 Chicken chromosome/scaffold name
    695                                           Chicken chromosome/scaffold start (bp)
    696                                             Chicken chromosome/scaffold end (bp)
    697                                                   Query protein or transcript ID
    698                                                Last common ancestor with Chicken
    699                                                            Chicken homology type
    700                                 %id. target Chicken gene identical to query gene
    701                                 %id. query gene identical to target Chicken gene
    702                                            Chicken Gene-order conservation score
    703                                     Chicken orthology confidence [0 low, 1 high]
    704                                                        Chimpanzee gene stable ID
    705                                                             Chimpanzee gene name
    706                                       Chimpanzee protein or transcript stable ID
    707                                              Chimpanzee chromosome/scaffold name
    708                                        Chimpanzee chromosome/scaffold start (bp)
    709                                          Chimpanzee chromosome/scaffold end (bp)
    710                                                   Query protein or transcript ID
    711                                             Last common ancestor with Chimpanzee
    712                                                         Chimpanzee homology type
    713                              %id. target Chimpanzee gene identical to query gene
    714                              %id. query gene identical to target Chimpanzee gene
    715                                         Chimpanzee Gene-order conservation score
    716                                       Chimpanzee Whole-genome alignment coverage
    717                                  Chimpanzee orthology confidence [0 low, 1 high]
    718                                           Chinese hamster CHOK1GS gene stable ID
    719                                                Chinese hamster CHOK1GS gene name
    720                          Chinese hamster CHOK1GS protein or transcript stable ID
    721                                 Chinese hamster CHOK1GS chromosome/scaffold name
    722                           Chinese hamster CHOK1GS chromosome/scaffold start (bp)
    723                             Chinese hamster CHOK1GS chromosome/scaffold end (bp)
    724                                                   Query protein or transcript ID
    725                                Last common ancestor with Chinese hamster CHOK1GS
    726                                            Chinese hamster CHOK1GS homology type
    727                 %id. target Chinese hamster CHOK1GS gene identical to query gene
    728                 %id. query gene identical to target Chinese hamster CHOK1GS gene
    729                            Chinese hamster CHOK1GS Gene-order conservation score
    730                          Chinese hamster CHOK1GS Whole-genome alignment coverage
    731                     Chinese hamster CHOK1GS orthology confidence [0 low, 1 high]
    732                                                    Chinese medaka gene stable ID
    733                                                         Chinese medaka gene name
    734                                   Chinese medaka protein or transcript stable ID
    735                                          Chinese medaka chromosome/scaffold name
    736                                    Chinese medaka chromosome/scaffold start (bp)
    737                                      Chinese medaka chromosome/scaffold end (bp)
    738                                                   Query protein or transcript ID
    739                                         Last common ancestor with Chinese medaka
    740                                                     Chinese medaka homology type
    741                          %id. target Chinese medaka gene identical to query gene
    742                          %id. query gene identical to target Chinese medaka gene
    743                                     Chinese medaka Gene-order conservation score
    744                              Chinese medaka orthology confidence [0 low, 1 high]
    745                                          Chinese softshell turtle gene stable ID
    746                                               Chinese softshell turtle gene name
    747                         Chinese softshell turtle protein or transcript stable ID
    748                                Chinese softshell turtle chromosome/scaffold name
    749                          Chinese softshell turtle chromosome/scaffold start (bp)
    750                            Chinese softshell turtle chromosome/scaffold end (bp)
    751                                                   Query protein or transcript ID
    752                               Last common ancestor with Chinese softshell turtle
    753                                           Chinese softshell turtle homology type
    754                %id. target Chinese softshell turtle gene identical to query gene
    755                %id. query gene identical to target Chinese softshell turtle gene
    756                           Chinese softshell turtle Gene-order conservation score
    757                    Chinese softshell turtle orthology confidence [0 low, 1 high]
    758                                                    Chinook salmon gene stable ID
    759                                                         Chinook salmon gene name
    760                                   Chinook salmon protein or transcript stable ID
    761                                          Chinook salmon chromosome/scaffold name
    762                                    Chinook salmon chromosome/scaffold start (bp)
    763                                      Chinook salmon chromosome/scaffold end (bp)
    764                                                   Query protein or transcript ID
    765                                         Last common ancestor with Chinook salmon
    766                                                     Chinook salmon homology type
    767                          %id. target Chinook salmon gene identical to query gene
    768                          %id. query gene identical to target Chinook salmon gene
    769                                     Chinook salmon Gene-order conservation score
    770                              Chinook salmon orthology confidence [0 low, 1 high]
    771                                                    Climbing perch gene stable ID
    772                                                         Climbing perch gene name
    773                                   Climbing perch protein or transcript stable ID
    774                                          Climbing perch chromosome/scaffold name
    775                                    Climbing perch chromosome/scaffold start (bp)
    776                                      Climbing perch chromosome/scaffold end (bp)
    777                                                   Query protein or transcript ID
    778                                         Last common ancestor with Climbing perch
    779                                                     Climbing perch homology type
    780                          %id. target Climbing perch gene identical to query gene
    781                          %id. query gene identical to target Climbing perch gene
    782                                     Climbing perch Gene-order conservation score
    783                              Climbing perch orthology confidence [0 low, 1 high]
    784                                                 Clown anemonefish gene stable ID
    785                                                      Clown anemonefish gene name
    786                                Clown anemonefish protein or transcript stable ID
    787                                       Clown anemonefish chromosome/scaffold name
    788                                 Clown anemonefish chromosome/scaffold start (bp)
    789                                   Clown anemonefish chromosome/scaffold end (bp)
    790                                                   Query protein or transcript ID
    791                                      Last common ancestor with Clown anemonefish
    792                                                  Clown anemonefish homology type
    793                       %id. target Clown anemonefish gene identical to query gene
    794                       %id. query gene identical to target Clown anemonefish gene
    795                                  Clown anemonefish Gene-order conservation score
    796                           Clown anemonefish orthology confidence [0 low, 1 high]
    797                                                        Coelacanth gene stable ID
    798                                                             Coelacanth gene name
    799                                       Coelacanth protein or transcript stable ID
    800                                              Coelacanth chromosome/scaffold name
    801                                        Coelacanth chromosome/scaffold start (bp)
    802                                          Coelacanth chromosome/scaffold end (bp)
    803                                                   Query protein or transcript ID
    804                                             Last common ancestor with Coelacanth
    805                                                         Coelacanth homology type
    806                              %id. target Coelacanth gene identical to query gene
    807                              %id. query gene identical to target Coelacanth gene
    808                                         Coelacanth Gene-order conservation score
    809                                  Coelacanth orthology confidence [0 low, 1 high]
    810                                                       Coho salmon gene stable ID
    811                                                            Coho salmon gene name
    812                                      Coho salmon protein or transcript stable ID
    813                                             Coho salmon chromosome/scaffold name
    814                                       Coho salmon chromosome/scaffold start (bp)
    815                                         Coho salmon chromosome/scaffold end (bp)
    816                                                   Query protein or transcript ID
    817                                            Last common ancestor with Coho salmon
    818                                                        Coho salmon homology type
    819                             %id. target Coho salmon gene identical to query gene
    820                             %id. query gene identical to target Coho salmon gene
    821                                        Coho salmon Gene-order conservation score
    822                                 Coho salmon orthology confidence [0 low, 1 high]
    823                                               Collared flycatcher gene stable ID
    824                                                    Collared flycatcher gene name
    825                              Collared flycatcher protein or transcript stable ID
    826                                     Collared flycatcher chromosome/scaffold name
    827                               Collared flycatcher chromosome/scaffold start (bp)
    828                                 Collared flycatcher chromosome/scaffold end (bp)
    829                                                   Query protein or transcript ID
    830                                    Last common ancestor with Collared flycatcher
    831                                                Collared flycatcher homology type
    832                     %id. target Collared flycatcher gene identical to query gene
    833                     %id. query gene identical to target Collared flycatcher gene
    834                                Collared flycatcher Gene-order conservation score
    835                         Collared flycatcher orthology confidence [0 low, 1 high]
    836                                                     Common canary gene stable ID
    837                                                          Common canary gene name
    838                                    Common canary protein or transcript stable ID
    839                                           Common canary chromosome/scaffold name
    840                                     Common canary chromosome/scaffold start (bp)
    841                                       Common canary chromosome/scaffold end (bp)
    842                                                   Query protein or transcript ID
    843                                          Last common ancestor with Common canary
    844                                                      Common canary homology type
    845                           %id. target Common canary gene identical to query gene
    846                           %id. query gene identical to target Common canary gene
    847                                      Common canary Gene-order conservation score
    848                               Common canary orthology confidence [0 low, 1 high]
    849                                                       Common carp gene stable ID
    850                                                            Common carp gene name
    851                                      Common carp protein or transcript stable ID
    852                                             Common carp chromosome/scaffold name
    853                                       Common carp chromosome/scaffold start (bp)
    854                                         Common carp chromosome/scaffold end (bp)
    855                                                   Query protein or transcript ID
    856                                            Last common ancestor with Common carp
    857                                                        Common carp homology type
    858                             %id. target Common carp gene identical to query gene
    859                             %id. query gene identical to target Common carp gene
    860                                        Common carp Gene-order conservation score
    861                                 Common carp orthology confidence [0 low, 1 high]
    862                                                Common wall lizard gene stable ID
    863                                                     Common wall lizard gene name
    864                               Common wall lizard protein or transcript stable ID
    865                                      Common wall lizard chromosome/scaffold name
    866                                Common wall lizard chromosome/scaffold start (bp)
    867                                  Common wall lizard chromosome/scaffold end (bp)
    868                                                   Query protein or transcript ID
    869                                     Last common ancestor with Common wall lizard
    870                                                 Common wall lizard homology type
    871                      %id. target Common wall lizard gene identical to query gene
    872                      %id. query gene identical to target Common wall lizard gene
    873                                 Common wall lizard Gene-order conservation score
    874                          Common wall lizard orthology confidence [0 low, 1 high]
    875                                                     Common wombat gene stable ID
    876                                                          Common wombat gene name
    877                                    Common wombat protein or transcript stable ID
    878                                           Common wombat chromosome/scaffold name
    879                                     Common wombat chromosome/scaffold start (bp)
    880                                       Common wombat chromosome/scaffold end (bp)
    881                                                   Query protein or transcript ID
    882                                          Last common ancestor with Common wombat
    883                                                      Common wombat homology type
    884                           %id. target Common wombat gene identical to query gene
    885                           %id. query gene identical to target Common wombat gene
    886                                      Common wombat Gene-order conservation score
    887                               Common wombat orthology confidence [0 low, 1 high]
    888                                                 Coquerel's sifaka gene stable ID
    889                                                      Coquerel's sifaka gene name
    890                                Coquerel's sifaka protein or transcript stable ID
    891                                       Coquerel's sifaka chromosome/scaffold name
    892                                 Coquerel's sifaka chromosome/scaffold start (bp)
    893                                   Coquerel's sifaka chromosome/scaffold end (bp)
    894                                                   Query protein or transcript ID
    895                                      Last common ancestor with Coquerel's sifaka
    896                                                  Coquerel's sifaka homology type
    897                       %id. target Coquerel's sifaka gene identical to query gene
    898                       %id. query gene identical to target Coquerel's sifaka gene
    899                                  Coquerel's sifaka Gene-order conservation score
    900                           Coquerel's sifaka orthology confidence [0 low, 1 high]
    901                                                               Cow gene stable ID
    902                                                                    Cow gene name
    903                                              Cow protein or transcript stable ID
    904                                                     Cow chromosome/scaffold name
    905                                               Cow chromosome/scaffold start (bp)
    906                                                 Cow chromosome/scaffold end (bp)
    907                                                   Query protein or transcript ID
    908                                                    Last common ancestor with Cow
    909                                                                Cow homology type
    910                                     %id. target Cow gene identical to query gene
    911                                     %id. query gene identical to target Cow gene
    912                                                Cow Gene-order conservation score
    913                                              Cow Whole-genome alignment coverage
    914                                         Cow orthology confidence [0 low, 1 high]
    915                                               Crab-eating macaque gene stable ID
    916                                                    Crab-eating macaque gene name
    917                              Crab-eating macaque protein or transcript stable ID
    918                                     Crab-eating macaque chromosome/scaffold name
    919                               Crab-eating macaque chromosome/scaffold start (bp)
    920                                 Crab-eating macaque chromosome/scaffold end (bp)
    921                                                   Query protein or transcript ID
    922                                    Last common ancestor with Crab-eating macaque
    923                                                Crab-eating macaque homology type
    924                     %id. target Crab-eating macaque gene identical to query gene
    925                     %id. query gene identical to target Crab-eating macaque gene
    926                                Crab-eating macaque Gene-order conservation score
    927                              Crab-eating macaque Whole-genome alignment coverage
    928                         Crab-eating macaque orthology confidence [0 low, 1 high]
    929                                                              Degu gene stable ID
    930                                                                   Degu gene name
    931                                             Degu protein or transcript stable ID
    932                                                    Degu chromosome/scaffold name
    933                                              Degu chromosome/scaffold start (bp)
    934                                                Degu chromosome/scaffold end (bp)
    935                                                   Query protein or transcript ID
    936                                                   Last common ancestor with Degu
    937                                                               Degu homology type
    938                                    %id. target Degu gene identical to query gene
    939                                    %id. query gene identical to target Degu gene
    940                                               Degu Gene-order conservation score
    941                                        Degu orthology confidence [0 low, 1 high]
    942                                                  Denticle herring gene stable ID
    943                                                       Denticle herring gene name
    944                                 Denticle herring protein or transcript stable ID
    945                                        Denticle herring chromosome/scaffold name
    946                                  Denticle herring chromosome/scaffold start (bp)
    947                                    Denticle herring chromosome/scaffold end (bp)
    948                                                   Query protein or transcript ID
    949                                       Last common ancestor with Denticle herring
    950                                                   Denticle herring homology type
    951                        %id. target Denticle herring gene identical to query gene
    952                        %id. query gene identical to target Denticle herring gene
    953                                   Denticle herring Gene-order conservation score
    954                            Denticle herring orthology confidence [0 low, 1 high]
    955                                                             Dingo gene stable ID
    956                                                                  Dingo gene name
    957                                            Dingo protein or transcript stable ID
    958                                                   Dingo chromosome/scaffold name
    959                                             Dingo chromosome/scaffold start (bp)
    960                                               Dingo chromosome/scaffold end (bp)
    961                                                   Query protein or transcript ID
    962                                                  Last common ancestor with Dingo
    963                                                              Dingo homology type
    964                                   %id. target Dingo gene identical to query gene
    965                                   %id. query gene identical to target Dingo gene
    966                                              Dingo Gene-order conservation score
    967                                            Dingo Whole-genome alignment coverage
    968                                       Dingo orthology confidence [0 low, 1 high]
    969                                                               Dog gene stable ID
    970                                                                    Dog gene name
    971                                              Dog protein or transcript stable ID
    972                                                     Dog chromosome/scaffold name
    973                                               Dog chromosome/scaffold start (bp)
    974                                                 Dog chromosome/scaffold end (bp)
    975                                                   Query protein or transcript ID
    976                                                    Last common ancestor with Dog
    977                                                                Dog homology type
    978                                     %id. target Dog gene identical to query gene
    979                                     %id. query gene identical to target Dog gene
    980                                                Dog Gene-order conservation score
    981                                              Dog Whole-genome alignment coverage
    982                                         Dog orthology confidence [0 low, 1 high]
    983                                                           Dolphin gene stable ID
    984                                                                Dolphin gene name
    985                                          Dolphin protein or transcript stable ID
    986                                                 Dolphin chromosome/scaffold name
    987                                           Dolphin chromosome/scaffold start (bp)
    988                                             Dolphin chromosome/scaffold end (bp)
    989                                                   Query protein or transcript ID
    990                                                Last common ancestor with Dolphin
    991                                                            Dolphin homology type
    992                                 %id. target Dolphin gene identical to query gene
    993                                 %id. query gene identical to target Dolphin gene
    994                                            Dolphin Gene-order conservation score
    995                                     Dolphin orthology confidence [0 low, 1 high]
    996                                                      Domestic yak gene stable ID
    997                                                           Domestic yak gene name
    998                                     Domestic yak protein or transcript stable ID
    999                                            Domestic yak chromosome/scaffold name
    1000                                     Domestic yak chromosome/scaffold start (bp)
    1001                                       Domestic yak chromosome/scaffold end (bp)
    1002                                                  Query protein or transcript ID
    1003                                          Last common ancestor with Domestic yak
    1004                                                      Domestic yak homology type
    1005                           %id. target Domestic yak gene identical to query gene
    1006                           %id. query gene identical to target Domestic yak gene
    1007                                      Domestic yak Gene-order conservation score
    1008                                    Domestic yak Whole-genome alignment coverage
    1009                               Domestic yak orthology confidence [0 low, 1 high]
    1010                                                           Donkey gene stable ID
    1011                                                                Donkey gene name
    1012                                          Donkey protein or transcript stable ID
    1013                                                 Donkey chromosome/scaffold name
    1014                                           Donkey chromosome/scaffold start (bp)
    1015                                             Donkey chromosome/scaffold end (bp)
    1016                                                  Query protein or transcript ID
    1017                                                Last common ancestor with Donkey
    1018                                                            Donkey homology type
    1019                                 %id. target Donkey gene identical to query gene
    1020                                 %id. query gene identical to target Donkey gene
    1021                                            Donkey Gene-order conservation score
    1022                                     Donkey orthology confidence [0 low, 1 high]
    1023                                                            Drill gene stable ID
    1024                                                                 Drill gene name
    1025                                           Drill protein or transcript stable ID
    1026                                                  Drill chromosome/scaffold name
    1027                                            Drill chromosome/scaffold start (bp)
    1028                                              Drill chromosome/scaffold end (bp)
    1029                                                  Query protein or transcript ID
    1030                                                 Last common ancestor with Drill
    1031                                                             Drill homology type
    1032                                  %id. target Drill gene identical to query gene
    1033                                  %id. query gene identical to target Drill gene
    1034                                             Drill Gene-order conservation score
    1035                                      Drill orthology confidence [0 low, 1 high]
    1036                                          Drosophila melanogaster gene stable ID
    1037                                               Drosophila melanogaster gene name
    1038                         Drosophila melanogaster protein or transcript stable ID
    1039                                Drosophila melanogaster chromosome/scaffold name
    1040                          Drosophila melanogaster chromosome/scaffold start (bp)
    1041                            Drosophila melanogaster chromosome/scaffold end (bp)
    1042                                                  Query protein or transcript ID
    1043                               Last common ancestor with Drosophila melanogaster
    1044                                           Drosophila melanogaster homology type
    1045                %id. target Drosophila melanogaster gene identical to query gene
    1046                %id. query gene identical to target Drosophila melanogaster gene
    1047                    Drosophila melanogaster orthology confidence [0 low, 1 high]
    1048                                                             Duck gene stable ID
    1049                                                                  Duck gene name
    1050                                            Duck protein or transcript stable ID
    1051                                                   Duck chromosome/scaffold name
    1052                                             Duck chromosome/scaffold start (bp)
    1053                                               Duck chromosome/scaffold end (bp)
    1054                                                  Query protein or transcript ID
    1055                                                  Last common ancestor with Duck
    1056                                                              Duck homology type
    1057                                   %id. target Duck gene identical to query gene
    1058                                   %id. query gene identical to target Duck gene
    1059                                              Duck Gene-order conservation score
    1060                                       Duck orthology confidence [0 low, 1 high]
    1061                                              Eastern brown snake gene stable ID
    1062                                                   Eastern brown snake gene name
    1063                             Eastern brown snake protein or transcript stable ID
    1064                                    Eastern brown snake chromosome/scaffold name
    1065                              Eastern brown snake chromosome/scaffold start (bp)
    1066                                Eastern brown snake chromosome/scaffold end (bp)
    1067                                                  Query protein or transcript ID
    1068                                   Last common ancestor with Eastern brown snake
    1069                                               Eastern brown snake homology type
    1070                    %id. target Eastern brown snake gene identical to query gene
    1071                    %id. query gene identical to target Eastern brown snake gene
    1072                               Eastern brown snake Gene-order conservation score
    1073                        Eastern brown snake orthology confidence [0 low, 1 high]
    1074                                                    Eastern happy gene stable ID
    1075                                                         Eastern happy gene name
    1076                                   Eastern happy protein or transcript stable ID
    1077                                          Eastern happy chromosome/scaffold name
    1078                                    Eastern happy chromosome/scaffold start (bp)
    1079                                      Eastern happy chromosome/scaffold end (bp)
    1080                                                  Query protein or transcript ID
    1081                                         Last common ancestor with Eastern happy
    1082                                                     Eastern happy homology type
    1083                          %id. target Eastern happy gene identical to query gene
    1084                          %id. query gene identical to target Eastern happy gene
    1085                                     Eastern happy Gene-order conservation score
    1086                              Eastern happy orthology confidence [0 low, 1 high]
    1087                                                     Electric eel gene stable ID
    1088                                                          Electric eel gene name
    1089                                    Electric eel protein or transcript stable ID
    1090                                           Electric eel chromosome/scaffold name
    1091                                     Electric eel chromosome/scaffold start (bp)
    1092                                       Electric eel chromosome/scaffold end (bp)
    1093                                                  Query protein or transcript ID
    1094                                          Last common ancestor with Electric eel
    1095                                                      Electric eel homology type
    1096                           %id. target Electric eel gene identical to query gene
    1097                           %id. query gene identical to target Electric eel gene
    1098                                      Electric eel Gene-order conservation score
    1099                               Electric eel orthology confidence [0 low, 1 high]
    1100                                                         Elephant gene stable ID
    1101                                                              Elephant gene name
    1102                                        Elephant protein or transcript stable ID
    1103                                               Elephant chromosome/scaffold name
    1104                                         Elephant chromosome/scaffold start (bp)
    1105                                           Elephant chromosome/scaffold end (bp)
    1106                                                  Query protein or transcript ID
    1107                                              Last common ancestor with Elephant
    1108                                                          Elephant homology type
    1109                               %id. target Elephant gene identical to query gene
    1110                               %id. query gene identical to target Elephant gene
    1111                                          Elephant Gene-order conservation score
    1112                                        Elephant Whole-genome alignment coverage
    1113                                   Elephant orthology confidence [0 low, 1 high]
    1114                                                   Elephant shark gene stable ID
    1115                                                        Elephant shark gene name
    1116                                  Elephant shark protein or transcript stable ID
    1117                                         Elephant shark chromosome/scaffold name
    1118                                   Elephant shark chromosome/scaffold start (bp)
    1119                                     Elephant shark chromosome/scaffold end (bp)
    1120                                                  Query protein or transcript ID
    1121                                        Last common ancestor with Elephant shark
    1122                                                    Elephant shark homology type
    1123                         %id. target Elephant shark gene identical to query gene
    1124                         %id. query gene identical to target Elephant shark gene
    1125                             Elephant shark orthology confidence [0 low, 1 high]
    1126                                            Eurasian red squirrel gene stable ID
    1127                                                 Eurasian red squirrel gene name
    1128                           Eurasian red squirrel protein or transcript stable ID
    1129                                  Eurasian red squirrel chromosome/scaffold name
    1130                            Eurasian red squirrel chromosome/scaffold start (bp)
    1131                              Eurasian red squirrel chromosome/scaffold end (bp)
    1132                                                  Query protein or transcript ID
    1133                                 Last common ancestor with Eurasian red squirrel
    1134                                             Eurasian red squirrel homology type
    1135                  %id. target Eurasian red squirrel gene identical to query gene
    1136                  %id. query gene identical to target Eurasian red squirrel gene
    1137                             Eurasian red squirrel Gene-order conservation score
    1138                           Eurasian red squirrel Whole-genome alignment coverage
    1139                      Eurasian red squirrel orthology confidence [0 low, 1 high]
    1140                                                 European seabass gene stable ID
    1141                                                      European seabass gene name
    1142                                European seabass protein or transcript stable ID
    1143                                       European seabass chromosome/scaffold name
    1144                                 European seabass chromosome/scaffold start (bp)
    1145                                   European seabass chromosome/scaffold end (bp)
    1146                                                  Query protein or transcript ID
    1147                                      Last common ancestor with European seabass
    1148                                                  European seabass homology type
    1149                       %id. target European seabass gene identical to query gene
    1150                       %id. query gene identical to target European seabass gene
    1151                                  European seabass Gene-order conservation score
    1152                           European seabass orthology confidence [0 low, 1 high]
    1153                                                           Ferret gene stable ID
    1154                                                                Ferret gene name
    1155                                          Ferret protein or transcript stable ID
    1156                                                 Ferret chromosome/scaffold name
    1157                                           Ferret chromosome/scaffold start (bp)
    1158                                             Ferret chromosome/scaffold end (bp)
    1159                                                  Query protein or transcript ID
    1160                                                Last common ancestor with Ferret
    1161                                                            Ferret homology type
    1162                                 %id. target Ferret gene identical to query gene
    1163                                 %id. query gene identical to target Ferret gene
    1164                                            Ferret Gene-order conservation score
    1165                                     Ferret orthology confidence [0 low, 1 high]
    1166                                                             Fugu gene stable ID
    1167                                                                  Fugu gene name
    1168                                            Fugu protein or transcript stable ID
    1169                                                   Fugu chromosome/scaffold name
    1170                                             Fugu chromosome/scaffold start (bp)
    1171                                               Fugu chromosome/scaffold end (bp)
    1172                                                  Query protein or transcript ID
    1173                                                  Last common ancestor with Fugu
    1174                                                              Fugu homology type
    1175                                   %id. target Fugu gene identical to query gene
    1176                                   %id. query gene identical to target Fugu gene
    1177                                              Fugu Gene-order conservation score
    1178                                       Fugu orthology confidence [0 low, 1 high]
    1179                                                      Giant panda gene stable ID
    1180                                                           Giant panda gene name
    1181                                     Giant panda protein or transcript stable ID
    1182                                            Giant panda chromosome/scaffold name
    1183                                      Giant panda chromosome/scaffold start (bp)
    1184                                        Giant panda chromosome/scaffold end (bp)
    1185                                                  Query protein or transcript ID
    1186                                           Last common ancestor with Giant panda
    1187                                                       Giant panda homology type
    1188                            %id. target Giant panda gene identical to query gene
    1189                            %id. query gene identical to target Giant panda gene
    1190                                       Giant panda Gene-order conservation score
    1191                                Giant panda orthology confidence [0 low, 1 high]
    1192                                                           Gibbon gene stable ID
    1193                                                                Gibbon gene name
    1194                                          Gibbon protein or transcript stable ID
    1195                                                 Gibbon chromosome/scaffold name
    1196                                           Gibbon chromosome/scaffold start (bp)
    1197                                             Gibbon chromosome/scaffold end (bp)
    1198                                                  Query protein or transcript ID
    1199                                                Last common ancestor with Gibbon
    1200                                                            Gibbon homology type
    1201                                 %id. target Gibbon gene identical to query gene
    1202                                 %id. query gene identical to target Gibbon gene
    1203                                            Gibbon Gene-order conservation score
    1204                                          Gibbon Whole-genome alignment coverage
    1205                                     Gibbon orthology confidence [0 low, 1 high]
    1206                                                Gilthead seabream gene stable ID
    1207                                                     Gilthead seabream gene name
    1208                               Gilthead seabream protein or transcript stable ID
    1209                                      Gilthead seabream chromosome/scaffold name
    1210                                Gilthead seabream chromosome/scaffold start (bp)
    1211                                  Gilthead seabream chromosome/scaffold end (bp)
    1212                                                  Query protein or transcript ID
    1213                                     Last common ancestor with Gilthead seabream
    1214                                                 Gilthead seabream homology type
    1215                      %id. target Gilthead seabream gene identical to query gene
    1216                      %id. query gene identical to target Gilthead seabream gene
    1217                                 Gilthead seabream Gene-order conservation score
    1218                          Gilthead seabream orthology confidence [0 low, 1 high]
    1219                                                             Goat gene stable ID
    1220                                                                  Goat gene name
    1221                                            Goat protein or transcript stable ID
    1222                                                   Goat chromosome/scaffold name
    1223                                             Goat chromosome/scaffold start (bp)
    1224                                               Goat chromosome/scaffold end (bp)
    1225                                                  Query protein or transcript ID
    1226                                                  Last common ancestor with Goat
    1227                                                              Goat homology type
    1228                                   %id. target Goat gene identical to query gene
    1229                                   %id. query gene identical to target Goat gene
    1230                                              Goat Gene-order conservation score
    1231                                            Goat Whole-genome alignment coverage
    1232                                       Goat orthology confidence [0 low, 1 high]
    1233                                                   Golden Hamster gene stable ID
    1234                                                        Golden Hamster gene name
    1235                                  Golden Hamster protein or transcript stable ID
    1236                                         Golden Hamster chromosome/scaffold name
    1237                                   Golden Hamster chromosome/scaffold start (bp)
    1238                                     Golden Hamster chromosome/scaffold end (bp)
    1239                                                  Query protein or transcript ID
    1240                                        Last common ancestor with Golden Hamster
    1241                                                    Golden Hamster homology type
    1242                         %id. target Golden Hamster gene identical to query gene
    1243                         %id. query gene identical to target Golden Hamster gene
    1244                                    Golden Hamster Gene-order conservation score
    1245                             Golden Hamster orthology confidence [0 low, 1 high]
    1246                                                     Golden eagle gene stable ID
    1247                                                          Golden eagle gene name
    1248                                    Golden eagle protein or transcript stable ID
    1249                                           Golden eagle chromosome/scaffold name
    1250                                     Golden eagle chromosome/scaffold start (bp)
    1251                                       Golden eagle chromosome/scaffold end (bp)
    1252                                                  Query protein or transcript ID
    1253                                          Last common ancestor with Golden eagle
    1254                                                      Golden eagle homology type
    1255                           %id. target Golden eagle gene identical to query gene
    1256                           %id. query gene identical to target Golden eagle gene
    1257                                      Golden eagle Gene-order conservation score
    1258                               Golden eagle orthology confidence [0 low, 1 high]
    1259                                         Golden snub-nosed monkey gene stable ID
    1260                                              Golden snub-nosed monkey gene name
    1261                        Golden snub-nosed monkey protein or transcript stable ID
    1262                               Golden snub-nosed monkey chromosome/scaffold name
    1263                         Golden snub-nosed monkey chromosome/scaffold start (bp)
    1264                           Golden snub-nosed monkey chromosome/scaffold end (bp)
    1265                                                  Query protein or transcript ID
    1266                              Last common ancestor with Golden snub-nosed monkey
    1267                                          Golden snub-nosed monkey homology type
    1268               %id. target Golden snub-nosed monkey gene identical to query gene
    1269               %id. query gene identical to target Golden snub-nosed monkey gene
    1270                          Golden snub-nosed monkey Gene-order conservation score
    1271                   Golden snub-nosed monkey orthology confidence [0 low, 1 high]
    1272                                               Golden-line barbel gene stable ID
    1273                                                    Golden-line barbel gene name
    1274                              Golden-line barbel protein or transcript stable ID
    1275                                     Golden-line barbel chromosome/scaffold name
    1276                               Golden-line barbel chromosome/scaffold start (bp)
    1277                                 Golden-line barbel chromosome/scaffold end (bp)
    1278                                                  Query protein or transcript ID
    1279                                    Last common ancestor with Golden-line barbel
    1280                                                Golden-line barbel homology type
    1281                     %id. target Golden-line barbel gene identical to query gene
    1282                     %id. query gene identical to target Golden-line barbel gene
    1283                                Golden-line barbel Gene-order conservation score
    1284                         Golden-line barbel orthology confidence [0 low, 1 high]
    1285                                                         Goldfish gene stable ID
    1286                                                              Goldfish gene name
    1287                                        Goldfish protein or transcript stable ID
    1288                                               Goldfish chromosome/scaffold name
    1289                                         Goldfish chromosome/scaffold start (bp)
    1290                                           Goldfish chromosome/scaffold end (bp)
    1291                                                  Query protein or transcript ID
    1292                                              Last common ancestor with Goldfish
    1293                                                          Goldfish homology type
    1294                               %id. target Goldfish gene identical to query gene
    1295                               %id. query gene identical to target Goldfish gene
    1296                                          Goldfish Gene-order conservation score
    1297                                   Goldfish orthology confidence [0 low, 1 high]
    1298                                       Goodes thornscrub tortoise gene stable ID
    1299                                            Goodes thornscrub tortoise gene name
    1300                      Goodes thornscrub tortoise protein or transcript stable ID
    1301                             Goodes thornscrub tortoise chromosome/scaffold name
    1302                       Goodes thornscrub tortoise chromosome/scaffold start (bp)
    1303                         Goodes thornscrub tortoise chromosome/scaffold end (bp)
    1304                                                  Query protein or transcript ID
    1305                            Last common ancestor with Goodes thornscrub tortoise
    1306                                        Goodes thornscrub tortoise homology type
    1307             %id. target Goodes thornscrub tortoise gene identical to query gene
    1308             %id. query gene identical to target Goodes thornscrub tortoise gene
    1309                        Goodes thornscrub tortoise Gene-order conservation score
    1310                 Goodes thornscrub tortoise orthology confidence [0 low, 1 high]
    1311                                                          Gorilla gene stable ID
    1312                                                               Gorilla gene name
    1313                                         Gorilla protein or transcript stable ID
    1314                                                Gorilla chromosome/scaffold name
    1315                                          Gorilla chromosome/scaffold start (bp)
    1316                                            Gorilla chromosome/scaffold end (bp)
    1317                                                  Query protein or transcript ID
    1318                                               Last common ancestor with Gorilla
    1319                                                           Gorilla homology type
    1320                                %id. target Gorilla gene identical to query gene
    1321                                %id. query gene identical to target Gorilla gene
    1322                                           Gorilla Gene-order conservation score
    1323                                         Gorilla Whole-genome alignment coverage
    1324                                    Gorilla orthology confidence [0 low, 1 high]
    1325                                                        Great Tit gene stable ID
    1326                                                             Great Tit gene name
    1327                                       Great Tit protein or transcript stable ID
    1328                                              Great Tit chromosome/scaffold name
    1329                                        Great Tit chromosome/scaffold start (bp)
    1330                                          Great Tit chromosome/scaffold end (bp)
    1331                                                  Query protein or transcript ID
    1332                                             Last common ancestor with Great Tit
    1333                                                         Great Tit homology type
    1334                              %id. target Great Tit gene identical to query gene
    1335                              %id. query gene identical to target Great Tit gene
    1336                                         Great Tit Gene-order conservation score
    1337                                  Great Tit orthology confidence [0 low, 1 high]
    1338                                                Greater amberjack gene stable ID
    1339                                                     Greater amberjack gene name
    1340                               Greater amberjack protein or transcript stable ID
    1341                                      Greater amberjack chromosome/scaffold name
    1342                                Greater amberjack chromosome/scaffold start (bp)
    1343                                  Greater amberjack chromosome/scaffold end (bp)
    1344                                                  Query protein or transcript ID
    1345                                     Last common ancestor with Greater amberjack
    1346                                                 Greater amberjack homology type
    1347                      %id. target Greater amberjack gene identical to query gene
    1348                      %id. query gene identical to target Greater amberjack gene
    1349                                 Greater amberjack Gene-order conservation score
    1350                          Greater amberjack orthology confidence [0 low, 1 high]
    1351                                             Greater bamboo lemur gene stable ID
    1352                                                  Greater bamboo lemur gene name
    1353                            Greater bamboo lemur protein or transcript stable ID
    1354                                   Greater bamboo lemur chromosome/scaffold name
    1355                             Greater bamboo lemur chromosome/scaffold start (bp)
    1356                               Greater bamboo lemur chromosome/scaffold end (bp)
    1357                                                  Query protein or transcript ID
    1358                                  Last common ancestor with Greater bamboo lemur
    1359                                              Greater bamboo lemur homology type
    1360                   %id. target Greater bamboo lemur gene identical to query gene
    1361                   %id. query gene identical to target Greater bamboo lemur gene
    1362                              Greater bamboo lemur Gene-order conservation score
    1363                       Greater bamboo lemur orthology confidence [0 low, 1 high]
    1364                                            Greater horseshoe bat gene stable ID
    1365                                                 Greater horseshoe bat gene name
    1366                           Greater horseshoe bat protein or transcript stable ID
    1367                                  Greater horseshoe bat chromosome/scaffold name
    1368                            Greater horseshoe bat chromosome/scaffold start (bp)
    1369                              Greater horseshoe bat chromosome/scaffold end (bp)
    1370                                                  Query protein or transcript ID
    1371                                 Last common ancestor with Greater horseshoe bat
    1372                                             Greater horseshoe bat homology type
    1373                  %id. target Greater horseshoe bat gene identical to query gene
    1374                  %id. query gene identical to target Greater horseshoe bat gene
    1375                             Greater horseshoe bat Gene-order conservation score
    1376                           Greater horseshoe bat Whole-genome alignment coverage
    1377                      Greater horseshoe bat orthology confidence [0 low, 1 high]
    1378                                                      Green anole gene stable ID
    1379                                                           Green anole gene name
    1380                                     Green anole protein or transcript stable ID
    1381                                            Green anole chromosome/scaffold name
    1382                                      Green anole chromosome/scaffold start (bp)
    1383                                        Green anole chromosome/scaffold end (bp)
    1384                                                  Query protein or transcript ID
    1385                                           Last common ancestor with Green anole
    1386                                                       Green anole homology type
    1387                            %id. target Green anole gene identical to query gene
    1388                            %id. query gene identical to target Green anole gene
    1389                                       Green anole Gene-order conservation score
    1390                                Green anole orthology confidence [0 low, 1 high]
    1391                                                       Guinea Pig gene stable ID
    1392                                                            Guinea Pig gene name
    1393                                      Guinea Pig protein or transcript stable ID
    1394                                             Guinea Pig chromosome/scaffold name
    1395                                       Guinea Pig chromosome/scaffold start (bp)
    1396                                         Guinea Pig chromosome/scaffold end (bp)
    1397                                                  Query protein or transcript ID
    1398                                            Last common ancestor with Guinea Pig
    1399                                                        Guinea Pig homology type
    1400                             %id. target Guinea Pig gene identical to query gene
    1401                             %id. query gene identical to target Guinea Pig gene
    1402                                        Guinea Pig Gene-order conservation score
    1403                                      Guinea Pig Whole-genome alignment coverage
    1404                                 Guinea Pig orthology confidence [0 low, 1 high]
    1405                                                            Guppy gene stable ID
    1406                                                                 Guppy gene name
    1407                                           Guppy protein or transcript stable ID
    1408                                                  Guppy chromosome/scaffold name
    1409                                            Guppy chromosome/scaffold start (bp)
    1410                                              Guppy chromosome/scaffold end (bp)
    1411                                                  Query protein or transcript ID
    1412                                                 Last common ancestor with Guppy
    1413                                                             Guppy homology type
    1414                                  %id. target Guppy gene identical to query gene
    1415                                  %id. query gene identical to target Guppy gene
    1416                                             Guppy Gene-order conservation score
    1417                                      Guppy orthology confidence [0 low, 1 high]
    1418                                                          Hagfish gene stable ID
    1419                                                               Hagfish gene name
    1420                                         Hagfish protein or transcript stable ID
    1421                                                Hagfish chromosome/scaffold name
    1422                                          Hagfish chromosome/scaffold start (bp)
    1423                                            Hagfish chromosome/scaffold end (bp)
    1424                                                  Query protein or transcript ID
    1425                                               Last common ancestor with Hagfish
    1426                                                           Hagfish homology type
    1427                                %id. target Hagfish gene identical to query gene
    1428                                %id. query gene identical to target Hagfish gene
    1429                                    Hagfish orthology confidence [0 low, 1 high]
    1430                                                         Hedgehog gene stable ID
    1431                                                              Hedgehog gene name
    1432                                        Hedgehog protein or transcript stable ID
    1433                                               Hedgehog chromosome/scaffold name
    1434                                         Hedgehog chromosome/scaffold start (bp)
    1435                                           Hedgehog chromosome/scaffold end (bp)
    1436                                                  Query protein or transcript ID
    1437                                              Last common ancestor with Hedgehog
    1438                                                          Hedgehog homology type
    1439                               %id. target Hedgehog gene identical to query gene
    1440                               %id. query gene identical to target Hedgehog gene
    1441                                          Hedgehog Gene-order conservation score
    1442                                   Hedgehog orthology confidence [0 low, 1 high]
    1443                                                            Horse gene stable ID
    1444                                                                 Horse gene name
    1445                                           Horse protein or transcript stable ID
    1446                                                  Horse chromosome/scaffold name
    1447                                            Horse chromosome/scaffold start (bp)
    1448                                              Horse chromosome/scaffold end (bp)
    1449                                                  Query protein or transcript ID
    1450                                                 Last common ancestor with Horse
    1451                                                             Horse homology type
    1452                                  %id. target Horse gene identical to query gene
    1453                                  %id. query gene identical to target Horse gene
    1454                                             Horse Gene-order conservation score
    1455                                           Horse Whole-genome alignment coverage
    1456                                      Horse orthology confidence [0 low, 1 high]
    1457                                                           Huchen gene stable ID
    1458                                                                Huchen gene name
    1459                                          Huchen protein or transcript stable ID
    1460                                                 Huchen chromosome/scaffold name
    1461                                           Huchen chromosome/scaffold start (bp)
    1462                                             Huchen chromosome/scaffold end (bp)
    1463                                                  Query protein or transcript ID
    1464                                                Last common ancestor with Huchen
    1465                                                            Huchen homology type
    1466                                 %id. target Huchen gene identical to query gene
    1467                                 %id. query gene identical to target Huchen gene
    1468                                            Huchen Gene-order conservation score
    1469                                     Huchen orthology confidence [0 low, 1 high]
    1470                                                            Human gene stable ID
    1471                                                                 Human gene name
    1472                                           Human protein or transcript stable ID
    1473                                                  Human chromosome/scaffold name
    1474                                            Human chromosome/scaffold start (bp)
    1475                                              Human chromosome/scaffold end (bp)
    1476                                                  Query protein or transcript ID
    1477                                                 Last common ancestor with Human
    1478                                                             Human homology type
    1479                                  %id. target Human gene identical to query gene
    1480                                  %id. query gene identical to target Human gene
    1481                                             Human Gene-order conservation score
    1482                                           Human Whole-genome alignment coverage
    1483                                      Human orthology confidence [0 low, 1 high]
    1484                                             Hybrid - Bos Indicus gene stable ID
    1485                                                  Hybrid - Bos Indicus gene name
    1486                            Hybrid - Bos Indicus protein or transcript stable ID
    1487                                   Hybrid - Bos Indicus chromosome/scaffold name
    1488                             Hybrid - Bos Indicus chromosome/scaffold start (bp)
    1489                               Hybrid - Bos Indicus chromosome/scaffold end (bp)
    1490                                                  Query protein or transcript ID
    1491                                  Last common ancestor with Hybrid - Bos Indicus
    1492                                              Hybrid - Bos Indicus homology type
    1493                   %id. target Hybrid - Bos Indicus gene identical to query gene
    1494                   %id. query gene identical to target Hybrid - Bos Indicus gene
    1495                              Hybrid - Bos Indicus Gene-order conservation score
    1496                            Hybrid - Bos Indicus Whole-genome alignment coverage
    1497                       Hybrid - Bos Indicus orthology confidence [0 low, 1 high]
    1498                                                            Hyrax gene stable ID
    1499                                                                 Hyrax gene name
    1500                                           Hyrax protein or transcript stable ID
    1501                                                  Hyrax chromosome/scaffold name
    1502                                            Hyrax chromosome/scaffold start (bp)
    1503                                              Hyrax chromosome/scaffold end (bp)
    1504                                                  Query protein or transcript ID
    1505                                                 Last common ancestor with Hyrax
    1506                                                             Hyrax homology type
    1507                                  %id. target Hyrax gene identical to query gene
    1508                                  %id. query gene identical to target Hyrax gene
    1509                                             Hyrax Gene-order conservation score
    1510                                      Hyrax orthology confidence [0 low, 1 high]
    1511                                                     Indian cobra gene stable ID
    1512                                                          Indian cobra gene name
    1513                                    Indian cobra protein or transcript stable ID
    1514                                           Indian cobra chromosome/scaffold name
    1515                                     Indian cobra chromosome/scaffold start (bp)
    1516                                       Indian cobra chromosome/scaffold end (bp)
    1517                                                  Query protein or transcript ID
    1518                                          Last common ancestor with Indian cobra
    1519                                                      Indian cobra homology type
    1520                           %id. target Indian cobra gene identical to query gene
    1521                           %id. query gene identical to target Indian cobra gene
    1522                                      Indian cobra Gene-order conservation score
    1523                               Indian cobra orthology confidence [0 low, 1 high]
    1524                                                    Indian medaka gene stable ID
    1525                                                         Indian medaka gene name
    1526                                   Indian medaka protein or transcript stable ID
    1527                                          Indian medaka chromosome/scaffold name
    1528                                    Indian medaka chromosome/scaffold start (bp)
    1529                                      Indian medaka chromosome/scaffold end (bp)
    1530                                                  Query protein or transcript ID
    1531                                         Last common ancestor with Indian medaka
    1532                                                     Indian medaka homology type
    1533                          %id. target Indian medaka gene identical to query gene
    1534                          %id. query gene identical to target Indian medaka gene
    1535                                     Indian medaka Gene-order conservation score
    1536                              Indian medaka orthology confidence [0 low, 1 high]
    1537                                             Japanese medaka HdrR gene stable ID
    1538                                                  Japanese medaka HdrR gene name
    1539                            Japanese medaka HdrR protein or transcript stable ID
    1540                                   Japanese medaka HdrR chromosome/scaffold name
    1541                             Japanese medaka HdrR chromosome/scaffold start (bp)
    1542                               Japanese medaka HdrR chromosome/scaffold end (bp)
    1543                                                  Query protein or transcript ID
    1544                                  Last common ancestor with Japanese medaka HdrR
    1545                                              Japanese medaka HdrR homology type
    1546                   %id. target Japanese medaka HdrR gene identical to query gene
    1547                   %id. query gene identical to target Japanese medaka HdrR gene
    1548                              Japanese medaka HdrR Gene-order conservation score
    1549                       Japanese medaka HdrR orthology confidence [0 low, 1 high]
    1550                                                   Japanese quail gene stable ID
    1551                                                        Japanese quail gene name
    1552                                  Japanese quail protein or transcript stable ID
    1553                                         Japanese quail chromosome/scaffold name
    1554                                   Japanese quail chromosome/scaffold start (bp)
    1555                                     Japanese quail chromosome/scaffold end (bp)
    1556                                                  Query protein or transcript ID
    1557                                        Last common ancestor with Japanese quail
    1558                                                    Japanese quail homology type
    1559                         %id. target Japanese quail gene identical to query gene
    1560                         %id. query gene identical to target Japanese quail gene
    1561                                    Japanese quail Gene-order conservation score
    1562                             Japanese quail orthology confidence [0 low, 1 high]
    1563                                                Javanese ricefish gene stable ID
    1564                                                     Javanese ricefish gene name
    1565                               Javanese ricefish protein or transcript stable ID
    1566                                      Javanese ricefish chromosome/scaffold name
    1567                                Javanese ricefish chromosome/scaffold start (bp)
    1568                                  Javanese ricefish chromosome/scaffold end (bp)
    1569                                                  Query protein or transcript ID
    1570                                     Last common ancestor with Javanese ricefish
    1571                                                 Javanese ricefish homology type
    1572                      %id. target Javanese ricefish gene identical to query gene
    1573                      %id. query gene identical to target Javanese ricefish gene
    1574                                 Javanese ricefish Gene-order conservation score
    1575                          Javanese ricefish orthology confidence [0 low, 1 high]
    1576                                                           Kakapo gene stable ID
    1577                                                                Kakapo gene name
    1578                                          Kakapo protein or transcript stable ID
    1579                                                 Kakapo chromosome/scaffold name
    1580                                           Kakapo chromosome/scaffold start (bp)
    1581                                             Kakapo chromosome/scaffold end (bp)
    1582                                                  Query protein or transcript ID
    1583                                                Last common ancestor with Kakapo
    1584                                                            Kakapo homology type
    1585                                 %id. target Kakapo gene identical to query gene
    1586                                 %id. query gene identical to target Kakapo gene
    1587                                            Kakapo Gene-order conservation score
    1588                                     Kakapo orthology confidence [0 low, 1 high]
    1589                                                     Kangaroo rat gene stable ID
    1590                                                          Kangaroo rat gene name
    1591                                    Kangaroo rat protein or transcript stable ID
    1592                                           Kangaroo rat chromosome/scaffold name
    1593                                     Kangaroo rat chromosome/scaffold start (bp)
    1594                                       Kangaroo rat chromosome/scaffold end (bp)
    1595                                                  Query protein or transcript ID
    1596                                          Last common ancestor with Kangaroo rat
    1597                                                      Kangaroo rat homology type
    1598                           %id. target Kangaroo rat gene identical to query gene
    1599                           %id. query gene identical to target Kangaroo rat gene
    1600                                      Kangaroo rat Gene-order conservation score
    1601                                    Kangaroo rat Whole-genome alignment coverage
    1602                               Kangaroo rat orthology confidence [0 low, 1 high]
    1603                                                            Koala gene stable ID
    1604                                                                 Koala gene name
    1605                                           Koala protein or transcript stable ID
    1606                                                  Koala chromosome/scaffold name
    1607                                            Koala chromosome/scaffold start (bp)
    1608                                              Koala chromosome/scaffold end (bp)
    1609                                                  Query protein or transcript ID
    1610                                                 Last common ancestor with Koala
    1611                                                             Koala homology type
    1612                                  %id. target Koala gene identical to query gene
    1613                                  %id. query gene identical to target Koala gene
    1614                                             Koala Gene-order conservation score
    1615                                      Koala orthology confidence [0 low, 1 high]
    1616                                                          Lamprey gene stable ID
    1617                                                               Lamprey gene name
    1618                                         Lamprey protein or transcript stable ID
    1619                                                Lamprey chromosome/scaffold name
    1620                                          Lamprey chromosome/scaffold start (bp)
    1621                                            Lamprey chromosome/scaffold end (bp)
    1622                                                  Query protein or transcript ID
    1623                                               Last common ancestor with Lamprey
    1624                                                           Lamprey homology type
    1625                                %id. target Lamprey gene identical to query gene
    1626                                %id. query gene identical to target Lamprey gene
    1627                                    Lamprey orthology confidence [0 low, 1 high]
    1628                                             Large yellow croaker gene stable ID
    1629                                                  Large yellow croaker gene name
    1630                            Large yellow croaker protein or transcript stable ID
    1631                                   Large yellow croaker chromosome/scaffold name
    1632                             Large yellow croaker chromosome/scaffold start (bp)
    1633                               Large yellow croaker chromosome/scaffold end (bp)
    1634                                                  Query protein or transcript ID
    1635                                  Last common ancestor with Large yellow croaker
    1636                                              Large yellow croaker homology type
    1637                   %id. target Large yellow croaker gene identical to query gene
    1638                   %id. query gene identical to target Large yellow croaker gene
    1639                              Large yellow croaker Gene-order conservation score
    1640                       Large yellow croaker orthology confidence [0 low, 1 high]
    1641                                               Leishan spiny toad gene stable ID
    1642                                                    Leishan spiny toad gene name
    1643                              Leishan spiny toad protein or transcript stable ID
    1644                                     Leishan spiny toad chromosome/scaffold name
    1645                               Leishan spiny toad chromosome/scaffold start (bp)
    1646                                 Leishan spiny toad chromosome/scaffold end (bp)
    1647                                                  Query protein or transcript ID
    1648                                    Last common ancestor with Leishan spiny toad
    1649                                                Leishan spiny toad homology type
    1650                     %id. target Leishan spiny toad gene identical to query gene
    1651                     %id. query gene identical to target Leishan spiny toad gene
    1652                                Leishan spiny toad Gene-order conservation score
    1653                         Leishan spiny toad orthology confidence [0 low, 1 high]
    1654                                                          Leopard gene stable ID
    1655                                                               Leopard gene name
    1656                                         Leopard protein or transcript stable ID
    1657                                                Leopard chromosome/scaffold name
    1658                                          Leopard chromosome/scaffold start (bp)
    1659                                            Leopard chromosome/scaffold end (bp)
    1660                                                  Query protein or transcript ID
    1661                                               Last common ancestor with Leopard
    1662                                                           Leopard homology type
    1663                                %id. target Leopard gene identical to query gene
    1664                                %id. query gene identical to target Leopard gene
    1665                                           Leopard Gene-order conservation score
    1666                                         Leopard Whole-genome alignment coverage
    1667                                    Leopard orthology confidence [0 low, 1 high]
    1668                                           Lesser Egyptian jerboa gene stable ID
    1669                                                Lesser Egyptian jerboa gene name
    1670                          Lesser Egyptian jerboa protein or transcript stable ID
    1671                                 Lesser Egyptian jerboa chromosome/scaffold name
    1672                           Lesser Egyptian jerboa chromosome/scaffold start (bp)
    1673                             Lesser Egyptian jerboa chromosome/scaffold end (bp)
    1674                                                  Query protein or transcript ID
    1675                                Last common ancestor with Lesser Egyptian jerboa
    1676                                            Lesser Egyptian jerboa homology type
    1677                 %id. target Lesser Egyptian jerboa gene identical to query gene
    1678                 %id. query gene identical to target Lesser Egyptian jerboa gene
    1679                            Lesser Egyptian jerboa Gene-order conservation score
    1680                     Lesser Egyptian jerboa orthology confidence [0 low, 1 high]
    1681                                           Lesser hedgehog tenrec gene stable ID
    1682                                                Lesser hedgehog tenrec gene name
    1683                          Lesser hedgehog tenrec protein or transcript stable ID
    1684                                 Lesser hedgehog tenrec chromosome/scaffold name
    1685                           Lesser hedgehog tenrec chromosome/scaffold start (bp)
    1686                             Lesser hedgehog tenrec chromosome/scaffold end (bp)
    1687                                                  Query protein or transcript ID
    1688                                Last common ancestor with Lesser hedgehog tenrec
    1689                                            Lesser hedgehog tenrec homology type
    1690                 %id. target Lesser hedgehog tenrec gene identical to query gene
    1691                 %id. query gene identical to target Lesser hedgehog tenrec gene
    1692                            Lesser hedgehog tenrec Gene-order conservation score
    1693                     Lesser hedgehog tenrec orthology confidence [0 low, 1 high]
    1694                                                             Lion gene stable ID
    1695                                                                  Lion gene name
    1696                                            Lion protein or transcript stable ID
    1697                                                   Lion chromosome/scaffold name
    1698                                             Lion chromosome/scaffold start (bp)
    1699                                               Lion chromosome/scaffold end (bp)
    1700                                                  Query protein or transcript ID
    1701                                                  Last common ancestor with Lion
    1702                                                              Lion homology type
    1703                                   %id. target Lion gene identical to query gene
    1704                                   %id. query gene identical to target Lion gene
    1705                                              Lion Gene-order conservation score
    1706                                            Lion Whole-genome alignment coverage
    1707                                       Lion orthology confidence [0 low, 1 high]
    1708                                           Long-tailed chinchilla gene stable ID
    1709                                                Long-tailed chinchilla gene name
    1710                          Long-tailed chinchilla protein or transcript stable ID
    1711                                 Long-tailed chinchilla chromosome/scaffold name
    1712                           Long-tailed chinchilla chromosome/scaffold start (bp)
    1713                             Long-tailed chinchilla chromosome/scaffold end (bp)
    1714                                                  Query protein or transcript ID
    1715                                Last common ancestor with Long-tailed chinchilla
    1716                                            Long-tailed chinchilla homology type
    1717                 %id. target Long-tailed chinchilla gene identical to query gene
    1718                 %id. query gene identical to target Long-tailed chinchilla gene
    1719                            Long-tailed chinchilla Gene-order conservation score
    1720                     Long-tailed chinchilla orthology confidence [0 low, 1 high]
    1721                                                         Lumpfish gene stable ID
    1722                                                              Lumpfish gene name
    1723                                        Lumpfish protein or transcript stable ID
    1724                                               Lumpfish chromosome/scaffold name
    1725                                         Lumpfish chromosome/scaffold start (bp)
    1726                                           Lumpfish chromosome/scaffold end (bp)
    1727                                                  Query protein or transcript ID
    1728                                              Last common ancestor with Lumpfish
    1729                                                          Lumpfish homology type
    1730                               %id. target Lumpfish gene identical to query gene
    1731                               %id. query gene identical to target Lumpfish gene
    1732                                          Lumpfish Gene-order conservation score
    1733                                   Lumpfish orthology confidence [0 low, 1 high]
    1734                                                 Lyretail cichlid gene stable ID
    1735                                                      Lyretail cichlid gene name
    1736                                Lyretail cichlid protein or transcript stable ID
    1737                                       Lyretail cichlid chromosome/scaffold name
    1738                                 Lyretail cichlid chromosome/scaffold start (bp)
    1739                                   Lyretail cichlid chromosome/scaffold end (bp)
    1740                                                  Query protein or transcript ID
    1741                                      Last common ancestor with Lyretail cichlid
    1742                                                  Lyretail cichlid homology type
    1743                       %id. target Lyretail cichlid gene identical to query gene
    1744                       %id. query gene identical to target Lyretail cichlid gene
    1745                                  Lyretail cichlid Gene-order conservation score
    1746                           Lyretail cichlid orthology confidence [0 low, 1 high]
    1747                                                Ma's night monkey gene stable ID
    1748                                                     Ma's night monkey gene name
    1749                               Ma's night monkey protein or transcript stable ID
    1750                                      Ma's night monkey chromosome/scaffold name
    1751                                Ma's night monkey chromosome/scaffold start (bp)
    1752                                  Ma's night monkey chromosome/scaffold end (bp)
    1753                                                  Query protein or transcript ID
    1754                                     Last common ancestor with Ma's night monkey
    1755                                                 Ma's night monkey homology type
    1756                      %id. target Ma's night monkey gene identical to query gene
    1757                      %id. query gene identical to target Ma's night monkey gene
    1758                                 Ma's night monkey Gene-order conservation score
    1759                          Ma's night monkey orthology confidence [0 low, 1 high]
    1760                                                          Macaque gene stable ID
    1761                                                               Macaque gene name
    1762                                         Macaque protein or transcript stable ID
    1763                                                Macaque chromosome/scaffold name
    1764                                          Macaque chromosome/scaffold start (bp)
    1765                                            Macaque chromosome/scaffold end (bp)
    1766                                                  Query protein or transcript ID
    1767                                               Last common ancestor with Macaque
    1768                                                           Macaque homology type
    1769                                %id. target Macaque gene identical to query gene
    1770                                %id. query gene identical to target Macaque gene
    1771                                           Macaque Gene-order conservation score
    1772                                         Macaque Whole-genome alignment coverage
    1773                                    Macaque orthology confidence [0 low, 1 high]
    1774                                             Mainland tiger snake gene stable ID
    1775                                                  Mainland tiger snake gene name
    1776                            Mainland tiger snake protein or transcript stable ID
    1777                                   Mainland tiger snake chromosome/scaffold name
    1778                             Mainland tiger snake chromosome/scaffold start (bp)
    1779                               Mainland tiger snake chromosome/scaffold end (bp)
    1780                                                  Query protein or transcript ID
    1781                                  Last common ancestor with Mainland tiger snake
    1782                                              Mainland tiger snake homology type
    1783                   %id. target Mainland tiger snake gene identical to query gene
    1784                   %id. query gene identical to target Mainland tiger snake gene
    1785                              Mainland tiger snake Gene-order conservation score
    1786                       Mainland tiger snake orthology confidence [0 low, 1 high]
    1787                                            Makobe Island cichlid gene stable ID
    1788                                                 Makobe Island cichlid gene name
    1789                           Makobe Island cichlid protein or transcript stable ID
    1790                                  Makobe Island cichlid chromosome/scaffold name
    1791                            Makobe Island cichlid chromosome/scaffold start (bp)
    1792                              Makobe Island cichlid chromosome/scaffold end (bp)
    1793                                                  Query protein or transcript ID
    1794                                 Last common ancestor with Makobe Island cichlid
    1795                                             Makobe Island cichlid homology type
    1796                  %id. target Makobe Island cichlid gene identical to query gene
    1797                  %id. query gene identical to target Makobe Island cichlid gene
    1798                             Makobe Island cichlid Gene-order conservation score
    1799                      Makobe Island cichlid orthology confidence [0 low, 1 high]
    1800                                                 Mangrove rivulus gene stable ID
    1801                                                      Mangrove rivulus gene name
    1802                                Mangrove rivulus protein or transcript stable ID
    1803                                       Mangrove rivulus chromosome/scaffold name
    1804                                 Mangrove rivulus chromosome/scaffold start (bp)
    1805                                   Mangrove rivulus chromosome/scaffold end (bp)
    1806                                                  Query protein or transcript ID
    1807                                      Last common ancestor with Mangrove rivulus
    1808                                                  Mangrove rivulus homology type
    1809                       %id. target Mangrove rivulus gene identical to query gene
    1810                       %id. query gene identical to target Mangrove rivulus gene
    1811                                  Mangrove rivulus Gene-order conservation score
    1812                           Mangrove rivulus orthology confidence [0 low, 1 high]
    1813                                              Medium ground-finch gene stable ID
    1814                                                   Medium ground-finch gene name
    1815                             Medium ground-finch protein or transcript stable ID
    1816                                    Medium ground-finch chromosome/scaffold name
    1817                              Medium ground-finch chromosome/scaffold start (bp)
    1818                                Medium ground-finch chromosome/scaffold end (bp)
    1819                                                  Query protein or transcript ID
    1820                                   Last common ancestor with Medium ground-finch
    1821                                               Medium ground-finch homology type
    1822                    %id. target Medium ground-finch gene identical to query gene
    1823                    %id. query gene identical to target Medium ground-finch gene
    1824                               Medium ground-finch Gene-order conservation score
    1825                        Medium ground-finch orthology confidence [0 low, 1 high]
    1826                                                          Megabat gene stable ID
    1827                                                               Megabat gene name
    1828                                         Megabat protein or transcript stable ID
    1829                                                Megabat chromosome/scaffold name
    1830                                          Megabat chromosome/scaffold start (bp)
    1831                                            Megabat chromosome/scaffold end (bp)
    1832                                                  Query protein or transcript ID
    1833                                               Last common ancestor with Megabat
    1834                                                           Megabat homology type
    1835                                %id. target Megabat gene identical to query gene
    1836                                %id. query gene identical to target Megabat gene
    1837                                           Megabat Gene-order conservation score
    1838                                    Megabat orthology confidence [0 low, 1 high]
    1839                                                    Mexican tetra gene stable ID
    1840                                                         Mexican tetra gene name
    1841                                   Mexican tetra protein or transcript stable ID
    1842                                          Mexican tetra chromosome/scaffold name
    1843                                    Mexican tetra chromosome/scaffold start (bp)
    1844                                      Mexican tetra chromosome/scaffold end (bp)
    1845                                                  Query protein or transcript ID
    1846                                         Last common ancestor with Mexican tetra
    1847                                                     Mexican tetra homology type
    1848                          %id. target Mexican tetra gene identical to query gene
    1849                          %id. query gene identical to target Mexican tetra gene
    1850                                     Mexican tetra Gene-order conservation score
    1851                              Mexican tetra orthology confidence [0 low, 1 high]
    1852                                                         Microbat gene stable ID
    1853                                                              Microbat gene name
    1854                                        Microbat protein or transcript stable ID
    1855                                               Microbat chromosome/scaffold name
    1856                                         Microbat chromosome/scaffold start (bp)
    1857                                           Microbat chromosome/scaffold end (bp)
    1858                                                  Query protein or transcript ID
    1859                                              Last common ancestor with Microbat
    1860                                                          Microbat homology type
    1861                               %id. target Microbat gene identical to query gene
    1862                               %id. query gene identical to target Microbat gene
    1863                                          Microbat Gene-order conservation score
    1864                                   Microbat orthology confidence [0 low, 1 high]
    1865                                                    Midas cichlid gene stable ID
    1866                                                         Midas cichlid gene name
    1867                                   Midas cichlid protein or transcript stable ID
    1868                                          Midas cichlid chromosome/scaffold name
    1869                                    Midas cichlid chromosome/scaffold start (bp)
    1870                                      Midas cichlid chromosome/scaffold end (bp)
    1871                                                  Query protein or transcript ID
    1872                                         Last common ancestor with Midas cichlid
    1873                                                     Midas cichlid homology type
    1874                          %id. target Midas cichlid gene identical to query gene
    1875                          %id. query gene identical to target Midas cichlid gene
    1876                                     Midas cichlid Gene-order conservation score
    1877                              Midas cichlid orthology confidence [0 low, 1 high]
    1878                                                            Mouse gene stable ID
    1879                                                                 Mouse gene name
    1880                                           Mouse protein or transcript stable ID
    1881                                                  Mouse chromosome/scaffold name
    1882                                            Mouse chromosome/scaffold start (bp)
    1883                                              Mouse chromosome/scaffold end (bp)
    1884                                                  Query protein or transcript ID
    1885                                                 Last common ancestor with Mouse
    1886                                                             Mouse homology type
    1887                                  %id. target Mouse gene identical to query gene
    1888                                  %id. query gene identical to target Mouse gene
    1889                                             Mouse Gene-order conservation score
    1890                                           Mouse Whole-genome alignment coverage
    1891                                      Mouse orthology confidence [0 low, 1 high]
    1892                                                      Mouse Lemur gene stable ID
    1893                                                           Mouse Lemur gene name
    1894                                     Mouse Lemur protein or transcript stable ID
    1895                                            Mouse Lemur chromosome/scaffold name
    1896                                      Mouse Lemur chromosome/scaffold start (bp)
    1897                                        Mouse Lemur chromosome/scaffold end (bp)
    1898                                                  Query protein or transcript ID
    1899                                           Last common ancestor with Mouse Lemur
    1900                                                       Mouse Lemur homology type
    1901                            %id. target Mouse Lemur gene identical to query gene
    1902                            %id. query gene identical to target Mouse Lemur gene
    1903                                       Mouse Lemur Gene-order conservation score
    1904                                     Mouse Lemur Whole-genome alignment coverage
    1905                                Mouse Lemur orthology confidence [0 low, 1 high]
    1906                                                        Mummichog gene stable ID
    1907                                                             Mummichog gene name
    1908                                       Mummichog protein or transcript stable ID
    1909                                              Mummichog chromosome/scaffold name
    1910                                        Mummichog chromosome/scaffold start (bp)
    1911                                          Mummichog chromosome/scaffold end (bp)
    1912                                                  Query protein or transcript ID
    1913                                             Last common ancestor with Mummichog
    1914                                                         Mummichog homology type
    1915                              %id. target Mummichog gene identical to query gene
    1916                              %id. query gene identical to target Mummichog gene
    1917                                         Mummichog Gene-order conservation score
    1918                                  Mummichog orthology confidence [0 low, 1 high]
    1919                                            Naked mole-rat female gene stable ID
    1920                                                 Naked mole-rat female gene name
    1921                           Naked mole-rat female protein or transcript stable ID
    1922                                  Naked mole-rat female chromosome/scaffold name
    1923                            Naked mole-rat female chromosome/scaffold start (bp)
    1924                              Naked mole-rat female chromosome/scaffold end (bp)
    1925                                                  Query protein or transcript ID
    1926                                 Last common ancestor with Naked mole-rat female
    1927                                             Naked mole-rat female homology type
    1928                  %id. target Naked mole-rat female gene identical to query gene
    1929                  %id. query gene identical to target Naked mole-rat female gene
    1930                             Naked mole-rat female Gene-order conservation score
    1931                      Naked mole-rat female orthology confidence [0 low, 1 high]
    1932                                                          Narwhal gene stable ID
    1933                                                               Narwhal gene name
    1934                                         Narwhal protein or transcript stable ID
    1935                                                Narwhal chromosome/scaffold name
    1936                                          Narwhal chromosome/scaffold start (bp)
    1937                                            Narwhal chromosome/scaffold end (bp)
    1938                                                  Query protein or transcript ID
    1939                                               Last common ancestor with Narwhal
    1940                                                           Narwhal homology type
    1941                                %id. target Narwhal gene identical to query gene
    1942                                %id. query gene identical to target Narwhal gene
    1943                                           Narwhal Gene-order conservation score
    1944                                         Narwhal Whole-genome alignment coverage
    1945                                    Narwhal orthology confidence [0 low, 1 high]
    1946                                                     Nile tilapia gene stable ID
    1947                                                          Nile tilapia gene name
    1948                                    Nile tilapia protein or transcript stable ID
    1949                                           Nile tilapia chromosome/scaffold name
    1950                                     Nile tilapia chromosome/scaffold start (bp)
    1951                                       Nile tilapia chromosome/scaffold end (bp)
    1952                                                  Query protein or transcript ID
    1953                                          Last common ancestor with Nile tilapia
    1954                                                      Nile tilapia homology type
    1955                           %id. target Nile tilapia gene identical to query gene
    1956                           %id. query gene identical to target Nile tilapia gene
    1957                                      Nile tilapia Gene-order conservation score
    1958                               Nile tilapia orthology confidence [0 low, 1 high]
    1959                                     Northern American deer mouse gene stable ID
    1960                                          Northern American deer mouse gene name
    1961                    Northern American deer mouse protein or transcript stable ID
    1962                           Northern American deer mouse chromosome/scaffold name
    1963                     Northern American deer mouse chromosome/scaffold start (bp)
    1964                       Northern American deer mouse chromosome/scaffold end (bp)
    1965                                                  Query protein or transcript ID
    1966                          Last common ancestor with Northern American deer mouse
    1967                                      Northern American deer mouse homology type
    1968           %id. target Northern American deer mouse gene identical to query gene
    1969           %id. query gene identical to target Northern American deer mouse gene
    1970                      Northern American deer mouse Gene-order conservation score
    1971                    Northern American deer mouse Whole-genome alignment coverage
    1972               Northern American deer mouse orthology confidence [0 low, 1 high]
    1973                                                    Northern pike gene stable ID
    1974                                                         Northern pike gene name
    1975                                   Northern pike protein or transcript stable ID
    1976                                          Northern pike chromosome/scaffold name
    1977                                    Northern pike chromosome/scaffold start (bp)
    1978                                      Northern pike chromosome/scaffold end (bp)
    1979                                                  Query protein or transcript ID
    1980                                         Last common ancestor with Northern pike
    1981                                                     Northern pike homology type
    1982                          %id. target Northern pike gene identical to query gene
    1983                          %id. query gene identical to target Northern pike gene
    1984                                     Northern pike Gene-order conservation score
    1985                              Northern pike orthology confidence [0 low, 1 high]
    1986                                                     Olive baboon gene stable ID
    1987                                                          Olive baboon gene name
    1988                                    Olive baboon protein or transcript stable ID
    1989                                           Olive baboon chromosome/scaffold name
    1990                                     Olive baboon chromosome/scaffold start (bp)
    1991                                       Olive baboon chromosome/scaffold end (bp)
    1992                                                  Query protein or transcript ID
    1993                                          Last common ancestor with Olive baboon
    1994                                                      Olive baboon homology type
    1995                           %id. target Olive baboon gene identical to query gene
    1996                           %id. query gene identical to target Olive baboon gene
    1997                                      Olive baboon Gene-order conservation score
    1998                               Olive baboon orthology confidence [0 low, 1 high]
    1999                                                          Opossum gene stable ID
    2000                                                               Opossum gene name
    2001                                         Opossum protein or transcript stable ID
    2002                                                Opossum chromosome/scaffold name
    2003                                          Opossum chromosome/scaffold start (bp)
    2004                                            Opossum chromosome/scaffold end (bp)
    2005                                                  Query protein or transcript ID
    2006                                               Last common ancestor with Opossum
    2007                                                           Opossum homology type
    2008                                %id. target Opossum gene identical to query gene
    2009                                %id. query gene identical to target Opossum gene
    2010                                           Opossum Gene-order conservation score
    2011                                    Opossum orthology confidence [0 low, 1 high]
    2012                                                 Orange clownfish gene stable ID
    2013                                                      Orange clownfish gene name
    2014                                Orange clownfish protein or transcript stable ID
    2015                                       Orange clownfish chromosome/scaffold name
    2016                                 Orange clownfish chromosome/scaffold start (bp)
    2017                                   Orange clownfish chromosome/scaffold end (bp)
    2018                                                  Query protein or transcript ID
    2019                                      Last common ancestor with Orange clownfish
    2020                                                  Orange clownfish homology type
    2021                       %id. target Orange clownfish gene identical to query gene
    2022                       %id. query gene identical to target Orange clownfish gene
    2023                                  Orange clownfish Gene-order conservation score
    2024                           Orange clownfish orthology confidence [0 low, 1 high]
    2025                                                   Painted turtle gene stable ID
    2026                                                        Painted turtle gene name
    2027                                  Painted turtle protein or transcript stable ID
    2028                                         Painted turtle chromosome/scaffold name
    2029                                   Painted turtle chromosome/scaffold start (bp)
    2030                                     Painted turtle chromosome/scaffold end (bp)
    2031                                                  Query protein or transcript ID
    2032                                        Last common ancestor with Painted turtle
    2033                                                    Painted turtle homology type
    2034                         %id. target Painted turtle gene identical to query gene
    2035                         %id. query gene identical to target Painted turtle gene
    2036                                    Painted turtle Gene-order conservation score
    2037                             Painted turtle orthology confidence [0 low, 1 high]
    2038                                         Paramormyrops kingsleyae gene stable ID
    2039                                              Paramormyrops kingsleyae gene name
    2040                        Paramormyrops kingsleyae protein or transcript stable ID
    2041                               Paramormyrops kingsleyae chromosome/scaffold name
    2042                         Paramormyrops kingsleyae chromosome/scaffold start (bp)
    2043                           Paramormyrops kingsleyae chromosome/scaffold end (bp)
    2044                                                  Query protein or transcript ID
    2045                              Last common ancestor with Paramormyrops kingsleyae
    2046                                          Paramormyrops kingsleyae homology type
    2047               %id. target Paramormyrops kingsleyae gene identical to query gene
    2048               %id. query gene identical to target Paramormyrops kingsleyae gene
    2049                          Paramormyrops kingsleyae Gene-order conservation score
    2050                   Paramormyrops kingsleyae orthology confidence [0 low, 1 high]
    2051                                                      Pig - Bamei gene stable ID
    2052                                                           Pig - Bamei gene name
    2053                                     Pig - Bamei protein or transcript stable ID
    2054                                            Pig - Bamei chromosome/scaffold name
    2055                                      Pig - Bamei chromosome/scaffold start (bp)
    2056                                        Pig - Bamei chromosome/scaffold end (bp)
    2057                                                  Query protein or transcript ID
    2058                                           Last common ancestor with Pig - Bamei
    2059                                                       Pig - Bamei homology type
    2060                            %id. target Pig - Bamei gene identical to query gene
    2061                            %id. query gene identical to target Pig - Bamei gene
    2062                                       Pig - Bamei Gene-order conservation score
    2063                                     Pig - Bamei Whole-genome alignment coverage
    2064                                Pig - Bamei orthology confidence [0 low, 1 high]
    2065                                                  Pig - Berkshire gene stable ID
    2066                                                       Pig - Berkshire gene name
    2067                                 Pig - Berkshire protein or transcript stable ID
    2068                                        Pig - Berkshire chromosome/scaffold name
    2069                                  Pig - Berkshire chromosome/scaffold start (bp)
    2070                                    Pig - Berkshire chromosome/scaffold end (bp)
    2071                                                  Query protein or transcript ID
    2072                                       Last common ancestor with Pig - Berkshire
    2073                                                   Pig - Berkshire homology type
    2074                        %id. target Pig - Berkshire gene identical to query gene
    2075                        %id. query gene identical to target Pig - Berkshire gene
    2076                                   Pig - Berkshire Gene-order conservation score
    2077                                 Pig - Berkshire Whole-genome alignment coverage
    2078                            Pig - Berkshire orthology confidence [0 low, 1 high]
    2079                                                  Pig - Hampshire gene stable ID
    2080                                                       Pig - Hampshire gene name
    2081                                 Pig - Hampshire protein or transcript stable ID
    2082                                        Pig - Hampshire chromosome/scaffold name
    2083                                  Pig - Hampshire chromosome/scaffold start (bp)
    2084                                    Pig - Hampshire chromosome/scaffold end (bp)
    2085                                                  Query protein or transcript ID
    2086                                       Last common ancestor with Pig - Hampshire
    2087                                                   Pig - Hampshire homology type
    2088                        %id. target Pig - Hampshire gene identical to query gene
    2089                        %id. query gene identical to target Pig - Hampshire gene
    2090                                   Pig - Hampshire Gene-order conservation score
    2091                                 Pig - Hampshire Whole-genome alignment coverage
    2092                            Pig - Hampshire orthology confidence [0 low, 1 high]
    2093                                                     Pig - Jinhua gene stable ID
    2094                                                          Pig - Jinhua gene name
    2095                                    Pig - Jinhua protein or transcript stable ID
    2096                                           Pig - Jinhua chromosome/scaffold name
    2097                                     Pig - Jinhua chromosome/scaffold start (bp)
    2098                                       Pig - Jinhua chromosome/scaffold end (bp)
    2099                                                  Query protein or transcript ID
    2100                                          Last common ancestor with Pig - Jinhua
    2101                                                      Pig - Jinhua homology type
    2102                           %id. target Pig - Jinhua gene identical to query gene
    2103                           %id. query gene identical to target Pig - Jinhua gene
    2104                                      Pig - Jinhua Gene-order conservation score
    2105                                    Pig - Jinhua Whole-genome alignment coverage
    2106                               Pig - Jinhua orthology confidence [0 low, 1 high]
    2107                                                   Pig - Landrace gene stable ID
    2108                                                        Pig - Landrace gene name
    2109                                  Pig - Landrace protein or transcript stable ID
    2110                                         Pig - Landrace chromosome/scaffold name
    2111                                   Pig - Landrace chromosome/scaffold start (bp)
    2112                                     Pig - Landrace chromosome/scaffold end (bp)
    2113                                                  Query protein or transcript ID
    2114                                        Last common ancestor with Pig - Landrace
    2115                                                    Pig - Landrace homology type
    2116                         %id. target Pig - Landrace gene identical to query gene
    2117                         %id. query gene identical to target Pig - Landrace gene
    2118                                    Pig - Landrace Gene-order conservation score
    2119                                  Pig - Landrace Whole-genome alignment coverage
    2120                             Pig - Landrace orthology confidence [0 low, 1 high]
    2121                                                 Pig - Largewhite gene stable ID
    2122                                                      Pig - Largewhite gene name
    2123                                Pig - Largewhite protein or transcript stable ID
    2124                                       Pig - Largewhite chromosome/scaffold name
    2125                                 Pig - Largewhite chromosome/scaffold start (bp)
    2126                                   Pig - Largewhite chromosome/scaffold end (bp)
    2127                                                  Query protein or transcript ID
    2128                                      Last common ancestor with Pig - Largewhite
    2129                                                  Pig - Largewhite homology type
    2130                       %id. target Pig - Largewhite gene identical to query gene
    2131                       %id. query gene identical to target Pig - Largewhite gene
    2132                                  Pig - Largewhite Gene-order conservation score
    2133                                Pig - Largewhite Whole-genome alignment coverage
    2134                           Pig - Largewhite orthology confidence [0 low, 1 high]
    2135                                                    Pig - Meishan gene stable ID
    2136                                                         Pig - Meishan gene name
    2137                                   Pig - Meishan protein or transcript stable ID
    2138                                          Pig - Meishan chromosome/scaffold name
    2139                                    Pig - Meishan chromosome/scaffold start (bp)
    2140                                      Pig - Meishan chromosome/scaffold end (bp)
    2141                                                  Query protein or transcript ID
    2142                                         Last common ancestor with Pig - Meishan
    2143                                                     Pig - Meishan homology type
    2144                          %id. target Pig - Meishan gene identical to query gene
    2145                          %id. query gene identical to target Pig - Meishan gene
    2146                                     Pig - Meishan Gene-order conservation score
    2147                                   Pig - Meishan Whole-genome alignment coverage
    2148                              Pig - Meishan orthology confidence [0 low, 1 high]
    2149                                                   Pig - Pietrain gene stable ID
    2150                                                        Pig - Pietrain gene name
    2151                                  Pig - Pietrain protein or transcript stable ID
    2152                                         Pig - Pietrain chromosome/scaffold name
    2153                                   Pig - Pietrain chromosome/scaffold start (bp)
    2154                                     Pig - Pietrain chromosome/scaffold end (bp)
    2155                                                  Query protein or transcript ID
    2156                                        Last common ancestor with Pig - Pietrain
    2157                                                    Pig - Pietrain homology type
    2158                         %id. target Pig - Pietrain gene identical to query gene
    2159                         %id. query gene identical to target Pig - Pietrain gene
    2160                                    Pig - Pietrain Gene-order conservation score
    2161                                  Pig - Pietrain Whole-genome alignment coverage
    2162                             Pig - Pietrain orthology confidence [0 low, 1 high]
    2163                                                  Pig - Rongchang gene stable ID
    2164                                                       Pig - Rongchang gene name
    2165                                 Pig - Rongchang protein or transcript stable ID
    2166                                        Pig - Rongchang chromosome/scaffold name
    2167                                  Pig - Rongchang chromosome/scaffold start (bp)
    2168                                    Pig - Rongchang chromosome/scaffold end (bp)
    2169                                                  Query protein or transcript ID
    2170                                       Last common ancestor with Pig - Rongchang
    2171                                                   Pig - Rongchang homology type
    2172                        %id. target Pig - Rongchang gene identical to query gene
    2173                        %id. query gene identical to target Pig - Rongchang gene
    2174                                   Pig - Rongchang Gene-order conservation score
    2175                                 Pig - Rongchang Whole-genome alignment coverage
    2176                            Pig - Rongchang orthology confidence [0 low, 1 high]
    2177                                                    Pig - Tibetan gene stable ID
    2178                                                         Pig - Tibetan gene name
    2179                                   Pig - Tibetan protein or transcript stable ID
    2180                                          Pig - Tibetan chromosome/scaffold name
    2181                                    Pig - Tibetan chromosome/scaffold start (bp)
    2182                                      Pig - Tibetan chromosome/scaffold end (bp)
    2183                                                  Query protein or transcript ID
    2184                                         Last common ancestor with Pig - Tibetan
    2185                                                     Pig - Tibetan homology type
    2186                          %id. target Pig - Tibetan gene identical to query gene
    2187                          %id. query gene identical to target Pig - Tibetan gene
    2188                                     Pig - Tibetan Gene-order conservation score
    2189                                   Pig - Tibetan Whole-genome alignment coverage
    2190                              Pig - Tibetan orthology confidence [0 low, 1 high]
    2191                                                  Pig - Wuzhishan gene stable ID
    2192                                                       Pig - Wuzhishan gene name
    2193                                 Pig - Wuzhishan protein or transcript stable ID
    2194                                        Pig - Wuzhishan chromosome/scaffold name
    2195                                  Pig - Wuzhishan chromosome/scaffold start (bp)
    2196                                    Pig - Wuzhishan chromosome/scaffold end (bp)
    2197                                                  Query protein or transcript ID
    2198                                       Last common ancestor with Pig - Wuzhishan
    2199                                                   Pig - Wuzhishan homology type
    2200                        %id. target Pig - Wuzhishan gene identical to query gene
    2201                        %id. query gene identical to target Pig - Wuzhishan gene
    2202                                   Pig - Wuzhishan Gene-order conservation score
    2203                                 Pig - Wuzhishan Whole-genome alignment coverage
    2204                            Pig - Wuzhishan orthology confidence [0 low, 1 high]
    2205                                                       Pig USMARC gene stable ID
    2206                                                            Pig USMARC gene name
    2207                                      Pig USMARC protein or transcript stable ID
    2208                                             Pig USMARC chromosome/scaffold name
    2209                                       Pig USMARC chromosome/scaffold start (bp)
    2210                                         Pig USMARC chromosome/scaffold end (bp)
    2211                                                  Query protein or transcript ID
    2212                                            Last common ancestor with Pig USMARC
    2213                                                        Pig USMARC homology type
    2214                             %id. target Pig USMARC gene identical to query gene
    2215                             %id. query gene identical to target Pig USMARC gene
    2216                                        Pig USMARC Gene-order conservation score
    2217                                      Pig USMARC Whole-genome alignment coverage
    2218                                 Pig USMARC orthology confidence [0 low, 1 high]
    2219                                               Pig-tailed macaque gene stable ID
    2220                                                    Pig-tailed macaque gene name
    2221                              Pig-tailed macaque protein or transcript stable ID
    2222                                     Pig-tailed macaque chromosome/scaffold name
    2223                               Pig-tailed macaque chromosome/scaffold start (bp)
    2224                                 Pig-tailed macaque chromosome/scaffold end (bp)
    2225                                                  Query protein or transcript ID
    2226                                    Last common ancestor with Pig-tailed macaque
    2227                                                Pig-tailed macaque homology type
    2228                     %id. target Pig-tailed macaque gene identical to query gene
    2229                     %id. query gene identical to target Pig-tailed macaque gene
    2230                                Pig-tailed macaque Gene-order conservation score
    2231                         Pig-tailed macaque orthology confidence [0 low, 1 high]
    2232                                                             Pika gene stable ID
    2233                                                                  Pika gene name
    2234                                            Pika protein or transcript stable ID
    2235                                                   Pika chromosome/scaffold name
    2236                                             Pika chromosome/scaffold start (bp)
    2237                                               Pika chromosome/scaffold end (bp)
    2238                                                  Query protein or transcript ID
    2239                                                  Last common ancestor with Pika
    2240                                                              Pika homology type
    2241                                   %id. target Pika gene identical to query gene
    2242                                   %id. query gene identical to target Pika gene
    2243                                              Pika Gene-order conservation score
    2244                                       Pika orthology confidence [0 low, 1 high]
    2245                                                       Pike-perch gene stable ID
    2246                                                            Pike-perch gene name
    2247                                      Pike-perch protein or transcript stable ID
    2248                                             Pike-perch chromosome/scaffold name
    2249                                       Pike-perch chromosome/scaffold start (bp)
    2250                                         Pike-perch chromosome/scaffold end (bp)
    2251                                                  Query protein or transcript ID
    2252                                            Last common ancestor with Pike-perch
    2253                                                        Pike-perch homology type
    2254                             %id. target Pike-perch gene identical to query gene
    2255                             %id. query gene identical to target Pike-perch gene
    2256                                        Pike-perch Gene-order conservation score
    2257                                 Pike-perch orthology confidence [0 low, 1 high]
    2258                                             Pinecone soldierfish gene stable ID
    2259                                                  Pinecone soldierfish gene name
    2260                            Pinecone soldierfish protein or transcript stable ID
    2261                                   Pinecone soldierfish chromosome/scaffold name
    2262                             Pinecone soldierfish chromosome/scaffold start (bp)
    2263                               Pinecone soldierfish chromosome/scaffold end (bp)
    2264                                                  Query protein or transcript ID
    2265                                  Last common ancestor with Pinecone soldierfish
    2266                                              Pinecone soldierfish homology type
    2267                   %id. target Pinecone soldierfish gene identical to query gene
    2268                   %id. query gene identical to target Pinecone soldierfish gene
    2269                              Pinecone soldierfish Gene-order conservation score
    2270                       Pinecone soldierfish orthology confidence [0 low, 1 high]
    2271                                                Pink-footed goose gene stable ID
    2272                                                     Pink-footed goose gene name
    2273                               Pink-footed goose protein or transcript stable ID
    2274                                      Pink-footed goose chromosome/scaffold name
    2275                                Pink-footed goose chromosome/scaffold start (bp)
    2276                                  Pink-footed goose chromosome/scaffold end (bp)
    2277                                                  Query protein or transcript ID
    2278                                     Last common ancestor with Pink-footed goose
    2279                                                 Pink-footed goose homology type
    2280                      %id. target Pink-footed goose gene identical to query gene
    2281                      %id. query gene identical to target Pink-footed goose gene
    2282                                 Pink-footed goose Gene-order conservation score
    2283                          Pink-footed goose orthology confidence [0 low, 1 high]
    2284                                                        Platyfish gene stable ID
    2285                                                             Platyfish gene name
    2286                                       Platyfish protein or transcript stable ID
    2287                                              Platyfish chromosome/scaffold name
    2288                                        Platyfish chromosome/scaffold start (bp)
    2289                                          Platyfish chromosome/scaffold end (bp)
    2290                                                  Query protein or transcript ID
    2291                                             Last common ancestor with Platyfish
    2292                                                         Platyfish homology type
    2293                              %id. target Platyfish gene identical to query gene
    2294                              %id. query gene identical to target Platyfish gene
    2295                                         Platyfish Gene-order conservation score
    2296                                  Platyfish orthology confidence [0 low, 1 high]
    2297                                                         Platypus gene stable ID
    2298                                                              Platypus gene name
    2299                                        Platypus protein or transcript stable ID
    2300                                               Platypus chromosome/scaffold name
    2301                                         Platypus chromosome/scaffold start (bp)
    2302                                           Platypus chromosome/scaffold end (bp)
    2303                                                  Query protein or transcript ID
    2304                                              Last common ancestor with Platypus
    2305                                                          Platypus homology type
    2306                               %id. target Platypus gene identical to query gene
    2307                               %id. query gene identical to target Platypus gene
    2308                                          Platypus Gene-order conservation score
    2309                                   Platypus orthology confidence [0 low, 1 high]
    2310                                                       Polar bear gene stable ID
    2311                                                            Polar bear gene name
    2312                                      Polar bear protein or transcript stable ID
    2313                                             Polar bear chromosome/scaffold name
    2314                                       Polar bear chromosome/scaffold start (bp)
    2315                                         Polar bear chromosome/scaffold end (bp)
    2316                                                  Query protein or transcript ID
    2317                                            Last common ancestor with Polar bear
    2318                                                        Polar bear homology type
    2319                             %id. target Polar bear gene identical to query gene
    2320                             %id. query gene identical to target Polar bear gene
    2321                                        Polar bear Gene-order conservation score
    2322                                 Polar bear orthology confidence [0 low, 1 high]
    2323                                                     Prairie vole gene stable ID
    2324                                                          Prairie vole gene name
    2325                                    Prairie vole protein or transcript stable ID
    2326                                           Prairie vole chromosome/scaffold name
    2327                                     Prairie vole chromosome/scaffold start (bp)
    2328                                       Prairie vole chromosome/scaffold end (bp)
    2329                                                  Query protein or transcript ID
    2330                                          Last common ancestor with Prairie vole
    2331                                                      Prairie vole homology type
    2332                           %id. target Prairie vole gene identical to query gene
    2333                           %id. query gene identical to target Prairie vole gene
    2334                                      Prairie vole Gene-order conservation score
    2335                                    Prairie vole Whole-genome alignment coverage
    2336                               Prairie vole orthology confidence [0 low, 1 high]
    2337                                                           Rabbit gene stable ID
    2338                                                                Rabbit gene name
    2339                                          Rabbit protein or transcript stable ID
    2340                                                 Rabbit chromosome/scaffold name
    2341                                           Rabbit chromosome/scaffold start (bp)
    2342                                             Rabbit chromosome/scaffold end (bp)
    2343                                                  Query protein or transcript ID
    2344                                                Last common ancestor with Rabbit
    2345                                                            Rabbit homology type
    2346                                 %id. target Rabbit gene identical to query gene
    2347                                 %id. query gene identical to target Rabbit gene
    2348                                            Rabbit Gene-order conservation score
    2349                                          Rabbit Whole-genome alignment coverage
    2350                                     Rabbit orthology confidence [0 low, 1 high]
    2351                                                    Rainbow trout gene stable ID
    2352                                                         Rainbow trout gene name
    2353                                   Rainbow trout protein or transcript stable ID
    2354                                          Rainbow trout chromosome/scaffold name
    2355                                    Rainbow trout chromosome/scaffold start (bp)
    2356                                      Rainbow trout chromosome/scaffold end (bp)
    2357                                                  Query protein or transcript ID
    2358                                         Last common ancestor with Rainbow trout
    2359                                                     Rainbow trout homology type
    2360                          %id. target Rainbow trout gene identical to query gene
    2361                          %id. query gene identical to target Rainbow trout gene
    2362                                     Rainbow trout Gene-order conservation score
    2363                              Rainbow trout orthology confidence [0 low, 1 high]
    2364                                                              Rat gene stable ID
    2365                                                                   Rat gene name
    2366                                             Rat protein or transcript stable ID
    2367                                                    Rat chromosome/scaffold name
    2368                                              Rat chromosome/scaffold start (bp)
    2369                                                Rat chromosome/scaffold end (bp)
    2370                                                  Query protein or transcript ID
    2371                                                   Last common ancestor with Rat
    2372                                                               Rat homology type
    2373                                    %id. target Rat gene identical to query gene
    2374                                    %id. query gene identical to target Rat gene
    2375                                               Rat Gene-order conservation score
    2376                                             Rat Whole-genome alignment coverage
    2377                                        Rat orthology confidence [0 low, 1 high]
    2378                                                          Red fox gene stable ID
    2379                                                               Red fox gene name
    2380                                         Red fox protein or transcript stable ID
    2381                                                Red fox chromosome/scaffold name
    2382                                          Red fox chromosome/scaffold start (bp)
    2383                                            Red fox chromosome/scaffold end (bp)
    2384                                                  Query protein or transcript ID
    2385                                               Last common ancestor with Red fox
    2386                                                           Red fox homology type
    2387                                %id. target Red fox gene identical to query gene
    2388                                %id. query gene identical to target Red fox gene
    2389                                           Red fox Gene-order conservation score
    2390                                         Red fox Whole-genome alignment coverage
    2391                                    Red fox orthology confidence [0 low, 1 high]
    2392                                              Red-bellied piranha gene stable ID
    2393                                                   Red-bellied piranha gene name
    2394                             Red-bellied piranha protein or transcript stable ID
    2395                                    Red-bellied piranha chromosome/scaffold name
    2396                              Red-bellied piranha chromosome/scaffold start (bp)
    2397                                Red-bellied piranha chromosome/scaffold end (bp)
    2398                                                  Query protein or transcript ID
    2399                                   Last common ancestor with Red-bellied piranha
    2400                                               Red-bellied piranha homology type
    2401                    %id. target Red-bellied piranha gene identical to query gene
    2402                    %id. query gene identical to target Red-bellied piranha gene
    2403                               Red-bellied piranha Gene-order conservation score
    2404                        Red-bellied piranha orthology confidence [0 low, 1 high]
    2405                                                         Reedfish gene stable ID
    2406                                                              Reedfish gene name
    2407                                        Reedfish protein or transcript stable ID
    2408                                               Reedfish chromosome/scaffold name
    2409                                         Reedfish chromosome/scaffold start (bp)
    2410                                           Reedfish chromosome/scaffold end (bp)
    2411                                                  Query protein or transcript ID
    2412                                              Last common ancestor with Reedfish
    2413                                                          Reedfish homology type
    2414                               %id. target Reedfish gene identical to query gene
    2415                               %id. query gene identical to target Reedfish gene
    2416                                          Reedfish Gene-order conservation score
    2417                                   Reedfish orthology confidence [0 low, 1 high]
    2418                                                     Ryukyu mouse gene stable ID
    2419                                                          Ryukyu mouse gene name
    2420                                    Ryukyu mouse protein or transcript stable ID
    2421                                           Ryukyu mouse chromosome/scaffold name
    2422                                     Ryukyu mouse chromosome/scaffold start (bp)
    2423                                       Ryukyu mouse chromosome/scaffold end (bp)
    2424                                                  Query protein or transcript ID
    2425                                          Last common ancestor with Ryukyu mouse
    2426                                                      Ryukyu mouse homology type
    2427                           %id. target Ryukyu mouse gene identical to query gene
    2428                           %id. query gene identical to target Ryukyu mouse gene
    2429                                      Ryukyu mouse Gene-order conservation score
    2430                                    Ryukyu mouse Whole-genome alignment coverage
    2431                               Ryukyu mouse orthology confidence [0 low, 1 high]
    2432                                         Saccharomyces cerevisiae gene stable ID
    2433                                              Saccharomyces cerevisiae gene name
    2434                        Saccharomyces cerevisiae protein or transcript stable ID
    2435                               Saccharomyces cerevisiae chromosome/scaffold name
    2436                         Saccharomyces cerevisiae chromosome/scaffold start (bp)
    2437                           Saccharomyces cerevisiae chromosome/scaffold end (bp)
    2438                                                  Query protein or transcript ID
    2439                              Last common ancestor with Saccharomyces cerevisiae
    2440                                          Saccharomyces cerevisiae homology type
    2441               %id. target Saccharomyces cerevisiae gene identical to query gene
    2442               %id. query gene identical to target Saccharomyces cerevisiae gene
    2443                   Saccharomyces cerevisiae orthology confidence [0 low, 1 high]
    2444                                                    Sailfin molly gene stable ID
    2445                                                         Sailfin molly gene name
    2446                                   Sailfin molly protein or transcript stable ID
    2447                                          Sailfin molly chromosome/scaffold name
    2448                                    Sailfin molly chromosome/scaffold start (bp)
    2449                                      Sailfin molly chromosome/scaffold end (bp)
    2450                                                  Query protein or transcript ID
    2451                                         Last common ancestor with Sailfin molly
    2452                                                     Sailfin molly homology type
    2453                          %id. target Sailfin molly gene identical to query gene
    2454                          %id. query gene identical to target Sailfin molly gene
    2455                                     Sailfin molly Gene-order conservation score
    2456                              Sailfin molly orthology confidence [0 low, 1 high]
    2457                                                            Sheep gene stable ID
    2458                                                                 Sheep gene name
    2459                                           Sheep protein or transcript stable ID
    2460                                                  Sheep chromosome/scaffold name
    2461                                            Sheep chromosome/scaffold start (bp)
    2462                                              Sheep chromosome/scaffold end (bp)
    2463                                                  Query protein or transcript ID
    2464                                                 Last common ancestor with Sheep
    2465                                                             Sheep homology type
    2466                                  %id. target Sheep gene identical to query gene
    2467                                  %id. query gene identical to target Sheep gene
    2468                                             Sheep Gene-order conservation score
    2469                                           Sheep Whole-genome alignment coverage
    2470                                      Sheep orthology confidence [0 low, 1 high]
    2471                                                Sheepshead minnow gene stable ID
    2472                                                     Sheepshead minnow gene name
    2473                               Sheepshead minnow protein or transcript stable ID
    2474                                      Sheepshead minnow chromosome/scaffold name
    2475                                Sheepshead minnow chromosome/scaffold start (bp)
    2476                                  Sheepshead minnow chromosome/scaffold end (bp)
    2477                                                  Query protein or transcript ID
    2478                                     Last common ancestor with Sheepshead minnow
    2479                                                 Sheepshead minnow homology type
    2480                      %id. target Sheepshead minnow gene identical to query gene
    2481                      %id. query gene identical to target Sheepshead minnow gene
    2482                                 Sheepshead minnow Gene-order conservation score
    2483                          Sheepshead minnow orthology confidence [0 low, 1 high]
    2484                                                            Shrew gene stable ID
    2485                                                                 Shrew gene name
    2486                                           Shrew protein or transcript stable ID
    2487                                                  Shrew chromosome/scaffold name
    2488                                            Shrew chromosome/scaffold start (bp)
    2489                                              Shrew chromosome/scaffold end (bp)
    2490                                                  Query protein or transcript ID
    2491                                                 Last common ancestor with Shrew
    2492                                                             Shrew homology type
    2493                                  %id. target Shrew gene identical to query gene
    2494                                  %id. query gene identical to target Shrew gene
    2495                                             Shrew Gene-order conservation score
    2496                                      Shrew orthology confidence [0 low, 1 high]
    2497                                                      Shrew mouse gene stable ID
    2498                                                           Shrew mouse gene name
    2499                                     Shrew mouse protein or transcript stable ID
    2500                                            Shrew mouse chromosome/scaffold name
    2501                                      Shrew mouse chromosome/scaffold start (bp)
    2502                                        Shrew mouse chromosome/scaffold end (bp)
    2503                                                  Query protein or transcript ID
    2504                                           Last common ancestor with Shrew mouse
    2505                                                       Shrew mouse homology type
    2506                            %id. target Shrew mouse gene identical to query gene
    2507                            %id. query gene identical to target Shrew mouse gene
    2508                                       Shrew mouse Gene-order conservation score
    2509                                     Shrew mouse Whole-genome alignment coverage
    2510                                Shrew mouse orthology confidence [0 low, 1 high]
    2511                                            Siamese fighting fish gene stable ID
    2512                                                 Siamese fighting fish gene name
    2513                           Siamese fighting fish protein or transcript stable ID
    2514                                  Siamese fighting fish chromosome/scaffold name
    2515                            Siamese fighting fish chromosome/scaffold start (bp)
    2516                              Siamese fighting fish chromosome/scaffold end (bp)
    2517                                                  Query protein or transcript ID
    2518                                 Last common ancestor with Siamese fighting fish
    2519                                             Siamese fighting fish homology type
    2520                  %id. target Siamese fighting fish gene identical to query gene
    2521                  %id. query gene identical to target Siamese fighting fish gene
    2522                             Siamese fighting fish Gene-order conservation score
    2523                      Siamese fighting fish orthology confidence [0 low, 1 high]
    2524                                               Siberian musk deer gene stable ID
    2525                                                    Siberian musk deer gene name
    2526                              Siberian musk deer protein or transcript stable ID
    2527                                     Siberian musk deer chromosome/scaffold name
    2528                               Siberian musk deer chromosome/scaffold start (bp)
    2529                                 Siberian musk deer chromosome/scaffold end (bp)
    2530                                                  Query protein or transcript ID
    2531                                    Last common ancestor with Siberian musk deer
    2532                                                Siberian musk deer homology type
    2533                     %id. target Siberian musk deer gene identical to query gene
    2534                     %id. query gene identical to target Siberian musk deer gene
    2535                                Siberian musk deer Gene-order conservation score
    2536                         Siberian musk deer orthology confidence [0 low, 1 high]
    2537                                                            Sloth gene stable ID
    2538                                                                 Sloth gene name
    2539                                           Sloth protein or transcript stable ID
    2540                                                  Sloth chromosome/scaffold name
    2541                                            Sloth chromosome/scaffold start (bp)
    2542                                              Sloth chromosome/scaffold end (bp)
    2543                                                  Query protein or transcript ID
    2544                                                 Last common ancestor with Sloth
    2545                                                             Sloth homology type
    2546                                  %id. target Sloth gene identical to query gene
    2547                                  %id. query gene identical to target Sloth gene
    2548                                             Sloth Gene-order conservation score
    2549                                      Sloth orthology confidence [0 low, 1 high]
    2550                                                   Sooty mangabey gene stable ID
    2551                                                        Sooty mangabey gene name
    2552                                  Sooty mangabey protein or transcript stable ID
    2553                                         Sooty mangabey chromosome/scaffold name
    2554                                   Sooty mangabey chromosome/scaffold start (bp)
    2555                                     Sooty mangabey chromosome/scaffold end (bp)
    2556                                                  Query protein or transcript ID
    2557                                        Last common ancestor with Sooty mangabey
    2558                                                    Sooty mangabey homology type
    2559                         %id. target Sooty mangabey gene identical to query gene
    2560                         %id. query gene identical to target Sooty mangabey gene
    2561                                    Sooty mangabey Gene-order conservation score
    2562                             Sooty mangabey orthology confidence [0 low, 1 high]
    2563                                                      Sperm whale gene stable ID
    2564                                                           Sperm whale gene name
    2565                                     Sperm whale protein or transcript stable ID
    2566                                            Sperm whale chromosome/scaffold name
    2567                                      Sperm whale chromosome/scaffold start (bp)
    2568                                        Sperm whale chromosome/scaffold end (bp)
    2569                                                  Query protein or transcript ID
    2570                                           Last common ancestor with Sperm whale
    2571                                                       Sperm whale homology type
    2572                            %id. target Sperm whale gene identical to query gene
    2573                            %id. query gene identical to target Sperm whale gene
    2574                                       Sperm whale Gene-order conservation score
    2575                                     Sperm whale Whole-genome alignment coverage
    2576                                Sperm whale orthology confidence [0 low, 1 high]
    2577                                                    Spiny chromis gene stable ID
    2578                                                         Spiny chromis gene name
    2579                                   Spiny chromis protein or transcript stable ID
    2580                                          Spiny chromis chromosome/scaffold name
    2581                                    Spiny chromis chromosome/scaffold start (bp)
    2582                                      Spiny chromis chromosome/scaffold end (bp)
    2583                                                  Query protein or transcript ID
    2584                                         Last common ancestor with Spiny chromis
    2585                                                     Spiny chromis homology type
    2586                          %id. target Spiny chromis gene identical to query gene
    2587                          %id. query gene identical to target Spiny chromis gene
    2588                                     Spiny chromis Gene-order conservation score
    2589                              Spiny chromis orthology confidence [0 low, 1 high]
    2590                                                      Spotted gar gene stable ID
    2591                                                           Spotted gar gene name
    2592                                     Spotted gar protein or transcript stable ID
    2593                                            Spotted gar chromosome/scaffold name
    2594                                      Spotted gar chromosome/scaffold start (bp)
    2595                                        Spotted gar chromosome/scaffold end (bp)
    2596                                                  Query protein or transcript ID
    2597                                           Last common ancestor with Spotted gar
    2598                                                       Spotted gar homology type
    2599                            %id. target Spotted gar gene identical to query gene
    2600                            %id. query gene identical to target Spotted gar gene
    2601                                       Spotted gar Gene-order conservation score
    2602                                Spotted gar orthology confidence [0 low, 1 high]
    2603                                                         Squirrel gene stable ID
    2604                                                              Squirrel gene name
    2605                                        Squirrel protein or transcript stable ID
    2606                                               Squirrel chromosome/scaffold name
    2607                                         Squirrel chromosome/scaffold start (bp)
    2608                                           Squirrel chromosome/scaffold end (bp)
    2609                                                  Query protein or transcript ID
    2610                                              Last common ancestor with Squirrel
    2611                                                          Squirrel homology type
    2612                               %id. target Squirrel gene identical to query gene
    2613                               %id. query gene identical to target Squirrel gene
    2614                                          Squirrel Gene-order conservation score
    2615                                   Squirrel orthology confidence [0 low, 1 high]
    2616                                                     Steppe mouse gene stable ID
    2617                                                          Steppe mouse gene name
    2618                                    Steppe mouse protein or transcript stable ID
    2619                                           Steppe mouse chromosome/scaffold name
    2620                                     Steppe mouse chromosome/scaffold start (bp)
    2621                                       Steppe mouse chromosome/scaffold end (bp)
    2622                                                  Query protein or transcript ID
    2623                                          Last common ancestor with Steppe mouse
    2624                                                      Steppe mouse homology type
    2625                           %id. target Steppe mouse gene identical to query gene
    2626                           %id. query gene identical to target Steppe mouse gene
    2627                                      Steppe mouse Gene-order conservation score
    2628                               Steppe mouse orthology confidence [0 low, 1 high]
    2629                                                      Stickleback gene stable ID
    2630                                                           Stickleback gene name
    2631                                     Stickleback protein or transcript stable ID
    2632                                            Stickleback chromosome/scaffold name
    2633                                      Stickleback chromosome/scaffold start (bp)
    2634                                        Stickleback chromosome/scaffold end (bp)
    2635                                                  Query protein or transcript ID
    2636                                           Last common ancestor with Stickleback
    2637                                                       Stickleback homology type
    2638                            %id. target Stickleback gene identical to query gene
    2639                            %id. query gene identical to target Stickleback gene
    2640                                       Stickleback Gene-order conservation score
    2641                                Stickleback orthology confidence [0 low, 1 high]
    2642                                               Sumatran orangutan gene stable ID
    2643                                                    Sumatran orangutan gene name
    2644                              Sumatran orangutan protein or transcript stable ID
    2645                                     Sumatran orangutan chromosome/scaffold name
    2646                               Sumatran orangutan chromosome/scaffold start (bp)
    2647                                 Sumatran orangutan chromosome/scaffold end (bp)
    2648                                                  Query protein or transcript ID
    2649                                    Last common ancestor with Sumatran orangutan
    2650                                                Sumatran orangutan homology type
    2651                     %id. target Sumatran orangutan gene identical to query gene
    2652                     %id. query gene identical to target Sumatran orangutan gene
    2653                                Sumatran orangutan Gene-order conservation score
    2654                         Sumatran orangutan orthology confidence [0 low, 1 high]
    2655                                                          Tarsier gene stable ID
    2656                                                               Tarsier gene name
    2657                                         Tarsier protein or transcript stable ID
    2658                                                Tarsier chromosome/scaffold name
    2659                                          Tarsier chromosome/scaffold start (bp)
    2660                                            Tarsier chromosome/scaffold end (bp)
    2661                                                  Query protein or transcript ID
    2662                                               Last common ancestor with Tarsier
    2663                                                           Tarsier homology type
    2664                                %id. target Tarsier gene identical to query gene
    2665                                %id. query gene identical to target Tarsier gene
    2666                                           Tarsier Gene-order conservation score
    2667                                    Tarsier orthology confidence [0 low, 1 high]
    2668                                                  Tasmanian devil gene stable ID
    2669                                                       Tasmanian devil gene name
    2670                                 Tasmanian devil protein or transcript stable ID
    2671                                        Tasmanian devil chromosome/scaffold name
    2672                                  Tasmanian devil chromosome/scaffold start (bp)
    2673                                    Tasmanian devil chromosome/scaffold end (bp)
    2674                                                  Query protein or transcript ID
    2675                                       Last common ancestor with Tasmanian devil
    2676                                                   Tasmanian devil homology type
    2677                        %id. target Tasmanian devil gene identical to query gene
    2678                        %id. query gene identical to target Tasmanian devil gene
    2679                                   Tasmanian devil Gene-order conservation score
    2680                            Tasmanian devil orthology confidence [0 low, 1 high]
    2681                                                        Tetraodon gene stable ID
    2682                                                             Tetraodon gene name
    2683                                       Tetraodon protein or transcript stable ID
    2684                                              Tetraodon chromosome/scaffold name
    2685                                        Tetraodon chromosome/scaffold start (bp)
    2686                                          Tetraodon chromosome/scaffold end (bp)
    2687                                                  Query protein or transcript ID
    2688                                             Last common ancestor with Tetraodon
    2689                                                         Tetraodon homology type
    2690                              %id. target Tetraodon gene identical to query gene
    2691                              %id. query gene identical to target Tetraodon gene
    2692                                         Tetraodon Gene-order conservation score
    2693                                  Tetraodon orthology confidence [0 low, 1 high]
    2694                                            Three-toed box turtle gene stable ID
    2695                                                 Three-toed box turtle gene name
    2696                           Three-toed box turtle protein or transcript stable ID
    2697                                  Three-toed box turtle chromosome/scaffold name
    2698                            Three-toed box turtle chromosome/scaffold start (bp)
    2699                              Three-toed box turtle chromosome/scaffold end (bp)
    2700                                                  Query protein or transcript ID
    2701                                 Last common ancestor with Three-toed box turtle
    2702                                             Three-toed box turtle homology type
    2703                  %id. target Three-toed box turtle gene identical to query gene
    2704                  %id. query gene identical to target Three-toed box turtle gene
    2705                             Three-toed box turtle Gene-order conservation score
    2706                      Three-toed box turtle orthology confidence [0 low, 1 high]
    2707                                                            Tiger gene stable ID
    2708                                                                 Tiger gene name
    2709                                           Tiger protein or transcript stable ID
    2710                                                  Tiger chromosome/scaffold name
    2711                                            Tiger chromosome/scaffold start (bp)
    2712                                              Tiger chromosome/scaffold end (bp)
    2713                                                  Query protein or transcript ID
    2714                                                 Last common ancestor with Tiger
    2715                                                             Tiger homology type
    2716                                  %id. target Tiger gene identical to query gene
    2717                                  %id. query gene identical to target Tiger gene
    2718                                             Tiger Gene-order conservation score
    2719                                      Tiger orthology confidence [0 low, 1 high]
    2720                                              Tiger tail seahorse gene stable ID
    2721                                                   Tiger tail seahorse gene name
    2722                             Tiger tail seahorse protein or transcript stable ID
    2723                                    Tiger tail seahorse chromosome/scaffold name
    2724                              Tiger tail seahorse chromosome/scaffold start (bp)
    2725                                Tiger tail seahorse chromosome/scaffold end (bp)
    2726                                                  Query protein or transcript ID
    2727                                   Last common ancestor with Tiger tail seahorse
    2728                                               Tiger tail seahorse homology type
    2729                    %id. target Tiger tail seahorse gene identical to query gene
    2730                    %id. query gene identical to target Tiger tail seahorse gene
    2731                               Tiger tail seahorse Gene-order conservation score
    2732                        Tiger tail seahorse orthology confidence [0 low, 1 high]
    2733                                                      Tongue sole gene stable ID
    2734                                                           Tongue sole gene name
    2735                                     Tongue sole protein or transcript stable ID
    2736                                            Tongue sole chromosome/scaffold name
    2737                                      Tongue sole chromosome/scaffold start (bp)
    2738                                        Tongue sole chromosome/scaffold end (bp)
    2739                                                  Query protein or transcript ID
    2740                                           Last common ancestor with Tongue sole
    2741                                                       Tongue sole homology type
    2742                            %id. target Tongue sole gene identical to query gene
    2743                            %id. query gene identical to target Tongue sole gene
    2744                                       Tongue sole Gene-order conservation score
    2745                                Tongue sole orthology confidence [0 low, 1 high]
    2746                                                       Tree Shrew gene stable ID
    2747                                                            Tree Shrew gene name
    2748                                      Tree Shrew protein or transcript stable ID
    2749                                             Tree Shrew chromosome/scaffold name
    2750                                       Tree Shrew chromosome/scaffold start (bp)
    2751                                         Tree Shrew chromosome/scaffold end (bp)
    2752                                                  Query protein or transcript ID
    2753                                            Last common ancestor with Tree Shrew
    2754                                                        Tree Shrew homology type
    2755                             %id. target Tree Shrew gene identical to query gene
    2756                             %id. query gene identical to target Tree Shrew gene
    2757                                        Tree Shrew Gene-order conservation score
    2758                                 Tree Shrew orthology confidence [0 low, 1 high]
    2759                                             Tropical clawed frog gene stable ID
    2760                                                  Tropical clawed frog gene name
    2761                            Tropical clawed frog protein or transcript stable ID
    2762                                   Tropical clawed frog chromosome/scaffold name
    2763                             Tropical clawed frog chromosome/scaffold start (bp)
    2764                               Tropical clawed frog chromosome/scaffold end (bp)
    2765                                                  Query protein or transcript ID
    2766                                  Last common ancestor with Tropical clawed frog
    2767                                              Tropical clawed frog homology type
    2768                   %id. target Tropical clawed frog gene identical to query gene
    2769                   %id. query gene identical to target Tropical clawed frog gene
    2770                              Tropical clawed frog Gene-order conservation score
    2771                       Tropical clawed frog orthology confidence [0 low, 1 high]
    2772                                                          Tuatara gene stable ID
    2773                                                               Tuatara gene name
    2774                                         Tuatara protein or transcript stable ID
    2775                                                Tuatara chromosome/scaffold name
    2776                                          Tuatara chromosome/scaffold start (bp)
    2777                                            Tuatara chromosome/scaffold end (bp)
    2778                                                  Query protein or transcript ID
    2779                                               Last common ancestor with Tuatara
    2780                                                           Tuatara homology type
    2781                                %id. target Tuatara gene identical to query gene
    2782                                %id. query gene identical to target Tuatara gene
    2783                                           Tuatara Gene-order conservation score
    2784                                    Tuatara orthology confidence [0 low, 1 high]
    2785                                                           Turbot gene stable ID
    2786                                                                Turbot gene name
    2787                                          Turbot protein or transcript stable ID
    2788                                                 Turbot chromosome/scaffold name
    2789                                           Turbot chromosome/scaffold start (bp)
    2790                                             Turbot chromosome/scaffold end (bp)
    2791                                                  Query protein or transcript ID
    2792                                                Last common ancestor with Turbot
    2793                                                            Turbot homology type
    2794                                 %id. target Turbot gene identical to query gene
    2795                                 %id. query gene identical to target Turbot gene
    2796                                            Turbot Gene-order conservation score
    2797                                     Turbot orthology confidence [0 low, 1 high]
    2798                                                           Turkey gene stable ID
    2799                                                                Turkey gene name
    2800                                          Turkey protein or transcript stable ID
    2801                                                 Turkey chromosome/scaffold name
    2802                                           Turkey chromosome/scaffold start (bp)
    2803                                             Turkey chromosome/scaffold end (bp)
    2804                                                  Query protein or transcript ID
    2805                                                Last common ancestor with Turkey
    2806                                                            Turkey homology type
    2807                                 %id. target Turkey gene identical to query gene
    2808                                 %id. query gene identical to target Turkey gene
    2809                                            Turkey Gene-order conservation score
    2810                                     Turkey orthology confidence [0 low, 1 high]
    2811                                              Turquoise killifish gene stable ID
    2812                                                   Turquoise killifish gene name
    2813                             Turquoise killifish protein or transcript stable ID
    2814                                    Turquoise killifish chromosome/scaffold name
    2815                              Turquoise killifish chromosome/scaffold start (bp)
    2816                                Turquoise killifish chromosome/scaffold end (bp)
    2817                                                  Query protein or transcript ID
    2818                                   Last common ancestor with Turquoise killifish
    2819                                               Turquoise killifish homology type
    2820                    %id. target Turquoise killifish gene identical to query gene
    2821                    %id. query gene identical to target Turquoise killifish gene
    2822                               Turquoise killifish Gene-order conservation score
    2823                        Turquoise killifish orthology confidence [0 low, 1 high]
    2824                           Upper Galilee mountains blind mole rat gene stable ID
    2825                                Upper Galilee mountains blind mole rat gene name
    2826          Upper Galilee mountains blind mole rat protein or transcript stable ID
    2827                 Upper Galilee mountains blind mole rat chromosome/scaffold name
    2828           Upper Galilee mountains blind mole rat chromosome/scaffold start (bp)
    2829             Upper Galilee mountains blind mole rat chromosome/scaffold end (bp)
    2830                                                  Query protein or transcript ID
    2831                Last common ancestor with Upper Galilee mountains blind mole rat
    2832                            Upper Galilee mountains blind mole rat homology type
    2833 %id. target Upper Galilee mountains blind mole rat gene identical to query gene
    2834 %id. query gene identical to target Upper Galilee mountains blind mole rat gene
    2835            Upper Galilee mountains blind mole rat Gene-order conservation score
    2836     Upper Galilee mountains blind mole rat orthology confidence [0 low, 1 high]
    2837                                                          Vaquita gene stable ID
    2838                                                               Vaquita gene name
    2839                                         Vaquita protein or transcript stable ID
    2840                                                Vaquita chromosome/scaffold name
    2841                                          Vaquita chromosome/scaffold start (bp)
    2842                                            Vaquita chromosome/scaffold end (bp)
    2843                                                  Query protein or transcript ID
    2844                                               Last common ancestor with Vaquita
    2845                                                           Vaquita homology type
    2846                                %id. target Vaquita gene identical to query gene
    2847                                %id. query gene identical to target Vaquita gene
    2848                                           Vaquita Gene-order conservation score
    2849                                         Vaquita Whole-genome alignment coverage
    2850                                    Vaquita orthology confidence [0 low, 1 high]
    2851                                                       Vervet-AGM gene stable ID
    2852                                                            Vervet-AGM gene name
    2853                                      Vervet-AGM protein or transcript stable ID
    2854                                             Vervet-AGM chromosome/scaffold name
    2855                                       Vervet-AGM chromosome/scaffold start (bp)
    2856                                         Vervet-AGM chromosome/scaffold end (bp)
    2857                                                  Query protein or transcript ID
    2858                                            Last common ancestor with Vervet-AGM
    2859                                                        Vervet-AGM homology type
    2860                             %id. target Vervet-AGM gene identical to query gene
    2861                             %id. query gene identical to target Vervet-AGM gene
    2862                                        Vervet-AGM Gene-order conservation score
    2863                                      Vervet-AGM Whole-genome alignment coverage
    2864                                 Vervet-AGM orthology confidence [0 low, 1 high]
    2865                                                          Wallaby gene stable ID
    2866                                                               Wallaby gene name
    2867                                         Wallaby protein or transcript stable ID
    2868                                                Wallaby chromosome/scaffold name
    2869                                          Wallaby chromosome/scaffold start (bp)
    2870                                            Wallaby chromosome/scaffold end (bp)
    2871                                                  Query protein or transcript ID
    2872                                               Last common ancestor with Wallaby
    2873                                                           Wallaby homology type
    2874                                %id. target Wallaby gene identical to query gene
    2875                                %id. query gene identical to target Wallaby gene
    2876                                           Wallaby Gene-order conservation score
    2877                                    Wallaby orthology confidence [0 low, 1 high]
    2878                                        White-tufted-ear marmoset gene stable ID
    2879                                             White-tufted-ear marmoset gene name
    2880                       White-tufted-ear marmoset protein or transcript stable ID
    2881                              White-tufted-ear marmoset chromosome/scaffold name
    2882                        White-tufted-ear marmoset chromosome/scaffold start (bp)
    2883                          White-tufted-ear marmoset chromosome/scaffold end (bp)
    2884                                                  Query protein or transcript ID
    2885                             Last common ancestor with White-tufted-ear marmoset
    2886                                         White-tufted-ear marmoset homology type
    2887              %id. target White-tufted-ear marmoset gene identical to query gene
    2888              %id. query gene identical to target White-tufted-ear marmoset gene
    2889                         White-tufted-ear marmoset Gene-order conservation score
    2890                  White-tufted-ear marmoset orthology confidence [0 low, 1 high]
    2891                                                         Wild yak gene stable ID
    2892                                                              Wild yak gene name
    2893                                        Wild yak protein or transcript stable ID
    2894                                               Wild yak chromosome/scaffold name
    2895                                         Wild yak chromosome/scaffold start (bp)
    2896                                           Wild yak chromosome/scaffold end (bp)
    2897                                                  Query protein or transcript ID
    2898                                              Last common ancestor with Wild yak
    2899                                                          Wild yak homology type
    2900                               %id. target Wild yak gene identical to query gene
    2901                               %id. query gene identical to target Wild yak gene
    2902                                          Wild yak Gene-order conservation score
    2903                                   Wild yak orthology confidence [0 low, 1 high]
    2904                                                     Yarkand deer gene stable ID
    2905                                                          Yarkand deer gene name
    2906                                    Yarkand deer protein or transcript stable ID
    2907                                           Yarkand deer chromosome/scaffold name
    2908                                     Yarkand deer chromosome/scaffold start (bp)
    2909                                       Yarkand deer chromosome/scaffold end (bp)
    2910                                                  Query protein or transcript ID
    2911                                          Last common ancestor with Yarkand deer
    2912                                                      Yarkand deer homology type
    2913                           %id. target Yarkand deer gene identical to query gene
    2914                           %id. query gene identical to target Yarkand deer gene
    2915                                      Yarkand deer Gene-order conservation score
    2916                                    Yarkand deer Whole-genome alignment coverage
    2917                               Yarkand deer orthology confidence [0 low, 1 high]
    2918                                             Yellowtail amberjack gene stable ID
    2919                                                  Yellowtail amberjack gene name
    2920                            Yellowtail amberjack protein or transcript stable ID
    2921                                   Yellowtail amberjack chromosome/scaffold name
    2922                             Yellowtail amberjack chromosome/scaffold start (bp)
    2923                               Yellowtail amberjack chromosome/scaffold end (bp)
    2924                                                  Query protein or transcript ID
    2925                                  Last common ancestor with Yellowtail amberjack
    2926                                              Yellowtail amberjack homology type
    2927                   %id. target Yellowtail amberjack gene identical to query gene
    2928                   %id. query gene identical to target Yellowtail amberjack gene
    2929                              Yellowtail amberjack Gene-order conservation score
    2930                       Yellowtail amberjack orthology confidence [0 low, 1 high]
    2931                                                      Zebra finch gene stable ID
    2932                                                           Zebra finch gene name
    2933                                     Zebra finch protein or transcript stable ID
    2934                                            Zebra finch chromosome/scaffold name
    2935                                      Zebra finch chromosome/scaffold start (bp)
    2936                                        Zebra finch chromosome/scaffold end (bp)
    2937                                                  Query protein or transcript ID
    2938                                           Last common ancestor with Zebra finch
    2939                                                       Zebra finch homology type
    2940                            %id. target Zebra finch gene identical to query gene
    2941                            %id. query gene identical to target Zebra finch gene
    2942                                       Zebra finch Gene-order conservation score
    2943                                Zebra finch orthology confidence [0 low, 1 high]
    2944                                                      Zebra mbuna gene stable ID
    2945                                                           Zebra mbuna gene name
    2946                                     Zebra mbuna protein or transcript stable ID
    2947                                            Zebra mbuna chromosome/scaffold name
    2948                                      Zebra mbuna chromosome/scaffold start (bp)
    2949                                        Zebra mbuna chromosome/scaffold end (bp)
    2950                                                  Query protein or transcript ID
    2951                                           Last common ancestor with Zebra mbuna
    2952                                                       Zebra mbuna homology type
    2953                            %id. target Zebra mbuna gene identical to query gene
    2954                            %id. query gene identical to target Zebra mbuna gene
    2955                                       Zebra mbuna Gene-order conservation score
    2956                                Zebra mbuna orthology confidence [0 low, 1 high]
    2957                                                        Zebrafish gene stable ID
    2958                                                             Zebrafish gene name
    2959                                       Zebrafish protein or transcript stable ID
    2960                                              Zebrafish chromosome/scaffold name
    2961                                        Zebrafish chromosome/scaffold start (bp)
    2962                                          Zebrafish chromosome/scaffold end (bp)
    2963                                                  Query protein or transcript ID
    2964                                             Last common ancestor with Zebrafish
    2965                                                         Zebrafish homology type
    2966                              %id. target Zebrafish gene identical to query gene
    2967                              %id. query gene identical to target Zebrafish gene
    2968                                         Zebrafish Gene-order conservation score
    2969                                  Zebrafish orthology confidence [0 low, 1 high]
    2970                                                      Zig-zag eel gene stable ID
    2971                                                           Zig-zag eel gene name
    2972                                     Zig-zag eel protein or transcript stable ID
    2973                                            Zig-zag eel chromosome/scaffold name
    2974                                      Zig-zag eel chromosome/scaffold start (bp)
    2975                                        Zig-zag eel chromosome/scaffold end (bp)
    2976                                                  Query protein or transcript ID
    2977                                           Last common ancestor with Zig-zag eel
    2978                                                       Zig-zag eel homology type
    2979                            %id. target Zig-zag eel gene identical to query gene
    2980                            %id. query gene identical to target Zig-zag eel gene
    2981                                       Zig-zag eel Gene-order conservation score
    2982                                Zig-zag eel orthology confidence [0 low, 1 high]
    2983                                                    Pig paralogue gene stable ID
    2984                                              Pig paralogue associated gene name
    2985                                          Pig paralogue protein or transcript ID
    2986                                          Pig paralogue chromosome/scaffold name
    2987                                    Pig paralogue chromosome/scaffold start (bp)
    2988                                      Pig paralogue chromosome/scaffold end (bp)
    2989                                        Paralogue query protein or transcript ID
    2990                                         Paralogue last common ancestor with Pig
    2991                                                     Pig paralogue homology type
    2992                          Paralogue %id. target Pig gene identical to query gene
    2993                          Paralogue %id. query gene identical to target Pig gene
    2994                                                          Unspliced (Transcript)
    2995                                                                Unspliced (Gene)
    2996                                                              Flank (Transcript)
    2997                                                                    Flank (Gene)
    2998                                                Flank-coding region (Transcript)
    2999                                                      Flank-coding region (Gene)
    3000                                                                          5' UTR
    3001                                                                          3' UTR
    3002                                                                  Exon sequences
    3003                                                                  cDNA sequences
    3004                                                                 Coding sequence
    3005                                                                         Peptide
    3006                                                                  upstream_flank
    3007                                                                downstream_flank
    3008                                                                  Gene stable ID
    3009                                                          Gene stable ID version
    3010                                                                Gene description
    3011                                                                       Gene name
    3012                                                             Source of gene name
    3013                                                        Chromosome/scaffold name
    3014                                                                 Gene start (bp)
    3015                                                                   Gene end (bp)
    3016                                                                       Gene type
    3017                                                                  Version (gene)
    3018                                                                      UniParc ID
    3019                                                         UniProtKB/Swiss-Prot ID
    3020                                                             UniProtKB/TrEMBL ID
    3021                                                         CDS start (within cDNA)
    3022                                                           CDS end (within cDNA)
    3023                                                                    5' UTR start
    3024                                                                      5' UTR end
    3025                                                                    3' UTR start
    3026                                                                      3' UTR end
    3027                                                            Transcript stable ID
    3028                                                    Transcript stable ID version
    3029                                                               Protein stable ID
    3030                                                       Protein stable ID version
    3031                                                                 Transcript type
    3032                                                            Version (transcript)
    3033                                                               Version (protein)
    3034                                                                          Strand
    3035                                                           Transcript start (bp)
    3036                                                             Transcript end (bp)
    3037                                                  Transcription start site (TSS)
    3038                                      Transcript length (including UTRs and CDS)
    3039                                                                      CDS Length
    3040                                                                       CDS start
    3041                                                                         CDS end
    3042                                                                  Exon stable ID
    3043                                                          Exon region start (bp)
    3044                                                            Exon region end (bp)
    3045                                                                          Strand
    3046                                                         Exon rank in transcript
    3047                                                                     Start phase
    3048                                                                       End phase
    3049                                                               cDNA coding start
    3050                                                                 cDNA coding end
    3051                                                            Genomic coding start
    3052                                                              Genomic coding end
    3053                                                               Constitutive exon
                 page
    1    feature_page
    2    feature_page
    3    feature_page
    4    feature_page
    5    feature_page
    6    feature_page
    7    feature_page
    8    feature_page
    9    feature_page
    10   feature_page
    11   feature_page
    12   feature_page
    13   feature_page
    14   feature_page
    15   feature_page
    16   feature_page
    17   feature_page
    18   feature_page
    19   feature_page
    20   feature_page
    21   feature_page
    22   feature_page
    23   feature_page
    24   feature_page
    25   feature_page
    26   feature_page
    27   feature_page
    28   feature_page
    29   feature_page
    30   feature_page
    31   feature_page
    32   feature_page
    33   feature_page
    34   feature_page
    35   feature_page
    36   feature_page
    37   feature_page
    38   feature_page
    39   feature_page
    40   feature_page
    41   feature_page
    42   feature_page
    43   feature_page
    44   feature_page
    45   feature_page
    46   feature_page
    47   feature_page
    48   feature_page
    49   feature_page
    50   feature_page
    51   feature_page
    52   feature_page
    53   feature_page
    54   feature_page
    55   feature_page
    56   feature_page
    57   feature_page
    58   feature_page
    59   feature_page
    60   feature_page
    61   feature_page
    62   feature_page
    63   feature_page
    64   feature_page
    65   feature_page
    66   feature_page
    67   feature_page
    68   feature_page
    69   feature_page
    70   feature_page
    71   feature_page
    72   feature_page
    73   feature_page
    74   feature_page
    75   feature_page
    76   feature_page
    77   feature_page
    78   feature_page
    79   feature_page
    80   feature_page
    81   feature_page
    82   feature_page
    83   feature_page
    84   feature_page
    85   feature_page
    86   feature_page
    87   feature_page
    88   feature_page
    89   feature_page
    90   feature_page
    91   feature_page
    92   feature_page
    93   feature_page
    94   feature_page
    95   feature_page
    96   feature_page
    97   feature_page
    98   feature_page
    99   feature_page
    100  feature_page
    101  feature_page
    102  feature_page
    103  feature_page
    104  feature_page
    105  feature_page
    106  feature_page
    107  feature_page
    108  feature_page
    109  feature_page
    110  feature_page
    111  feature_page
    112  feature_page
    113  feature_page
    114  feature_page
    115  feature_page
    116  feature_page
    117  feature_page
    118  feature_page
    119  feature_page
    120  feature_page
    121  feature_page
    122  feature_page
    123  feature_page
    124  feature_page
    125  feature_page
    126  feature_page
    127  feature_page
    128  feature_page
    129  feature_page
    130  feature_page
    131  feature_page
    132  feature_page
    133  feature_page
    134  feature_page
    135  feature_page
    136  feature_page
    137  feature_page
    138  feature_page
    139  feature_page
    140  feature_page
    141  feature_page
    142  feature_page
    143  feature_page
    144  feature_page
    145  feature_page
    146     structure
    147     structure
    148     structure
    149     structure
    150     structure
    151     structure
    152     structure
    153     structure
    154     structure
    155     structure
    156     structure
    157     structure
    158     structure
    159     structure
    160     structure
    161     structure
    162     structure
    163     structure
    164     structure
    165     structure
    166     structure
    167     structure
    168     structure
    169     structure
    170     structure
    171     structure
    172     structure
    173     structure
    174     structure
    175     structure
    176     structure
    177     structure
    178     structure
    179     structure
    180     structure
    181     structure
    182     structure
    183     structure
    184     structure
    185     structure
    186      homologs
    187      homologs
    188      homologs
    189      homologs
    190      homologs
    191      homologs
    192      homologs
    193      homologs
    194      homologs
    195      homologs
    196      homologs
    197      homologs
    198      homologs
    199      homologs
    200      homologs
    201      homologs
    202      homologs
    203      homologs
    204      homologs
    205      homologs
    206      homologs
    207      homologs
    208      homologs
    209      homologs
    210      homologs
    211      homologs
    212      homologs
    213      homologs
    214      homologs
    215      homologs
    216      homologs
    217      homologs
    218      homologs
    219      homologs
    220      homologs
    221      homologs
    222      homologs
    223      homologs
    224      homologs
    225      homologs
    226      homologs
    227      homologs
    228      homologs
    229      homologs
    230      homologs
    231      homologs
    232      homologs
    233      homologs
    234      homologs
    235      homologs
    236      homologs
    237      homologs
    238      homologs
    239      homologs
    240      homologs
    241      homologs
    242      homologs
    243      homologs
    244      homologs
    245      homologs
    246      homologs
    247      homologs
    248      homologs
    249      homologs
    250      homologs
    251      homologs
    252      homologs
    253      homologs
    254      homologs
    255      homologs
    256      homologs
    257      homologs
    258      homologs
    259      homologs
    260      homologs
    261      homologs
    262      homologs
    263      homologs
    264      homologs
    265      homologs
    266      homologs
    267      homologs
    268      homologs
    269      homologs
    270      homologs
    271      homologs
    272      homologs
    273      homologs
    274      homologs
    275      homologs
    276      homologs
    277      homologs
    278      homologs
    279      homologs
    280      homologs
    281      homologs
    282      homologs
    283      homologs
    284      homologs
    285      homologs
    286      homologs
    287      homologs
    288      homologs
    289      homologs
    290      homologs
    291      homologs
    292      homologs
    293      homologs
    294      homologs
    295      homologs
    296      homologs
    297      homologs
    298      homologs
    299      homologs
    300      homologs
    301      homologs
    302      homologs
    303      homologs
    304      homologs
    305      homologs
    306      homologs
    307      homologs
    308      homologs
    309      homologs
    310      homologs
    311      homologs
    312      homologs
    313      homologs
    314      homologs
    315      homologs
    316      homologs
    317      homologs
    318      homologs
    319      homologs
    320      homologs
    321      homologs
    322      homologs
    323      homologs
    324      homologs
    325      homologs
    326      homologs
    327      homologs
    328      homologs
    329      homologs
    330      homologs
    331      homologs
    332      homologs
    333      homologs
    334      homologs
    335      homologs
    336      homologs
    337      homologs
    338      homologs
    339      homologs
    340      homologs
    341      homologs
    342      homologs
    343      homologs
    344      homologs
    345      homologs
    346      homologs
    347      homologs
    348      homologs
    349      homologs
    350      homologs
    351      homologs
    352      homologs
    353      homologs
    354      homologs
    355      homologs
    356      homologs
    357      homologs
    358      homologs
    359      homologs
    360      homologs
    361      homologs
    362      homologs
    363      homologs
    364      homologs
    365      homologs
    366      homologs
    367      homologs
    368      homologs
    369      homologs
    370      homologs
    371      homologs
    372      homologs
    373      homologs
    374      homologs
    375      homologs
    376      homologs
    377      homologs
    378      homologs
    379      homologs
    380      homologs
    381      homologs
    382      homologs
    383      homologs
    384      homologs
    385      homologs
    386      homologs
    387      homologs
    388      homologs
    389      homologs
    390      homologs
    391      homologs
    392      homologs
    393      homologs
    394      homologs
    395      homologs
    396      homologs
    397      homologs
    398      homologs
    399      homologs
    400      homologs
    401      homologs
    402      homologs
    403      homologs
    404      homologs
    405      homologs
    406      homologs
    407      homologs
    408      homologs
    409      homologs
    410      homologs
    411      homologs
    412      homologs
    413      homologs
    414      homologs
    415      homologs
    416      homologs
    417      homologs
    418      homologs
    419      homologs
    420      homologs
    421      homologs
    422      homologs
    423      homologs
    424      homologs
    425      homologs
    426      homologs
    427      homologs
    428      homologs
    429      homologs
    430      homologs
    431      homologs
    432      homologs
    433      homologs
    434      homologs
    435      homologs
    436      homologs
    437      homologs
    438      homologs
    439      homologs
    440      homologs
    441      homologs
    442      homologs
    443      homologs
    444      homologs
    445      homologs
    446      homologs
    447      homologs
    448      homologs
    449      homologs
    450      homologs
    451      homologs
    452      homologs
    453      homologs
    454      homologs
    455      homologs
    456      homologs
    457      homologs
    458      homologs
    459      homologs
    460      homologs
    461      homologs
    462      homologs
    463      homologs
    464      homologs
    465      homologs
    466      homologs
    467      homologs
    468      homologs
    469      homologs
    470      homologs
    471      homologs
    472      homologs
    473      homologs
    474      homologs
    475      homologs
    476      homologs
    477      homologs
    478      homologs
    479      homologs
    480      homologs
    481      homologs
    482      homologs
    483      homologs
    484      homologs
    485      homologs
    486      homologs
    487      homologs
    488      homologs
    489      homologs
    490      homologs
    491      homologs
    492      homologs
    493      homologs
    494      homologs
    495      homologs
    496      homologs
    497      homologs
    498      homologs
    499      homologs
    500      homologs
    501      homologs
    502      homologs
    503      homologs
    504      homologs
    505      homologs
    506      homologs
    507      homologs
    508      homologs
    509      homologs
    510      homologs
    511      homologs
    512      homologs
    513      homologs
    514      homologs
    515      homologs
    516      homologs
    517      homologs
    518      homologs
    519      homologs
    520      homologs
    521      homologs
    522      homologs
    523      homologs
    524      homologs
    525      homologs
    526      homologs
    527      homologs
    528      homologs
    529      homologs
    530      homologs
    531      homologs
    532      homologs
    533      homologs
    534      homologs
    535      homologs
    536      homologs
    537      homologs
    538      homologs
    539      homologs
    540      homologs
    541      homologs
    542      homologs
    543      homologs
    544      homologs
    545      homologs
    546      homologs
    547      homologs
    548      homologs
    549      homologs
    550      homologs
    551      homologs
    552      homologs
    553      homologs
    554      homologs
    555      homologs
    556      homologs
    557      homologs
    558      homologs
    559      homologs
    560      homologs
    561      homologs
    562      homologs
    563      homologs
    564      homologs
    565      homologs
    566      homologs
    567      homologs
    568      homologs
    569      homologs
    570      homologs
    571      homologs
    572      homologs
    573      homologs
    574      homologs
    575      homologs
    576      homologs
    577      homologs
    578      homologs
    579      homologs
    580      homologs
    581      homologs
    582      homologs
    583      homologs
    584      homologs
    585      homologs
    586      homologs
    587      homologs
    588      homologs
    589      homologs
    590      homologs
    591      homologs
    592      homologs
    593      homologs
    594      homologs
    595      homologs
    596      homologs
    597      homologs
    598      homologs
    599      homologs
    600      homologs
    601      homologs
    602      homologs
    603      homologs
    604      homologs
    605      homologs
    606      homologs
    607      homologs
    608      homologs
    609      homologs
    610      homologs
    611      homologs
    612      homologs
    613      homologs
    614      homologs
    615      homologs
    616      homologs
    617      homologs
    618      homologs
    619      homologs
    620      homologs
    621      homologs
    622      homologs
    623      homologs
    624      homologs
    625      homologs
    626      homologs
    627      homologs
    628      homologs
    629      homologs
    630      homologs
    631      homologs
    632      homologs
    633      homologs
    634      homologs
    635      homologs
    636      homologs
    637      homologs
    638      homologs
    639      homologs
    640      homologs
    641      homologs
    642      homologs
    643      homologs
    644      homologs
    645      homologs
    646      homologs
    647      homologs
    648      homologs
    649      homologs
    650      homologs
    651      homologs
    652      homologs
    653      homologs
    654      homologs
    655      homologs
    656      homologs
    657      homologs
    658      homologs
    659      homologs
    660      homologs
    661      homologs
    662      homologs
    663      homologs
    664      homologs
    665      homologs
    666      homologs
    667      homologs
    668      homologs
    669      homologs
    670      homologs
    671      homologs
    672      homologs
    673      homologs
    674      homologs
    675      homologs
    676      homologs
    677      homologs
    678      homologs
    679      homologs
    680      homologs
    681      homologs
    682      homologs
    683      homologs
    684      homologs
    685      homologs
    686      homologs
    687      homologs
    688      homologs
    689      homologs
    690      homologs
    691      homologs
    692      homologs
    693      homologs
    694      homologs
    695      homologs
    696      homologs
    697      homologs
    698      homologs
    699      homologs
    700      homologs
    701      homologs
    702      homologs
    703      homologs
    704      homologs
    705      homologs
    706      homologs
    707      homologs
    708      homologs
    709      homologs
    710      homologs
    711      homologs
    712      homologs
    713      homologs
    714      homologs
    715      homologs
    716      homologs
    717      homologs
    718      homologs
    719      homologs
    720      homologs
    721      homologs
    722      homologs
    723      homologs
    724      homologs
    725      homologs
    726      homologs
    727      homologs
    728      homologs
    729      homologs
    730      homologs
    731      homologs
    732      homologs
    733      homologs
    734      homologs
    735      homologs
    736      homologs
    737      homologs
    738      homologs
    739      homologs
    740      homologs
    741      homologs
    742      homologs
    743      homologs
    744      homologs
    745      homologs
    746      homologs
    747      homologs
    748      homologs
    749      homologs
    750      homologs
    751      homologs
    752      homologs
    753      homologs
    754      homologs
    755      homologs
    756      homologs
    757      homologs
    758      homologs
    759      homologs
    760      homologs
    761      homologs
    762      homologs
    763      homologs
    764      homologs
    765      homologs
    766      homologs
    767      homologs
    768      homologs
    769      homologs
    770      homologs
    771      homologs
    772      homologs
    773      homologs
    774      homologs
    775      homologs
    776      homologs
    777      homologs
    778      homologs
    779      homologs
    780      homologs
    781      homologs
    782      homologs
    783      homologs
    784      homologs
    785      homologs
    786      homologs
    787      homologs
    788      homologs
    789      homologs
    790      homologs
    791      homologs
    792      homologs
    793      homologs
    794      homologs
    795      homologs
    796      homologs
    797      homologs
    798      homologs
    799      homologs
    800      homologs
    801      homologs
    802      homologs
    803      homologs
    804      homologs
    805      homologs
    806      homologs
    807      homologs
    808      homologs
    809      homologs
    810      homologs
    811      homologs
    812      homologs
    813      homologs
    814      homologs
    815      homologs
    816      homologs
    817      homologs
    818      homologs
    819      homologs
    820      homologs
    821      homologs
    822      homologs
    823      homologs
    824      homologs
    825      homologs
    826      homologs
    827      homologs
    828      homologs
    829      homologs
    830      homologs
    831      homologs
    832      homologs
    833      homologs
    834      homologs
    835      homologs
    836      homologs
    837      homologs
    838      homologs
    839      homologs
    840      homologs
    841      homologs
    842      homologs
    843      homologs
    844      homologs
    845      homologs
    846      homologs
    847      homologs
    848      homologs
    849      homologs
    850      homologs
    851      homologs
    852      homologs
    853      homologs
    854      homologs
    855      homologs
    856      homologs
    857      homologs
    858      homologs
    859      homologs
    860      homologs
    861      homologs
    862      homologs
    863      homologs
    864      homologs
    865      homologs
    866      homologs
    867      homologs
    868      homologs
    869      homologs
    870      homologs
    871      homologs
    872      homologs
    873      homologs
    874      homologs
    875      homologs
    876      homologs
    877      homologs
    878      homologs
    879      homologs
    880      homologs
    881      homologs
    882      homologs
    883      homologs
    884      homologs
    885      homologs
    886      homologs
    887      homologs
    888      homologs
    889      homologs
    890      homologs
    891      homologs
    892      homologs
    893      homologs
    894      homologs
    895      homologs
    896      homologs
    897      homologs
    898      homologs
    899      homologs
    900      homologs
    901      homologs
    902      homologs
    903      homologs
    904      homologs
    905      homologs
    906      homologs
    907      homologs
    908      homologs
    909      homologs
    910      homologs
    911      homologs
    912      homologs
    913      homologs
    914      homologs
    915      homologs
    916      homologs
    917      homologs
    918      homologs
    919      homologs
    920      homologs
    921      homologs
    922      homologs
    923      homologs
    924      homologs
    925      homologs
    926      homologs
    927      homologs
    928      homologs
    929      homologs
    930      homologs
    931      homologs
    932      homologs
    933      homologs
    934      homologs
    935      homologs
    936      homologs
    937      homologs
    938      homologs
    939      homologs
    940      homologs
    941      homologs
    942      homologs
    943      homologs
    944      homologs
    945      homologs
    946      homologs
    947      homologs
    948      homologs
    949      homologs
    950      homologs
    951      homologs
    952      homologs
    953      homologs
    954      homologs
    955      homologs
    956      homologs
    957      homologs
    958      homologs
    959      homologs
    960      homologs
    961      homologs
    962      homologs
    963      homologs
    964      homologs
    965      homologs
    966      homologs
    967      homologs
    968      homologs
    969      homologs
    970      homologs
    971      homologs
    972      homologs
    973      homologs
    974      homologs
    975      homologs
    976      homologs
    977      homologs
    978      homologs
    979      homologs
    980      homologs
    981      homologs
    982      homologs
    983      homologs
    984      homologs
    985      homologs
    986      homologs
    987      homologs
    988      homologs
    989      homologs
    990      homologs
    991      homologs
    992      homologs
    993      homologs
    994      homologs
    995      homologs
    996      homologs
    997      homologs
    998      homologs
    999      homologs
    1000     homologs
    1001     homologs
    1002     homologs
    1003     homologs
    1004     homologs
    1005     homologs
    1006     homologs
    1007     homologs
    1008     homologs
    1009     homologs
    1010     homologs
    1011     homologs
    1012     homologs
    1013     homologs
    1014     homologs
    1015     homologs
    1016     homologs
    1017     homologs
    1018     homologs
    1019     homologs
    1020     homologs
    1021     homologs
    1022     homologs
    1023     homologs
    1024     homologs
    1025     homologs
    1026     homologs
    1027     homologs
    1028     homologs
    1029     homologs
    1030     homologs
    1031     homologs
    1032     homologs
    1033     homologs
    1034     homologs
    1035     homologs
    1036     homologs
    1037     homologs
    1038     homologs
    1039     homologs
    1040     homologs
    1041     homologs
    1042     homologs
    1043     homologs
    1044     homologs
    1045     homologs
    1046     homologs
    1047     homologs
    1048     homologs
    1049     homologs
    1050     homologs
    1051     homologs
    1052     homologs
    1053     homologs
    1054     homologs
    1055     homologs
    1056     homologs
    1057     homologs
    1058     homologs
    1059     homologs
    1060     homologs
    1061     homologs
    1062     homologs
    1063     homologs
    1064     homologs
    1065     homologs
    1066     homologs
    1067     homologs
    1068     homologs
    1069     homologs
    1070     homologs
    1071     homologs
    1072     homologs
    1073     homologs
    1074     homologs
    1075     homologs
    1076     homologs
    1077     homologs
    1078     homologs
    1079     homologs
    1080     homologs
    1081     homologs
    1082     homologs
    1083     homologs
    1084     homologs
    1085     homologs
    1086     homologs
    1087     homologs
    1088     homologs
    1089     homologs
    1090     homologs
    1091     homologs
    1092     homologs
    1093     homologs
    1094     homologs
    1095     homologs
    1096     homologs
    1097     homologs
    1098     homologs
    1099     homologs
    1100     homologs
    1101     homologs
    1102     homologs
    1103     homologs
    1104     homologs
    1105     homologs
    1106     homologs
    1107     homologs
    1108     homologs
    1109     homologs
    1110     homologs
    1111     homologs
    1112     homologs
    1113     homologs
    1114     homologs
    1115     homologs
    1116     homologs
    1117     homologs
    1118     homologs
    1119     homologs
    1120     homologs
    1121     homologs
    1122     homologs
    1123     homologs
    1124     homologs
    1125     homologs
    1126     homologs
    1127     homologs
    1128     homologs
    1129     homologs
    1130     homologs
    1131     homologs
    1132     homologs
    1133     homologs
    1134     homologs
    1135     homologs
    1136     homologs
    1137     homologs
    1138     homologs
    1139     homologs
    1140     homologs
    1141     homologs
    1142     homologs
    1143     homologs
    1144     homologs
    1145     homologs
    1146     homologs
    1147     homologs
    1148     homologs
    1149     homologs
    1150     homologs
    1151     homologs
    1152     homologs
    1153     homologs
    1154     homologs
    1155     homologs
    1156     homologs
    1157     homologs
    1158     homologs
    1159     homologs
    1160     homologs
    1161     homologs
    1162     homologs
    1163     homologs
    1164     homologs
    1165     homologs
    1166     homologs
    1167     homologs
    1168     homologs
    1169     homologs
    1170     homologs
    1171     homologs
    1172     homologs
    1173     homologs
    1174     homologs
    1175     homologs
    1176     homologs
    1177     homologs
    1178     homologs
    1179     homologs
    1180     homologs
    1181     homologs
    1182     homologs
    1183     homologs
    1184     homologs
    1185     homologs
    1186     homologs
    1187     homologs
    1188     homologs
    1189     homologs
    1190     homologs
    1191     homologs
    1192     homologs
    1193     homologs
    1194     homologs
    1195     homologs
    1196     homologs
    1197     homologs
    1198     homologs
    1199     homologs
    1200     homologs
    1201     homologs
    1202     homologs
    1203     homologs
    1204     homologs
    1205     homologs
    1206     homologs
    1207     homologs
    1208     homologs
    1209     homologs
    1210     homologs
    1211     homologs
    1212     homologs
    1213     homologs
    1214     homologs
    1215     homologs
    1216     homologs
    1217     homologs
    1218     homologs
    1219     homologs
    1220     homologs
    1221     homologs
    1222     homologs
    1223     homologs
    1224     homologs
    1225     homologs
    1226     homologs
    1227     homologs
    1228     homologs
    1229     homologs
    1230     homologs
    1231     homologs
    1232     homologs
    1233     homologs
    1234     homologs
    1235     homologs
    1236     homologs
    1237     homologs
    1238     homologs
    1239     homologs
    1240     homologs
    1241     homologs
    1242     homologs
    1243     homologs
    1244     homologs
    1245     homologs
    1246     homologs
    1247     homologs
    1248     homologs
    1249     homologs
    1250     homologs
    1251     homologs
    1252     homologs
    1253     homologs
    1254     homologs
    1255     homologs
    1256     homologs
    1257     homologs
    1258     homologs
    1259     homologs
    1260     homologs
    1261     homologs
    1262     homologs
    1263     homologs
    1264     homologs
    1265     homologs
    1266     homologs
    1267     homologs
    1268     homologs
    1269     homologs
    1270     homologs
    1271     homologs
    1272     homologs
    1273     homologs
    1274     homologs
    1275     homologs
    1276     homologs
    1277     homologs
    1278     homologs
    1279     homologs
    1280     homologs
    1281     homologs
    1282     homologs
    1283     homologs
    1284     homologs
    1285     homologs
    1286     homologs
    1287     homologs
    1288     homologs
    1289     homologs
    1290     homologs
    1291     homologs
    1292     homologs
    1293     homologs
    1294     homologs
    1295     homologs
    1296     homologs
    1297     homologs
    1298     homologs
    1299     homologs
    1300     homologs
    1301     homologs
    1302     homologs
    1303     homologs
    1304     homologs
    1305     homologs
    1306     homologs
    1307     homologs
    1308     homologs
    1309     homologs
    1310     homologs
    1311     homologs
    1312     homologs
    1313     homologs
    1314     homologs
    1315     homologs
    1316     homologs
    1317     homologs
    1318     homologs
    1319     homologs
    1320     homologs
    1321     homologs
    1322     homologs
    1323     homologs
    1324     homologs
    1325     homologs
    1326     homologs
    1327     homologs
    1328     homologs
    1329     homologs
    1330     homologs
    1331     homologs
    1332     homologs
    1333     homologs
    1334     homologs
    1335     homologs
    1336     homologs
    1337     homologs
    1338     homologs
    1339     homologs
    1340     homologs
    1341     homologs
    1342     homologs
    1343     homologs
    1344     homologs
    1345     homologs
    1346     homologs
    1347     homologs
    1348     homologs
    1349     homologs
    1350     homologs
    1351     homologs
    1352     homologs
    1353     homologs
    1354     homologs
    1355     homologs
    1356     homologs
    1357     homologs
    1358     homologs
    1359     homologs
    1360     homologs
    1361     homologs
    1362     homologs
    1363     homologs
    1364     homologs
    1365     homologs
    1366     homologs
    1367     homologs
    1368     homologs
    1369     homologs
    1370     homologs
    1371     homologs
    1372     homologs
    1373     homologs
    1374     homologs
    1375     homologs
    1376     homologs
    1377     homologs
    1378     homologs
    1379     homologs
    1380     homologs
    1381     homologs
    1382     homologs
    1383     homologs
    1384     homologs
    1385     homologs
    1386     homologs
    1387     homologs
    1388     homologs
    1389     homologs
    1390     homologs
    1391     homologs
    1392     homologs
    1393     homologs
    1394     homologs
    1395     homologs
    1396     homologs
    1397     homologs
    1398     homologs
    1399     homologs
    1400     homologs
    1401     homologs
    1402     homologs
    1403     homologs
    1404     homologs
    1405     homologs
    1406     homologs
    1407     homologs
    1408     homologs
    1409     homologs
    1410     homologs
    1411     homologs
    1412     homologs
    1413     homologs
    1414     homologs
    1415     homologs
    1416     homologs
    1417     homologs
    1418     homologs
    1419     homologs
    1420     homologs
    1421     homologs
    1422     homologs
    1423     homologs
    1424     homologs
    1425     homologs
    1426     homologs
    1427     homologs
    1428     homologs
    1429     homologs
    1430     homologs
    1431     homologs
    1432     homologs
    1433     homologs
    1434     homologs
    1435     homologs
    1436     homologs
    1437     homologs
    1438     homologs
    1439     homologs
    1440     homologs
    1441     homologs
    1442     homologs
    1443     homologs
    1444     homologs
    1445     homologs
    1446     homologs
    1447     homologs
    1448     homologs
    1449     homologs
    1450     homologs
    1451     homologs
    1452     homologs
    1453     homologs
    1454     homologs
    1455     homologs
    1456     homologs
    1457     homologs
    1458     homologs
    1459     homologs
    1460     homologs
    1461     homologs
    1462     homologs
    1463     homologs
    1464     homologs
    1465     homologs
    1466     homologs
    1467     homologs
    1468     homologs
    1469     homologs
    1470     homologs
    1471     homologs
    1472     homologs
    1473     homologs
    1474     homologs
    1475     homologs
    1476     homologs
    1477     homologs
    1478     homologs
    1479     homologs
    1480     homologs
    1481     homologs
    1482     homologs
    1483     homologs
    1484     homologs
    1485     homologs
    1486     homologs
    1487     homologs
    1488     homologs
    1489     homologs
    1490     homologs
    1491     homologs
    1492     homologs
    1493     homologs
    1494     homologs
    1495     homologs
    1496     homologs
    1497     homologs
    1498     homologs
    1499     homologs
    1500     homologs
    1501     homologs
    1502     homologs
    1503     homologs
    1504     homologs
    1505     homologs
    1506     homologs
    1507     homologs
    1508     homologs
    1509     homologs
    1510     homologs
    1511     homologs
    1512     homologs
    1513     homologs
    1514     homologs
    1515     homologs
    1516     homologs
    1517     homologs
    1518     homologs
    1519     homologs
    1520     homologs
    1521     homologs
    1522     homologs
    1523     homologs
    1524     homologs
    1525     homologs
    1526     homologs
    1527     homologs
    1528     homologs
    1529     homologs
    1530     homologs
    1531     homologs
    1532     homologs
    1533     homologs
    1534     homologs
    1535     homologs
    1536     homologs
    1537     homologs
    1538     homologs
    1539     homologs
    1540     homologs
    1541     homologs
    1542     homologs
    1543     homologs
    1544     homologs
    1545     homologs
    1546     homologs
    1547     homologs
    1548     homologs
    1549     homologs
    1550     homologs
    1551     homologs
    1552     homologs
    1553     homologs
    1554     homologs
    1555     homologs
    1556     homologs
    1557     homologs
    1558     homologs
    1559     homologs
    1560     homologs
    1561     homologs
    1562     homologs
    1563     homologs
    1564     homologs
    1565     homologs
    1566     homologs
    1567     homologs
    1568     homologs
    1569     homologs
    1570     homologs
    1571     homologs
    1572     homologs
    1573     homologs
    1574     homologs
    1575     homologs
    1576     homologs
    1577     homologs
    1578     homologs
    1579     homologs
    1580     homologs
    1581     homologs
    1582     homologs
    1583     homologs
    1584     homologs
    1585     homologs
    1586     homologs
    1587     homologs
    1588     homologs
    1589     homologs
    1590     homologs
    1591     homologs
    1592     homologs
    1593     homologs
    1594     homologs
    1595     homologs
    1596     homologs
    1597     homologs
    1598     homologs
    1599     homologs
    1600     homologs
    1601     homologs
    1602     homologs
    1603     homologs
    1604     homologs
    1605     homologs
    1606     homologs
    1607     homologs
    1608     homologs
    1609     homologs
    1610     homologs
    1611     homologs
    1612     homologs
    1613     homologs
    1614     homologs
    1615     homologs
    1616     homologs
    1617     homologs
    1618     homologs
    1619     homologs
    1620     homologs
    1621     homologs
    1622     homologs
    1623     homologs
    1624     homologs
    1625     homologs
    1626     homologs
    1627     homologs
    1628     homologs
    1629     homologs
    1630     homologs
    1631     homologs
    1632     homologs
    1633     homologs
    1634     homologs
    1635     homologs
    1636     homologs
    1637     homologs
    1638     homologs
    1639     homologs
    1640     homologs
    1641     homologs
    1642     homologs
    1643     homologs
    1644     homologs
    1645     homologs
    1646     homologs
    1647     homologs
    1648     homologs
    1649     homologs
    1650     homologs
    1651     homologs
    1652     homologs
    1653     homologs
    1654     homologs
    1655     homologs
    1656     homologs
    1657     homologs
    1658     homologs
    1659     homologs
    1660     homologs
    1661     homologs
    1662     homologs
    1663     homologs
    1664     homologs
    1665     homologs
    1666     homologs
    1667     homologs
    1668     homologs
    1669     homologs
    1670     homologs
    1671     homologs
    1672     homologs
    1673     homologs
    1674     homologs
    1675     homologs
    1676     homologs
    1677     homologs
    1678     homologs
    1679     homologs
    1680     homologs
    1681     homologs
    1682     homologs
    1683     homologs
    1684     homologs
    1685     homologs
    1686     homologs
    1687     homologs
    1688     homologs
    1689     homologs
    1690     homologs
    1691     homologs
    1692     homologs
    1693     homologs
    1694     homologs
    1695     homologs
    1696     homologs
    1697     homologs
    1698     homologs
    1699     homologs
    1700     homologs
    1701     homologs
    1702     homologs
    1703     homologs
    1704     homologs
    1705     homologs
    1706     homologs
    1707     homologs
    1708     homologs
    1709     homologs
    1710     homologs
    1711     homologs
    1712     homologs
    1713     homologs
    1714     homologs
    1715     homologs
    1716     homologs
    1717     homologs
    1718     homologs
    1719     homologs
    1720     homologs
    1721     homologs
    1722     homologs
    1723     homologs
    1724     homologs
    1725     homologs
    1726     homologs
    1727     homologs
    1728     homologs
    1729     homologs
    1730     homologs
    1731     homologs
    1732     homologs
    1733     homologs
    1734     homologs
    1735     homologs
    1736     homologs
    1737     homologs
    1738     homologs
    1739     homologs
    1740     homologs
    1741     homologs
    1742     homologs
    1743     homologs
    1744     homologs
    1745     homologs
    1746     homologs
    1747     homologs
    1748     homologs
    1749     homologs
    1750     homologs
    1751     homologs
    1752     homologs
    1753     homologs
    1754     homologs
    1755     homologs
    1756     homologs
    1757     homologs
    1758     homologs
    1759     homologs
    1760     homologs
    1761     homologs
    1762     homologs
    1763     homologs
    1764     homologs
    1765     homologs
    1766     homologs
    1767     homologs
    1768     homologs
    1769     homologs
    1770     homologs
    1771     homologs
    1772     homologs
    1773     homologs
    1774     homologs
    1775     homologs
    1776     homologs
    1777     homologs
    1778     homologs
    1779     homologs
    1780     homologs
    1781     homologs
    1782     homologs
    1783     homologs
    1784     homologs
    1785     homologs
    1786     homologs
    1787     homologs
    1788     homologs
    1789     homologs
    1790     homologs
    1791     homologs
    1792     homologs
    1793     homologs
    1794     homologs
    1795     homologs
    1796     homologs
    1797     homologs
    1798     homologs
    1799     homologs
    1800     homologs
    1801     homologs
    1802     homologs
    1803     homologs
    1804     homologs
    1805     homologs
    1806     homologs
    1807     homologs
    1808     homologs
    1809     homologs
    1810     homologs
    1811     homologs
    1812     homologs
    1813     homologs
    1814     homologs
    1815     homologs
    1816     homologs
    1817     homologs
    1818     homologs
    1819     homologs
    1820     homologs
    1821     homologs
    1822     homologs
    1823     homologs
    1824     homologs
    1825     homologs
    1826     homologs
    1827     homologs
    1828     homologs
    1829     homologs
    1830     homologs
    1831     homologs
    1832     homologs
    1833     homologs
    1834     homologs
    1835     homologs
    1836     homologs
    1837     homologs
    1838     homologs
    1839     homologs
    1840     homologs
    1841     homologs
    1842     homologs
    1843     homologs
    1844     homologs
    1845     homologs
    1846     homologs
    1847     homologs
    1848     homologs
    1849     homologs
    1850     homologs
    1851     homologs
    1852     homologs
    1853     homologs
    1854     homologs
    1855     homologs
    1856     homologs
    1857     homologs
    1858     homologs
    1859     homologs
    1860     homologs
    1861     homologs
    1862     homologs
    1863     homologs
    1864     homologs
    1865     homologs
    1866     homologs
    1867     homologs
    1868     homologs
    1869     homologs
    1870     homologs
    1871     homologs
    1872     homologs
    1873     homologs
    1874     homologs
    1875     homologs
    1876     homologs
    1877     homologs
    1878     homologs
    1879     homologs
    1880     homologs
    1881     homologs
    1882     homologs
    1883     homologs
    1884     homologs
    1885     homologs
    1886     homologs
    1887     homologs
    1888     homologs
    1889     homologs
    1890     homologs
    1891     homologs
    1892     homologs
    1893     homologs
    1894     homologs
    1895     homologs
    1896     homologs
    1897     homologs
    1898     homologs
    1899     homologs
    1900     homologs
    1901     homologs
    1902     homologs
    1903     homologs
    1904     homologs
    1905     homologs
    1906     homologs
    1907     homologs
    1908     homologs
    1909     homologs
    1910     homologs
    1911     homologs
    1912     homologs
    1913     homologs
    1914     homologs
    1915     homologs
    1916     homologs
    1917     homologs
    1918     homologs
    1919     homologs
    1920     homologs
    1921     homologs
    1922     homologs
    1923     homologs
    1924     homologs
    1925     homologs
    1926     homologs
    1927     homologs
    1928     homologs
    1929     homologs
    1930     homologs
    1931     homologs
    1932     homologs
    1933     homologs
    1934     homologs
    1935     homologs
    1936     homologs
    1937     homologs
    1938     homologs
    1939     homologs
    1940     homologs
    1941     homologs
    1942     homologs
    1943     homologs
    1944     homologs
    1945     homologs
    1946     homologs
    1947     homologs
    1948     homologs
    1949     homologs
    1950     homologs
    1951     homologs
    1952     homologs
    1953     homologs
    1954     homologs
    1955     homologs
    1956     homologs
    1957     homologs
    1958     homologs
    1959     homologs
    1960     homologs
    1961     homologs
    1962     homologs
    1963     homologs
    1964     homologs
    1965     homologs
    1966     homologs
    1967     homologs
    1968     homologs
    1969     homologs
    1970     homologs
    1971     homologs
    1972     homologs
    1973     homologs
    1974     homologs
    1975     homologs
    1976     homologs
    1977     homologs
    1978     homologs
    1979     homologs
    1980     homologs
    1981     homologs
    1982     homologs
    1983     homologs
    1984     homologs
    1985     homologs
    1986     homologs
    1987     homologs
    1988     homologs
    1989     homologs
    1990     homologs
    1991     homologs
    1992     homologs
    1993     homologs
    1994     homologs
    1995     homologs
    1996     homologs
    1997     homologs
    1998     homologs
    1999     homologs
    2000     homologs
    2001     homologs
    2002     homologs
    2003     homologs
    2004     homologs
    2005     homologs
    2006     homologs
    2007     homologs
    2008     homologs
    2009     homologs
    2010     homologs
    2011     homologs
    2012     homologs
    2013     homologs
    2014     homologs
    2015     homologs
    2016     homologs
    2017     homologs
    2018     homologs
    2019     homologs
    2020     homologs
    2021     homologs
    2022     homologs
    2023     homologs
    2024     homologs
    2025     homologs
    2026     homologs
    2027     homologs
    2028     homologs
    2029     homologs
    2030     homologs
    2031     homologs
    2032     homologs
    2033     homologs
    2034     homologs
    2035     homologs
    2036     homologs
    2037     homologs
    2038     homologs
    2039     homologs
    2040     homologs
    2041     homologs
    2042     homologs
    2043     homologs
    2044     homologs
    2045     homologs
    2046     homologs
    2047     homologs
    2048     homologs
    2049     homologs
    2050     homologs
    2051     homologs
    2052     homologs
    2053     homologs
    2054     homologs
    2055     homologs
    2056     homologs
    2057     homologs
    2058     homologs
    2059     homologs
    2060     homologs
    2061     homologs
    2062     homologs
    2063     homologs
    2064     homologs
    2065     homologs
    2066     homologs
    2067     homologs
    2068     homologs
    2069     homologs
    2070     homologs
    2071     homologs
    2072     homologs
    2073     homologs
    2074     homologs
    2075     homologs
    2076     homologs
    2077     homologs
    2078     homologs
    2079     homologs
    2080     homologs
    2081     homologs
    2082     homologs
    2083     homologs
    2084     homologs
    2085     homologs
    2086     homologs
    2087     homologs
    2088     homologs
    2089     homologs
    2090     homologs
    2091     homologs
    2092     homologs
    2093     homologs
    2094     homologs
    2095     homologs
    2096     homologs
    2097     homologs
    2098     homologs
    2099     homologs
    2100     homologs
    2101     homologs
    2102     homologs
    2103     homologs
    2104     homologs
    2105     homologs
    2106     homologs
    2107     homologs
    2108     homologs
    2109     homologs
    2110     homologs
    2111     homologs
    2112     homologs
    2113     homologs
    2114     homologs
    2115     homologs
    2116     homologs
    2117     homologs
    2118     homologs
    2119     homologs
    2120     homologs
    2121     homologs
    2122     homologs
    2123     homologs
    2124     homologs
    2125     homologs
    2126     homologs
    2127     homologs
    2128     homologs
    2129     homologs
    2130     homologs
    2131     homologs
    2132     homologs
    2133     homologs
    2134     homologs
    2135     homologs
    2136     homologs
    2137     homologs
    2138     homologs
    2139     homologs
    2140     homologs
    2141     homologs
    2142     homologs
    2143     homologs
    2144     homologs
    2145     homologs
    2146     homologs
    2147     homologs
    2148     homologs
    2149     homologs
    2150     homologs
    2151     homologs
    2152     homologs
    2153     homologs
    2154     homologs
    2155     homologs
    2156     homologs
    2157     homologs
    2158     homologs
    2159     homologs
    2160     homologs
    2161     homologs
    2162     homologs
    2163     homologs
    2164     homologs
    2165     homologs
    2166     homologs
    2167     homologs
    2168     homologs
    2169     homologs
    2170     homologs
    2171     homologs
    2172     homologs
    2173     homologs
    2174     homologs
    2175     homologs
    2176     homologs
    2177     homologs
    2178     homologs
    2179     homologs
    2180     homologs
    2181     homologs
    2182     homologs
    2183     homologs
    2184     homologs
    2185     homologs
    2186     homologs
    2187     homologs
    2188     homologs
    2189     homologs
    2190     homologs
    2191     homologs
    2192     homologs
    2193     homologs
    2194     homologs
    2195     homologs
    2196     homologs
    2197     homologs
    2198     homologs
    2199     homologs
    2200     homologs
    2201     homologs
    2202     homologs
    2203     homologs
    2204     homologs
    2205     homologs
    2206     homologs
    2207     homologs
    2208     homologs
    2209     homologs
    2210     homologs
    2211     homologs
    2212     homologs
    2213     homologs
    2214     homologs
    2215     homologs
    2216     homologs
    2217     homologs
    2218     homologs
    2219     homologs
    2220     homologs
    2221     homologs
    2222     homologs
    2223     homologs
    2224     homologs
    2225     homologs
    2226     homologs
    2227     homologs
    2228     homologs
    2229     homologs
    2230     homologs
    2231     homologs
    2232     homologs
    2233     homologs
    2234     homologs
    2235     homologs
    2236     homologs
    2237     homologs
    2238     homologs
    2239     homologs
    2240     homologs
    2241     homologs
    2242     homologs
    2243     homologs
    2244     homologs
    2245     homologs
    2246     homologs
    2247     homologs
    2248     homologs
    2249     homologs
    2250     homologs
    2251     homologs
    2252     homologs
    2253     homologs
    2254     homologs
    2255     homologs
    2256     homologs
    2257     homologs
    2258     homologs
    2259     homologs
    2260     homologs
    2261     homologs
    2262     homologs
    2263     homologs
    2264     homologs
    2265     homologs
    2266     homologs
    2267     homologs
    2268     homologs
    2269     homologs
    2270     homologs
    2271     homologs
    2272     homologs
    2273     homologs
    2274     homologs
    2275     homologs
    2276     homologs
    2277     homologs
    2278     homologs
    2279     homologs
    2280     homologs
    2281     homologs
    2282     homologs
    2283     homologs
    2284     homologs
    2285     homologs
    2286     homologs
    2287     homologs
    2288     homologs
    2289     homologs
    2290     homologs
    2291     homologs
    2292     homologs
    2293     homologs
    2294     homologs
    2295     homologs
    2296     homologs
    2297     homologs
    2298     homologs
    2299     homologs
    2300     homologs
    2301     homologs
    2302     homologs
    2303     homologs
    2304     homologs
    2305     homologs
    2306     homologs
    2307     homologs
    2308     homologs
    2309     homologs
    2310     homologs
    2311     homologs
    2312     homologs
    2313     homologs
    2314     homologs
    2315     homologs
    2316     homologs
    2317     homologs
    2318     homologs
    2319     homologs
    2320     homologs
    2321     homologs
    2322     homologs
    2323     homologs
    2324     homologs
    2325     homologs
    2326     homologs
    2327     homologs
    2328     homologs
    2329     homologs
    2330     homologs
    2331     homologs
    2332     homologs
    2333     homologs
    2334     homologs
    2335     homologs
    2336     homologs
    2337     homologs
    2338     homologs
    2339     homologs
    2340     homologs
    2341     homologs
    2342     homologs
    2343     homologs
    2344     homologs
    2345     homologs
    2346     homologs
    2347     homologs
    2348     homologs
    2349     homologs
    2350     homologs
    2351     homologs
    2352     homologs
    2353     homologs
    2354     homologs
    2355     homologs
    2356     homologs
    2357     homologs
    2358     homologs
    2359     homologs
    2360     homologs
    2361     homologs
    2362     homologs
    2363     homologs
    2364     homologs
    2365     homologs
    2366     homologs
    2367     homologs
    2368     homologs
    2369     homologs
    2370     homologs
    2371     homologs
    2372     homologs
    2373     homologs
    2374     homologs
    2375     homologs
    2376     homologs
    2377     homologs
    2378     homologs
    2379     homologs
    2380     homologs
    2381     homologs
    2382     homologs
    2383     homologs
    2384     homologs
    2385     homologs
    2386     homologs
    2387     homologs
    2388     homologs
    2389     homologs
    2390     homologs
    2391     homologs
    2392     homologs
    2393     homologs
    2394     homologs
    2395     homologs
    2396     homologs
    2397     homologs
    2398     homologs
    2399     homologs
    2400     homologs
    2401     homologs
    2402     homologs
    2403     homologs
    2404     homologs
    2405     homologs
    2406     homologs
    2407     homologs
    2408     homologs
    2409     homologs
    2410     homologs
    2411     homologs
    2412     homologs
    2413     homologs
    2414     homologs
    2415     homologs
    2416     homologs
    2417     homologs
    2418     homologs
    2419     homologs
    2420     homologs
    2421     homologs
    2422     homologs
    2423     homologs
    2424     homologs
    2425     homologs
    2426     homologs
    2427     homologs
    2428     homologs
    2429     homologs
    2430     homologs
    2431     homologs
    2432     homologs
    2433     homologs
    2434     homologs
    2435     homologs
    2436     homologs
    2437     homologs
    2438     homologs
    2439     homologs
    2440     homologs
    2441     homologs
    2442     homologs
    2443     homologs
    2444     homologs
    2445     homologs
    2446     homologs
    2447     homologs
    2448     homologs
    2449     homologs
    2450     homologs
    2451     homologs
    2452     homologs
    2453     homologs
    2454     homologs
    2455     homologs
    2456     homologs
    2457     homologs
    2458     homologs
    2459     homologs
    2460     homologs
    2461     homologs
    2462     homologs
    2463     homologs
    2464     homologs
    2465     homologs
    2466     homologs
    2467     homologs
    2468     homologs
    2469     homologs
    2470     homologs
    2471     homologs
    2472     homologs
    2473     homologs
    2474     homologs
    2475     homologs
    2476     homologs
    2477     homologs
    2478     homologs
    2479     homologs
    2480     homologs
    2481     homologs
    2482     homologs
    2483     homologs
    2484     homologs
    2485     homologs
    2486     homologs
    2487     homologs
    2488     homologs
    2489     homologs
    2490     homologs
    2491     homologs
    2492     homologs
    2493     homologs
    2494     homologs
    2495     homologs
    2496     homologs
    2497     homologs
    2498     homologs
    2499     homologs
    2500     homologs
    2501     homologs
    2502     homologs
    2503     homologs
    2504     homologs
    2505     homologs
    2506     homologs
    2507     homologs
    2508     homologs
    2509     homologs
    2510     homologs
    2511     homologs
    2512     homologs
    2513     homologs
    2514     homologs
    2515     homologs
    2516     homologs
    2517     homologs
    2518     homologs
    2519     homologs
    2520     homologs
    2521     homologs
    2522     homologs
    2523     homologs
    2524     homologs
    2525     homologs
    2526     homologs
    2527     homologs
    2528     homologs
    2529     homologs
    2530     homologs
    2531     homologs
    2532     homologs
    2533     homologs
    2534     homologs
    2535     homologs
    2536     homologs
    2537     homologs
    2538     homologs
    2539     homologs
    2540     homologs
    2541     homologs
    2542     homologs
    2543     homologs
    2544     homologs
    2545     homologs
    2546     homologs
    2547     homologs
    2548     homologs
    2549     homologs
    2550     homologs
    2551     homologs
    2552     homologs
    2553     homologs
    2554     homologs
    2555     homologs
    2556     homologs
    2557     homologs
    2558     homologs
    2559     homologs
    2560     homologs
    2561     homologs
    2562     homologs
    2563     homologs
    2564     homologs
    2565     homologs
    2566     homologs
    2567     homologs
    2568     homologs
    2569     homologs
    2570     homologs
    2571     homologs
    2572     homologs
    2573     homologs
    2574     homologs
    2575     homologs
    2576     homologs
    2577     homologs
    2578     homologs
    2579     homologs
    2580     homologs
    2581     homologs
    2582     homologs
    2583     homologs
    2584     homologs
    2585     homologs
    2586     homologs
    2587     homologs
    2588     homologs
    2589     homologs
    2590     homologs
    2591     homologs
    2592     homologs
    2593     homologs
    2594     homologs
    2595     homologs
    2596     homologs
    2597     homologs
    2598     homologs
    2599     homologs
    2600     homologs
    2601     homologs
    2602     homologs
    2603     homologs
    2604     homologs
    2605     homologs
    2606     homologs
    2607     homologs
    2608     homologs
    2609     homologs
    2610     homologs
    2611     homologs
    2612     homologs
    2613     homologs
    2614     homologs
    2615     homologs
    2616     homologs
    2617     homologs
    2618     homologs
    2619     homologs
    2620     homologs
    2621     homologs
    2622     homologs
    2623     homologs
    2624     homologs
    2625     homologs
    2626     homologs
    2627     homologs
    2628     homologs
    2629     homologs
    2630     homologs
    2631     homologs
    2632     homologs
    2633     homologs
    2634     homologs
    2635     homologs
    2636     homologs
    2637     homologs
    2638     homologs
    2639     homologs
    2640     homologs
    2641     homologs
    2642     homologs
    2643     homologs
    2644     homologs
    2645     homologs
    2646     homologs
    2647     homologs
    2648     homologs
    2649     homologs
    2650     homologs
    2651     homologs
    2652     homologs
    2653     homologs
    2654     homologs
    2655     homologs
    2656     homologs
    2657     homologs
    2658     homologs
    2659     homologs
    2660     homologs
    2661     homologs
    2662     homologs
    2663     homologs
    2664     homologs
    2665     homologs
    2666     homologs
    2667     homologs
    2668     homologs
    2669     homologs
    2670     homologs
    2671     homologs
    2672     homologs
    2673     homologs
    2674     homologs
    2675     homologs
    2676     homologs
    2677     homologs
    2678     homologs
    2679     homologs
    2680     homologs
    2681     homologs
    2682     homologs
    2683     homologs
    2684     homologs
    2685     homologs
    2686     homologs
    2687     homologs
    2688     homologs
    2689     homologs
    2690     homologs
    2691     homologs
    2692     homologs
    2693     homologs
    2694     homologs
    2695     homologs
    2696     homologs
    2697     homologs
    2698     homologs
    2699     homologs
    2700     homologs
    2701     homologs
    2702     homologs
    2703     homologs
    2704     homologs
    2705     homologs
    2706     homologs
    2707     homologs
    2708     homologs
    2709     homologs
    2710     homologs
    2711     homologs
    2712     homologs
    2713     homologs
    2714     homologs
    2715     homologs
    2716     homologs
    2717     homologs
    2718     homologs
    2719     homologs
    2720     homologs
    2721     homologs
    2722     homologs
    2723     homologs
    2724     homologs
    2725     homologs
    2726     homologs
    2727     homologs
    2728     homologs
    2729     homologs
    2730     homologs
    2731     homologs
    2732     homologs
    2733     homologs
    2734     homologs
    2735     homologs
    2736     homologs
    2737     homologs
    2738     homologs
    2739     homologs
    2740     homologs
    2741     homologs
    2742     homologs
    2743     homologs
    2744     homologs
    2745     homologs
    2746     homologs
    2747     homologs
    2748     homologs
    2749     homologs
    2750     homologs
    2751     homologs
    2752     homologs
    2753     homologs
    2754     homologs
    2755     homologs
    2756     homologs
    2757     homologs
    2758     homologs
    2759     homologs
    2760     homologs
    2761     homologs
    2762     homologs
    2763     homologs
    2764     homologs
    2765     homologs
    2766     homologs
    2767     homologs
    2768     homologs
    2769     homologs
    2770     homologs
    2771     homologs
    2772     homologs
    2773     homologs
    2774     homologs
    2775     homologs
    2776     homologs
    2777     homologs
    2778     homologs
    2779     homologs
    2780     homologs
    2781     homologs
    2782     homologs
    2783     homologs
    2784     homologs
    2785     homologs
    2786     homologs
    2787     homologs
    2788     homologs
    2789     homologs
    2790     homologs
    2791     homologs
    2792     homologs
    2793     homologs
    2794     homologs
    2795     homologs
    2796     homologs
    2797     homologs
    2798     homologs
    2799     homologs
    2800     homologs
    2801     homologs
    2802     homologs
    2803     homologs
    2804     homologs
    2805     homologs
    2806     homologs
    2807     homologs
    2808     homologs
    2809     homologs
    2810     homologs
    2811     homologs
    2812     homologs
    2813     homologs
    2814     homologs
    2815     homologs
    2816     homologs
    2817     homologs
    2818     homologs
    2819     homologs
    2820     homologs
    2821     homologs
    2822     homologs
    2823     homologs
    2824     homologs
    2825     homologs
    2826     homologs
    2827     homologs
    2828     homologs
    2829     homologs
    2830     homologs
    2831     homologs
    2832     homologs
    2833     homologs
    2834     homologs
    2835     homologs
    2836     homologs
    2837     homologs
    2838     homologs
    2839     homologs
    2840     homologs
    2841     homologs
    2842     homologs
    2843     homologs
    2844     homologs
    2845     homologs
    2846     homologs
    2847     homologs
    2848     homologs
    2849     homologs
    2850     homologs
    2851     homologs
    2852     homologs
    2853     homologs
    2854     homologs
    2855     homologs
    2856     homologs
    2857     homologs
    2858     homologs
    2859     homologs
    2860     homologs
    2861     homologs
    2862     homologs
    2863     homologs
    2864     homologs
    2865     homologs
    2866     homologs
    2867     homologs
    2868     homologs
    2869     homologs
    2870     homologs
    2871     homologs
    2872     homologs
    2873     homologs
    2874     homologs
    2875     homologs
    2876     homologs
    2877     homologs
    2878     homologs
    2879     homologs
    2880     homologs
    2881     homologs
    2882     homologs
    2883     homologs
    2884     homologs
    2885     homologs
    2886     homologs
    2887     homologs
    2888     homologs
    2889     homologs
    2890     homologs
    2891     homologs
    2892     homologs
    2893     homologs
    2894     homologs
    2895     homologs
    2896     homologs
    2897     homologs
    2898     homologs
    2899     homologs
    2900     homologs
    2901     homologs
    2902     homologs
    2903     homologs
    2904     homologs
    2905     homologs
    2906     homologs
    2907     homologs
    2908     homologs
    2909     homologs
    2910     homologs
    2911     homologs
    2912     homologs
    2913     homologs
    2914     homologs
    2915     homologs
    2916     homologs
    2917     homologs
    2918     homologs
    2919     homologs
    2920     homologs
    2921     homologs
    2922     homologs
    2923     homologs
    2924     homologs
    2925     homologs
    2926     homologs
    2927     homologs
    2928     homologs
    2929     homologs
    2930     homologs
    2931     homologs
    2932     homologs
    2933     homologs
    2934     homologs
    2935     homologs
    2936     homologs
    2937     homologs
    2938     homologs
    2939     homologs
    2940     homologs
    2941     homologs
    2942     homologs
    2943     homologs
    2944     homologs
    2945     homologs
    2946     homologs
    2947     homologs
    2948     homologs
    2949     homologs
    2950     homologs
    2951     homologs
    2952     homologs
    2953     homologs
    2954     homologs
    2955     homologs
    2956     homologs
    2957     homologs
    2958     homologs
    2959     homologs
    2960     homologs
    2961     homologs
    2962     homologs
    2963     homologs
    2964     homologs
    2965     homologs
    2966     homologs
    2967     homologs
    2968     homologs
    2969     homologs
    2970     homologs
    2971     homologs
    2972     homologs
    2973     homologs
    2974     homologs
    2975     homologs
    2976     homologs
    2977     homologs
    2978     homologs
    2979     homologs
    2980     homologs
    2981     homologs
    2982     homologs
    2983     homologs
    2984     homologs
    2985     homologs
    2986     homologs
    2987     homologs
    2988     homologs
    2989     homologs
    2990     homologs
    2991     homologs
    2992     homologs
    2993     homologs
    2994    sequences
    2995    sequences
    2996    sequences
    2997    sequences
    2998    sequences
    2999    sequences
    3000    sequences
    3001    sequences
    3002    sequences
    3003    sequences
    3004    sequences
    3005    sequences
    3006    sequences
    3007    sequences
    3008    sequences
    3009    sequences
    3010    sequences
    3011    sequences
    3012    sequences
    3013    sequences
    3014    sequences
    3015    sequences
    3016    sequences
    3017    sequences
    3018    sequences
    3019    sequences
    3020    sequences
    3021    sequences
    3022    sequences
    3023    sequences
    3024    sequences
    3025    sequences
    3026    sequences
    3027    sequences
    3028    sequences
    3029    sequences
    3030    sequences
    3031    sequences
    3032    sequences
    3033    sequences
    3034    sequences
    3035    sequences
    3036    sequences
    3037    sequences
    3038    sequences
    3039    sequences
    3040    sequences
    3041    sequences
    3042    sequences
    3043    sequences
    3044    sequences
    3045    sequences
    3046    sequences
    3047    sequences
    3048    sequences
    3049    sequences
    3050    sequences
    3051    sequences
    3052    sequences
    3053    sequences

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

    # A tibble: 11 × 11
       ID         Description setSize enrichmentScore   NES  pvalue p.adjust  qvalue
       <chr>      <chr>         <int>           <dbl> <dbl>   <dbl>    <dbl>   <dbl>
     1 GO:0006396 RNA proces…     310           0.415  1.69 4.30e-7 0.000691 6.67e-4
     2 GO:0045184 establishm…     368           0.392  1.61 4.83e-7 0.000691 6.67e-4
     3 GO:0015031 protein tr…     347           0.391  1.58 1.42e-6 0.00136  1.31e-3
     4 GO:0006397 mRNA proce…     144           0.493  1.89 1.07e-5 0.00765  7.38e-3
     5 GO:0046907 intracellu…     388           0.360  1.47 1.92e-5 0.0110   1.06e-2
     6 GO:0071705 nitrogen c…     451           0.327  1.40 2.83e-5 0.0135   1.30e-2
     7 GO:0008380 RNA splici…     134           0.487  1.86 5.29e-5 0.0201   1.94e-2
     8 GO:0006886 intracellu…     217           0.414  1.65 5.62e-5 0.0201   1.94e-2
     9 GO:0006354 DNA-templa…      23           0.749  2.07 8.83e-5 0.0280   2.71e-2
    10 GO:0006368 transcript…      20           0.803  2.20 1.13e-4 0.0300   2.90e-2
    11 GO:0035966 response t…      31           0.675  1.98 1.15e-4 0.0300   2.90e-2
    # ℹ 3 more variables: rank <dbl>, leading_edge <chr>, core_enrichment <chr>

### Of course Gene IDs may be hard to understand

``` r
setReadable(gsego, OrgDb = org.db, keyType="ENTREZID") %>% as_tibble() %>% pull(core_enrichment)
```

     [1] "U2SURP/RCL1/RBFOX2/ESRP1/USP39/PNN/TRMT10A/CSTF2/DNAJC24/GPAT2/LEO1/LUC7L/RBM3/MBNL3/NSA2/ADAT1/BUD31/NUDT21/AFF2/PTBP3/PRPF19/AFF2/RPS7/RPRD1B/MBNL1/TSN/NHP2/POP4/TPRKB/TPRKB/AHCYL1/TRIT1/APOBEC1/WDR83/SON/THOC7/WTAP/LOC102162486/LSM2/POP7/DYRK1A/SLC38A2/RBM41/NPM3/RBM42/SNRPC/HSD17B10/RBFOX2/TRIT1/FTSJ1/SUGP2/PIK3R1/TXNL4A/USP39/THOC7/PQBP1/RBMX/PPIL3/FAM172A/MBNL1/SART3/RBM39/DDX52/RPL35/CMTR1/TPRKB/AHCYL1/TRMT10A/RPUSD3/LOC100519675/RPL35A/RBM25/RBFOX2/MBNL1/LOC100518848/RPS21/RPL26/RPUSD3/RPL35/RPS25/ESRP1/PRPF39/MRM1/HNRNPF/SNRPE/SNRNP27/MTFMT/LOC100524391/RPS6/FMR1/RRP36/RPL27/RBM26/DIMT1/TSNAX/SNRPE/SCAF11/INTS3/PRKRA/YJU2B/CDC40/SART3/RBM17/TSEN2/BMP4"                                                                         
     [2] "SNX27/ZDHHC23/AP1B1/APPL1/PEX14/EMC9/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/AP4S1/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/IL-6/IL6/MLPH/APOD/RAB20/SNX27/VPS16/ADAM9/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/MYO6/CCN3/LOC100511343/KCNJ11/SNX2/INSIG1/EDNRB/RAB3C/SNX27/KCNB1/APOD/SNX9/RAB3B/RAB11A/RAB3B/CD74/SCAMP2/CD36/PPARG/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/PPARG/STX16/NOS2/NOS2"                                                                                                                                                                                                                                                                                                                 
     [3] "SNX27/ZDHHC23/AP1B1/APPL1/PEX14/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/AP4S1/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/IL-6/IL6/MLPH/APOD/RAB20/SNX27/VPS16/ADAM9/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/MYO6/CCN3/LOC100511343/KCNJ11/SNX2/INSIG1/EDNRB/RAB3C/SNX27/KCNB1/APOD/SNX9/RAB3B/RAB11A/RAB3B/CD74/SCAMP2/CD36/PPARG/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/PPARG/STX16/NOS2/NOS2"                                                                                                                                                                                                                                                                                                                      
     [4] "RBFOX2/USP39/PNN/CSTF2/LEO1/LUC7L/RBM3/MBNL3/BUD31/NUDT21/PTBP3/PRPF19/RPRD1B/AHCYL1/APOBEC1/WDR83/SON/THOC7/WTAP/LOC102162486/LSM2/DYRK1A/RBM41/RBM42/SNRPC/RBFOX2/SUGP2/TXNL4A/USP39/THOC7/PQBP1/RBMX/FAM172A/RBM39/CMTR1/AHCYL1/RBM25/RBFOX2/PRPF39/SNRPE/SNRNP27/FMR1/RBM26/SNRPE/SCAF11/YJU2B/CDC40/RBM17/ZBTB7A/WTAP/THOC7/AHCYL1/SUGP2/METTL3/RBM5/PAN2/RBM5/CSTF2/LSM5/LOC102162486/ZRANB2/NOVA2/SF3B6/TRA2B/YJU2B/BUD31/CPSF3/RBM4/LSM1/PAPOLA/DDX39B/SON/STRAP/CSTF2/RBM5/SNRPD2/RBM41/RBM14/USP39/PPIL1/SRSF7/SNRPF/SF3B2/PRPF3/C1H9orf78/SMN1/TENT2"                                                                                                                                                                                                      
     [5] "SLC25A31/RAMP1/RAMP1/HSPA1L/VPS26A/AGK/FGF9/SEC22C/TMED6/SRPRA/AGK/RAB11FIP4/VIPAS39/ARL4D/PKIG/ZFAND2A/TICAM2/SNX32/HDAC6/SEC23A/STX7/STX19/AP4E1/KIF16B/TRIM23/NUP153/RAB9A/LMAN2/RAE1/SNX5/TMEM41B/INPP5K/HTATIP2/RAB9A/MYRIP/BICD1/CHMP3/OAZ3/CEP120/YIPF5/AP2B1/HHEX/AHCYL1/TRIM23/TRAPPC2/ERGIC3/RILPL1/NXT2/SRP19/BBS5/SLC1A1/PTPN11/CHMP5/APPL1/GOSR1/CHMP4C/STRADB/AP2B1/STX7/TMEM87A/TIMM22/TAMALIN/SLC25A4/NUP153/FAF2/RANBP1/YIPF6/AP3S2/DMTN/AP1S2/DMTN/HTATIP2/DENND2A/TMED1/SNX32/HSPA9/TXNIP/IFT74/CHMP2B/SNX10/SAR1B/CHTOP/SRP54/RINT1/PIK3R1/IPO8/PEX6/PREB/ZDHHC7/CDKN1B/SSR3/STX2/IPO8/HDAC6/CEP120/GOLGA7/STX6/RAB9A/AKIRIN2/PEX2/LOC100157391/IFT25/GOLGA7/NXT1/TRIM23/AHCYL1/STRADB/VPS29/RAB18/DERL3/CHCHD4/SCARB2/BICD1/TOMM40/HDAC6/SLC25A4"
     [6] "SSTR1/SNX27/ZDHHC23/AP1B1/APPL1/PEX14/SFXN2/SLC44A1/STXBP1/VPS16/HPS4/GOSR2/VPS36/STX17/CALCRL/VIPAS39/SNX16/BBC3/PORCN/LRRC8D/AP4S1/KCNJ10/RAB34/BIRC5/LOC100511343/SIRT4/NUP93/RHCE/IL-6/IL6/SFXN2/MLPH/UPK3A/APOD/RAB20/SLC25A44/SNX27/VPS16/SFXN4/ADAM9/SLC1A5/ABCB9/HNRNPA2B1/SLC6A6/TNPO3/TVP23B/SEC61A2/APOD/MYO6/DUOXA2/SCAMP2/RUFY1/SELENBP1/RHBG/SYT13/SYT17/MYO6/CCN3/SYT17/LOC100511343/RHCG/KCNJ11/SNX2/INSIG1/SLC7A2/EDNRB/SLC22A3/RAB3C/SNX27/KCNB1/SLC5A8/APOD/SNX9/RAB3B/SLC7A2/SLC43A2/RAB11A/RAB3B/EIF4A3/SLC6A6/CD74/SCAMP2/IGF2BP2/CD36/SLC28A2/SLC3A2/SLC6A2/SIDT1/PPARG/SLC7A10/COPA/SEC61A2/VPS53/ADRA2A/CD36/NUP93/LEP/KTN1/KIF5C/PPARG/STX16/NOS2/SLC1A3/SLC1A3/SLC1A3/SLC1A3/IGF2BP1/NOS2"                                                 
     [7] "RBFOX2/ESRP1/USP39/PNN/LUC7L/RBM3/MBNL3/BUD31/AFF2/PTBP3/PRPF19/AFF2/MBNL1/WDR83/SON/WTAP/LOC102162486/LSM2/DYRK1A/SLC38A2/RBM41/RBM42/SNRPC/RBFOX2/SUGP2/PIK3R1/TXNL4A/USP39/PQBP1/RBMX/PPIL3/FAM172A/MBNL1/RBM39/RBM25/RBFOX2/MBNL1/ESRP1/PRPF39/HNRNPF/SNRPE/SNRNP27/FMR1/SNRPE/SCAF11/YJU2B/CDC40/RBM17/TSEN2/ZBTB8OS/ZBTB7A/MBNL1/WTAP/SUGP2/METTL3/RBM5/RBM5/LSM5/LOC102162486/ZRANB2/ESRP1/NOVA2/CLK1/SF3B6/TRA2B/YJU2B/BUD31/RBM4/DDX39B/SON/STRAP/TMBIM6/RBM5/SNRPD2/CLK4/RBM41/RBM14/USP39/PPIL1/SRSF7/SNRPF/SF3B2/PRPF3/C1H9orf78"                                                                                                                                                                                                                         
     [8] "RAMP1/RAMP1/HSPA1L/VPS26A/AGK/FGF9/TMED6/SRPRA/AGK/VIPAS39/ARL4D/PKIG/ZFAND2A/TICAM2/HDAC6/SEC23A/STX7/STX19/AP4E1/TRIM23/SNX5/INPP5K/MYRIP/OAZ3/AP2B1/AHCYL1/TRIM23/RILPL1/NXT2/SRP19/SLC1A1/PTPN11/APPL1/STRADB/AP2B1/STX7/TIMM22/TAMALIN/FAF2/AP3S2/DMTN/AP1S2/DMTN/TMED1/HSPA9/TXNIP/SNX10/SAR1B/SRP54/PIK3R1/IPO8/PEX6/PREB/ZDHHC7/SSR3/STX2/IPO8/HDAC6/GOLGA7/STX6/AKIRIN2/PEX2/LOC100157391/GOLGA7/NXT1/TRIM23/AHCYL1/STRADB/RAB18/DERL3/CHCHD4/SCARB2/TOMM40/HDAC6"                                                                                                                                                                                                                                                                                           
     [9] "ZMYND11/SKIC8/ELOA/LEO1"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              
    [10] "ZMYND11/SKIC8/ELOA/LEO1"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                              
    [11] "TMTC4/HSPA1L/NFE2L2/YOD1/HDAC6/STT3B/ATF3/STT3B/DDRGK1/TMTC4/NFE2L2/HSPA9/PIK3R1/HDAC6/AKIRIN2/DERL3/HDAC6"                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                                           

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

    # A tibble: 12 × 11
       ID        Description setSize enrichmentScore   NES   pvalue p.adjust  qvalue
       <chr>     <chr>         <int>           <dbl> <dbl>    <dbl>    <dbl>   <dbl>
     1 GO:00041… aspartic-t…      45          -0.876 -2.31 1   e-10  2.90e-7 2.80e-7
     2 GO:00986… anion tran…      37          -0.823 -2.11 7.06e- 8  9.54e-5 9.20e-5
     3 GO:00049… G protein-…     255          -0.557 -1.77 9.87e- 8  9.54e-5 9.20e-5
     4 GO:00167… hydrolase …      88          -0.682 -1.97 5.58e- 7  4.04e-4 3.90e-4
     5 GO:19024… L-alpha-am…      27          -0.841 -2.04 8.01e- 7  4.65e-4 4.48e-4
     6 GO:00059… carbohydra…     238          -0.535 -1.69 5.39e- 6  2.61e-3 2.52e-3
     7 GO:00158… L-amino ac…      24          -0.839 -1.99 6.87e- 6  2.85e-3 2.75e-3
     8 GO:00071… G protein-…     355          -0.495 -1.59 1.23e- 5  4.44e-3 4.29e-3
     9 GO:00426… ATPase-cou…      41          -0.714 -1.85 7.11e- 5  2.29e-2 2.21e-2
    10 GO:00048… transmembr…     149          -0.556 -1.71 8.60e- 5  2.50e-2 2.41e-2
    11 GO:00427… fibrinolys…      13           0.856  2.07 1.44e- 4  3.78e-2 3.65e-2
    12 GO:00068… ion transp…     440          -0.447 -1.45 1.97e- 4  4.76e-2 4.59e-2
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
     1 ssc04141 Protein proc…     119           0.576  2.09 1.60e-8  5.10e-6 4.51e-6
     2 ssc03010 Ribosome           91           0.578  2.01 3.39e-6  5.40e-4 4.78e-4
     3 ssc05171 Coronavirus …     135           0.428  1.59 4.82e-4  5.13e-2 4.53e-2
     4 ssc03040 Spliceosome        92           0.470  1.63 1.19e-3  8.97e-2 7.93e-2
     5 ssc05208 Chemical car…     157           0.395  1.49 1.41e-3  8.97e-2 7.93e-2
     6 ssc05219 Bladder canc…      31           0.631  1.82 1.81e-3  9.64e-2 8.52e-2
     7 ssc03050 Proteasome         35           0.617  1.81 3.47e-3  1.12e-1 9.91e-2
     8 ssc00020 Citrate cycl…      16           0.716  1.77 4.46e-3  1.12e-1 9.91e-2
     9 ssc05213 Endometrial …      42           0.566  1.70 4.33e-3  1.12e-1 9.91e-2
    10 ssc04657 IL-17 signal…      56           0.511  1.63 4.83e-3  1.12e-1 9.91e-2
    # ℹ 309 more rows
    # ℹ 3 more variables: rank <dbl>, leading_edge <chr>, core_enrichment <chr>

[^1]: From `BiocHubsShiny` vignette :
    https://bioconductor.org/packages/release/bioc/vignettes/BiocHubsShiny/inst/doc/BiocHubsShiny.html
