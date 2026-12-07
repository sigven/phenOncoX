# Getting started

  
  

### Installation

``` r

if (!("remotes" %in% installed.packages())) {
 install.packages("remotes")
}
remotes::install_github('sigven/phenOncoX')
```

  
  

### Core OncoTree terms

This shows how to retrieve cancer phenotype terms in, as defined in
[OncoTree](http://oncotree.mskcc.org/#/home) (*max tree depth* = 2)

``` r

## load the data
download_dir <- tempdir()

oncotree <- phenOncoX::get_tree(
  cache_dir = download_dir, max_tree_depth = 2)

## Number of records
nrow(oncotree$records)
```

    [1] 266

``` r

## Show metadata for underlying resources
oncotree$metadata
```

        source                                    source_description
    1 OncoTree A cancer classification system for precision oncology
                            source_url
    1 http://oncotree.mskcc.org/#/home
                                            source_citation source_version
    1 Kundra et al., JCO Clin Cancer Inform, 2021; 33625877     2025_10_03
      source_abbreviation source_license
    1            oncotree      CC BY 4.0
                                source_license_url
    1 https://creativecommons.org/licenses/by/4.0/

  
  

### Cancer phenotype terms

``` r

## get all cancer phenotype terms - OncoTree-expanded 
oncoterms <- phenOncoX::get_terms(
  cache_dir = download_dir)

## Number of records
nrow(oncoterms$records)
```

    [1] 32013

  
  

### Term statistics per primary tumor type/tissue

``` r

## get all cancer phenotype terms
oncoterms <- phenOncoX::get_terms(
  cache_dir = download_dir)

## Number of records
as.data.frame(oncoterms$records |>
  dplyr::filter(!is.na(primary_site)) |>
  dplyr::group_by(primary_site) |> 
  dplyr::summarise(num_terms = dplyr::n(),
                   .groups = "drop") |>
  dplyr::arrange(dplyr::desc(num_terms)))
```

                    primary_site num_terms
    1                   Lymphoid      4980
    2                Soft Tissue      3228
    3              Head and Neck      3091
    4                  CNS/Brain      2998
    5                    Myeloid      2158
    6                       Skin      2066
    7                       Lung      1790
    8               Colon/Rectum      1163
    9       Ovary/Fallopian Tube       967
    10                      Bone       871
    11                    Breast       863
    12         Esophagus/Stomach       835
    13                     Liver       778
    14     Bladder/Urinary Tract       573
    15                    Uterus       542
    16 Peripheral Nervous System       523
    17                    Kidney       519
    18             Biliary Tract       436
    19                  Pancreas       394
    20                    Cervix       381
    21                       Eye       348
    22              Vulva/Vagina       285
    23                   Thyroid       272
    24                    Testis       254
    25             Other/Unknown       249
    26                  Prostate       242
    27                    Pleura       171
    28                Peritoneum       117
    29                    Thymus       115
    30             Adrenal Gland        88
    31                     Penis        66
    32          Ampulla of Vater        51

### Terms relevant for prostate cancer

``` r

## get all oncoterms for prostate cancer
oncoterms_prostate <- phenOncoX::get_terms(
  cache_dir = download_dir, 
  site = "Prostate")

# ## Make as datatable
# prostate_terms_table <- DT::datatable(
#   dplyr::select(
#     oncoterms_prostate$records, 
#     primary_site, cui, cui_name,
#     dplyr::everything()),
#   escape = FALSE,
#   extensions = c("Buttons", "Responsive"), 
#   width = "100%",
#   options = list(
#     buttons = c("csv", "excel"), 
#     dom = "Bfrtip"))

prostate_terms_table <- reactable::reactable(
  dplyr::select(
    oncoterms_prostate$records, 
    primary_site, cui, cui_name,
    dplyr::everything()),
  filterable = TRUE,
  sortable = TRUE,
  striped = TRUE,
  compact = TRUE,
  searchable = TRUE,
  defaultPageSize = 10
  #downloadable = TRUE
)
```

  

  
  

## Session Info

``` r

sessionInfo()
```

    R version 4.6.2 (2026-10-29)
    Platform: x86_64-pc-linux-gnu
    Running under: Ubuntu 26.04.1 LTS

    Matrix products: default
    BLAS:   /usr/lib/x86_64-linux-gnu/openblas-pthread/libblas.so.3
    LAPACK: /usr/lib/x86_64-linux-gnu/openblas-pthread/libopenblasp-r0.3.32.so;  LAPACK version 3.12.0

    locale:
     [1] LC_CTYPE=C.UTF-8       LC_NUMERIC=C           LC_TIME=C.UTF-8
     [4] LC_COLLATE=C.UTF-8     LC_MONETARY=C.UTF-8    LC_MESSAGES=C.UTF-8
     [7] LC_PAPER=C.UTF-8       LC_NAME=C              LC_ADDRESS=C
    [10] LC_TELEPHONE=C         LC_MEASUREMENT=C.UTF-8 LC_IDENTIFICATION=C

    time zone: UTC
    tzcode source: system (glibc)

    attached base packages:
    [1] stats     graphics  grDevices utils     datasets  methods   base

    loaded via a namespace (and not attached):
     [1] jsonlite_2.0.0    dplyr_1.2.1       compiler_4.6.2    crayon_1.5.3
     [5] tidyselect_1.2.1  phenOncoX_1.2.8   yaml_2.3.12       fastmap_1.2.0
     [9] R6_2.6.1          generics_0.1.4    curl_8.2.0        knitr_1.52
    [13] htmlwidgets_1.6.4 tibble_3.3.1      reactable_0.4.5   pillar_1.11.1
    [17] rlang_1.3.0       lgr_0.5.2         reactR_0.6.1      xfun_0.63
    [21] fs_2.1.0          otel_0.3.0        cli_3.6.6         withr_3.0.3
    [25] magrittr_2.0.5    crosstalk_1.2.2   digest_0.6.39     lifecycle_1.0.5
    [29] vctrs_0.7.3       evaluate_1.0.5    gargle_1.7.0      glue_1.8.1
    [33] googledrive_2.2.0 rmarkdown_2.32    purrr_1.2.2       httr_1.4.9
    [37] tools_4.6.2       pkgconfig_2.0.3   htmltools_0.5.9  

  
  

## References

Huang, Kuan-Lin, R Jay Mashl, Yige Wu, et al. 2018. “Pathogenic Germline
Variants in 10,389 Adult Cancers.” *Cell* 173 (2): 355–370.e14.
<http://dx.doi.org/10.1016/j.cell.2018.03.039>.

Kundra, Ritika, Hongxin Zhang, Robert Sheridan, et al. 2021. “OncoTree:
A Cancer Classification System for Precision Oncology.” *JCO Clin Cancer
Inform* 5 (February): 221–30. <http://dx.doi.org/10.1200/CCI.20.00108>.

Louden, Diana Nelson. 2020. “MedGen: NCBI’s Portal to Information on
Medical Conditions with a Genetic Component.” *Med. Ref. Serv. Q.* 39
(2): 183–91. <https://doi.org/10.1080/02763869.2020.1726152>.

Malone, James, Ele Holloway, Tomasz Adamusiak, et al. 2010. “Modeling
Sample Variables with an Experimental Factor Ontology.” *Bioinformatics*
26 (8): 1112–18. <http://dx.doi.org/10.1093/bioinformatics/btq099>.

Schriml, Lynn Marie, Cesar Arze, Suvarna Nadendla, et al. 2012. “Disease
Ontology: A Backbone for Disease Semantic Integration.” *Nucleic Acids
Res.* 40 (Database issue): D940–6.
<http://dx.doi.org/10.1093/nar/gkr972>.
