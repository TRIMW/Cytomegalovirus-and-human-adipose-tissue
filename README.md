# BulkRNAseq analysis for the study W. Trim et al. "Latent Cytomegalovirus infection is associated with adipose tissue inflammation in healthy men":

[DeSeq2](deseq2_adipose_star_rsem.R) was used for differential expression analysis, as well as PCA.
[ClusterProfiler](clusterProfiler_star_rsem_adipose_old_version.R) was used for fgsea gene set enrichment visualization.

sessionInfo() output:
```
> sessionInfo()
R version 4.5.1 (2025-06-13)
Platform: x86_64-apple-darwin20
Running under: macOS Sonoma 14.6.1

Matrix products: default
BLAS:   /System/Library/Frameworks/Accelerate.framework/Versions/A/Frameworks/vecLib.framework/Versions/A/libBLAS.dylib 
LAPACK: /Library/Frameworks/R.framework/Versions/4.5-x86_64/Resources/lib/libRlapack.dylib;  LAPACK version 3.12.1

locale:
[1] en_US.UTF-8/en_US.UTF-8/en_US.UTF-8/C/en_US.UTF-8/en_US.UTF-8

time zone: America/New_York
tzcode source: internal

attached base packages:
[1] stats4    stats     graphics  grDevices utils     datasets  methods   base     

other attached packages:
 [1] ComplexUpset_1.3.3          tximport_1.36.1             DESeq2_1.48.2              
 [4] SummarizedExperiment_1.38.1 Biobase_2.68.0              MatrixGenerics_1.20.0      
 [7] matrixStats_1.5.0           GenomicRanges_1.60.0        GenomeInfoDb_1.44.3        
[10] IRanges_2.42.0              S4Vectors_0.48.1            BiocGenerics_0.54.1        
[13] generics_0.1.4              colorspace_2.1-2            tidyr_1.3.1                
[16] stringr_1.6.0               dplyr_1.2.1                 enrichplot_1.31.2.003      
[19] devtools_2.4.6              usethis_3.2.1               biomaRt_2.64.0             
[22] clusterProfiler_4.16.0      ggplot2_4.0.3              

loaded via a namespace (and not attached):
  [1] RColorBrewer_1.1-3      rstudioapi_0.17.1       jsonlite_2.0.0          tidydr_0.0.6           
  [5] magrittr_2.0.4          ggtangle_0.0.9.002      farver_2.1.2            ragg_1.5.0             
  [9] fs_1.6.6                vctrs_0.7.3             memoise_2.0.1           ggtree_3.16.3          
 [13] S4Arrays_1.8.1          progress_1.2.3          curl_7.0.0              SparseArray_1.8.1      
 [17] gridGraphics_0.5-1      desc_1.4.3              plyr_1.8.9              testthat_3.3.0         
 [21] httr2_1.2.1             cachem_1.1.0            igraph_2.2.1            lifecycle_1.0.5        
 [25] pkgconfig_2.0.3         Matrix_1.7-4            R6_2.6.1                fastmap_1.2.0          
 [29] gson_0.1.0              GenomeInfoDbData_1.2.14 digest_0.6.39           aplot_0.2.9            
 [33] ggnewscale_0.5.2        patchwork_1.3.2         AnnotationDbi_1.70.0    rprojroot_2.1.1        
 [37] pkgload_1.4.1           textshaping_1.0.4       RSQLite_2.4.4           org.Hs.eg.db_3.21.0    
 [41] labeling_0.4.3          filelock_1.0.3          abind_1.4-8             httr_1.4.7             
 [45] polyclip_1.10-7         compiler_4.5.1          remotes_2.5.0           bit64_4.6.0-1          
 [49] withr_3.0.2             S7_0.2.1                BiocParallel_1.42.2     DBI_1.2.3              
 [53] UpSetR_1.4.0            pkgbuild_1.4.8          ggforce_0.5.0           R.utils_2.13.0         
 [57] MASS_7.3-65             DelayedArray_0.34.1     rappdirs_0.3.3          sessioninfo_1.2.3      
 [61] tools_4.5.1             ape_5.8-1               scatterpie_0.2.6        R.oo_1.27.1            
 [65] glue_1.8.0              nlme_3.1-168            GOSemSim_2.34.0         grid_4.5.1             
 [69] cluster_2.1.8.2         reshape2_1.4.5          fgsea_1.35.6            gtable_0.3.6           
 [73] tzdb_0.5.0              R.methodsS3_1.8.2       data.table_1.17.8       hms_1.1.4              
 [77] xml2_1.5.0              XVector_0.48.0          ggrepel_0.9.6           pillar_1.11.1          
 [81] vroom_1.7.0             yulab.utils_0.2.3       splines_4.5.1           tweenr_2.0.3           
 [85] BiocFileCache_2.16.2    treeio_1.32.0           lattice_0.22-7          bit_4.6.0              
 [89] tidyselect_1.2.1        locfit_1.5-9.12         GO.db_3.21.0            Biostrings_2.76.0      
 [93] gridExtra_2.3           ggtreeExtra_1.18.1      brio_1.1.5              stringi_1.8.7          
 [97] UCSC.utils_1.4.0        lazyeval_0.2.2          ggfun_0.2.0             codetools_0.2-20       
[101] tibble_3.3.0            qvalue_2.40.0           BiocManager_1.30.27     ggplotify_0.1.3        
[105] cli_3.6.5               systemfonts_1.3.1       Rcpp_1.1.1-1.1          dbplyr_2.5.1           
[109] png_0.1-8               parallel_4.5.1          ellipsis_0.3.2          readr_2.1.6            
[113] blob_1.2.4              prettyunits_1.2.0       DOSE_4.2.0              tidytree_0.4.6         
[117] enrichit_0.0.8          scales_1.4.0            purrr_1.2.2             crayon_1.5.3           
[121] rlang_1.2.0             cowplot_1.2.0           fastmatch_1.1-6         KEGGREST_1.48.1     
```