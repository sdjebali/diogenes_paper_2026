
source(".Rprofile")
params <- list(
    ensembl_dataset = "hsapiens_gene_ensembl",
    ensembl_version = 114,
    algorithm = "weight01",
    statistic = "fisher",
    background = "/work/project/bridge/workspace/sdjebali/diogenes/data/block.spls.quant.allgn.txt",
    selection = "/work/project/bridge/workspace/sdjebali/diogenes/results/go.analysis/long/females/44females.blockspls.long.2000best.comp1.txt",
    hsa_orthology = FALSE,
    outprefix = "/work/project/bridge/workspace/sdjebali/diogenes/results/go.analysis/long/females/hs_go_enrichment_female",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = "/work/project/bridge/workspace/sdjebali/diogenes/scripts/go.analysis/long/females/functional_enrichment_analysis.qmd",    
    execute_params = params,
)

