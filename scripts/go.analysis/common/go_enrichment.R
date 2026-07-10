
source(".Rprofile")
params <- list(
    ensembl_dataset = "hsapiens_gene_ensembl",
    ensembl_version = 114,
    algorithm = "weight01",
    statistic = "fisher",
    background = "/home/sdjebali/bridge/workspace/sdjebali/papers/diogenes_paper_2026/data/block.spls.mirna.allgn.targets.expr.gnid.txt",
    selection = "/home/sdjebali/bridge/workspace/sdjebali/papers/diogenes_paper_2026/results/go.analysis/common/common.gnid.2000bestlongindb.and.exprtargetsof20bestsmall.txt",
    hsa_orthology = FALSE,
    outprefix = "/home/sdjebali/bridge/workspace/sdjebali/papers/diogenes_paper_2026/results/go.analysis/common/hs_go_enrichment",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = "/home/sdjebali/bridge/workspace/sdjebali/papers/diogenes_paper_2026/scripts/go.analysis/common/functional_enrichment_analysis.qmd",    
    execute_params = params,
)

