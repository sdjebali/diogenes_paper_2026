# GO term enrichment analysis on the 2000 top long genes of sPLS component 1 for the 66 patients


## Ask for the necesary computing resources, set working directory and ask for R

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Make the two input files for the GO script (genes to test and universe, as ensids)

### The `txt` file of the 2000 genes to test for comp1 (as ens gene ids)

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)   **** 13550 gene names
# BUD23 0.0831215895735271
# 2000 (2 fields)
cd $basedir/results/go.analysis/long
awk -v fileRef=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(i=1; i<=nb[$1]; i++){print gnid[$1,i]}}' $basedir/results/mixomics/66patients.blockspls.long.2000best.comp1.tsv > 66patients.blockspls.long.2000best.comp1.txt
c 66patients.blockspls.long.2000best.comp1.txt
# ENSG00000071462
# 1960 (1 fields)  *** less than 2000 since in the big matrix we converted the ensid into gene names and going back to ensid we could have some that are not expressed
```

### The `txt` file of the universe of expressed genes (as ens gene ids)

In fact already available at:
```
$basedir/data/block.spls.quant.allgn.txt
# ENSG00000000003
# 13682 (1 fields)
```

## Write all the script files necessary for the run

### `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/long
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/long/go_enrichment.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment.sh
```


### `R` script in `scripts` directory

Since previous problems with ens115 try with ens114:
```
cd $basedir/scripts/go.analysis/long
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.quant.allgn.txt\",
    selection = \"$basedir/results/go.analysis/long/66patients.blockspls.long.2000best.comp1.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/long/hs_go_enrichment\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/long/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment.R
```

### Copy `quarto` script in `scripts`directory

```
cd $basedir/scripts/go.analysis/long
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

## Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/long
resdir=$basedir/results/go.analysis/long
chmod u+x run_go_enrichment.sh 
time ./run_go_enrichment.sh > $resdir/run_go.out 2> $resdir/run_go.err
# real    4m45.803s
```

## Split the results into 3 files, one for each GO tree, replacing spaces by underscores, with header and wo last column

```
cd $basedir/results/go.analysis/long
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_"a[n]".tsv"}' hs_go_enrichment_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0002181    cytoplasmic_translation 155     50      23.81   4.2e-08
# 34 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0003735    structural_constituent_of_ribosome      152     49      23.28   1.2e-07
# 15 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0070062    extracellular_exosome   1581    304     240.86  2.3e-06
# 13 (6 fields)
```


## Look at the results of the GO script 

```
cd $basedir/results/go.analysis/long
cat hs_go_enrichment_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0002181      cytoplasmic_translation 155     50      23.81   4.2e-08
GO:0042776      proton_motive_force-driven_mitochondrial_ATP_synthesis  58      25      8.91    1.4e-06
GO:1902600      proton_transmembrane_transport  144     36      22.12   0.00032
GO:0006120      mitochondrial_electron_transport,_NADH_to_ubiquinone    43      15      6.61    0.00098
GO:0051225      spindle_assembly        113     29      17.36   0.00133
GO:0045719      negative_regulation_of_glycogen_biosynthetic_process    7       5       1.08    0.00136
GO:0097178      ruffle_assembly 38      13      5.84    0.00145
GO:0098586      cellular_response_to_virus      48      16      7.37    0.00152
GO:0071816      tail-anchored_membrane_protein_insertion_into_ER_membrane       17      8       2.61    0.00202
GO:0061037      negative_regulation_of_cartilage_development    22      7       3.38    0.00243
GO:1990544      mitochondrial_ATP_transmembrane_transport       5       4       0.77    0.00244
GO:0090235      regulation_of_metaphase_plate_congression       14      5       2.15    0.00244
GO:0051895      negative_regulation_of_focal_adhesion_assembly  14      7       2.15    0.00253
GO:0075522      IRES-dependent_viral_translational_initiation   11      6       1.69    0.003
GO:0046325      negative_regulation_of_glucose_import   11      6       1.69    0.003
GO:0051306      mitotic_sister_chromatid_separation     50      12      7.68    0.00361
GO:2000466      negative_regulation_of_glycogen_(starch)_synthase_activity      3       3       0.46    0.00362
GO:0140021      mitochondrial_ADP_transmembrane_transport       3       3       0.46    0.00362
GO:1903940      negative_regulation_of_TORC2_signaling  3       3       0.46    0.00362
GO:2000675      negative_regulation_of_type_B_pancreatic_cell_apoptotic_process 3       3       0.46    0.00362
GO:0075342      disruption_by_symbiont_of_host_cell_PML_body    3       3       0.46    0.00362
GO:0030950      establishment_or_maintenance_of_actin_cytoskeleton_polarity     3       3       0.46    0.00362
GO:0006693      prostaglandin_metabolic_process 38      10      5.84    0.00412
GO:0000132      establishment_of_mitotic_spindle_orientation    31      11      4.76    0.00471
GO:0006006      glucose_metabolic_process       145     28      22.28   0.00472
GO:0140673      transcription_elongation-coupled_chromatin_remodeling   9       5       1.38    0.00624
GO:2000378      negative_regulation_of_reactive_oxygen_species_metabolic_process        31      11      4.76    0.00632
GO:0044381      glucose_import_in_response_to_insulin_stimulus  6       4       0.92    0.00642
GO:1903895      negative_regulation_of_IRE1-mediated_unfolded_protein_response  6       4       0.92    0.00642
GO:0021680      cerebellar_Purkinje_cell_layer_development      21      6       3.23    0.00642
GO:0042593      glucose_homeostasis     173     33      26.58   0.00649
GO:0042026      protein_refolding       26      10      3.99    0.00682
GO:0000070      mitotic_sister_chromatid_segregation    159     33      24.43   0.00834
```


## To the 3 GO tsv files add the list of gene names 

Note that we want the gene names that are in the term AND in our 2k genes and to have them separated into 2 columns, the ones with a positive contribribution to the component and the ones with a negative contribution to the component

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
# GO_ID nb_sig_genes    sig_genes
# GO:0000002    5       ENSG00000025708,ENSG00000106028,ENSG00000151729,ENSG00000167136,ENSG00000215041
# 8600 (2 fields)
# 12049 (3 fields)
# TSPAN6        0
# TNMD  0
# 13682 (2 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0002181    cytoplasmic_translation 155     50      23.81   4.2e-08
# 34 (6 fields)
cd $basedir/results/go.analysis/long
i=1
time for go in BP MF CC
do
awk -v fileRef1=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_sig_genes_per_term.tsv -v fileRef3=$basedir/results/mixomics/66patients.blockspls.long.allgn.comp1.signed.tsv -f $basedir/scripts/go.analysis/long/add_pos_neg_contrib_to_GO_file.awk hs_go_enrichment_$go.tsv > hs_go_enrichment_$go\_pos_neg_contribtocomp_gnnames.tsv
c hs_go_enrichment_$go\_pos_neg_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0002181    cytoplasmic_translation 155     50      23.81   4.2e-08 YBX3,ZC3H15,AARS1,EIF3B,RPL28,DRG2,ETF1,SH3BGRL,SMYD5,RPS11,RPL32,ZNF385A,RPL29,RPL39,MCTS1,       RPS20,EIF4B,RPL31,RPLP0,EIF3D,EIF5,AKT2,RPL19,RPS13,RPS25,RPL27,RPS15A,RPS6,RPS2,RPL13A,RPL11,RPS8,RPS27A,RPL37,RPL10,RPL7A,ALKBH3,RPS21,RPS7,RPL38,RPL4,EIF3F,RPL35A,RPS23,RPL14,RPL23A,RPL10A,MTOR,RPS18,RPL36A,
# 34 (8 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0003735    structural_constituent_of_ribosome      152     49      23.28   1.2e-07 RPL28,RPS11,RPL32,RPL29,MRPL55,RPL39L,RPL39,MRPS18B,MRPL23,MRPL12, RPS20,RPL31,RPLP0,MRPS33,MRPL32,RPL19,RPS13,MRPL51,MRPL3,RPS25,RPL27,RPS15A,RPS6,RPS2,RPL13A,RPL11,RPS8,MRPL9,RPS27A,RPL37,RPL10,RPL7A,RPL36AL,RPS21,RPS7,RPL38,RPL4,MRPS22,MRPS16,RPL35A,RPS23,RPL14,MRPL42,RPL23A,RPL10A,RPS18,RPL36A,MRPL33,MRPS21,
# 15 (8 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0070062    extracellular_exosome   1581    304     240.86  2.3e-06 SPAG9,PTBP1,...,H2AJ,PSMB3,    PAFAH1B1,RPS20,...,BRK1,PECAM1,
# 13 (8 fields)  *** real    0m2.441s
```




