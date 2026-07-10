# GO term enrichment analysis on the 98 common genes between the 2000 best long and the targets of the 20 best small of spls comp1 for the 66 patients

## Ask for the necesary computing resources, set working directory and ask for R

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Make the two input files for the GO script (genes to test and universe, as ensids)

## The `txt` file of the common genes to test for comp1 (as ens gene ids)

```
cd $basedir/results/go.analysis/commonç
awk -v fileRef=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(i=1; i<=nb[$1]; i++){print gnid[$1,i]}}' $basedir/results/mixomics/common.gnname.2000bestlongindb.and.exprtargetsof20bestsmall.txt > common.gnid.2000bestlongindb.and.exprtargetsof20bestsmall.txt 
# ENSG00000115977
# ENSG00000168792
# 300 (1 fields)
```

## The `txt` file of the universe of expressed genes (as ens gene ids)

Here need to take the expressed genes that are also targets in db, and in fact already available here:
```
$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt
# ENSG00000000003
# 10709 (1 fields)
```

## Write all the script files necessary for the run

### `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/common
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/common/go_enrichment.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment.sh
```

### `R` script in `scripts` directory

Since previous problems with ens115 try with ens114:
```
cd $basedir/scripts/go.analysis/common
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt\",
    selection = \"$basedir/results/go.analysis/common/common.gnid.2000bestlongindb.and.exprtargetsof20bestsmall.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/common/hs_go_enrichment\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/common/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment.R
```

### Copy `quarto` file in `scripts` directory

```
cd $basedir/scripts/go.analysis/common
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

## Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/common
resdir=$basedir/results/go.analysis/common
chmod u+x run_go_enrichment.sh 
time ./run_go_enrichment.sh > $resdir/run_go.out 2> $resdir/run_go.err
# real    3m16.444s
```

### Split results into 3 files, one for each GO tree, replacing spaces by underscores, with header and wo last column

```
cd $basedir/results/go.analysis/common
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_"a[n]".tsv"}' hs_go_enrichment_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0006002    fructose_6-phosphate_metabolic_process  9       4       0.26    7.5e-05
# 33 (6 fields) 
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0050692    DNA_binding_domain_binding      3       2       0.08    0.0024
# 30 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0044305    calyx_of_Held   10      3       0.28    0.0024
# 8 (6 fields)
```

### Look at the BP results of the GO script 

```
cd $basedir/results/go.analysis/common
cat hs_go_enrichment_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0006002      fructose_6-phosphate_metabolic_process  9       4       0.26    7.5e-05
GO:0046324      regulation_of_glucose_import    35      6       1.01    8e-04
GO:1904059      regulation_of_locomotor_rhythm  2       2       0.06    0.00082
GO:0031929      TOR_signaling   144     10      4.14    0.00114
GO:0006112      energy_reserve_metabolic_process        73      7       2.1     0.00169
GO:0048015      phosphatidylinositol-mediated_signaling 20      4       0.57    0.00224
GO:0007599      hemostasis      157     10      4.51    0.00236
GO:0060129      thyroid-stimulating_hormone-secreting_cell_differentiation      3       2       0.09    0.00242
GO:0001878      response_to_yeast       3       2       0.09    0.00242
GO:0075522      IRES-dependent_viral_translational_initiation   10      3       0.29    0.00242
GO:0046325      negative_regulation_of_glucose_import   10      3       0.29    0.00242
GO:0001578      microtubule_bundle_formation    45      6       1.29    0.00266
GO:0000244      spliceosomal_tri-snRNP_complex_assembly 11      3       0.32    0.00326
GO:0032570      response_to_progesterone        23      4       0.66    0.00383
GO:0007179      transforming_growth_factor_beta_receptor_signaling_pathway      164     8       4.71    0.0044
GO:0140238      presynaptic_endocytosis 64      7       1.84    0.00464
GO:0051156      glucose_6-phosphate_metabolic_process   21      3       0.6     0.00473
GO:0061431      cellular_response_to_methionine 4       2       0.11    0.00475
GO:0048550      negative_regulation_of_pinocytosis      4       2       0.11    0.00475
GO:1904761      negative_regulation_of_myofibroblast_differentiation    4       2       0.11    0.00475
GO:0044860      protein_localization_to_plasma_membrane_raft    4       2       0.11    0.00475
GO:0061621      canonical_glycolysis    13      3       0.37    0.00541
GO:0006468      protein_phosphorylation 665     29      19.1    0.00566
GO:0051225      spindle_assembly        99      10      2.84    0.0066
GO:0071391      cellular_response_to_estrogen_stimulus  14      3       0.4     0.00674
GO:0090235      regulation_of_metaphase_plate_congression       14      3       0.4     0.00674
GO:1902895      positive_regulation_of_miRNA_transcription      43      5       1.23    0.00743
GO:0044387      negative_regulation_of_protein_kinase_activity_by_regulation_of_protein_phosphorylation 5       2       0.14    0.00776
GO:2000727      positive_regulation_of_cardiac_muscle_cell_differentiation      5       2       0.14    0.00776
GO:0032355      response_to_estradiol   61      6       1.75    0.00786
GO:0060340      positive_regulation_of_type_I_interferon-mediated_signaling_pathway     15      3       0.43    0.00825
GO:0002092      positive_regulation_of_receptor_internalization 16      3       0.46    0.00994
```


### To the 3 GO `tsv` files add the list of gene names in the term and the tested genes

```
cd $basedir/results/go.analysis/common
i=1
time for go in BP MF CC
do
awk -v fileRef1=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_sig_genes_per_term.tsv -f $basedir/scripts/go.analysis/small/add_contrib_to_GO_file.awk hs_go_enrichment_$go.tsv > hs_go_enrichment_$go\_contribtocomp_gnnames.tsv
c hs_go_enrichment_$go\_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0006002    fructose_6-phosphate_metabolic_process  9       4       0.26    7.5e-05 GPI,PFKM,HK2,GFPT1,
# 33 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0050692    DNA_binding_domain_binding      3       2       0.08    0.0024  ARMC10,RXRA,
# 30 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0044305    calyx_of_Held   10      3       0.28    0.0024  GIT1,CALM2,ACTG1,
# 8 (7 fields) *** real    0m0.631s
```




