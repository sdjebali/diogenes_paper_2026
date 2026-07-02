GO term enrichment analysis on the 98 common genes between the 2000 best long 
and the targets of the 20 best small of spls comp1 for the 44 females

On the genotoul cluster and asking for an interactive node for 10 hours and with 8G of ram, and defining a basedir (to change according to where you cloned the repo and/or work)

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=/work/project/bridge/workspace/sdjebali/diogenes
```

# Make the two input files for the GO script (genes to test and universe, as ensids)

## The `txt` file of the common genes to test for comp1 (as ens gene ids)

```
cd $basedir/results/go.analysis/common/females
awk -v fileRef=../../../../data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(i=1; i<=nb[$1]; i++){print gnid[$1,i]}}' ../../../mixomics/females/common.gnname.2000bestlongindb.and.exprtargetsof20bestsmall.txt > common.gnid.2000bestlongindb.and.exprtargetsof20bestsmall.txt 
# ENSG00000115977
# 98 (1 fields)
```

## The `txt` file of the universe of expressed genes (as ens gene ids)

here need to take the expressed genes that are also targets in db, and in fact already available here:

```
$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt
# ENSG00000000003
# 10709 (1 fields)
```

# Write all the script files necessary for the run

## `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/common/females
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/common/females/go_enrichment_female.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment_female.sh
```

## `R` script in `scripts` directory

Since previous problems with ens115 try with ens114, which should not be too different for human:

```
cd $basedir/scripts/go.analysis/common/females
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt\",
    selection = \"$basedir/results/go.analysis/common/females/common.gnid.2000bestlongindb.and.exprtargetsof20bestsmall.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/common/females/hs_go_enrichment_female\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/common/females/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment_female.R
```

## Copy `quarto` file in `scripts` directory

```
cd $basedir/scripts/go.analysis/common/females
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

# Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/common/females
resdir=$basedir/results/go.analysis/common/females
chmod u+x run_go_enrichment_female.sh 
time ./run_go_enrichment_female.sh > $resdir/run_go_female.out 2> $resdir/run_go_female.err
# real	3m45.480s
```

## Split results into 3 files, one for each GO tree, replacing spaces by underscores, with header and wo last column

```
cd $basedir/results/go.analysis/common/females
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_female_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_female_"a[n]".tsv"}' hs_go_enrichment_female_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0017148    negative_regulation_of_translation      154     6       1.46    0.0021
# 31 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0019144    ADP-sugar_diphosphatase_activity        2       2       0.02    9e-05
# 13 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0005925    focal_adhesion  360     10      3.33    0.0018
# 6 (6 fields)
```

## Look at the BP results of the GO script 

```
cd $basedir/results/go.analysis/common/females
cat hs_go_enrichment_female_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0017148      negative_regulation_of_translation      154     6       1.46    0.0021
GO:0046325      negative_regulation_of_glucose_import   10      2       0.1     0.0038
GO:0051301      cell_division   469     10      4.46    0.0048
GO:0007051      spindle_organization    153     7       1.45    0.007
GO:1901224      positive_regulation_of_non-canonical_NF-kappaB_signal_transduction      45      3       0.43    0.0088
GO:0009191      ribonucleoside_diphosphate_catabolic_process    5       2       0.05    0.0094
GO:1900260      negative_regulation_of_RNA-dependent_RNA_polymerase_activity    1       1       0.01    0.0095
GO:2000124      regulation_of_endocannabinoid_signaling_pathway 1       1       0.01    0.0095
GO:0061015      snRNA_import_into_nucleus       1       1       0.01    0.0095
GO:1902888      protein_localization_to_astral_microtubule      1       1       0.01    0.0095
GO:1902871      positive_regulation_of_amacrine_cell_differentiation    1       1       0.01    0.0095
GO:0140462      pericentric_heterochromatin_organization        1       1       0.01    0.0095
GO:0010725      regulation_of_primitive_erythrocyte_differentiation     1       1       0.01    0.0095
GO:1901194      negative_regulation_of_formation_of_translation_preinitiation_complex   1       1       0.01    0.0095
GO:1903778      protein_localization_to_vacuolar_membrane       1       1       0.01    0.0095
GO:0070175      positive_regulation_of_enamel_mineralization    1       1       0.01    0.0095
GO:0160038      somatic_sensory_system_development      1       1       0.01    0.0095
GO:0035854      eosinophil_fate_commitment      1       1       0.01    0.0095
GO:0061481      response_to_TNF_agonist 1       1       0.01    0.0095
GO:0002480      antigen_processing_and_presentation_of_exogenous_peptide_antigen_via_MHC_class_I,_TAP-independent       1       1       0.01    0.0095
GO:0032307      negative_regulation_of_prostaglandin_secretion  1       1       0.01    0.0095
GO:1902480      protein_localization_to_mitotic_spindle 1       1       0.01    0.0095
GO:0046630      gamma-delta_T_cell_proliferation        1       1       0.01    0.0095
GO:0018013      N-terminal_peptidyl-glycine_methylation 1       1       0.01    0.0095
GO:0018016      N-terminal_peptidyl-proline_dimethylation       1       1       0.01    0.0095
GO:0071544      diphosphoinositol_polyphosphate_catabolic_process       1       1       0.01    0.0095
GO:0035572      N-terminal_peptidyl-serine_dimethylation        1       1       0.01    0.0095
GO:0035573      N-terminal_peptidyl-serine_trimethylation       1       1       0.01    0.0095
GO:0019303      D-ribose_catabolic_process      1       1       0.01    0.0095
GO:0048075      positive_regulation_of_eye_pigmentation 1       1       0.01    0.0095
```

we see translation, glucose, mitosis, specific, catabolic, RNA pol, cannabis, snrna, blood, sensory, immunity, eye ...

## How many terms are common with the results found on all patients?

```
cd $basedir/results/go.analysis/common/females
cat hs_go_enrichment_female_BP.tsv ../all/hs_go_enrichment_BP_contribtocomp_gnnames.tsv | awk '$1!~/GO.ID/{print $2}' | sort | uniq -c | awk '$1==2{print $2}' 
# negative_regulation_of_glucose_import *** a single term common with all and linked to glucose, maybe nice
```

## To the 3 GO `tsv` files add the list of gene names in the term and the tested genes

```
cd $basedir/results/go.analysis/common/females
i=1
time for go in BP MF CC
do
awk -v fileRef1=../../../../data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_female_sig_genes_per_term.tsv -f ../../../../scripts/go.analysis/small/add_contrib_to_GO_file.awk hs_go_enrichment_female_$go.tsv > hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
c hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0017148    negative_regulation_of_translation      154     6       1.46    0.0021  ALKBH5,CSNK2A1,RPL13A,PURB,RPS3,CALR,
# 31 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0019144    ADP-sugar_diphosphatase_activity        2       2       0.02    9e-05   NUDT5,NUDT9,
# 13 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0005925    focal_adhesion  360     10      3.33    0.0018  MAP4K4,MAPRE1,SORBS3,CDC42EP1,HMGA1,RPL13A,RPS3,SLC4A2,CALR,PPP1CC,
# 6 (7 fields) *** real    0m0.314s
```

## Put these results, BP, MF and CC, in the right sheet of the google `excel` file

The google excel is [here](https://docs.google.com/spreadsheets/d/1bLyEwADXnicL632leAmhWwh1cO6lCwMaXphO6Pzw3Tw/edit?gid=1067671547#gid=1067671547)

so use the below command to print on the screen and then copy paste there

```
cd $basedir/results/go.analysis/common/females
i=1
for go in BP MF CC
do 
echo $i $go
cat hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
done
```



