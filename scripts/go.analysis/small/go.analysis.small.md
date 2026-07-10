# GO term enrichment analysis on the expressed targets of the 20 top small genes of sPLS component 1 for the 66 patients

Note that unlike for the top 2000 long genes of each comp, this GO analysis involves to first look for the expressed targets of the 20 best small of comp1

Meanwhile the number of long genes that are both in the set of 2000 top long genes and in the set of expressed targets of the 200 best small of comp1 is computed, and we also check whether this number is more than expected by chance

## Ask for the necesary computing resources, set working directory and ask for R

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Getting expressed targets of the 20 best small of comp1


### Add to the 20 best small of comp 1, the list of targets from the db functional links and the list of expressed target genes

Be careful: using all functional links from the db and only when the id match exactly (turn `-` into `. only)

```
# miRTarBase ID	miRNA	Species (miRNA)	Target Gene	Target Gene (Entrez ID)	Species (Target Gene)	Experiments	Support Type	References (PMID)
# MIRT002091	ath-miR398c-3p	Arabidopsis thaliana	CSD2	817365	Arabidopsis thaliana	Western blot	Functional MTI	18392778
# 477676 (10 fields)
# 1474 (11 fields)
# 3088 (12 fields)
# ...
# 60 (24 fields)
# 2 (45 fields)
# hsa.miR.4485  0.639689232617554       pos
# hsa.miR.125a.5p       0.447940313866611       neg
# 20 (3 fields)
cd $basedir/results/go.analysis/small
i=1
gunzip $basedir/data/miRTarBase_MTI.tsv.gz
time awk -v fileRef=$basedir/data/miRTarBase_MTI.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){split($0,a,"\t"); if(a[3]=="Homo sapiens"&&((a[8]=="Functional MTI (Weak)")||(a[8]=="Functional MTI"))){gsub(/-/,".",a[2]); seen[a[2],a[4]]++; if(seen[a[2],a[4]]==1){tarlist[a[2]]=(tarlist[a[2]])(a[4])(",")}}}} {print $0, nn(tarlist[$1])} function nn(x){return (x!="" ? x : "NA")}' $basedir/results/mixomics/66patients.blockspls.small.20best.comp$i.signcat.tsv > 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv
gzip $basedir/data/miRTarBase_MTI.tsv
# hsa.miR.4485  0.639689232617554       pos     NA
# hsa.miR.125a.5p       0.447940313866611       neg     CDKN1A,LIN28A,...,RSG1,TNPO3,
# 20 (4 fields) *** real    0m3.668s
```

How many small of each comp and each direction with a target list?

```
for i in 1; do  echo $i; awk '{print $3, ($4=="NA" ? "NA" : "ok")}' 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv | sort | uniq -c  ; done
# 1
#   4 neg NA
#   3 neg ok
#   2 pos NA
#   11 pos ok  *** 3 neg in db out of 7 and 11 pos in db out of 13
#                  ie a total of 14 out of 20 in db
```

### Add the list of expressed target genes

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
cd $basedir/results/go.analysis/small
ouruniv=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv
i=1
time awk -v fileRef=$ouruniv 'BEGIN{OFS="\t"; while (getline < fileRef >0){ok[$3]=1}} {split($NF,a,","); k=1; s=""; while(a[k]!=""){if(ok[a[k]]==1){s=(s)(a[k])(",")} k++} if($NF=="NA"||s==""){print $0, "NA"}else{print $0, s}}' 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv > 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv
# hsa.miR.4485  0.639689232617554       pos     NA      NA
# hsa.miR.125a.5p       0.447940313866611       neg     CDKN1A,LIN28A,...,RSG1,TNPO3,       CDKN1A,NTRK3,...,TACC2,TNPO3,
# 20 (5 fields)
```

And put this in the excel file, in the mirtargets sheet:
```
cd $basedir/results/go.analysis/small
for i in 1
do
    echo comp$i
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $5}' 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv
done
```

### Make the list of expressed target genes not separating directions

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
cd $basedir/results/go.analysis/small
ouruniv=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv
i=1
awk '{if($5!="NA"){n=split($5,a,","); for(i=1; i<n; i++){if(a[i]!=""){print a[i]}}}}' 66patients.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv | sort | uniq > small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.txt
# AACS
# AAK1
# 1819 (1 fields)
```

## GO analysis on the expressed targets of the 20 best small of comp1

### Make a `txt` file of ensids (needed by GO script) of the genes to test

Those are the target genes of the 20 small of comp1 that are also in our 11k expr long that are also in DB and this time together for the pos and the neg small genes (wrt comp1). They have already been computed above so here just need to translate into ensids.

```
# ENSG00000000003	protein_coding	TSPAN67
# 13682 (3 fields) 
# AACS
# 1819 (1 fields)
cd $basedir/results/go.analysis/small
i=1
awk -v fileRef=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(k=1; k<=nb[$1]; k++){print gnid[$1,k]}}' small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.txt > small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.ensid.txt
# ENSG00000081760
# ENSG00000115977
# 1819 (1 fields)
```

### Make a `txt` file of the universe corresponding to the targets of all small expressed that are also expressed 

This was already done before (**to document more**) and is present in `$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt`:

```
# ENSG00000175899
# 10709 (1 fields)
```

#### `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/small
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/small/go_enrichment.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment.sh
```

#### `R` script in `scripts` directory

Since previous problems with ens115 try with ens114:
```
cd $basedir/scripts/go.analysis/small
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt\",
    selection = \"$basedir/results/go.analysis/small/small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.ensid.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/small/hs_go_enrichment\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/small/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment.R
```

#### Copy `quarto` file in `scripts` directory

```
cd $basedir/scripts/go.analysis/small
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

### Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/small
resdir=$basedir/results/go.analysis/small
chmod u+x run_go_enrichment.sh 
time ./run_go_enrichment.sh > $resdir/run_go.out 2> $resdir/run_go.err
# real    4m4.333s
```

### Split the results into 3 files, one for each GO tree, replacing spaces by underscores, with header and w/o last column

```
cd $basedir/results/go.analysis/small
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_"a[n]".tsv"}' hs_go_enrichment_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0045944    positive_regulation_of_transcription_by_RNA_polymerase_II       854     192     147.92  9.3e-06
# 54 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0000978    RNA_polymerase_II_cis-regulatory_region_sequence-specific_DNA_binding   668     165     115.42  5e-06
# 25 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0005654    nucleoplasm     3290    654     566.55  0.00011
# 13 (6 fields) *** 53, 24 and 12 terms
```

### Look at the results of the GO script 

```
cd $basedir/results/go.analysis/small
cat hs_go_enrichment_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0045944      positive_regulation_of_transcription_by_RNA_polymerase_II       854     192     147.92  9.3e-06
GO:1902895      positive_regulation_of_miRNA_transcription      43      18      7.45    0.00014
GO:0000122      negative_regulation_of_transcription_by_RNA_polymerase_II       660     152     114.32  0.00015
GO:0060325      face_morphogenesis      22      11      3.81    0.00044
GO:0061621      canonical_glycolysis    13      8       2.25    0.00045
GO:0071385      cellular_response_to_glucocorticoid_stimulus    39      15      6.76    0.00048
GO:0033572      transferrin_transport   6       5       1.04    8e-04
GO:0006207      'de_novo'_pyrimidine_nucleobase_biosynthetic_process    6       5       1.04    8e-04
GO:1990090      cellular_response_to_nerve_growth_factor_stimulus       32      13      5.54    0.00081
GO:0007056      spindle_assembly_involved_in_female_meiosis     7       5       1.21    9e-04
GO:0014834      skeletal_muscle_satellite_cell_maintenance_involved_in_skeletal_muscle_regeneration     4       4       0.69    9e-04
GO:0006225      UDP_biosynthetic_process        4       4       0.69    9e-04
GO:0006606      protein_import_into_nucleus     129     34      22.34   0.00091
GO:0071364      cellular_response_to_epidermal_growth_factor_stimulus   38      15      6.58    0.00101
GO:0006002      fructose_6-phosphate_metabolic_process  9       6       1.56    0.0014
GO:0007595      lactation       25      11      4.33    0.00169
GO:0032481      positive_regulation_of_type_I_interferon_production     63      16      10.91   0.00204
GO:0043066      negative_regulation_of_apoptotic_process        604     127     104.62  0.00257
GO:2000767      positive_regulation_of_cytoplasmic_translation  13      7       2.25    0.003
GO:0034122      negative_regulation_of_toll-like_receptor_signaling_pathway     13      7       2.25    0.003
GO:0032570      response_to_progesterone        23      10      3.98    0.00304
GO:0033077      T_cell_differentiation_in_thymus        68      20      11.78   0.00349
GO:1904894      positive_regulation_of_receptor_signaling_pathway_via_STAT      27      9       4.68    0.00386
GO:0060430      lung_saccule_development        6       5       1.04    0.00386
GO:0042482      positive_regulation_of_odontogenesis    7       5       1.21    0.00386
GO:0090235      regulation_of_metaphase_plate_congression       14      6       2.42    0.00386
GO:0002502      peptide_antigen_assembly_with_MHC_class_I_protein_complex       5       4       0.87    0.00387
GO:0120162      positive_regulation_of_cold-induced_thermogenesis       72      22      12.47   0.00404
GO:0030522      intracellular_receptor_signaling_pathway        299     69      51.79   0.0042
GO:0050821      protein_stabilization   192     48      33.26   0.00422
GO:0008284      positive_regulation_of_cell_population_proliferation    782     176     135.45  0.00472
GO:0002062      chondrocyte_differentiation     82      19      14.2    0.00494
GO:2001234      negative_regulation_of_apoptotic_signaling_pathway      182     35      31.52   0.00512
GO:1990428      miRNA_transport 3       3       0.52    0.00519
GO:0044205      'de_novo'_UMP_biosynthetic_process      3       3       0.52    0.00519
GO:0001922      B-1_B_cell_homeostasis  3       3       0.52    0.00519
GO:1905460      negative_regulation_of_vascular_associated_smooth_muscle_cell_apoptotic_process 3       3       0.52    0.00519
GO:0001578      microtubule_bundle_formation    45      16      7.79    0.00542
GO:0060020      Bergmann_glial_cell_differentiation     8       5       1.39    0.00546
GO:0006338      chromatin_remodeling    714     157     123.67  0.00547
GO:0009410      response_to_xenobiotic_stimulus 231     56      40.01   0.00554
GO:0098761      cellular_response_to_interleukin-7      15      7       2.6     0.00559
GO:0045184      establishment_of_protein_localization   1276    246     221.01  0.00619
GO:0070059      intrinsic_apoptotic_signaling_pathway_in_response_to_endoplasmic_reticulum_stress       55      14      9.53    0.00626
GO:0030308      negative_regulation_of_cell_growth      117     29      20.27   0.00707
GO:0007179      transforming_growth_factor_beta_receptor_signaling_pathway      164     49      28.41   0.00723
GO:1900227      positive_regulation_of_NLRP3_inflammasome_complex_assembly      22      9       3.81    0.00787
GO:0030511      positive_regulation_of_transforming_growth_factor_beta_receptor_signaling_pathway       26      10      4.5     0.00857
GO:0021983      pituitary_gland_development     16      8       2.77    0.00953
GO:0071456      cellular_response_to_hypoxia    108     27      18.71   0.00965
GO:0001701      in_utero_embryonic_development  294     69      50.92   0.0097
GO:0044344      cellular_response_to_fibroblast_growth_factor_stimulus  103     26      17.84   0.00979
GO:0036302      atrioventricular_canal_development      10      5       1.73    0.01
```

### To the 3 GO `tsv` files add the list of gene names in the term and the tested genes

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
# GO_ID nb_sig_genes    sig_genes
# GO:0000002    7       ENSG00000005156,ENSG00000103423,ENSG00000114120,ENSG00000130766,ENSG00000141510,ENSG00000143799,ENSG00000215041
# 7731 (2 fields)
# 12371 (3 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0045944    positive_regulation_of_transcription_by_RNA_polymerase_II       854     192     147.92  9.3e-06
# 54 (6 fields)
cd $basedir/results/go.analysis/small
i=1
time for go in BP MF CC
do
awk -v fileRef1=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_sig_genes_per_term.tsv -f $basedir/scripts/go.analysis/small/add_contrib_to_GO_file.awk hs_go_enrichment_$go.tsv > hs_go_enrichment_$go\_contribtocomp_gnnames.tsv
c hs_go_enrichment_$go\_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0045944    positive_regulation_of_transcription_by_RNA_polymerase_II       854     192     147.92  9.3e-06 NFIX,IGF1,...,NME2,HOXA10,
# 54 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0000978    RNA_polymerase_II_cis-regulatory_region_sequence-specific_DNA_binding   668     165     115.42  5e-06   NFIX,WIZ,...,ZNF324B,HOXA10,
# 25 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0005654    nucleoplasm     3290    654     566.55  0.00011 FKBP4,CDC27,...,CWC25,AATF,
# 13 (7 fields)  *** real    0m0.758s *** ok nb rows and format
```



