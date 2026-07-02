GO term enrichment analysis on the expressed targets of the 20 top small genes of sPLS component 1 for the 44 females

Note that unlike for the top 2000 long genes of each comp, the GO analysis involves to first look for the expressed targets of the 20 best small of comp1

Meanwhile the number of long genes that are both in the set of 2000 top long genes and in the set of expressed targets of the 200 best small of comp1 is computed, and we also check whether this number is more than expected by chance

On the genotoul cluster and asking for an interactive node for 10 hours and with 8G of ram, and defining a basedir (to change according to where you cloned the repo and/or work)

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=/work/project/bridge/workspace/sdjebali/diogenes
```

# Getting expressed targets of the 20 best small of comp1


## Add to the 20 best small of comp 1, the list of targets from the db functional links and the list of expressed target genes

Be careful: using all functional links from the db and only when the id match exactly (turn - to . only)

```
# miRTarBase ID	miRNA	Species (miRNA)	Target Gene	Target Gene (Entrez ID)	Species (Target Gene)	Experiments	Support Type	References (PMID)
# MIRT002091	ath-miR398c-3p	Arabidopsis thaliana	CSD2	817365	Arabidopsis thaliana	Western blot	Functional MTI	18392778
# 477676 (10 fields)
# 1474 (11 fields)
# 3088 (12 fields)
# ...
# 60 (24 fields)
# 2 (45 fields)
cd $basedir/results/go.analysis/small/females
i=1
time awk -v fileRef=../../../../data/miRTarBase_MTI.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){split($0,a,"\t"); if(a[3]=="Homo sapiens"&&((a[8]=="Functional MTI (Weak)")||(a[8]=="Functional MTI"))){gsub(/-/,".",a[2]); seen[a[2],a[4]]++; if(seen[a[2],a[4]]==1){tarlist[a[2]]=(tarlist[a[2]])(a[4])(",")}}}} {print $0, nn(tarlist[$1])} function nn(x){return (x!="" ? x : "NA")}' ../../../mixomics/females/44females.blockspls.small.20best.comp$i.signcat.tsv > 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv
# HBII.52.11    0.472443013725201       neg     NA
# HBII.52.29    0.472443013725201       neg     NA
# 20 (4 fields) *** real    0m3.668s
```

How many small of each comp and each direction with a target list?

```
for i in 1; do  echo $i; awk '{print $3, ($4=="NA" ? "NA" : "ok")}' 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv | sort | uniq -c  ; done
# 1
#   8 neg NA
#   2 neg ok
#   7 pos NA
#   3 pos ok  *** 2 neg in db out of 10 and 3 pos in db out of 10
#                 a total of 5 out of 20 in db, which is very low
```

## Add the list of expressed target genes

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
cd $basedir/results/go.analysis/small/females
ouruniv=../../../../data/block.spls.quant.allgn.id.bt.name.tsv
i=1
time awk -v fileRef=$ouruniv 'BEGIN{OFS="\t"; while (getline < fileRef >0){ok[$3]=1}} {split($NF,a,","); k=1; s=""; while(a[k]!=""){if(ok[a[k]]==1){s=(s)(a[k])(",")} k++} if($NF=="NA"||s==""){print $0, "NA"}else{print $0, s}}' 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.tsv > 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv
# HBII.52.11    0.472443013725201       neg     NA      NA
# HBII.52.29    0.472443013725201       neg     NA      NA
# 20 (5 fields)
```

And put this in the excel file, in the mirtargets sheet

```
cd $basedir/results/go.analysis/small/females
for i in 1
do
    echo comp$i
    awk 'BEGIN{OFS="\t"} {print $1, $2, $3, $5}' 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv
done
```

## Make the list of expressed target genes not separating directions

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
cd $basedir/results/go.analysis/small/females
ouruniv=../../../../data/block.spls.quant.allgn.id.bt.name.tsv
i=1
awk '{if($5!="NA"){n=split($5,a,","); for(i=1; i<n; i++){if(a[i]!=""){print a[i]}}}}' 44females.blockspls.small.20best.comp$i.signcat.mirtarbasetargetlist.functional.ouruniv.tsv | sort | uniq > small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.txt
# AAK1
# AASDHPPT
# 623 (1 fields)  *** was 769 for males but here only 5/20 with targets (and for males it was 10)
```

# Intersecting 2000 best long and expressed targets of 20 best small of comp1

Later on, less important for now (just need to find the intersection and then apply the fisher test)

# GO analysis on the expressed targets of the 20 best small of comp1

## Make a `txt` file of ensids (needed by GO script) of the genes to test

Those are the target genes of the 20 small of comp1 that are also in our 11k expr long that are also in DB and this time together for the pos and the neg small genes (wrt comp1). They have already been computed above so here just need to translate into ensids.

```
# ENSG00000000003	protein_coding	TSPAN67
# 13682 (3 fields) 
# AAK1
# 623 (1 fields) 
cd $basedir/results/go.analysis/small/females
i=1
awk -v fileRef=../../../../data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(k=1; k<=nb[$1]; k++){print gnid[$1,k]}}' small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.txt > small.20best.comp$i.alluniqmirtarbasetargetgenes.functional.expressed.ensid.txt
# ENSG00000115977
# 623 (1 fields)  *** same nb as above, good 
```

## Make a `txt` file of the universe corresponding to the targets of all small expressed that are also expressed 

This was already done before (**to document more**) and is present in `$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt`:

```
# ENSG00000175899
# 10709 (1 fields)
```

### `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/small/females
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/small/females/go_enrichment_female.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment_female.sh
```

### `R` script in `scripts` directory

Since previous problems with ens115 try with ens114, which should not be too different for human:
```
cd $basedir/scripts/go.analysis/small/females
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.mirna.allgn.targets.expr.gnid.txt\",
    selection = \"$basedir/results/go.analysis/small/females/small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.ensid.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/small/females/hs_go_enrichment_female\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/small/females/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment_female.R
```

### Copy `quarto` file in `scripts` directory

```
cd $basedir/scripts/go.analysis/small/females
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

## Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/small/females
resdir=$basedir/results/go.analysis/small/females
chmod u+x run_go_enrichment_female.sh 
time ./run_go_enrichment_female.sh > $resdir/run_go_female.out 2> $resdir/run_go_female.err
# real    3m31.097s
```

## Split the results into 3 files, one for each GO tree, replacing spaces by underscores, with header and wo last column

```
cd $basedir/results/go.analysis/small/females
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_female_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_female_"a[n]".tsv"}' hs_go_enrichment_female_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0140238    presynaptic_endocytosis 64      8       3.81    1.2e-05
# 27 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0010856    adenylate_cyclase_activator_activity    4       3       0.24    0.00079
# 30 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0051233    spindle_midzone 32      7       1.87    0.00099
# 10 (6 fields)  *** 26, 29 and 9 terms, was 20, 10 and 4 for males so more here, in particular for MF and was 53, 14 and 17 for all 66 patients so less here except for MF again
```

## Look at the results of the GO script 

```
cd $basedir/results/go.analysis/small/females
cat hs_go_enrichment_female_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0140238      presynaptic_endocytosis 64      8       3.81    1.2e-05
GO:0051301      cell_division   469     44      27.88   0.00027
GO:0097720      calcineurin-mediated_signaling  40      8       2.38    0.00079
GO:1905913      negative_regulation_of_calcium_ion_export_across_plasma_membrane        4       3       0.24    8e-04
GO:0045663      positive_regulation_of_myoblast_differentiation 35      8       2.08    0.00084
GO:0097421      liver_regeneration      16      5       0.95    0.00184
GO:0060316      positive_regulation_of_ryanodine-sensitive_calcium-release_channel_activity     5       3       0.3     0.00191
GO:1901842      negative_regulation_of_high_voltage-gated_calcium_channel_activity      5       3       0.3     0.00191
GO:0005513      detection_of_calcium_ion        10      4       0.59    0.00195
GO:0050848      regulation_of_calcium-mediated_signaling        69      9       4.1     0.00289
GO:0045184      establishment_of_protein_localization   1276    80      75.86   0.00326
GO:0070884      regulation_of_calcineurin-NFAT_signaling_cascade        28      4       1.66    0.00352
GO:0021902      commitment_of_neuronal_cell_to_specific_neuron_type_in_forebrain        2       2       0.12    0.00353
GO:0035685      helper_T_cell_diapedesis        2       2       0.12    0.00353
GO:0002344      B_cell_affinity_maturation      2       2       0.12    0.00353
GO:1990959      eosinophil_homeostasis  2       2       0.12    0.00353
GO:0001880      Mullerian_duct_regression       2       2       0.12    0.00353
GO:0019230      proprioception  2       2       0.12    0.00353
GO:0007080      mitotic_metaphase_chromosome_alignment  47      8       2.79    0.00354
GO:0048015      phosphatidylinositol-mediated_signaling 20      5       1.19    0.00536
GO:0060315      negative_regulation_of_ryanodine-sensitive_calcium-release_channel_activity     7       3       0.42    0.00611
GO:0042985      negative_regulation_of_amyloid_precursor_protein_biosynthetic_process   7       3       0.42    0.00611
GO:0032786      positive_regulation_of_DNA-templated_transcription,_elongation  50      5       2.97    0.00613
GO:0000122      negative_regulation_of_transcription_by_RNA_polymerase_II       660     55      39.24   0.00631
GO:1905564      positive_regulation_of_vascular_endothelial_cell_proliferation  14      4       0.83    0.00767
GO:0032465      regulation_of_cytokinesis       67      11      3.98    0.00865
```

we see neural, mitosis, specific terms (incl calcineurin), calcium, blood, muscle, liver, immunity and seems quite different from all patients where we had face, energy, metabolism, lung, bone, vascular, mirna, 

## How many terms are common with the results found on all patients?

```
cd $basedir/results/go.analysis/small/females
cat hs_go_enrichment_female_BP.tsv ../all/hs_go_enrichment_BP_contribtocomp_gnnames.tsv | awk '$1!~/GO.ID/{print $2}' | sort | uniq -c | awk '$1==2{print $2}' 
# negative_regulation_of_transcription_by_RNA_polymerase_II *** only one in common but could also occur by chance ..
```

## To the 3 GO `tsv` files add the list of gene names in the term and the tested genes

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
# GO_ID nb_sig_genes    sig_genes
# GO:0000002    1       ENSG00000143799
# 11489 (2 fields)
# 8613 (3 fields) 
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0035019    somatic_stem_cell_population_maintenance        51      11      3.71    0.00099
# 21 (6 fields) *** not right files but just here for format
cd $basedir/results/go.analysis/small/females
i=1
time for go in BP MF CC
do
awk -v fileRef1=../../../../data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_female_sig_genes_per_term.tsv -f ../../../../scripts/go.analysis/small/add_contrib_to_GO_file.awk hs_go_enrichment_female_$go.tsv > hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
c hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0140238    presynaptic_endocytosis 64      8       3.81    1.2e-05 ACTB,AAK1,CANX,CALM2,CTBP1,CALM3,ARF6,CALM1,
# 27 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0010856    adenylate_cyclase_activator_activity    4       3       0.24    0.00079 CALM2,CALM3,CALM1,
# 30 (7 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.namelist
# GO:0051233    spindle_midzone 32      7       1.87    0.00099 AURKA,MAPRE1,ARL8B,RACGAP1,PLK1,LUZP1,RCC2,
# 10 (7 fields) *** real    0m0.758s *** ok nb rows and format
```

## Put these results, BP, MF and then CC, in the right sheet of the google `excel` file

The google excel is [here](https://docs.google.com/spreadsheets/d/1bLyEwADXnicL632leAmhWwh1cO6lCwMaXphO6Pzw3Tw/edit?gid=1067671547#gid=1067671547)

so use the below command to print on the screen and then copy paste there

```
cd $basedir/results/go.analysis/small/females
i=1
for go in BP MF CC
do 
echo $i $go
cat hs_go_enrichment_female_$go\_contribtocomp_gnnames.tsv
done
```


