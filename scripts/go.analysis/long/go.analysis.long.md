GO term enrichment analysis on the 2000 top long genes of sPLS component 1 for the 44 females

On the genotoul cluster and asking for an interactive node for 10 hours and with 8G of ram, and defining a basedir (to change according to where you cloned the repo and/or work)

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=/work/project/bridge/workspace/sdjebali/diogenes
```

# Make the two input files for the GO script (genes to test and universe, as ensids)

## The `txt` file of the 2000 genes to test for comp1 (as ens gene ids)

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)   **** 13550 gene names
# SPNS1 0.0717776982417986
# 2000 (2 fields) 
cd $basedir/results/go.analysis/long/females
awk -v fileRef=../../../../data/block.spls.quant.allgn.id.bt.name.tsv 'BEGIN{while (getline < fileRef >0){nb[$3]++; gnid[$3,nb[$3]]=$1}} {for(i=1; i<=nb[$1]; i++){print gnid[$1,i]}}' ../../../mixomics/females/44females.blockspls.long.2000best.comp1.tsv > 44females.blockspls.long.2000best.comp1.txt
# ENSG00000169682
# 1983 (1 fields)  *** less than 2000 since in the big matrix we converted the ensid into gene names and going back to ensid we could have some that are not expressed
```

## The `txt` file of the universe of expressed genes (as ens gene ids)

in fact already available at

```
$basedir/data/block.spls.quant.allgn.txt
# ENSG00000000003
# 13682 (1 fields)
```

# Write all the script files necessary for the run

## `Bash` script in `scripts` directory

```
cd $basedir/scripts/go.analysis/long/females
echo "
cd /work/project/fragencode/tools/multi/Renv
source /work/project/fragencode/tools/modules.genologin.load.2025-06-11.sh
script=$basedir/scripts/go.analysis/long/females/go_enrichment_female.R
Rscript \$script
" | awk 'BEGIN{print "\#\!\/bin\/bash"} {print}' > run_go_enrichment_female.sh
```


## `R` script in `scripts` directory

Since previous problems with ens115 try with ens114, which should not be too different for human:
```
cd $basedir/scripts/go.analysis/long/females
echo "
source(\".Rprofile\")
params <- list(
    ensembl_dataset = \"hsapiens_gene_ensembl\",
    ensembl_version = 114,
    algorithm = \"weight01\",
    statistic = \"fisher\",
    background = \"$basedir/data/block.spls.quant.allgn.txt\",
    selection = \"$basedir/results/go.analysis/long/females/44females.blockspls.long.2000best.comp1.txt\",
    hsa_orthology = FALSE,
    outprefix = \"$basedir/results/go.analysis/long/females/hs_go_enrichment_female\",
    pval_thr = 0.01  
    )
quarto::quarto_render(
    input = \"$basedir/scripts/go.analysis/long/females/functional_enrichment_analysis.qmd\",    
    execute_params = params,
)
" > go_enrichment_female.R
```

## Copy `quarto` script in `scripts`directory

```
cd $basedir/scripts/go.analysis/long/females
cp /work/project/fragencode/tools/multi/go_enrichment/functional_enrichment_analysis.qmd .
```

# Launch the GO script and check everything went fine

```
cd $basedir/scripts/go.analysis/long/females
resdir=$basedir/results/go.analysis/small/females
chmod u+x run_go_enrichment_female.sh 
time ./run_go_enrichment_female.sh > $resdir/run_go_female.out 2> $resdir/run_go_female.err
# real    6m7.993s
```

# Split the results into 3 files, one for each GO tree, replacing spaces by underscores, with header and wo last column

```
cd $basedir/results/go.analysis/long/females
awk -v i=1 'BEGIN{OFS="\t"; go[1]="BP"; go[2]="MF"; go[3]="CC"} NR==1{n=split($0,a,"\t"); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} for(j=1; j<=3; j++){print (st)(a[k]) > "hs_go_enrichment_female_"go[j]".tsv"}} NR>=2{n=split($0,a,"\t"); gsub(/\ /,"_",a[2]); st=a[1]"\t"; for(k=2; k<(n-1); k++){st=(st)(a[k])("\t")} print (st)(a[k]) > "hs_go_enrichment_female_"a[n]".tsv"}' hs_go_enrichment_female_sig_terms.tsv
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0002181    cytoplasmic_translation 155     51      24.44   1.3e-06
# 29 (6 fields)  *** same number as for all patients and seems much more similar to res with all patients than male file
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0045296    cadherin_binding        280     84      44.3    4.2e-09
# 19 (6 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0070062    extracellular_exosome   1581    343     249.25  1.4e-11
# 26 (6 fields)
```


# Look at the results of the GO script 

```
cd $basedir/results/go.analysis/long/females
cat hs_go_enrichment_female_BP.tsv
GO.ID   Term    Annotated       Significant     Expected        pval
GO:0002181      cytoplasmic_translation 155     51      24.44   1.3e-06
GO:0042776      proton_motive_force-driven_mitochondrial_ATP_synthesis  58      26      9.15    2.3e-06
GO:1902600      proton_transmembrane_transport  144     47      22.71   6e-06
GO:0071816      tail-anchored_membrane_protein_insertion_into_ER_membrane       17      9       2.68    0.00043
GO:0061753      substrate_localization_to_autophagosome 4       4       0.63    0.00062
GO:0010761      fibroblast_migration    51      16      8.04    0.00146
GO:0061709      reticulophagy   19      9       3       0.00147
GO:0072673      lamellipodium_morphogenesis     17      8       2.68    0.00153
GO:0006611      protein_export_from_nucleus     58      16      9.15    0.00216
GO:0007042      lysosomal_lumen_acidification   24      10      3.78    0.00216
GO:0070370      cellular_heat_acclimation       5       4       0.79    0.0027
GO:0051290      protein_heterotetramerization   14      7       2.21    0.00295
GO:1903241      U2-type_prespliceosome_assembly 25      10      3.94    0.0031
GO:0045050      protein_insertion_into_ER_membrane_by_stop-transfer_membrane-anchor_sequence    11      6       1.73    0.00344
GO:0019068      virion_assembly 30      11      4.73    0.00355
GO:0021680      cerebellar_Purkinje_cell_layer_development      21      6       3.31    0.00358
GO:1900126      negative_regulation_of_hyaluronan_biosynthetic_process  3       3       0.47    0.00392
GO:1905673      positive_regulation_of_lysosome_organization    3       3       0.47    0.00392
GO:0044381      glucose_import_in_response_to_insulin_stimulus  6       4       0.95    0.00707
GO:1900426      positive_regulation_of_defense_response_to_bacterium    6       4       0.95    0.00707
GO:0097494      regulation_of_vesicle_size      17      5       2.68    0.00708
GO:0030182      neuron_differentiation  956     157     150.76  0.00714
GO:0050821      protein_stabilization   205     46      32.33   0.00715
GO:0006096      glycolytic_process      82      21      12.93   0.00728
GO:0061077      chaperone-mediated_protein_folding      69      24      10.88   0.00771
GO:0090148      membrane_fission        43      14      6.78    0.00822
GO:0035332      positive_regulation_of_hippo_signaling  13      6       2.05    0.00962
GO:0000045      autophagosome_assembly  105     33      16.56   0.0098
```

same nb as with all patients and seems very similar, see below, but in fact only 5 in common and then we have fibroblast, dvt, very specific terms, splicing, immunity, insulin, neuron, glycolisis ...


# How many terms are common with the results found on all patients?

```
# GO.ID	Term	Annotated	Significant	Expected	pval	testedgn.withposcontrib.oncomp	testedgn.withnegcontrib.oncomp
# GO:0002181	cytoplasmic_translation	191	57	29.56	1.2e-07	YBX3,ZC3H15,GSK3B,EIF3B,RPL28,RPS6KB1,DRG2,RRAGC,ETF1,SH3BGRL,SMYD5,RPS11,RPL32,ZNF385A,RPL29,GPR155,PLXNB2,RPL39,AKT1S1,MCTS1,	RPS20,EIF4B,RPL31,RPLP0,EIF3D,EIF5,AKT2,RPL19,RPS13,RPS25,RPL27,RPS15A,RPS6,RPS2,RPL13A,RPL11,RPS8,RPS27A,RPL37,RPL10,RPL7A,RRAGA,RPL36AL,ALKBH3,RPS21,RPS7,RPL38,RPL4,EIF3F,RPL35A,RPS23,RPL14,RPL23A,RPL10A,MTOR,RPS18,RPL36A,
# 30 (8 fields)
cd $basedir/results/go.analysis/long/females
cat hs_go_enrichment_female_BP.tsv ../all/hs_go_enrichment_BP_pos_neg_contribtocomp_gnnames.tsv | awk '$1!~/GO.ID/{print $2}' | sort | uniq -c | awk '$1==2{print $2}' 
cytoplasmic_translation
glucose_import_in_response_to_insulin_stimulus
proton_motive_force-driven_mitochondrial_ATP_synthesis
proton_transmembrane_transport
tail-anchored_membrane_protein_insertion_into_ER_membrane
```

in fact only 5 terms common with before, but also the 3 top terms of before which are cytoplasmic_translation, proton_motive_force-driven_mitochondrial_ATP_synthesis and proton_transmembrane_transport  but otherwise two others that are about glucose and a ER membrane and otherwise completely different

# To the 3 GO tsv files add the list of gene names 

Note that we want the gene names that are in the term AND in our 2k genes and to ahev them separated into 2 columns, the ones with a positive contribribution to the component and the ones with a negative contribution to the component

Note: changed wrt analysis on all patients since here mixomics analysis done on gene names and not on gene ids so read the gene correspondance file 1st

```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)
# GO_ID nb_sig_genes    sig_genes
# GO:0000002    2       ENSG00000143799,ENSG00000177302
# 9143 (2 fields)
# 11506 (3 fields)
# KANSL1        0.065194335615819
# TIMP3 0.06072478950903
# 2000 (2 fields)
# KANSL1        0.065194335615819
# TIMP3 0.06072478950903
# 2000 (2 fields)
# GO.ID Term    Annotated       Significant     Expected        pval
# GO:0006338    chromatin_remodeling    784     187     119.36  6.4e-07
# 56 (6 fields)
cd $basedir/results/go.analysis/long/females
i=1
time for go in BP MF CC
do
awk -v fileRef1=../../../../data/block.spls.quant.allgn.id.bt.name.tsv -v fileRef2=hs_go_enrichment_female_sig_genes_per_term.tsv -v fileRef3=../../../mixomics/females/44females.blockspls.long.allgn.comp1.signed.tsv -f ../../../../scripts/go.analysis/long/add_pos_neg_contrib_to_GO_file.awk hs_go_enrichment_female_$go.tsv > hs_go_enrichment_female_$go\_pos_neg_contribtocomp_gnnames.tsv
c hs_go_enrichment_female_$go\_pos_neg_contribtocomp_gnnames.tsv
done
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0002181    cytoplasmic_translation 155     51      24.44   1.3e-06 ZC3H15,PKM,AARS1,EIF3B,RPL28,DRG2,EIF3G,SH3BGRL,SMYD5,RPL35,RPS11,RPS3,RPL8,ZNF385A,RPL29,RPL27A,RPS9,RPL39,RPL41,      RPS20,RPL31,RPL6,EIF5,EIF3E,EIF4H,RPL19,RPS13,RPS25,RPS15A,PARP16,RPL13A,RPL11,RPS8,RPS27A,RPL37,RPL10,RPL7A,HNRNPU,EIF4A2,RPL22L1,METTL3,ALKBH3,RPS21,RPS7,PAIP1,EIF3K,RPL35A,RPL37A,RPL10A,MTOR,RPS18,
# 29 (8 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0045296    cadherin_binding        280     84      44.3    4.2e-09 CAPG,CNN2,NHERF2,ZC3H15,PKM,MARK2,SNX5,FXYD5,RANGAP1,AHSA1,NOP56,EMD,PFN1,EHD1,PPL,CDC42EP1,ARFIP2,P2RX4,TLN1,TMOD3,SH3GL1,ALDOA,TWF1,WASF2,TAGLN2,ABCF3,RPL29,S100A11,DCHS1,GOLGA2,BSG,KLC2,PLEC,EXOC3,PKP3,PTPN1,FLNA,SRC,SPTAN1,CLIC1,PPME1,TWF2,     LASP1,SNX1,CTNNA1,HSPA5,LIMA1,PICALM,PSEN1,CHMP5,RPL6,SH3GLB1,PACSIN2,EIF5,MAPRE1,VAPA,STK24,EIF3E,EIF4H,YWHAE,HSPA8,EIF4G2,ACVR1,PARK7,PCMT1,SEPTIN7,VAPB,MACF1,RAN,LDHA,CEMIP2,ABI1,RAB1A,RPL7A,BAG3,CCT8,YWHAZ,SEPTIN2,PDXDC1,IST1,ANXA2,HSPA1A,SNX2,PI4KA,
# 19 (8 fields)
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0070062    extracellular_exosome   1581    343     249.25  1.4e-11 ITGA3,PKD1,...,TWF2,PSMB3,  LAMP2,GGCT,...,PI4KA,PDCD6,
# 26 (8 fields) *** real    0m1.878s
```

# Put these results, BP, MF and then CC, in the right sheet of the google excel

The google excel is [here](https://docs.google.com/spreadsheets/d/1bLyEwADXnicL632leAmhWwh1cO6lCwMaXphO6Pzw3Tw/edit?gid=1067671547#gid=1067671547)

so use this command to print on the screen and then copy paste there

```
cd $basedir/results/go.analysis/long/females
i=1
for go in BP MF CC
do 
echo $i $go
cat hs_go_enrichment_female_$go\_pos_neg_contribtocomp_gnnames.tsv
done
```



