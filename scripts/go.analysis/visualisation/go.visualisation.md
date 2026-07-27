# Visual representation of enriched GO terms as barplots 

More precisely we will visualise for each enriched GO term its enrichment, and this for the enriched GO terms obtained for:
- top 2000 long genes
- long genes that are target of top 20 small genes
- common long genes between the two

this when using all 66 patients

It is important to perform all those visual representations in a single `md` file because we need to always use the same color for the same broad function, across the 3 plots.

## Ask for the necesary computing resources, set working directory and make R available

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Make `tsv` from the `excel` files from Nathalie/Laurie

The `excel` file from Nathalie/Laurie contains in each sheet (long/small/common) the enriched GO terms and the associated broad functions, but cannot be used as such in `ggplot2`. 

The following actions need to be performed on it:

1. copy the file into another local file named `$basename\_ok.xlsx` on which to work, to be able to modify it using `openoffice
2. for each of the 3 sheets present in the file, do the following:
   a. remove all rows located before the header and all gene columns located at the end 
   b. add a `broad_category` column in the header as 1st column
   c. add an `Enrichment` column and compute it as significant over expected
   d. replace spaces by underscore in broad category and also rename to have something similar to before, for instance replace regulation of transcription & miRNA by transcription_regulation_and_miRNA, and homogeneize to always have a lower case letter to start a broad function
   e. for the `broad_category` column, split merged cells into individual cells and drag and drop the 1st to get the same value in all.

Then save each sheet in a different csv file, rename as `tsv` and put in the repo's `results` directory:

```
dir=$basedir/results/go.analysis
mv GO_BP_long.tsv.csv $dir/long/GO_BP_long.tsv
mv GO_BP_small.tsv.csv $dir/small/GO_BP_small.tsv
mv GO_BP_common.tsv.csv $dir/common/GO_BP_common.tsv
```

# Get the list of all broad functions for long/small/common analyses and associate them to colors

## List of all broad functions

```
# broad_category	GO.ID	Term	Annotated	Significant	Expected	pval	Enrichment
# mitochondria	GO:0042776	proton_motive_force-driven_mitochondrial_ATP_synthesis	58	25	8.98	1.60E-06	2.78396
# 30 (8 fields)
# broad_category	GO.ID	Term	Annotated	Significant	Expected	pval	Enrichment
# transcription_regulation_and_miRNA	GO:0045944	positive_regulation_of_transcription_by_RNA_polymerase_II	875	196	151.66	1.50E-051.29236
# 53 (8 fields)
# broad_category	GO.ID	Term	Annotated	Significant	Expected	pval	Enrichment
# cell_shape	GO:0044860	protein_localization_to_plasma_membrane_raft	4	2	0.12	0.00491	16.6667
# 32 (8 fields)
cd $basedir/results/go.analysis/visualisation 
cat ../long/GO_BP_long.tsv ../small/GO_BP_small.tsv ../common/GO_BP_common.tsv | awk '$1!="broad_category"{print $1}' | sort | uniq > broad_categories.allplots.txt
# apoptosis
# carbohydrate_metabolism
# 21 (1 fields)  *** 21 terms so need 21 colors, take from Set1/2/3, see below
```

## Associate each function to a different color with R

In an `R` console do the following:
```
library(RColorBrewer)
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
# make the palette
##################
pal = c(brewer.pal(9,"Set1"), brewer.pal(8,"Set2"), brewer.pal(4, "Set3"))
pal
#  [1] "#E41A1C" "#377EB8" "#4DAF4A" "#984EA3" "#FF7F00" "#FFFF33" "#A65628"
#  [8] "#F781BF" "#999999" "#66C2A5" "#FC8D62" "#8DA0CB" "#E78AC3" "#A6D854"
# [15] "#FFD92F" "#E5C494" "#B3B3B3" "#8DD3C7" "#FFFFB3" "#BEBADA" "#FB8072"
# shuffle the palette
pal2 = sample(pal)
pal2
#  [1] "#BEBADA" "#E5C494" "#FB8072" "#FF7F00" "#FC8D62" "#984EA3" "#E41A1C"
#  [8] "#A65628" "#A6D854" "#66C2A5" "#F781BF" "#999999" "#FFFFB3" "#E78AC3"
# [15] "#8DD3C7" "#FFFF33" "#B3B3B3" "#8DA0CB" "#377EB8" "#FFD92F" "#4DAF4A"
# read the 21 broad categories
###############################
df= read.delim(paste0(basedir,"/results/go.analysis/visualisation/broad_categories.allplots.txt"), header=FALSE)
dim(df)
# [1] 21  1
head(df)
#                                       V1
# 1                              apoptosis
# 2                              autophagy
# 3                      calcium_transport
# 4                             cell_cycle
# 5 cell_proliferation_and_differentiation
# 6                             cell_shape
# assign a color to each category using cbind to bind by columns
################################################################
df2=cbind(df$V1,pal2)
dim(df2)
# [1] 21  2
head(df2)
#                                               pal2     
# [1,] "apoptosis"                              "#BEBADA"
# [2,] "carbohydrate_metabolism"                "#E5C494"
# [3,] "cell_proliferation_and_differentiation" "#FB8072"
# [4,] "cell_shape"                             "#FF7F00"
# [5,] "cellular_response"                      "#FC8D62"
# [6,] "cytoskeleton_and_cell_shape"            "#984EA3"
# write the result in a tsv file
################################
write.table(df2,file=paste0(basedir,"/results/go.analysis/visualisation/broad_categories.3plots.color.tsv"), quote = FALSE, sep = "\t",row.names = FALSE, col.names=FALSE)
# apoptosis	#BEBADA
# carbohydrate_metabolism	#E5C494
# 21 (2 fields)
```

# For long genes, add the # of pos & neg contributors, and the proportion of pos contrib for the plot

Here we use two files:
- `$basedir/results/go.analysis/long/hs_go_enrichment_BP_pos_neg_contribtocomp_gnnames.tsv`
whic is like this
```
# GO.ID	Term	Annotated	Significant	Expected	pval	testedgn.withposcontrib.oncomp	testedgn.withnegcontrib.oncomp
# GO:0002181	cytoplasmic_translation	155	50	23.81	4.2e-08	YBX3,ZC3H15,AARS1,EIF3B,RPL28,DRG2,ETF1,SH3BGRL,SMYD5,RPS11,RPL32,ZNF385A,RPL29,RPL39,MCTS1,	RPS20,EIF4B,RPL31,RPLP0,EIF3D,EIF5,AKT2,RPL19,RPS13,RPS25,RPL27,RPS15A,RPS6,RPS2,RPL13A,RPL11,RPS8,RPS27A,RPL37,RPL10,RPL7A,ALKBH3,RPS21,RPS7,RPL38,RPL4,EIF3F,RPL35A,RPS23,RPL14,RPL23A,RPL10A,MTOR,RPS18,RPL36A,
# 34 (8 fields)  *** in this file the nb of pos and neg genes is indeed column 4 (Significant)
```
- `$basedir/results/go.analysis/long/GO_BP_long.tsv`
```
# broad_category	GO.ID	Term	Annotated	Significant	Expected	pval	Enrichment
# mitochondria	GO:0042776	proton_motive_force-driven_mitochondrial_ATP_synthesis	58	25	8.98	1.60E-06	2.78396
# 30 (8 fields)
```

To make the file for `ggplot2` like this:
```
cd $basedir/results/go.analysis/visualisation
complete=../long/hs_go_enrichment_BP_pos_neg_contribtocomp_gnnames.tsv
awk -v fileRef=$complete 'BEGIN{OFS="\t"; while (getline < fileRef >0){n1=split($7,a,","); n2=split($8,b,","); nbposgn[$1]=n1-1; nbneggn[$1]=n2-1}} NR==1{print $0, "nbposgn", "nbneggn"} NR>=2{print $0, nbposgn[$1], nbneggn[$1]}' ../long/GO_BP_long.tsv > GO_BP_long_forggplot2.tsv
```

which has produced a file formatted like this:
```
# broad_category	GO.ID	Term	Annotated	Significant	Expected	pval	Enrichment	nbposgn	nbneggn
# mitochondria	GO:0042776	proton_motive_force-driven_mitochondrial_ATP_synthesis	58	25	8.98	1.60E-06	2.78396	8	17
# 30 (10 fields)
```

# With Jean's R script, make barplots for each of the 3 analyses

In an `R` console:
```
library(dplyr)
library(ggplot2)
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"

#####################################################################################
# Read the association between broad categories and colors to be used for all plots #
#####################################################################################
col.df = read.table(paste0(basedir,"/results/go.analysis/visualisation/broad_categories.3plots.color.tsv"), as.is=TRUE, sep='\t', comment.char='')
head(col.df)
#                                       V1      V2
# 1                              apoptosis #BEBADA
# 2                carbohydrate_metabolism #E5C494
# 3 cell_proliferation_and_differentiation #FB8072
# 4                             cell_shape #FF7F00
# 5                      cellular_response #FC8D62
# 6            cytoskeleton_and_cell_shape #984EA3   
col.pal = col.df[,2]
names(col.pal) = col.df[,1]

##########################################################################################
# Long: here code a bit more complex than for small and common since we have pos and neg contributors and we need a different transparency for each of them #
##########################################################################################
# read the input file into a data frame
########################################
df = read.table(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_forggplot2.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#   broad_category      GO.ID
# 1   mitochondria GO:0042776
# 2   mitochondria GO:1902600
# 3   mitochondria GO:0006120
# 4   mitochondria GO:1990544
# 5  TOR_signaling GO:1903940
# 6      apoptosis GO:2000675
#                                                              Term Annotated
# 1          proton_motive_force-driven_mitochondrial_ATP_synthesis        58
# 2                                  proton_transmembrane_transport       142
# 3            mitochondrial_electron_transport,_NADH_to_ubiquinone        43
# 4                       mitochondrial_ATP_transmembrane_transport         5
# 5                          negative_regulation_of_TORC2_signaling         4
# 6 negative_regulation_of_type_B_pancreatic_cell_apoptotic_process         3
#   Significant Expected     pval Enrichment nbposgn nbneggn
# 1          25     8.98 1.60e-06    2.78396       8      17
# 2          36    21.98 2.90e-04    1.63785      13      23
# 3          15     6.66 1.06e-03    2.25225       6       9
# 4           4     0.77 2.51e-03    5.19481       1       3
# 5           4     0.62 5.70e-04    6.45161       2       2
# 6           3     0.46 3.70e-03    6.52174       2       1
dim(df)
[1] 29 10
# sort the categories using the maximum enrichment in that block (and then the mean for ties)
#############################################################################################
cat.ord = df %>% group_by(broad_category) %>%
  summarize(Fold.Enrichment.max=max(Enrichment),
            Fold.Enrichment.mean=mean(Enrichment)) %>%
  arrange(Fold.Enrichment.max, Fold.Enrichment.mean)
# prepare the data.frame for the plot
######################################
dft = df %>%
  mutate(Broad_category=factor(broad_category, levels=cat.ord$broad_category)) %>% # define Broad_category as a factor with the GO terms in this precise order
  arrange(broad_category, Enrichment) %>%
  mutate(GO.Term.label=paste0(Term, '   ', signif(pval, 2)),
         GO.Term.label=factor(GO.Term.label, levels=unique(GO.Term.label)))
# create two fake bars for the positive/negative genes
######################################################
dft.s = rbind(
  dft %>% mutate(Enrichment=Enrichment*nbposgn/(nbposgn+nbneggn), sign='positive'),
  dft %>% mutate(Enrichment=Enrichment*(1-nbposgn/(nbposgn+nbneggn)), sign='negative')
)
# make the graph
#################
gp = ggplot(dft.s, aes(x=GO.Term.label, y=Enrichment, fill=Broad_category, alpha=sign)) +
  geom_col(color='black') + theme_bw() + coord_flip() +
  scale_alpha_manual(name='Direction', values=c(.4,1)) +
  scale_fill_manual(name='Term category', values=col.pal) + 
  guides(fill=guide_legend(reverse=TRUE)) +  ## for the legend to match the Y-axis order
  ylab('Fold enrichment') + xlab('GO term (FDR)')
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=20), legend.text = element_text(size=20))
# here need to expand the dimensions and make font smaller to see something
w=20
h=10
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long.png"), h=h, w=w)
dev.off()

#######################################################
# Small: here much simpler since no pos and neg genes #
#######################################################
# read the input file into a data frame
#######################################
df = read.delim(paste0(basedir,"/results/go.analysis/small/GO_BP_small.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#                           broad_category      GO.ID
# 1     transcription_regulation_and_miRNA GO:0045944
# 2     transcription_regulation_and_miRNA GO:0000122
# 3     transcription_regulation_and_miRNA GO:1902895
# 4     transcription_regulation_and_miRNA GO:1990428
# 5     transcription_regulation_and_miRNA GO:0000398
# 6 cell_proliferation_and_differentiation GO:0030308
#                                                        Term Annotated
# 1 positive_regulation_of_transcription_by_RNA_polymerase_II       875
# 2 negative_regulation_of_transcription_by_RNA_polymerase_II       698
# 3                positive_regulation_of_miRNA_transcription        43
# 4                                           miRNA_transport         3
# 5                            mRNA_splicing,_via_spliceosome       215
# 6                        negative_regulation_of_cell_growth       121
#   Significant Expected     pval Enrichment
# 1         196   151.66 0.000015    1.29236
# 2         160   120.98 0.000110    1.32253
# 3          18     7.45 0.000140    2.41611
# 4           3     0.52 0.005200    5.76923
# 5          44    37.27 0.005390    1.18057
# 6          31    20.97 0.004770    1.47830
dim(df)
# [1] 52  8
# sort the categories using the maximum enrichment in that block (and then the mean for ties)
##############################################################################################
cat.ord = df %>% group_by(broad_category) %>%
  summarize(Enrichment.max=max(Enrichment),
            Enrichment.mean=mean(Enrichment)) %>%
  arrange(Enrichment.max, Enrichment.mean)
# prepare the a data.frame for the plot
#######################################
dft = df %>%
  mutate(Broad_category=factor(broad_category, levels=cat.ord$broad_category)) %>% # define Broad_category as a factor with the GO terms in this precise order
  arrange(Broad_category, Enrichment) %>%
  mutate(GO.Term.label=paste0(Term, '   ', signif(pval, 2)),
         GO.Term.label=factor(GO.Term.label, levels=unique(GO.Term.label)))
# make the plot using Jean's code
#################################
gp = ggplot(dft, aes(x=GO.Term.label, y=Enrichment, fill=Broad_category)) +
  geom_col(color='black') + theme_bw() + coord_flip() +
  scale_fill_manual(name='Term category', values=col.pal) + 
  guides(fill=guide_legend(reverse=TRUE)) +  ## for the legend to match the Y-axis order
  ylab('Fold enrichment') + xlab('GO term (FDR)')
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=20), legend.text = element_text(size=20))
gp
w=20
h=10
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=15), legend.text = element_text(size=15))
gp
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_small.png"), h=h, w=w)
dev.off()

###################################
# Common: same as for small above #
###################################
# read the input file into a data frame
#######################################
df = read.delim(paste0(basedir,"/results/go.analysis/common/GO_BP_common.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
  broad_category      GO.ID                                         Term
1     cell_shape GO:0044860 protein_localization_to_plasma_membrane_raft
2     cell_shape GO:0044091                          membrane_biogenesis
3     cell_shape GO:0001578                 microtubule_bundle_formation
4     cell_shape GO:0051225                             spindle_assembly
5     cell_shape GO:0090235    regulation_of_metaphase_plate_congression
6     cell_shape GO:0071539           protein_localization_to_centrosome
  Annotated Significant Expected    pval Enrichment
1         4           2     0.12 0.00491   16.66670
2        50           3     1.46 0.00492    2.05479
3        40           6     1.17 0.00283    5.12821
4       101          11     2.95 0.00695    3.72881
5        14           3     0.41 0.00708    7.31707
6        31           5     0.91 0.00943    5.49451
dim(df)
# [1] 31  8
# sort the categories using the maximum enrichment in that block (and then the mean for ties)
##############################################################################################
cat.ord = df %>% group_by(broad_category) %>%
  summarize(Enrichment.max=max(Enrichment),
            Enrichment.mean=mean(Enrichment)) %>%
  arrange(Enrichment.max, Enrichment.mean)
# prepare the a data.frame for the plot
#######################################
dft = df %>%
  mutate(Broad_category=factor(broad_category, levels=cat.ord$broad_category)) %>% # define Broad_category as a factor with the GO terms in this precise order
  arrange(Broad_category, Enrichment) %>%
  mutate(GO.Term.label=paste0(Term, '   ', signif(pval, 2)),
         GO.Term.label=factor(GO.Term.label, levels=unique(GO.Term.label)))
# make the plot using Jean's code
#################################
gp = ggplot(dft, aes(x=GO.Term.label, y=Enrichment, fill=Broad_category)) +
  geom_col(color='black') + theme_bw() + coord_flip() +
  scale_fill_manual(name='Term category', values=col.pal) + 
  guides(fill=guide_legend(reverse=TRUE)) +  ## for the legend to match the Y-axis order
  ylab('Fold enrichment') + xlab('GO term (FDR)')
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=20), legend.text = element_text(size=20))
gp
w=20
h=10
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=15), legend.text = element_text(size=15))
gp
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_common.png"), h=h, w=w)
dev.off()
```