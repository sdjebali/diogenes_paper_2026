# Visual representation of enriched GO terms as barplots 

More precisely we will visualise for each enriched GO term its enrichment, and this for the enriched GO terms obtained for
- top 2000 long genes
- targets of top 20 small genes
- common long genes between the two

this when using all 66 patients

It is important to perform all those visual representations in a single `md` file because we need to always use the same color for the same broad function, across the 3 plots

## Ask for the necesary computing resources, set working directory and ask for R

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Get `tsv` files for plotting from the `excel` file from Nathalie/Laurie

The `excel` file from Nathalie/Laurie contains in each sheet (long/small/common) the enriched GO terms and the broad function, but cannot be used as such in `ggplot2`. 

The following actions need to be performed on it:

1. copy the file into another file named `$basename\_ok.xlsx` on which to work, locally to be able to use openoffice
2. for each of the 4 sheets present in the file, do the following:
   a. remove all rows before header and all gene columns    
   b. add `Broad_category` in the header (1st column)
   c. add an `Enrichment` column as significant over expected
   d. replace spaces by underscore in broad category and also rename to have something similar to before, for instance replace regulation of transcription & miRNA by transcription_regulation_and_miRNA, and homogeneize to always have a lower case letter to start a broad function
   e. for the `Broad_category` column, split merged cells into individual cells and drag and drop the 1st to get the same value in all

Then save each sheet in a different csv file and then rename as `tsv` and put in the repo's `results` directory:

```
dir=$basedir/results/go.analysis/visualisation
mv GO_BP_long.tsv.csv $dir/GO_BP_long.tsv
mv GO_BP_small.tsv.csv $dir/GO_BP_small.tsv
mv GO_BP_common.tsv.csv $dir/GO_BP_common.tsv
```

# Get the list of all broad functions for long/small/common `tsv` and associate them to colors

## List of all broad functions

```
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment
# cell_cycle	GO:1902459	positive_regulation_of_stem_cell_population_maintenance	14	6.7	0.00436	2.08955223880597
# 56 (7 fields)
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment
# cell_shape	GO:0072673	lamellipodium_morphogenesis	8	2.68	0.00153	2.98507462686567
# 29 (7 fields)
# Broad_category        Term    pval    Enrichment      propposgn
# mitochondria  proton_motive_force-driven_mitochondrial_ATP_synthesis  1.60E-06        2.78396 0.32
# 30 (5 fields)
# Broad_category        GO.ID   Term    Significant     Expected        pval    Enrichment
# radiation_response    GO:0006974      DNA_damage_response     64      52.56   1.09E-03        1.21765601217656
# 21 (7 fields)
# Broad_category       GO.ID   Term    Significant     Expected        pval    Enrichment
# cell_shape    GO:0051301      cell_division   44      27.88   2.70E-04        1.57819225251076
# 27 (7 fields)
# Broad_category        Term    pval    Enrichment
# transcription_regulation_and_miRNA    positive_regulation_of_transcription_by_RNA_polymerase_II       1.50E-05        1.29236
# 53 (4 fields)
cd $basedir/results/go.analysis/visualisation 
cat GO_BP_long.tsv GO_BP_small.tsv GO_BP_common.tsv | awk '$1!="Broad_category"{print $1}' | sort | uniq > broad_categories.allplots.txt
# apoptosis
# autophagy
# 30 (1 fields)  *** 21 before and 21 wo all but 30 altogether (and without common), quite a lot
```

## Associate each function to a different color with R

In an `R` console do the following:
```
library(RColorBrewer)
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
# make the palette
##################
pal = c(brewer.pal(9,"Set1"), brewer.pal(8,"Set2"), brewer.pal(12, "Set3"))
pal
#  [1] "#E41A1C" "#377EB8" "#4DAF4A" "#984EA3" "#FF7F00" "#FFFF33" "#A65628"
#  [8] "#F781BF" "#999999" "#66C2A5" "#FC8D62" "#8DA0CB" "#E78AC3" "#A6D854"
# [15] "#FFD92F" "#E5C494" "#B3B3B3" "#8DD3C7" "#FFFFB3" "#BEBADA" "#FB8072"
# write it in a file just in case
#################################
write.table(pal, file=paste0(basedir,"/results/go.analysis/visualisation/21colors.txt"), quote = FALSE, sep = "\t",row.names = FALSE, col.names=FALSE)
# #E41A1C
# #377EB8
# 21 (1 fields)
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
df2=cbind(df$V1,pal)
dim(df2)
# [1] 21  2
head(df2)
#                                               pal      
# [1,] "apoptosis"                              "#E41A1C"
# [2,] "autophagy"                              "#377EB8"
# [3,] "calcium_transport"                      "#4DAF4A"
# [4,] "cell_cycle"                             "#984EA3"
# [5,] "cell_proliferation_and_differentiation" "#FF7F00"
# [6,] "cell_shape"                             "#FFFF33"
# write the result in a tsv file
################################
write.table(df2,file=paste0(basedir,"/results/go.analysis/visualisation/broad_categories.allplots.color.tsv"), quote = FALSE, sep = "\t",row.names = FALSE, col.names=FALSE)
# apoptosis	#E41A1C
# autophagy	#377EB8
# 21 (2 fields)
```

# For long genes, add the # of pos & neg contributors, and the proportion of pos contrib

```
# GO.ID Term    Annotated       Significant     Expected        pval    testedgn.withposcontrib.oncomp  testedgn.withnegcontrib.oncomp
# GO:0006338    chromatin_remodeling    784     187     119.36  6.4e-07 CREBBP,KMT2E,...,KCNQ1OT1,KMT2B,     HPF1,HDAC4,...,H2BC15,DUSP14,
# 56 (8 fields)
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment
# cell_cycle	GO:1902459	positive_regulation_of_stem_cell_population_maintenance	14	6.7	0.00436	2.08955223880597
# 56 (7 fields)
cd $basedir/results/go.analysis/visualisation 
awk -v fileRef=../long/hs_go_enrichment_BP_pos_neg_contribtocomp_gnnames.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){n1=split($7,a,","); n2=split($8,b,","); nbpos[$1]=n1-1; nbneg[$1]=n2-1}} NR==1{print $0, "nbposgn", "nbneggn", "propposgn"} NR>=2{print $0, nbpos[$2], nbneg[$2], nbpos[$2]/(nbpos[$2]+nbneg[$2])}' GO_BP_long.tsv > GO_BP_long_nbgn_pos_neg_proppos.tsv
c GO_BP_long_nbgn_pos_neg_proppos.tsv
done
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment	nbposgn	nbneggn	propposgn
# cell_cycle	GO:1902459	positive_regulation_of_stem_cell_population_maintenance	14	6.7	0.00436	2.08955223880597	13	1	0.928571
# 56 (10 fields)
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment	nbposgn	nbneggn	propposgn
# cell_shape	GO:0072673	lamellipodium_morphogenesis	8	2.68	0.00153	2.98507462686567	4	4	0.5
# 29 (10 fields)
```

# With Jean's R script make barplots for each `tsv` file

In an `R` console:
```
library(dplyr)
library(ggplot2)
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"

#####################################################################################
# Read the association between broad categories and colors to be used for all plots #
#####################################################################################
col.df = read.table(paste0(basedir,"/results/go.analysis/visualisation/broad_categories.allplots.color.tsv"), as.is=TRUE, sep='\t', comment.char='')
head(col.df)
#                                       V1      V2
# 1                              apoptosis #E41A1C
# 2                              autophagy #377EB8
# 3                      calcium_transport #4DAF4A
# 4                             cell_cycle #984EA3
# 5 cell_proliferation_and_differentiation #FF7F00
# 6                             cell_shape #FFFF33#    
col.pal = col.df[,2]
names(col.pal) = col.df[,1]

##########################################################################################
# Long: here code a bit more complex than for small and common since pos and neg contrib #
##########################################################################################
# read the input file into a data frame
########################################
df = read.table(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_nbgn_pos_neg_proppos.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
dim(df)
# sort the categories using the maximum enrichment in that block (and then the mean for ties)
#############################################################################################
cat.ord = df %>% group_by(Broad_category) %>%
  summarize(Fold.Enrichment.max=max(Enrichment),
            Fold.Enrichment.mean=mean(Enrichment)) %>%
  arrange(Fold.Enrichment.max, Fold.Enrichment.mean)
# prepare the a data.frame for the plot
#######################################
dft = df %>%
  mutate(Broad_category=factor(Broad_category, levels=cat.ord$Broad_category)) %>% # define Broad_category as a factor with the GO terms in this precise order
  arrange(Broad_category, Enrichment) %>%
  mutate(GO.Term.label=paste0(Term, '   ', signif(pval, 2)),
         GO.Term.label=factor(GO.Term.label, levels=unique(GO.Term.label)))
# create two fake bars for the positive/negative genes
######################################################
dft.s = rbind(
  dft %>% mutate(Enrichment=Enrichment*propposgn, sign='positive'),
  dft %>% mutate(Enrichment=Enrichment*(1-propposgn), sign='negative')
)
# make the graph
#################
gp = ggplot(dft.s, aes(x=GO.Term.label, y=Enrichment, fill=Broad_category, alpha=sign)) +
  geom_col(color='black') + theme_bw() + coord_flip() +
  scale_alpha_manual(name='Direction', values=c(.4,1)) +
  scale_fill_manual(name='Term category', values=col.pal) + 
  guides(fill=guide_legend(reverse=TRUE)) +  ## for the legend to match the Y-axis order
  ylab('Fold enrichment') + xlab('GO term (FDR)')
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=15), legend.text = element_text(size=15))
gp
# here need to expand the dimensions and make font smaller otherwise we dont see anything
w=30
h=20
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_nbgn_pos_neg_proppos.png"), h=h, w=w)
dev.off()

#####################################################################
# Small: here no need to create two fake bars for pos and neg genes #
#####################################################################
# read the input file into a data frame
#######################################
df = read.delim(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
dim(df)
# sort the categories using the maximum enrichment in that block (and then the mean for ties)
##############################################################################################
cat.ord = df %>% group_by(Broad_category) %>%
  summarize(Enrichment.max=max(Enrichment),
            Enrichment.mean=mean(Enrichment)) %>%
  arrange(Enrichment.max, Enrichment.mean)
# prepare the a data.frame for the plot
#######################################
dft = df %>%
  mutate(Broad_category=factor(Broad_category, levels=cat.ord$Broad_category)) %>% # define Broad_category as a factor with the GO terms in this precise order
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
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=15), legend.text = element_text(size=15))
gp
# need to expand plot dimensions and lower font like for long male plot
w=30
h=20
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_small.png"), h=h, w=w)
dev.off()

# need to add viz for common
```