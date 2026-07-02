Visual representation as barplots of enrichment, of the enriched GO terms obtained for:
- top long genes
- targets of top small genes
- common genes between the two

this when using as patients:
- only 22 males
- only 44 females
- all 66 patients

It is important to perform all those visual representation in a single readme because we need to always use the same color for a broad function.

On the genotoul cluster and asking for an interactive node for 10 hours and with 8G of ram, and defining a basedir (to change according to where you cloned the repo and/or work)

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=/work/project/bridge/workspace/sdjebali/diogenes
```

# Get `tsv` files for plotting from the `excel` file from Nathalie/Laurie

The `excel` file from Nathalie/Laurie contains in each sheet (long/small/common x male/female/all) the enriched GO terms and the broad function, but cannot be used as such in `ggplot2`. 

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
mv GO_BP_long_male.tsv.csv $dir/GO_BP_long_male.tsv
mv GO_BP_long_female.tsv.csv $dir/GO_BP_long_female.tsv
mv GO_BP_small_male.tsv.csv $dir/GO_BP_small_male.tsv
mv GO_BP_small_female.tsv.csv $dir/GO_BP_small_female.tsv
```

# Get the list of all broad functions for long/small/common x male/female/all `tsv` and associate them to colors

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
cat GO_BP_long_male.tsv GO_BP_long_female.tsv GO_BP_long_all_proppos.tsv GO_BP_small_male.tsv GO_BP_small_female.tsv GO_BP_small_all.tsv | awk '$1!="Broad_category"{print $1}' | sort | uniq > broad_categories.allplots.txt
# apoptosis
# autophagy
# 30 (1 fields)  *** 21 before and 21 wo all but 30 altogether (and without common), quite a lot
```

## Associate each function to a different color with R

!!! not repeated with long and small for all 66 patients since we have 30 different broad categories and therefore 66 different colors and it will be difficult to see anything, maybe need to collapse things !!!

```
cd ~/fragencode/tools/multi/Renv
module load statistics/R/4.3.1
R
library(RColorBrewer)
basedir="/work/project/bridge/workspace/sdjebali/diogenes"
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
for sex in male female
do
awk -v fileRef=../long/$sex\s/hs_go_enrichment_$sex\_BP_pos_neg_contribtocomp_gnnames.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){n1=split($7,a,","); n2=split($8,b,","); nbpos[$1]=n1-1; nbneg[$1]=n2-1}} NR==1{print $0, "nbposgn", "nbneggn", "propposgn"} NR>=2{print $0, nbpos[$2], nbneg[$2], nbpos[$2]/(nbpos[$2]+nbneg[$2])}' GO_BP_long_$sex.tsv > GO_BP_long_$sex\_nbgn_pos_neg_proppos.tsv
c GO_BP_long_$sex\_nbgn_pos_neg_proppos.tsv
done
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment	nbposgn	nbneggn	propposgn
# cell_cycle	GO:1902459	positive_regulation_of_stem_cell_population_maintenance	14	6.7	0.00436	2.08955223880597	13	1	0.928571
# 56 (10 fields)
# Broad_category	GO.ID	Term	Significant	Expected	pval	Enrichment	nbposgn	nbneggn	propposgn
# cell_shape	GO:0072673	lamellipodium_morphogenesis	8	2.68	0.00153	2.98507462686567	4	4	0.5
# 29 (10 fields)
```

# With Jean's R script make barplots for each `tsv` file

```
cd ~/fragencode/tools/multi/Renv
module load statistics/R/4.3.1
R
library(dplyr)
library(ggplot2)
basedir="/work/project/bridge/workspace/sdjebali/diogenes"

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
# Males
#######
# read the input file into a data frame
########################################
df = read.table(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_male_nbgn_pos_neg_proppos.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#   Broad_category      GO.ID
# 1     cell_cycle GO:1902459
# 2     cell_cycle GO:0070316
# 3     cell_cycle GO:0000070
# 4     cell_cycle GO:0030071
# 5     cell_cycle GO:0006275
# 6     cell_cycle GO:0034728
#                                                      Term Significant Expected
# 1 positive_regulation_of_stem_cell_population_maintenance          14     6.70
# 2                       regulation_of_G0_to_G1_transition          11     4.72
# 3                    mitotic_sister_chromatid_segregation          36    24.21
# 4     regulation_of_mitotic_metaphase/anaphase_transition          19    11.57
# 5                           regulation_of_DNA_replication          25    16.14
# 6                                 nucleosome_organization          23    11.57
#      pval Enrichment nbposgn nbneggn propposgn
# 1 0.00436   2.089552      13       1  0.928571
# 2 0.00458   2.330508      11       0  1.000000
# 3 0.00790   1.486989      30       6  0.833333
# 4 0.00810   1.642178      17       2  0.894737
# 5 0.00741   1.548947      22       3  0.880000
# 6 0.00610   1.987900      21       2  0.913043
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
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_male_nbgn_pos_neg_proppos.png"), h=h, w=w)
dev.off()

# Females
#########
# read the input file into a data frame
########################################
df = read.table(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_female_nbgn_pos_neg_proppos.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#   Broad_category      GO.ID
# 1     cell_shape GO:0072673
# 2     cell_shape GO:0071816
# 3     cell_shape GO:0006611
# 4     cell_shape GO:0045050
# 5     cell_shape GO:0097494
# 6     cell_shape GO:0090148
#                                                                           Term
# 1                                                  lamellipodium_morphogenesis
# 2                    tail-anchored_membrane_protein_insertion_into_ER_membrane
# 3                                                  protein_export_from_nucleus
# 4 protein_insertion_into_ER_membrane_by_stop-transfer_membrane-anchor_sequence
# 5                                                   regulation_of_vesicle_size
# 6                                                             membrane_fission
#   Significant Expected    pval Enrichment nbposgn nbneggn propposgn
# 1           8     2.68 0.00153   2.985075       4       4  0.500000
# 2           9     2.68 0.00043   3.358209       4       5  0.444444
# 3          16     9.15 0.00216   1.748634       9       7  0.562500
# 4           6     1.73 0.00344   3.468208       1       5  0.166667
# 5           5     2.68 0.00708   1.865672       3       2  0.600000
# 6          14     6.78 0.00822   2.064897      10       4  0.714286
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
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=20), legend.text = element_text(size=20))
gp
w=20
h=10
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_female_nbgn_pos_neg_proppos.png"), h=h, w=w)
dev.off()

#####################################################################
# Small: here no need to create two fake bars for pos and neg genes #
#####################################################################
# Males
#######
# read the input file into a data frame
#######################################
df = read.delim(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_male.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#   Broad_category      GO.ID
# 1     cell_cycle GO:1902459
# 2     cell_cycle GO:0070316
# 3     cell_cycle GO:0000070
# 4     cell_cycle GO:0030071
# 5     cell_cycle GO:0006275
# 6     cell_cycle GO:0034728
#                                                      Term Significant Expected
# 1 positive_regulation_of_stem_cell_population_maintenance          14     6.70
# 2                       regulation_of_G0_to_G1_transition          11     4.72
# 3                    mitotic_sister_chromatid_segregation          36    24.21
# 4     regulation_of_mitotic_metaphase/anaphase_transition          19    11.57
# 5                           regulation_of_DNA_replication          25    16.14
# 6                                 nucleosome_organization          23    11.57
#      pval Enrichment
# 1 0.00436   2.089552
# 2 0.00458   2.330508
# 3 0.00790   1.486989
# 4 0.00810   1.642178
# 5 0.00741   1.548947
# 6 0.00610   1.987900
dim(df)
# [1] 55  7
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
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_small_male.png"), h=h, w=w)
dev.off()

# Females
#########
# read the input file into a data frame
#######################################
df = read.delim(paste0(basedir,"/results/go.analysis/visualisation/GO_BP_long_female.tsv"), as.is=TRUE, header=TRUE, sep='\t')
head(df)
#   Broad_category      GO.ID
# 1     cell_shape GO:0072673
# 2     cell_shape GO:0071816
# 3     cell_shape GO:0006611
# 4     cell_shape GO:0045050
# 5     cell_shape GO:0097494
# 6     cell_shape GO:0090148
#                                                                           Term
# 1                                                  lamellipodium_morphogenesis
# 2                    tail-anchored_membrane_protein_insertion_into_ER_membrane
# 3                                                  protein_export_from_nucleus
# 4 protein_insertion_into_ER_membrane_by_stop-transfer_membrane-anchor_sequence
# 5                                                   regulation_of_vesicle_size
# 6                                                             membrane_fission
#   Significant Expected    pval Enrichment
# 1           8     2.68 0.00153   2.985075
# 2           9     2.68 0.00043   3.358209
# 3          16     9.15 0.00216   1.748634
# 4           6     1.73 0.00344   3.468208
# 5           5     2.68 0.00708   1.865672
# 6          14     6.78 0.00822   2.064897
dim(df)
# [1] 28  7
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
gp = gp + theme(strip.text.x = element_text(size = 15), axis.text=element_text(size=15), axis.title=element_text(size=20), legend.text = element_text(size=20))
gp
w=20
h=10
ggsave(filename=paste0(basedir,"/results/go.analysis/visualisation/GO_BP_small_female.png"), h=h, w=w)
dev.off()

# and finally do the same with common when it works
```