# mixomics analyses

This is to apply mixomics block.(s)PLS on the 66 patients of the diogenes cohort that have long and small gene expression, as well as clinical data at CID2 and CID3 (see main readme for additional explanations)

## Ask for the necesary computing resources, set working directory and ask for R

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Perform mixomics analyses

First of all gunzip the big input file:
```
cd $basedir/results/gathering
gunzip 66patients.baseclin.quantseqgnname.mirnasimpleid.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv.gz
```

Then in an `R` console (with `R` version 4.3.1), do the following:
```
# Set the working dir (where you cloned this repo for instance) and load the necesary libraries 
#################################################### 
########################
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
library(mixOmics)
library(greekLetters)
library(igraph)


# Read the input file and check everything is fine
##################################################
df=read.table(paste0(basedir,"/results/gathering/66patients.baseclin.quantseqgnname.mirnasimpleid.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv"),sep="\t", h=TRUE)
dim(df)
# [1]    66 20304

# Extract just the long gene expression dataframe
#################################################
dflong=df[,c(6:13687)]
dim(dflong)
# [1]    66 13682

# Extract just the small gene expression dataframe 
###################################################
dfsmall=df[,c(13688:20296)]  
dim(dfsmall)
# [1]   66 6609

# Extract two clinical dataframes, one with the 5 delta var and
############################################################### sc22, and one with just sc23 to predict
#######################################
dfclin1=df[,c(20297:20302)]
head(dfclin1)
#     Delta.FM Delta.WSTCIR Delta.MATSUDA  Delta.CRP Delta.ADIPO     CID2.SC2
# 1 -0.1054339  -0.13129984     0.2499152  0.2298111   0.1890488 -0.002092336
# 2 -1.8341245  -1.30372536     1.8826993  4.0564824  -0.1986506  4.923187996
# 3 -0.4087854  -1.49582327     0.7195950 -0.4523214  -0.4953994  4.006186352
# 4 -0.8564859   2.91981449     0.2930252 -0.3195666  -0.2952646  2.709888926
# 5 -2.0178454  -1.37890121     0.8384918 -0.5411636   0.2642836 -0.731728364
# 6  0.1527191   0.07048041    -0.9250827 -0.5873399  -0.3185806 -0.587197818


# Change the column names to have the delta greek letter
########################################################
colnames(dfclin1) <- c(paste0(greeks("Delta"), "fat mass"), paste0(greeks("Delta"), "waist circum"), paste0(greeks("Delta"), "ISI-Matsuda"), paste0(greeks("Delta"), "CRP"), paste0(greeks("Delta"),"adiponectin"), "SCORE2.CID2")
head(dfclin1)
#       Δfat mass Δwaist circum ΔISI-Matsuda       ΔCRP Δadiponectin  SCORE2.CID2
# 1 -0.1054339   -0.13129984    0.2499152  0.2298111    0.1890488 -0.002092336
# 2 -1.8341245   -1.30372536    1.8826993  4.0564824   -0.1986506  4.923187996
# 3 -0.4087854   -1.49582327    0.7195950 -0.4523214   -0.4953994  4.006186352
# 4 -0.8564859    2.91981449    0.2930252 -0.3195666   -0.2952646  2.709888926
# 5 -2.0178454   -1.37890121    0.8384918 -0.5411636    0.2642836 -0.731728364
# 6  0.1527191    0.07048041   -0.9250827 -0.5873399   -0.3185806 -0.587197818

dfclin2=df[,20303]

# block.PLS taking the 3 first dataframes as input and the 4th
################################################################## one as output

X <- list(long = dflong, small = dfsmall, clinic = dfclin1)
clin <- as.matrix(dfclin2)
block.pls.result <- block.pls(X, clin, design = "full", near.zero.var=TRUE)

# Make variable plot after block.PLS
######################################
plotVar(block.pls.result, legend = TRUE, var.names = c(FALSE, FALSE, TRUE), col=c("lightblue","gold","black","red")) 
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockpls.plotvar.png"), width = 1200, height = 1000, units = "px", dpi = 200)
dev.off()

# Make individual plots after block.PLS, separately for each block
#######################################################################
# long
######
plotIndiv(block.pls.result, 
          ind.names=FALSE,
          group=factor(df$sex),
          pch=factor(df$sex),
          pch.levels=factor(df$sex),
          blocks = c(1),
	  legend.title = "",
	  legend.title.pch = "",
	  legend = TRUE,
	  size.xlabel=20,
	  size.ylabel=20,
	  size.legend=20,
	  size.legend.title=20)
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockpls.plotindiv.long.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()
# small
#######
plotIndiv(block.pls.result, 
          ind.names=FALSE,
          group=factor(df$sex),
          pch=factor(df$sex),
          pch.levels=factor(df$sex),
          blocks = c(2),
	  legend.title = "",
	  legend.title.pch = "",
	  legend = TRUE,
	  size.xlabel=20,
	  size.ylabel=20,
	  size.legend=20,
	  size.legend.title=20)
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockpls.plotindiv.small.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()
# clinical
##########
plotIndiv(block.pls.result, 
          ind.names=FALSE,
          group=factor(df$sex),
          pch=factor(df$sex),
          pch.levels=factor(df$sex),
          blocks = c(3),
	  legend.title = "",
	  legend.title.pch = "",
	  legend = TRUE,
	  size.xlabel=20,
	  size.ylabel=20,
	  size.legend=20,
	  size.legend.title=20)
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockpls.plotindiv.clinical.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()

# block.sPLS asking for 2000 top long, 20 top small genes and
############################################################# all 6 clinical variables on the two 1st components
###################################################
list.keepX = list(long = rep(2000,2), small = rep(20,2), clinic = rep(6,2)) 
list.keepY = c(rep(1, 2))
block.spls.result <- block.spls(X, clin, design = "full", 
                                keepX = list.keepX, keepY = list.keepY, near.zero.var=TRUE)


# Make variable plot after block.sPLS
#####################################
plotVar(block.spls.result, legend = TRUE, var.names = c(FALSE, FALSE, TRUE), col=c("lightblue","gold","black","red"))
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockspls.plotvar.png"), width = 1800, height = 1000, units = "px", dpi = 200)
dev.off()

# Make individual plots after block.sPLS
########################################
# Coloring by diet and shaping by sex
#####################################
plotIndiv(block.spls.result, 
          ind.names=FALSE,
          group=df$diet,
          pch = factor(df$sex),
          pch.levels = factor(df$sex),
          blocks = c(1,2,3),
	  legend.title = "diet",
	  legend.title.pch = "sex",
	  legend = TRUE)
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockspls.plotindiv.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()
# Coloring by center and shaping by sex
#######################################
plotIndiv(block.spls.result,  
          ind.names=FALSE,
          group=df$center,
          pch = factor(df$sex),
          pch.levels = factor(df$sex),
          legend.title = "center",
          legend.title.pch = "sex",
          blocks = c(1,2,3),
	  legend = TRUE)
ggsave(filename = paste0(basedir,"/results/mixomics/66patients.blockspls.plotindiv2.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()

# Make loading plots for comp1
##############################
png(filename = paste0(basedir,"/results/mixomics/66patients.blockspls.plotloadingscomp1.png"), width = 1200, height = 1200, units = "px", pointsize = 25)
plotLoadings(block.spls.result, block=c(1,2,3,4), subtitle = c("Long genes", "Small genes", "Clinical data", "SCORE2.CID3"), comp = 1, size.names=1000) 
dev.off()

# Network plots with 0.65 threshold to see well
################################################
net=network(block.spls.result, color.node = c("orange","lightblue"), cutoff = 0.65, save = 'jpeg', cex.node.name=0.4, size.node=0.1, name.save = paste0(basedir,"/results/mixomics/spls.3blocks.network.0.65thresh"))

## The list of gene names of the network
########################################
g=net$gR
dfnet=as_data_frame(g, what="edges")
dim(dfnet)
# [1] 141   8
head(dfnet)
#               from                    to     weight label.color     color   lty
# 1    NCAPH2_long hsa.miR.125a.5p_small -0.7178136       black #00A300FF solid
# 2    NCAPH2_long  hsa.miR.149.3p_small  0.6985729       black #950000FF solid
# 3    NCAPH2_long    hsa.miR.4530_small  0.6558763       black #320000FF solid
# 4      SNX1_long hsa.miR.125a.5p_small  0.6630487       black #450000FF solid
# 5 GABARAPL2_long hsa.miR.125a.5p_small  0.6701597       black #540000FF solid
# 6     NSMAF_long hsa.miR.125a.5p_small  0.6798323       black #6C0000FF solid
#   width label.cex
# 1     1  0.507807
# 2     1  0.507807
# 3     1  0.507807
# 4     1  0.507807
# 5     1  0.507807
# 6     1  0.507807   
write.table(dfnet, file = paste0(basedir,"/results/mixomics/66patients.spls.3blocks.network.0.65thresh.edges.tsv"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
# has produced a file like this
# from	to	weight	label.color	color	lty	width	label.cex
# NCAPH2_long	hsa.miR.125a.5p_small	-0.717813573206809	black	#00A300FF	solid	1	0.507807048259674
# 142 (8 fields)
```


## Gzip the big input file and extract the long gene in a 1 column `txt` file

Outside `R` and in another terminal, do the following:
```
cd $basedir/results/gathering
gzip 66patients.baseclin.quantseqgnname.mirnasimpleid.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv
cd $basedir/results/mixomics
awk 'NR>=2{split($1,a,"_long"); print a[1]}' 66patients.spls.3blocks.network.0.65thresh.edges.tsv | sort | uniq > 66patients.spls.3blocks.network.0.65thresh.longgn.txt
# ACADS
# ALYREF
# 78 (1 fields)
```

## Retrieve the 2000 top long and the 20 top small genes with their contribution to comp1

Within the `R` console again:
```
comp <- 1
# long genes
############
longgn= block.spls.result$loadings$long[, comp]
length(longgn)
# [1] 13682

# 2000 best long genes
######################
best2000longgn=sort(abs(longgn), decreasing = TRUE)[1:2000]
length(best2000longgn)
# [1] 2000
d2000=as.data.frame(best2000longgn)
head(d2000)
#          best2000longgn
# BUD23        0.08312159
# RNF187       0.07628161
# FAAP100      0.07546673
# MARS1        0.07272417
# HLA.C        0.07230745
# TBC1D10B     0.07194480
# write in a file
#################
write.table(d2000, file = paste0(basedir,"/results/mixomics/66patients.blockspls.long.2000best.comp1.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# BUD23	0.0831215895735271
# RNF187	0.07628161226384
# 2000 (2 fields)

# all long genes with signed values 
###################################
d=as.data.frame(longgn)
head(d)
#        longgn
# TSPAN6      0
# TNMD        0
# DPM1        0
# SCYL3       0
# FIRRM       0
# FGR         0
write.table(d, file = paste0(basedir,"/results/mixomics/66patients.blockspls.long.allgn.comp1.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# TSPAN6	0
# TNMD	0
# 13682 (2 fields)

# small genes
#############
smallgn= block.spls.result$loadings$small[, comp]
length(smallgn)
# [1] 6609

# 20 best small genes
#####################
best20smallgn=sort(abs(smallgn), decreasing = TRUE)[1:20]
length(best20smallgn)
# [1] 20
d20=as.data.frame(best20smallgn)
d20
#                    best20smallgn
# hsa.miR.4485         0.63968923
# hsa.miR.125a.5p      0.44794031
# hsa.miR.494.3p       0.37976285
# hsa.miR.4530         0.27750363
# hsa.miR.3620.5p      0.21489923
# hsa.miR.6793.3p      0.20035337
# ENSG00000238811.2    0.13824192
# hsa.miR.149.3p       0.13399169
# hsa.miR.4463         0.12133780
# hsa.miR.1224.3p      0.08299696
# U44                  0.08279383
# hsa.miR.574.3p       0.07168310
# hsa.miR.149.5p       0.06717481
# hsa.miR.1253         0.05516513
# X14qII.12.2          0.04870327
# Z17B                 0.03213056
# hsa.miR.1973         0.02034207
# hsa.mir.196b         0.01710837
# hsa.miR.4274         0.01213899
# hsa.miR.4508         0.01062022               

# write in a file
#################
write.table(d20, file = paste0(basedir,"/results/mixomics/66patients.blockspls.small.20best.comp1.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# hsa.miR.4485	0.639689232617554
# hsa.miR.125a.5p	0.447940313866611
# 20 (2 fields)

# all small genes with signed values 
#################################### 
d=as.data.frame(smallgn)
head(d)
#                 smallgn
# hsa.let.7a.5p         0
# hsa.let.7a.3p         0
# hsa.let.7a.2.3p       0
# hsa.let.7b.5p         0
# hsa.let.7b.3p         0
# hsa.let.7c.5p         0
write.table(d, file = paste0(basedir,"/results/mixomics/66patients.blockspls.small.allgn.comp1.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# hsa.let.7a.5p	0
# hsa.let.7a.3p	0
# 6609 (2 fields)
```

## Add the pos and neg directions to the small gene files

Outside `R`, do the following: 
```
cd $basedir/results/mixomics
i=1
awk -v fileRef=66patients.blockspls.small.allgn.comp$i.signed.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){sg[$1]=sign($2)}} {print $0, sg[$1]} function sign(x){return (x>0 ? "pos" : (x<0 ? "neg" : "NA"))}' 66patients.blockspls.small.20best.comp$i.tsv > 66patients.blockspls.small.20best.comp$i.signcat.tsv
# hsa.miR.4485	0.639689232617554	pos
# hsa.miR.125a.5p	0.447940313866611	neg
# 20 (3 fields)
```

## Compute the number of small in each direction

```
cd $basedir/results/mixomics
for i in 1; do echo $i;    awk '{print $3}' 66patients.blockspls.small.20best.comp$i.signcat.tsv | sort | uniq -c | sort -k1,1nr; done
# 1
#      13 neg
#       7 pos
```

## Intersect the 2000 best long with the targets of the 20 best small of comp1

Here we need to compare what is comparable, which means that:
- for the 2000 best long of spls comp1 we will take the ones that are also targets in the mirna db
- for the targets of the 20 best small of spls comp1 we will take the expressed ones

### List of 2000 best long that are also targets in the mirna db (gene names)

```
cd $basedir/results/mixomics
cat 66patients.blockspls.long.2000best.comp1.tsv $basedir/data/block.spls.mirna.allgn.targets.expr.gnname.txt | awk '{print $1}' | sort | uniq -c | awk '$1==2{print $2}' > 66patients.blockspls.long.2000best.comp1.indb.txt
# AAAS
# AAK1
# 1644 (1 fields) *** out of 2000 so some are lost
```

### List of expressed targets of the 20 best small (gene names)

In `scripts/go.analysis/small/go.analysis.small.md` we have already computed that for the GO analysis, this is a file called `results/go.analysis/small/small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.txt`. This file is exactly what we need here.

The file is formatted like this:
```
# AAK1
# AASDHPPT
# 623 (1 fields) *** 623 genes
```

### Intersection between the two

```
cd $basedir/results/mixomics
cat 66patients.blockspls.long.2000best.comp1.indb.txt $basedir/results/go.analysis/small/small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.txt | sort | uniq -c | awk '$1==2{print $2}' > common.gnname.2000bestlongindb.and.exprtargetsof20bestsmall.txt
# AAK1
# ABHD15
# 300 (1 fields)  
```

### Is it more than expected by chance?

```
f=`launch_fisher_test.sh 1644 623 300 10672 | awk '$1=="p-value"{print $NF}'`
echo $f
# 2.2e-16   *** yes indeed, very much so
```