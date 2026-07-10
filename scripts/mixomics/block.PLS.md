This is to apply mixomics block.(s)PLS on the 66 patients of the diogenes cohort that have long and small gene expression, as well as clinical data at CID2 and CID3 (see main readme for additional explanations)

On the genotoul slurm cluster, with `R` version 4.3.1, in the fragencode `Renv`, using the `R` console, loading the necesary packages and setting the base directory:

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
cd ~/fragencode/tools/multi/Renv
module load statistics/R/4.3.1
R
library(mixOmics)
library(greekLetters)
# the following needs to be changed according to where you are working or where you cloned the diogenes repository
basedir="/work/project/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
```

# Read the input file and check everything is fine

```
df=read.table(paste0(basedir,"/results/66patients.baseclin.quantseqgnname.mirnasimpleid.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv"),sep="\t", h=TRUE)
dim(df)
# [1]    44 20304
str(df)
# 'data.frame':	44 obs. of  20304 variables:
#  $ SUBJID            : chr  "7_077_2" "7_042_2" "2_077_2" "6_025_2" ...
#  $ center            : int  7 7 2 6 7 6 6 7 2 6 ...
#  $ sex               : int  2 2 2 2 2 2 2 2 2 2 ...
#  $ diet              : int  3 NA 4 4 5 1 3 3 3 4 ...
#  $ age               : int  54 52 39 40 35 41 46 39 43 48 ...
#  $ TSPAN6            : num  -0.1741 -0.0338 0.2451 -0.3306 -0.1752 ...
#  $ TNMD              : num  -0.0876 -0.4997 -0.5822 -0.6388 0.1493 ...
# ...
```

# Extract just the long gene expression dataframe

```
dflong=df[,c(6:13687)]
dim(dflong)
# [1]    44 13682
```

# Extract just the small gene expression dataframe 

```
dfsmall=df[,c(13688:20296)]  
dim(dfsmall)
# [1]   44 6609
```

# Extract two clinical dataframes, one with the 5 delta var and `sc22`, and one with just `sc23 to predict

```
dfclin1=df[,c(20297:20302)]
head(dfclin1)
#      Delta.FM Delta.WSTCIR Delta.MATSUDA  Delta.CRP Delta.ADIPO   CID2.SC2
# 1 -0.4087854  -1.49582327    0.71959497 -0.4523214  -0.4953994  4.0061864
# 2 -0.8564859   2.91981449    0.29302523 -0.3195666  -0.2952646  2.7098889
# 3 -2.0178454  -1.37890121    0.83849178 -0.5411636   0.2642836 -0.7317284
# 4  0.1527191   0.07048041   -0.92508267 -0.5873399  -0.3185806 -0.5871978
# 5  0.7365587   0.16273157   -0.87771639 -0.1952196   0.3177084 -0.1255981
# 6  0.2244819   0.56689291   -0.05358538 -0.6926807  -0.3840771 -0.8122994

# Change the column names to have the delta greek letter
colnames(dfclin1) <- c(paste0(greeks("Delta"), "fat mass"), paste0(greeks("Delta"), "waist circum"), paste0(greeks("Delta"), "ISI-Matsuda"), paste0(greeks("Delta"), "CRP"), paste0(greeks("Delta"),"adiponectin"), "SCORE2.CID2")
head(dfclin1)
#    Δfat mass Δwaist circum ΔISI-Matsuda       ΔCRP Δadiponectin SCORE2.CID2
# 1 -0.4087854   -1.49582327   0.71959497 -0.4523214   -0.4953994   4.0061864
# 2 -0.8564859    2.91981449   0.29302523 -0.3195666   -0.2952646   2.7098889
# 3 -2.0178454   -1.37890121   0.83849178 -0.5411636    0.2642836  -0.7317284
# 4  0.1527191    0.07048041  -0.92508267 -0.5873399   -0.3185806  -0.5871978
# 5  0.7365587    0.16273157  -0.87771639 -0.1952196    0.3177084  -0.1255981
# 6  0.2244819    0.56689291  -0.05358538 -0.6926807   -0.3840771  -0.8122994
 
dfclin2=df[,20303]
```

# Add age bin for the individual plots

```
df$age2 = floor((df$age)/10)
```

# `block.PLS` taking the 3 first dataframes as input and the 4th one as output

```
X <- list(long = dflong, small = dfsmall, clinic = dfclin1)
clin <- as.matrix(dfclin2)
block.pls.result <- block.pls(X, clin, design = "full", near.zero.var=TRUE)
```

# Make variable plot after `block.PLS`

```
plotVar(block.pls.result, legend = TRUE, var.names = c(FALSE, FALSE, TRUE), col=c("lightblue","gold","black","red")) 
ggsave(filename = paste0(basedir,"/results/mixomics/females/44females.blockpls.plotvar.png"), width = 1200, height = 1000, units = "px", dpi = 200)
dev.off()
# - FM and waist circum on 2 different components, less close than for all 66 patients
# - FM opposite to sc22 like before
# - CRP close to sc22 like before
# - adiponectin close to matsuda like before, but now also close to waist circum
```

# `block.sPLS` asking for 2000 top long, 20 top small genes and all 6 clinical variables on the two 1st components

```
list.keepX = list(long = rep(2000,2), small = rep(20,2), clinic = rep(6,2)) 
list.keepY = c(rep(1, 2))

block.spls.result <- block.spls(X, clin, design = "full", 
                                keepX = list.keepX, keepY = list.keepY, near.zero.var=TRUE)
```

# Make variable plot after `block.sPLS`

```
plotVar(block.spls.result, legend = TRUE, var.names = c(FALSE, FALSE, TRUE), col=c("lightblue","gold","black","red"))
ggsave(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotvar.png"), width = 1800, height = 1000, units = "px", dpi = 200)
dev.off()
```

# Make individual plots after `block.sPLS`

Coloring by diet and shaping by center, and not plotting `sc23`:

```
plotIndiv(block.spls.result, 
          ind.names=FALSE,
          group=df$diet,
          pch = df$center,
          pch.levels =df$center,
          blocks = c(1,2,3),
	  legend.title = "diet",
	  legend.title.pch = "center",
	  legend = TRUE)
# no separation by diet or center
ggsave(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotindiv.png"), width = 1200, height = 1200, units = "px", dpi = 200)
dev.off()
```


# Make loading plots for each comp (with variable contribution)

## for comp1

```
png(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotloadingscomp1.png"), width = 1200, height = 1200, units = "px", pointsize = 25)
plotLoadings(block.spls.result, block=c(1,2,3), comp = 1, size.names=1000) 
dev.off()
# and also checked with the following that sc23 contributed negatively to comp1, like with all 66 patients
png(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotloadingscomp1.4blocks.png"), width = 1200, height = 1200, units = "px", pointsize = 25)
plotLoadings(block.spls.result, comp = 1, size.names=1000) 
dev.off()
```

## for comp2

```
png(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotloadingscomp2.png"), width = 1200, height = 1200, units = "px", pointsize = 25)
plotLoadings(block.spls.result, block=c(1,2,3), comp = 2, size.names=1000) 
dev.off()
# and also checked with the following that sc23 contributed negatively to comp2 (like for 22 males but unlike for all 66 patients for which it contributed positively)
png(filename = paste0(basedir,"/results/mixomics/females/44females.blockspls.plotloadingscomp2.4blocks.png"), width = 1200, height = 1200, units = "px", pointsize = 25)
plotLoadings(block.spls.result, comp = 2, size.names=1000) 
dev.off()
```

# Network plots with 0.75, 0.8 and 0.85 thresholds for pseudo-correlations

Here many more genes than for males and therefore need to chose more stringent thresholds


```
network(block.spls.result, color.node = c("orange","lightblue"), cutoff = 0.75, save = 'jpeg', cex.node.name=0.4, size.node=0.1, name.save = paste0(basedir,"/results/mixomics/females/44females.spls.3blocks.network.0.75thresh"))

network(block.spls.result, color.node = c("orange","lightblue"), cutoff = 0.8, save = 'jpeg', cex.node.name=0.4, size.node=0.1, name.save = paste0(basedir,"/results/mixomics/females/44females.spls.3blocks.network.0.8thresh"))

net=network(block.spls.result, color.node = c("orange","lightblue"), cutoff = 0.85, save = 'jpeg', cex.node.name=0.4, size.node=0.1, name.save = paste0(basedir,"/results/mixomics/females/44females.spls.3blocks.network.0.85thresh"))

```

## The list of gene names of the last network for Laurie

```
library(igraph)
g=net$gR
dfnet=as_data_frame(g, what="edges")
dim(dfnet)
# [1] 116   8
head(dfnet)
#         from               to     weight label.color     color   lty width
# 1  MBD3_long HBII.52.11_small -0.8939739       black #009700FF solid     1
# 2  MBD3_long HBII.52.29_small -0.8939739       black #009700FF solid     1
# 3  MBD3_long HBII.52.36_small -0.8939739       black #009700FF solid     1
# 4  MBD3_long HBII.52.43_small -0.8939739       black #009700FF solid     1
# 5 GSTP1_long HBII.52.11_small -0.8795813       black #006300FF solid     1
# 6 GSTP1_long HBII.52.29_small -0.8795813       black #006300FF solid     1
#   label.cex
# 1 0.6434993
# 2 0.6434993
# 3 0.6434993
# 4 0.6434993
# 5 0.6434993
# 6 0.6434993
write.table(dfnet, file = paste0(basedir,"/results/mixomics/females/44females.spls.3blocks.network.0.85thresh.edges.tsv"), sep = "\t", row.names = FALSE, col.names = TRUE, quote = FALSE)
# from	to	weight	label.color	color	lty	width	label.cex
# MBD3_long	HBII.52.11_small	-0.893973880695979	black	#009700FF	solid	1	0.643499251881017
# 117 (8 fields)
```

Extract the long gene in a 1 column txt file to send to Laurie:

```
cd $basedir/results/mixomics/females
awk 'NR>=2{split($1,a,"_long"); print a[1]}' 44females.spls.3blocks.network.0.85thresh.edges.tsv | sort | uniq > 44females.spls.3blocks.network.0.85thresh.longgn.txt
# ACADS
# CHMP5
# 29 (1 fields)
```

# Retrieve the 2000 top long and the 20 top small genes with their contribution to each comp

## comp1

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
#         best2000longgn
# SPNS1       0.07177770
# DYRK1B      0.06261667
# COX6C       0.06174826
# RPL29       0.06074699
# SHARPIN     0.05990764
# PLEKHM2     0.05965283
# write in a file
#################
write.table(d2000, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.long.2000best.comp1.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# SPNS1	0.0717776982417986
# DYRK1B	0.0626166727966375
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
write.table(d, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.long.allgn.comp1.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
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
                 best20smallgn
# HBII.52.11         0.472443014
# HBII.52.29         0.472443014
# HBII.52.36         0.472443014
# HBII.52.43         0.472443014
# HBII.52.22         0.195225628
# X14qII.20.1        0.129726864
# hsa.miR.302c.5p    0.101282763
# ENSG00000239093    0.088120113
# hsa.miR.4477a      0.087370853
# hsa.miR.1253       0.080316478
# hsa.mir.4658       0.069758800
# ENSG00000207217    0.068668953
# hsa.miR.1224.3p    0.061543211
# hsa.mir.6789       0.048491851
# ACA57.2            0.042028858
# hsa.mir.4518       0.033667971
# HBII.85.3          0.025306821
# HBII.85.9          0.025306821
# hsa.miR.4777.5p    0.013932520
# hsa.mir.548f.1.2   0.006697082   *** few mirnas (5 with potential targets) but many HBII which are snornas apparently

# write in a file
#################
write.table(d20, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.small.20best.comp1.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# HBII.52.11	0.472443013725201
# HBII.52.29	0.472443013725201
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
write.table(d, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.small.allgn.comp1.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# hsa.let.7a.5p	0
# hsa.let.7a.3p	0
# 6609 (2 fields)
```

## comp2 

```
comp <- 2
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
#        best2000longgn
# TSPO        0.07813824
# DENND3      0.07415513
# COQ9        0.07372603
# TMEM41A     0.07264311
# ZCCHC24     0.07220931
# REEP6       0.06861863
# write in a file
#################
write.table(d2000, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.long.2000best.comp2.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# TSPO	0.0781382367428622
# DENND3	0.0741551280439112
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
write.table(d, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.long.allgn.comp2.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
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
#                 best20smallgn
# hsa.miR.103a.3p   0.591631873
# hsa.miR.93.5p     0.442637457
# hsa.miR.17.5p     0.306943556
# hsa.miR.107       0.270443384
# hsa.miR.425.5p    0.228758809
# hsa.miR.185.5p    0.212523430
# hsa.miR.532.5p    0.198878891
# hsa.miR.92a.3p    0.152764288
# hsa.miR.3940.5p   0.146571258
# hsa.miR.106a.5p   0.137775379
# hsa.mir.2115      0.130050931
# hsa.miR.191.5p    0.120489404
# hsa.miR.7641      0.116466027
# hsa.miR.362.5p    0.112215952
# hsa.miR.140.3p    0.101799884
# hsa.miR.20a.5p    0.088817103
# hsa.miR.3656      0.086018674
# hsa.miR.25.3p     0.049355685
# hsa.miR.93.3p     0.010285834
# hsa.miR.20b.5p    0.007597494  *** on comp2 only mirnas and with potential targets

# write in a file
#################
write.table(d20, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.small.20best.comp2.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# hsa.miR.103a.3p	0.591631872841835
# hsa.miR.93.5p	0.44263745738729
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
write.table(d, file = paste0(basedir,"/results/mixomics/females/44females.blockspls.small.allgn.comp2.signed.tsv"), sep = "\t", row.names = TRUE, col.names = FALSE, quote = FALSE)
# hsa.let.7a.5p	0
# hsa.let.7a.3p	0
# 6609 (2 fields)
```

# Add the pos and neg directions to the small gene files

```
cd $basedir/results/mixomics/females
i=1
awk -v fileRef=44females.blockspls.small.allgn.comp$i.signed.tsv 'BEGIN{OFS="\t"; while (getline < fileRef >0){sg[$1]=sign($2)}} {print $0, sg[$1]} function sign(x){return (x>0 ? "pos" : (x<0 ? "neg" : "NA"))}' 44females.blockspls.small.20best.comp$i.tsv > 44females.blockspls.small.20best.comp$i.signcat.tsv
# HBII.52.11    0.472443013725201       neg
# HBII.52.29    0.472443013725201       neg
# 20 (3 fields)
```

Compute number of small in each direction:

```
cd $basedir/results/mixomics/females
for i in 1; do echo $i;    awk '{print $3}' 44females.blockspls.small.20best.comp$i.signcat.tsv | sort | uniq -c | sort -k1,1nr; done
# 1
#      10 neg
#      10 pos
```

# Intersect the 2000 best long with the targets of the 20 best small of comp1

Here we need to compare what is comparable, which means that:
- for the 2000 best long of spls comp1 we will take the ones that are also targets in the mirna db
- for the targets of the 20 best small of spls comp1 we will take the expressed ones

## List of 2000 best long that are also targets in the mirna db (gene names)

```
cd $basedir/results/mixomics/females
cat 44females.blockspls.long.2000best.comp1.tsv ../../../data/block.spls.mirna.allgn.targets.expr.gnname.txt | awk '{print $1}' | sort | uniq -c | awk '$1==2{print $2}' > 44females.blockspls.long.2000best.comp1.indb.txt
# A4GALT
# 1671 (1 fields)  *** out of 2000 so quite some are lost
```

## List of expressed targets of the 20 best small (gene names)

In `scripts/go.analysis/small/females` we have already computed that for the GO analysis, this is a file called `small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.txt` and that lies in `$basedir/results/go.analysis/small/females`. This file is exactly what we need.

The file is formatted like this:
```
# AAK1
# AASDHPPT
# 623 (1 fields) *** 623 genes
```

## Intersection between the two

```
cd $basedir/results/mixomics/females
cat 44females.blockspls.long.2000best.comp1.indb.txt ../../go.analysis/small/females/small.20best.comp1.alluniqmirtarbasetargetgenes.functional.expressed.txt | sort | uniq -c | awk '$1==2{print $2}' > common.gnname.2000bestlongindb.and.exprtargetsof20bestsmall.txt
# AAK1
# ACSL4
# 98 (1 fields) *** 98, which does not seem much, see if more than by chance below
```

## Is it more than expected by chance?

```
cd ~/fragencode/tools/multi/Renv
module load statistics/R/4.3.1
dir=$basedir/results/mixomics/males
f=`launch_fisher_test.sh 1671 623 98 10672 | awk '$1=="p-value"{print $NF}'`
echo $f
# 0.4573
h=`launch_hypergeometric.sh 1671 623 98 10672 | awk '$1=="[1]"{print $NF}'`
echo $h
# 0.4573204  *** for females it is not more than expected by chance but here we only have 5 mirnas with targets in db
```