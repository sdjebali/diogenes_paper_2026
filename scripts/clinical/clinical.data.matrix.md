# Make a matrix of clinical variable difference between cid2 and cid3 and a matrix of scaled clinical data

## Ask for the necesary computing resources
```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## Matrix with all patients with score2 and for which we also have fat mass at cid2 and cid3 and their normalised differences

We have input files like this:
- the complete file of clinical data for all patients
```
# SUBJID	Age	cid1.bmi	cid1.mean.wstcir	cid1.sbp	cid1.dbp	wk8.total.loss.lcd	cid2.bmi	cid2.mean.wstcir	cid2.sbp	cid2.dbp	diet	cid3.bmi	cid3.mean.wstcir	cid3.sbp	cid3.dbp	cid1.fast.chol	cid1.fast.tg	cid1.fast.hdlc	cid1.fast.fructos	cid1.fast.adipo	cid1.fast.crp	cid2.fast.chol	cid2.fast.tg	cid2.fast.hdlc	cid2.fast.fructos	cid2.fast.adipo	cid2.fast.crp	cid3.fast.chol	cid3.fast.tg	cid3.fast.hdlc	cid3.fast.fructos	cid3.fast.adipo	cid3.fast.crp	cid1.fast.ldlc	cid2.fast.ldlc	cid3.fast.ldlc	scr.total.eintake	wk4.total.eintake	cid3.total.eintake	cid1.matsuda	cid2.matsuda	cid3.matsuda	cid1.ffm	cid1.fm	cid2.ffm	cid2.fm	cid3.ffm	cid3.fm	cid1.fast.insulin	cid1.fast.glucose	cid2.fast.insulin	cid2.fast.glucose	cid3.fast.insulin	cid3.fast.glucose	cid1.insulin.auc	cid2.insulin.auc	cid3.insulin.auc	cid1.glucose.auc	cid2.glucose.auc	cid3.glucose.auc	cid1.homa.ir	cid2.homa.ir	cid3.homa.ir	cid1.mets	cid2.mets	cid3.mets
# 1-001-2	42	30.6794419649824	110.75	120.5	81	10.69999981	27.3399706625886	105.45	103	75	3	26.0291501513686	104.3	122.5	71.5	2.884000063	0.860000014	0.629999995	132	9.880000114	0.418000013	4.494999886	0.910000026	1.24000001	182	14.31461239	3.904999971	4.801000118	1.159999967	1.149999976	235	10.29192162	2.164999962	1.870000005	2.849999905	3.130000114	10385.09961	8351.099609	7903.600098	5.255000114	NA	8.37774086	58.89999771	40.1	55.19999695	37	54.29999924	34.90000153	11.85000038	4.400000095	6.420000076	NA	7.279999733	4.199999809	5799.75	NA	4159.200195	711	NA	666	2.32	NA	1.36	00	0
# 623 (67 fields)
```
- the file of basic info and score2 for all (patient,cid) pairs
```
# subjid	cidno	center	sex	diet	age	score2
# 1-001-2	1	1	2	3	42	1.095968450285778
# 1810 (7 fields)
```

and the protocol is the following:
```
cd $basedir/clinical
pgm=$basedir/scripts/clinical/make.sc2.fm.file.awk
awk -v fileRef=$basedir/data/622.subjects.phenotypes.okheader.tsv -f $pgm $basedir/data/subjid.cidno.center.sex.diet.age.score2.indok.tsv > subjid.center.sex.diet.age.sc2.fm.cid123.normdiff23.tsv
```
and produces a file like this:
```
# subjid	center	sex	diet	age	cid1.sc2	cid2.sc2	cid3.sc2	cid1.fm	cid2.fm	cid3.fm	norm.sc2.diff.23	norm.fm.diff.23
# 5-018-2	5	2	1	44	1.151870311886427	0.9046712451030947	1.1306941983805552	45.1	41.70000076	41.90000153	0.24984	-0.031884
# 604 (13 fields)  
```

## `Tsv` file with header that has patients in rows and 18 clinical data w/o NAs and as columns 

Notes: 
- put all the clinical variables in the cid2, cid3, norm delta 2-3 order
- remove the patients with NAs

We have several input files here:
- the complete file of clinical data for all patients
```
# SUBJID	Age	cid1.bmi	cid1.mean.wstcir	cid1.sbp	cid1.dbp	wk8.total.loss.lcd	cid2.bmi	cid2.mean.wstcir	cid2.sbp	cid2.dbp	diet	cid3.bmi	cid3.mean.wstcir	cid3.sbp	cid3.dbp	cid1.fast.chol	cid1.fast.tg	cid1.fast.hdlc	cid1.fast.fructos	cid1.fast.adipo	cid1.fast.crp	cid2.fast.chol	cid2.fast.tg	cid2.fast.hdlc	cid2.fast.fructos	cid2.fast.adipo	cid2.fast.crp	cid3.fast.chol	cid3.fast.tg	cid3.fast.hdlc	cid3.fast.fructos	cid3.fast.adipo	cid3.fast.crp	cid1.fast.ldlc	cid2.fast.ldlccid3.fast.ldlc	scr.total.eintake	wk4.total.eintake	cid3.total.eintake	cid1.matsuda	cid2.matsuda	cid3.matsuda	cid1.ffm	cid1.fm	cid2.ffm	cid2.fm	cid3.ffm	cid3.fm	cid1.fast.insulin	cid1.fast.glucose	cid2.fast.insulin	cid2.fast.glucose	cid3.fast.insulin	cid3.fast.glucose	cid1.insulin.auc	cid2.insulin.auc	cid3.insulin.auc	cid1.glucose.auc	cid2.glucose.auc	cid3.glucose.auc	cid1.homa.ir	cid2.homa.ir	cid3.homa.ir	cid1.mets	cid2.mets	cid3.mets
# 1-001-2	42	30.6794419649824	110.75	120.5	81	10.69999981	27.3399706625886	105.45	103	75	3	26.0291501513686	104.3	122.5	71.5	2.884000063	0.860000014	0.629999995	132	9.880000114	0.418000013	4.494999886	0.910000026	1.24000001	182	14.31461239	3.904999971	4.801000118	1.159999967	1.149999976	235	10.29192162	2.164999962	1.870000005	2.849999905	3.130000114	10385.09961	8351.099609	7903.600098	5.255000114	NA	8.37774086	58.89999771	40.1	55.19999695	37	54.29999924	34.90000153	11.85000038	4.400000095	6.420000076	NA	7.279999733	4.199999809	5799.75	NA	4159.200195	711	NA	666	2.32	NA	1.36	0	0	0
# 623 (67 fields)  *** here cid2.mean.wstcir, cid3.mean.wstcir, cid2.fast.adipo, cid2.fast.crp, cid3.fast.adipo, cid3.fast.crp, cid2.matsuda, cid3.matsuda are in columns 9, 14, 27, 28, 33, 34, 42 and 43 respectively (and they never take the null value)
```
- the score2 file for almost all patients
```
# subjid	center	sex	diet	age	cid1.sc2	cid2.sc2	cid3.sc2	cid1.fm	cid2.fm	cid3.fm	norm.sc2.diff.23	norm.fm.diff.23
# 5-018-2	5	2	1	44	1.151870311886427	0.9046712451030947	1.1306941983805552	38.4	34.5	33.40000153	0.24984	-0.031884
# 604 (13 fields)
```

Here is the protocol:
```
cd $basedir/results/clinical
pgm=$basedir/scripts/clinical/join_two_clinical_files.awk
time awk -v fileRef=$basedir/data/622.subjects.phenotypes.okheader.tsv -f $pgm subjid.center.sex.diet.age.sc2.fm.cid123.normdiff23.tsv > subjid.center.sex.diet.age.sc2.fm.wstcir.matsuda.crp.adipo.cid2.3.normdiff23.tsv
```

that produces a file like this:
```
# subjid	center	sex	diet	age	cid2.sc2	cid3.sc2	norm.sc2.diff.23	cid2.fm	cid3.fm	norm.fm.diff.23	cid2.wstcir	cid3.wstcir	norm.wstcir.diff.23	cid2.matsuda	cid3.matsuda	norm.matsuda.diff.23	cid2.crp	cid3.crp	norm.crp.diff.23	cid2.adipo	cid3.adipo	norm.adipo.diff.23
# 5-018-2	5	2	1	44	0.9046712451030947	1.1306941983805552	0.24984	34.5	33.40000153	-0.031884	85.85	86.25	0.00465929	11.35015392	12.32283783	0.0856979	0.949999988	0.470999986	-0.504211	9.098378181	12.54714584	0.379053
# 216 (23 fields)  *** 215 patients now that the 4 other clinical variables were added
```

## Visualise and make a matrix of the scaled clinical data

In a `R` console (with `R` version 4.3.1) do the following:
```
basedir="~/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
# Load the necessary libraries
##############################
library("ggplot2")
library(tidyr)
# Set variables
###############
theme_set(theme_bw(base_size = 16))
# Load the data and look at it
##############################
df = read.table(paste0(basedir,"/results/clinical/subjid.center.sex.diet.age.sc2.fm.wstcir.matsuda.crp.adipo.cid2.3.normdiff23.tsv"), sep="\t", h=TRUE, stringsAsFactors = FALSE)
head(df)
#    subjid center sex diet age  cid2.sc2 cid3.sc2 norm.sc2.diff.23 cid2.fm
# 1 5-018-2      5   2    1  44 0.9046712 1.130694        0.2498400    34.5
# 2 3-049-1      3   1    2  35 1.2522913 1.164037       -0.0704745    42.3
# 3 7-032-2      7   2    5  41 2.8441894 3.989823        0.4027980    46.0
# 4 2-090-1      2   1    1  35 1.7549423 2.206148        0.2571060    39.4
# 5 1-045-1      1   1    4  42 1.6468092 2.162558        0.3131810    29.3
# 6 1-005-2      1   2    4  48 1.2057291 1.088251       -0.0974332    41.2
#   cid3.fm norm.fm.diff.23 cid2.wstcir cid3.wstcir norm.wstcir.diff.23
# 1    33.4      -0.0318840       85.85       86.25         0.004659290
# 2    43.0       0.0165485      120.00      125.25         0.043750000
# 3    41.0      -0.1086960      106.00      100.00        -0.056603800
# 4    38.1      -0.0329950      130.25      129.25        -0.007677540
# 5    28.3      -0.0341297      118.05      118.15         0.000847099
# 6    39.5      -0.0412622      105.00       99.35        -0.053809500
#   cid2.matsuda cid3.matsuda norm.matsuda.diff.23 cid2.crp cid3.crp
# 1    11.350154    12.322838            0.0856979    0.950    0.471
# 2     3.302580     3.872360            0.1725260    7.967    8.485
# 3     5.724723     7.578944            0.3238970    7.167    4.716
# 4     3.404873     3.719288            0.0923425    1.792    3.125
# 5     3.622817     3.414371           -0.0575371    0.312    1.459
# 6     4.785416     6.168909            0.2891060    2.337    2.453
#   norm.crp.diff.23 cid2.adipo cid3.adipo norm.adipo.diff.23
# 1       -0.5042110   9.098378  12.547146          0.3790530
# 2        0.0650182   9.226614   8.917225         -0.0335322
# 3       -0.3419840   7.543591   7.177726         -0.0485001
# 4        0.7438620   5.148000   7.181235          0.3949560
# 5        3.6762800   5.440000  10.267618          0.8874300
# 6        0.0496364  11.410000  11.638855          0.0200574
# note that here it is possible to have NAs in center, sex, diet or age 

# Plot the centered and scaled data
###################################
df2=subset(df, select = -subjid)
df2_centeredscaled=data.frame(lapply(df2, function(x) scale(x)))
head(df2_centeredscaled)
#       center        sex       diet          age     cid2.sc2   cid3.sc2
# 1  0.2624571  0.7377123 -1.4987027  0.317715343 -0.531108173 -0.4154699
# 2 -0.5000873 -1.3492371 -0.8001826 -1.153048267 -0.314828303 -0.3943517
# 3  1.0250015  0.7377123  1.2953776 -0.172539193  0.675607930  1.3954235
# 4 -0.8813595 -1.3492371 -1.4987027 -1.153048267 -0.002092336  0.2656929
# 5 -1.2626317 -1.3492371  0.5968575 -0.009121015 -0.069369848  0.2380841
# 6 -1.2626317  0.7377123  0.5968575  0.971388059 -0.343798045 -0.4423522
#   norm.sc2.diff.23    cid2.fm    cid3.fm norm.fm.diff.23 cid2.wstcir
# 1        0.6930377 -0.2062155 -0.2212902     -0.09432503  -1.0940520
# 2       -0.4166799  0.7325014  0.9911954      0.38994970   1.7850890
# 3        1.2229550  1.1777903  0.7385942     -0.86236532   0.6047676
# 4        0.7182105  0.3834915  0.3723223     -0.10543388   2.6492528
# 5        0.9124803 -0.8320268 -0.8654236     -0.11677970   1.6206871
# 6       -0.5100773  0.6001184  0.5491433     -0.18809730   0.5204590
#   cid3.wstcir norm.wstcir.diff.23 cid2.matsuda cid3.matsuda
# 1  -1.0349416         0.064278321    1.1031069    1.4750301
# 2   2.2022671         0.683990941   -1.2044669   -0.8543948
# 3   0.1063820        -0.906937347   -0.5099379    0.1673472
# 4   2.5342885        -0.131299842   -1.1751352   -0.8965901
# 5   1.6129291         0.003842916   -1.1126416   -0.9806422
# 6   0.0524285        -0.862638767   -0.7792762   -0.2213373
#   norm.matsuda.diff.23   cid2.crp    cid3.crp norm.crp.diff.23  cid2.adipo
# 1            0.2338510 -0.7166469 -0.87135425       -0.4546307  0.04341445
# 2            0.4437695  1.7230373  2.55889619       -0.1424660  0.08261721
# 3            0.8097292  1.4448917  0.94564276       -0.3656656 -0.43189683
# 4            0.2499152 -0.4238986  0.26464339        0.2298111 -1.16424923
# 5           -0.1124388 -0.9384679 -0.44845837        1.8379458 -1.07498230
# 6            0.7256173 -0.2344121 -0.02299426       -0.1509014  0.75009650
#   cid3.adipo norm.adipo.diff.23
# 1  0.4869074          0.1679062
# 2 -0.3386586         -0.3806143
# 3 -0.7342791         -0.4005137
# 4 -0.7334811          0.1890488
# 5 -0.0315338          0.8437792
# 6  0.2803315         -0.3093685
df2_centeredscaled_long=pivot_longer(df2_centeredscaled,everything())
head(df2_centeredscaled_long)
# A tibble: 6 × 2
#   name      value
#   <chr>     <dbl>
# 1 center    0.262
# 2 sex       0.738
# 3 diet     -1.50 
# 4 age       0.318
# 5 cid2.sc2 -0.531
# 6 cid3.sc2 -0.415
p <- ggplot(df2_centeredscaled_long, aes(value, 1)) + geom_violin() + geom_boxplot(alpha=0.3) + theme(axis.text.y=element_blank()) + theme(axis.text.x=element_text(angle=35, hjust=1, vjust=1),strip.text=element_text(size=20), strip.text.x = element_text(size=20)) + facet_wrap(vars(name),scales="free",nrow=4, ncol=6) + labs(x="Centered+scaled clinical phenotypes' values", y='')
p
w=16
h=9
ggsave(filename=paste0(basedir,"/results/clinical/215.subjects.cid2.3.23.phenotypes.centeredscaled.png"), h=h, w=w)
dev.off()

# Save the centered scaled data
###############################
# add the row names from df as a new column in df2_centeredscaled
#################################################################
SUBJID = df[,1]
df2_centeredscaled_with_patientids = cbind(SUBJID,df2_centeredscaled)
head(df2_centeredscaled_with_patientids)
#    SUBJID     center        sex       diet          age     cid2.sc2   cid3.sc2
# 1 5-018-2  0.2624571  0.7377123 -1.4987027  0.317715343 -0.531108173 -0.4154699
# 2 3-049-1 -0.5000873 -1.3492371 -0.8001826 -1.153048267 -0.314828303 -0.3943517
# 3 7-032-2  1.0250015  0.7377123  1.2953776 -0.172539193  0.675607930  1.3954235
# 4 2-090-1 -0.8813595 -1.3492371 -1.4987027 -1.153048267 -0.002092336  0.2656929
# 5 1-045-1 -1.2626317 -1.3492371  0.5968575 -0.009121015 -0.069369848  0.2380841
# 6 1-005-2 -1.2626317  0.7377123  0.5968575  0.971388059 -0.343798045 -0.4423522
#   norm.sc2.diff.23    cid2.fm    cid3.fm norm.fm.diff.23 cid2.wstcir
# 1        0.6930377 -0.2062155 -0.2212902     -0.09432503  -1.0940520
# 2       -0.4166799  0.7325014  0.9911954      0.38994970   1.7850890
# 3        1.2229550  1.1777903  0.7385942     -0.86236532   0.6047676
# 4        0.7182105  0.3834915  0.3723223     -0.10543388   2.6492528
# 5        0.9124803 -0.8320268 -0.8654236     -0.11677970   1.6206871
# 6       -0.5100773  0.6001184  0.5491433     -0.18809730   0.5204590
#   cid3.wstcir norm.wstcir.diff.23 cid2.matsuda cid3.matsuda
# 1  -1.0349416         0.064278321    1.1031069    1.4750301
# 2   2.2022671         0.683990941   -1.2044669   -0.8543948
# 3   0.1063820        -0.906937347   -0.5099379    0.1673472
# 4   2.5342885        -0.131299842   -1.1751352   -0.8965901
# 5   1.6129291         0.003842916   -1.1126416   -0.9806422
# 6   0.0524285        -0.862638767   -0.7792762   -0.2213373
#   norm.matsuda.diff.23   cid2.crp    cid3.crp norm.crp.diff.23  cid2.adipo
# 1            0.2338510 -0.7166469 -0.87135425       -0.4546307  0.04341445
# 2            0.4437695  1.7230373  2.55889619       -0.1424660  0.08261721
# 3            0.8097292  1.4448917  0.94564276       -0.3656656 -0.43189683
# 4            0.2499152 -0.4238986  0.26464339        0.2298111 -1.16424923
# 5           -0.1124388 -0.9384679 -0.44845837        1.8379458 -1.07498230
# 6            0.7256173 -0.2344121 -0.02299426       -0.1509014  0.75009650
#   cid3.adipo norm.adipo.diff.23
# 1  0.4869074          0.1679062
# 2 -0.3386586         -0.3806143
# 3 -0.7342791         -0.4005137
# 4 -0.7334811          0.1890488
# 5 -0.0315338          0.8437792
# 6  0.2803315         -0.3093685
# save the centered and scaled data in a file
#############################################
write.table(df2_centeredscaled_with_patientids, file = paste0(basedir,"/results/clinical/215.subjects.cid2.3.23.phenotypes.centeredscaled.tsv"), dec = ".", sep = "\t", quote = FALSE,row.names=FALSE) 
```

has produced a file that looks like this:
```
# SUBJID	center	sex	diet	age	cid2.sc2	cid3.sc2	norm.sc2.diff.23	cid2.fm	cid3.fm	norm.fm.diff.23	cid2.wstcir	cid3.wstcir	norm.wstcir.diff.23	cid2.matsuda	cid3.matsuda	norm.matsuda.diff.23	cid2.crp	cid3.crp	norm.crp.diff.23	cid2.adipo	cid3.adipo	norm.adipo.diff.23
# 5-018-2	0.262457143888782	0.737712347812099	-1.49870274429222	0.317715343088411	-0.531108172816617	-0.415469901153674	0.693037740366694	-0.20621546022137	-0.221290223789479	-0.094325032741949	-1.09405198982156	-1.03494160476201	0.0642783206057395	1.1031069033284	1.4750301076408	0.233850980752308	-0.716646859325442	-0.871354249622079	-0.454630672558315	0.0434144458381082	0.486907426321029	0.167906168851558
# 216 (23 fields)
```