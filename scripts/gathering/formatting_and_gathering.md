# Formatting and gathering long and small gene delta expressions and clinical data

## Transposed file of long gene expression with patient data

Make a `tsv` file with header for quantseq normalised expression that has:
- the individuals/time points as rows
- the genes as columns
- a column for the time point just after the indiv/timepoint column
- a column for the patient id just after the time point column

So first of all, in `R` transpose the long gene expression matrix (after gunziping the input file `normfeatures_normc_loess.tsv.gz`)

```
R
basedir="~/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
df=read.table(paste0(basedir,"/results/normalisation/normfeatures_normc_loess.tsv"), sep="\t", h=TRUE, stringsAsFactors = FALSE)
head(df)
# ...
#                   cid1_439   cid2_315   cid3_230   cid1_440   cid2_316
# ENSG00000000003  48.260939  41.851001  41.207045  43.900632  45.245490
# ENSG00000000005 842.009985 523.791360 528.581273 540.138704 421.587542
# ENSG00000000419  23.960591  20.464667  27.153383  25.183761  16.897579
# ENSG00000000457   9.142727   5.980226   9.002087  11.253837  11.419256
# ENSG00000000460   3.024109   4.476171   3.683403   3.434187   2.950361
# ENSG00000000938  33.221039  48.927755  27.542435  25.803555  43.954453
# ...
dim(df)
# [1] 15979   997
tdf=t(df)
head(tdf)
# ...
#        ENSG00000282961 ENSG00000283045 ENSG00000283050 ENSG00000283078
# cid1_1       1.2329529       0.4781444       0.0000000       1.2311721
# cid2_1       1.4399806       0.6819757       0.1643043       1.0782121
# cid2_2       0.4167184       0.3841653       0.1800992       1.4568546
# cid1_2       1.3702446       0.9354798       0.3620935       0.3911929
# cid1_3       1.1623827       0.7255705       0.0000000       2.1277853
# cid2_3       1.5018223       2.6281096       0.3531842       1.5032465
# ...
dim(tdf)
# [1]   997 15979
write.table(tdf, file = paste0(basedir,"/results/normalisation/normfeatures_normc_loess_transposed.tsv"), dec = ".", sep = "\t", quote = FALSE)  
```

has produced a file called `normfeatures_normc_loess_transposed.tsv` in `results/normalisation` formatted like this:
```
# ENSG00000000003 ENSG00000000005 ENSG00000000419 ... ENSG00000283122 ENSG00000283632 ENSG00000283633
# cid1_1 31.5143572051569 152.996433499275 ... 1.422016875724 1.9982447372408 1.74914546785695
# 1 (15979 fields)
# 997 (15980 fields) 
```

Put the correct identifier of subject id/time point (ie like in clinvar = 5-036-2-1 = in center 5, person 036 of female sex at cid 1) and add one column for the cid no, the gender no, the age, the center id, the subjectid and the diet

The correspondance file between the old and the new names of the quantseq samples is like this:

```
# 10031_1	cid1_1
# 10052_2	cid2_1
# 997 (2 fields)
```

where before the `_` is the center on 1 char (`b[1]`), then the person on 3 char ()`b[2]b[3]b[4]`), then the sex/gender on 1 char (`b[5]`) and after the `_` is the cidno on 1 char (`a[2]`). 

The basic patient information is like this:
```
# labExpId	gender	age	diet	center
# 1-001-2	2	4	3	1
# 623 (5 fields)
```

where `labExpId` is the `indiv-cidno (ind"-"a[2])`.

The gene expression transposed matrix is like this:
```
# ENSG00000000003 ENSG00000000005 ENSG00000000419 ... ENSG00000283122 ENSG00000283632 ENSG00000283633
# cid1_1 31.5143572051569 152.996433499275 ... 1.422016875724 1.9982447372408 1.74914546785695
# 1 (15979 fields)
# 997 (15980 fields) 
```

The process to add the basic patient data to the transposed gene expression matrix with ok patient ids is like this:
```
cd $basedir/results/gathering
time awk -v fileRef1=$basedir/data/quantseq.lid.init.forde.tsv -v fileRef2=$basedir/data//622.subjects.metadata.tsv 'BEGIN{OFS="\t"; while (getline < fileRef1 >0){lid[$2]=$1} while (getline < fileRef2 >0){diet[$1]=$4; age[$1]=$3}} NR==1{s="labExpId\tcidno\tgender\tage\tcenter\tsubjid\tdiet\t"; for(i=1; i<NF; i++){s=(s)($i)("\t")} print (s)($i)} NR>=2{split(lid[$1],a,"_"); split(a[1],b,""); ind=b[1]"-"b[2]b[3]b[4]"-"b[5]; s=(ind"-"a[2]"\t"a[2]"\t"b[5]"\t"(age[ind]!="" ? age[ind] : "NA")"\t"b[1]"\t"ind"\t"(diet[ind]!="" ? diet[ind] : "6")"\t"); for(i=2; i<NF; i++){s=(s)($i)("\t")} print (s)($i)}' $basedir/results/normalisation/normfeatures_normc_loess_transposed.tsv > normfeatures_normc_loess_transposed_withlid.cid.gender.age.center.subjid.diet.tsv
```

has produced a file like this:
```
# labExpId	cidno	gender	age	center	subjid	diet	ENSG00000000003	ENSG00000000005	ENSG00000000419	ENSG00000000457	...	ENSG00000283122	ENSG00000283632	ENSG00000283633
# 1-003-1-1	1	1	4	1	1-003-1	3	31.5143572051569	152.996433499275	21.146785796859	9.1452209336806	...	1.4220168757241.9982447372408	1.74914546785695
# 998 (15986 fields)  
```



## Matrix with patients as rows and as columns for each long gene, its normalized expression difference between cid2 and cid3

Note: this is the difference between expression at cid3 and expression at cid2 divided by expression at cid2 plus a 1e-3 pseudocount (computed within the script as the smaller possible non null value).

Input file of gene expression is like this:
```
# labExpId	cidno	gender	age	center	subjid	diet	ENSG00000000003	ENSG00000000005	ENSG00000000419	ENSG00000000457	...	ENSG00000283632	ENSG00000283633	ENSG00000283638
# 1-005-2-2	2	2	4	1	1-005-2	4	3.710517e+01	1.597701e+02	1.909600e+01	5.068725e+00	...	4.275128e+00	2.036942e+00	0.000000e+00
# 531 (13689 fields) 
```

Input file of patient ids to keep is like this:
```
# 2_001_2
# 2_002_2
# 143 (1 fields) 
```

and the procedure is the following:

```
cd $basedir/results/normalisation
pgm=~/fragencode/tools/multi/Scripts/add_norm_delta_expr.awk
awk -v fileRef=normfeatures_normc_loess_keepgnless53zeros_transposed_withlid.cid.gender.age.center.subjid.diet.tsv -f $pgm patients_with_quantseqexpr_cid23.txt > patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv
```

which produces a file like this:
```
# patient	ENSG00000000003	ENSG00000000005	ENSG00000000419	...	ENSG00000283078	ENSG00000283632	ENSG00000283633
# 2_001_2	0.309029	-0.407913	0.31892	...	1104.17	2.11297	-0.800016
# 144 (13683 fields)
```


## Make a complete `tsv` file for `mixomics`


Clinical file is like this:
```
# subjid	center	sex	diet	age	cid1.sc2	cid2.sc2	cid3.sc2	cid1.fm	cid2.fm	cid3.fm	norm.sc2.diff.23	norm.fm.diff.23
# 2_001_2	2	2	3	47	2.939145883075689	1.8209450479017786	2.3648867793891304	44.7	44.90000153	41.40000153	0.298714	-0.077951
# 100 (13 fields)
```

```
cd $basedir/results
pgm=$basedir/scripts/gathering/gather_quantseq_mirna_clinic.awk
awk -v fileRef1=../quantseq/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv -v fileRef2=../mirna/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv -f $pgm $basedir/data/patientsok_clinical.tsv > patientsok.clinic.basic.fm.sc2.quantseq.mirna.normdiffexpr.cid23.tsv
```

produces a file like this:

```
# subjid	diet1	diet2	diet3	diet4	diet5	age	male	female	center1	center2	center3	center4	center5	center6	center7	center9	fm2	fm3	norm.fm.diff.23	sc22	sc23	norm.sc2.diff.23	ENSG00000000003	ENSG00000000005	ENSG00000000419	ENSG00000000457	...	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 2_001_2	0	0	1	0	0	47	0	1	0	1	0	0	0	0	0	0	44.90000153	41.40000153	-0.077951	1.8209450479017786	2.3648867793891304	0.298714	0.300349	-0.411881	0.30941	-0.176437	...	-0.0524913	-0.0904286
# 100 (20314 fields)
```

## Tabulated file for `mixomics`

The `tsv` file of the 66 patients is called `` and is formatted like this:

```
# SUBJID center sex diet age TSPAN6 ... ENSG00000283633 hsa-let-7a-5p ... gi:555853.10 Delta.FM Delta.WSTCIR Delta.MATSUDA Delta.CRP Delta.ADIPO CID2.SC2 CID3.SC2 Delta.SC2
# 2_090_1 2 1 1 35 -0.278904 ... -0.20481 0.0853377 ... -0.0132179 -0.105433879748406 -0.131299842187894 0.249915190783208 0.229811134231047 0.189048763669598 -0.00209233573493544 0.265692935698436 0.718210527020228
# 67 (20304 fields)
```

This means that each patient is on a different row with its unique identifier first, then its center, its sex, its diet and its age, then the normalised delta expression `(expr(cid3)-expr(cid2))/(expr(cid2)+1e-3)` of each long gene, then the normalised delta expression of each small gene and finally the normalised difference of the fat mass, the waist circumference, the matsuda, the crp and the adiponectin, the score2 at cid2, the score2 at cid3 and the normalised difference of the score2.