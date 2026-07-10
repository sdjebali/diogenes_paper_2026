# Making a matrix of long gene expression difference between cid2 and cid3

Here the expressions of the initial 32k genes in all the cid2 and cid3 experiments for which we have quantseq data, i.e. 530, are normalised, starting from raw read counts (see previous [Imbert et al paper](https://hal.inrae.fr/hal-03540946v1/document), for details).

Then the genes with more than 10% of zero values are filtered out.

Finally the normalised gene expression differences are computed.

These 3 steps are described below.

Ask for resources and load `R`:
```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
```

## Make a matrix of gene expression for the normalisation script

For this we need a gene expression with genes as rows and samples as columns that has a header formatted like this: `cid2_rep1 ...  cid3_repX`. A two column file will also be made to record the correspondance between the new and the old sample names

The input file is formatted like this:

```
# gnid	10052_2	10071_2	10302_2	...	91092_2	91112_2	91112_3
# ENSG00000000003	195	217	128	...	148	159	180
# 32042 (531 fields)
```

The procedure is the following:

```
cd $basedir/results/long
time zcat $basedir/data/cleaned_count.patientsok.cid23.okheader.tsv.gz | awk 'NR==1{OFS="\t"; s=$1"\t"; for(i=2; i<NF; i++){split($i,a,"_"); nb[a[2]]++; newid="cid"a[2]"_rep"nb[a[2]]; s=(s)(newid)("\t"); print $i, newid > "quantseq.cid23.lid.init.tsv"} split($i,a,"_"); nb[a[2]]++; newid="cid"a[2]"_rep"nb[a[2]]; print (s)(newid); print $i, newid > "quantseq.cid23.lid.init.tsv"} NR>=2{print}' > cleaned_count.patientsok.cid23.geneswithexpr.headerok.tsv
```

the main output file looks like this:

```
# gnid	cid2_rep1	cid2_rep2 ... 	cid2_rep307	cid3_rep223
# ENSG00000000003	195	217	...	159	180
# 32042 (531 fields)
```

## Normalise gene expression across samples

Launch this script using `R` and with the 

```
cd $basedir/results/long
pgm=$basedir/scripts/long/data_normalization.sh
rmd=$basedir/scripts/long/data_normalization.Rmd
matrix=cleaned_count.patientsok.cid23.geneswithexpr.headerok.tsv
time $pgm --filepeaks $matrix --fileheaders $matrix --outdir $basedir/results/long --fromcol 2 --outname normfeatures --metadata "1,2"  --metadata_names "cidno,indiv" --colored_metadata cidno --sep "_" --norm all --rmd $rmd 
```

should take between 4 and 5 minutes and produce two tsv files with headers with normalised counts using `TMM` and `LOESS`.

Those files look like this:

```
# ""	"cid2_rep1"	"cid2_rep2"	...	"cid2_rep307"	"cid3_rep223"
# "ENSG00000000003"	37.1051697117774	45.6429271524703		...	34.7596937053737	46.6403401366107
# 25769 (531 fields)  
```

indicating that about 6300 genes were lost (0 expression in all samples) in the process. 

Notes:
- only the LOESS file is stored in this repository as a gzipped file called `normfeatures_normc_loess.tsv.gz` in the `$basedir/result/long/` directory (worked better than TMM)
- this script has also produced a normalisation report in html format called `report.html` that can be found in `$basedir/results/long`


## Low long gene expression filtering

For more robustness, genes with more than 10% zeros are filtered out (and double quotes are removed from the file at the same time):

```
cd $basedir/results/long
time awk -v maxnbzeros=53 'NR==1{OFS="\t"; s="gnid\t"; for (i=2; i<NF; i++){gsub(/\"/,"",$i); s=(s)($i)("\t")} gsub(/\"/,"",$i); print (s)($i)} NR>=2{gsub(/\"/,"",$0); s=0; for(i=2; i<=NF; i++){s+=($i==0 ? 1 : 0)} if(s<maxnbzeros){print}}' normfeatures_normc_loess.tsv > normfeatures_normc_loess_keepgnless53zeros.tsv
```

which has produced a file like this:

```
# gnid	cid2_rep1	cid2_rep2 ...	cid2_rep307	cid3_rep223
# ENSG00000000003	37.1051697117774	45.6429271524703	...	34.7596937053737	46.6403401366107
# 13683 (531 fields)  
```

meaning that expression filtering has further removed half of the genes.


## Transposed file of long gene expression with patient data

Make a `tsv` file with header for quantseq normalised expression that has:
- the individuals/time points as rows
- the genes as columns
- a column for the time point just after the indiv/timepoint column
- a column for the patient id just after the time point column

So first of all, in `R` transpose the long gene expression matrix (after gunziping the input file `normfeatures_normc_loess_keepgnless53zeros.tsv.gz`)

```
R
basedir="~/bridge/workspace/sdjebali/papers/diogenes_paper_2026"
df=read.table(paste0(basedir,"/results/long/normfeatures_normc_loess_keepgnless53zeros.tsv"), sep="\t", h=TRUE, stringsAsFactors = FALSE)
head(df)
# ...
#    cid2_rep60 cid3_rep38 cid3_rep39 cid3_rep40 cid2_rep61 cid2_rep62 cid2_rep63
# 1  43.601783  58.011422  65.746317  54.680103  48.966196  47.752129  47.131104
# 2 429.864144 544.132534 223.084391 377.441777 235.960727 218.320180 361.312178
# 3  32.256096  31.799834  38.905618  29.701943  20.250706  22.438267  13.572930
# 4   6.769541   9.269248  12.537941   8.347275   6.342443   6.698820   6.286247
# 5   4.224141   1.332859   4.996756   4.691740   4.157775   4.958205   3.312827
# 6 126.761221  81.866374  41.378082  63.221941 102.256254  96.831359 140.769644
# ...
dim(df)
# [1] 13682   531 
tdf=t(df)
head(tdf)
# ...
#           [,13678]          [,13679]          [,13680]         
# gnid      "ENSG00000282608" "ENSG00000282961" "ENSG00000283078"
# cid2_rep1 "2.085645e+01"    "1.399816e+00"    "1.051689e+00"   
# cid2_rep2 "2.953839e+00"    "4.159266e-01"    "1.457041e+00"   
# cid2_rep3 "2.241717e+00"    "1.463742e+00"    "1.464581e+00"   
# cid2_rep4 "6.035477e+00"    "1.950843e+00"    "2.592234e+00"   
# cid2_rep5 "   7.6172741"    "   0.2078657"    "   1.0395936"
# ...
dim(tdf)
# [1]   531 13682
write.table(tdf, file = paste0(basedir,"/results/long/normfeatures_normc_loess_keepgnless53zeros_transposed.tsv"), dec = ".", sep = "\t", quote = FALSE, col.names=FALSE)  
```

has produced a file called `normfeatures_normc_loess_keepgnless53zeros_transposed.tsv` in `results/long` formatted like this:
```
# gnid	ENSG00000000003	ENSG00000000005  ...  ENSG00000283632	ENSG00000283633
# cid2_rep1	3.710517e+01	1.597701e+02  ...  4.275128e+00	2.036942e+00
# 531 (13683 fields)
```

and that we gzip since it is very big.

## Fix identifier of subject id/time point and add basic patient info

Here we want to:

- have an identifier like in clinvar = 5-036-2-1 = in center 5, person 036 of female sex at cid 1 
- add one column for the cid no, the gender no, the age, the center, the subject id and the diet no

The correspondance file between the old and the new names of the quantseq samples is like this:

```
# 10052_2	cid2_rep1
# 10071_2	cid2_rep2
# 530 (2 fields)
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
# gnid	ENSG00000000003	ENSG00000000005  ...  ENSG00000283632	ENSG00000283633
# cid2_rep1	3.710517e+01	1.597701e+02  ...  4.275128e+00	2.036942e+00
# 531 (13683 fields) 
```

The process to add the basic patient data to the transposed gene expression matrix with ok patient ids is the following:
```
cd $basedir/results/gathering
pgm=$basedir/scripts/fix.patientid.and.add.basic.info.awk
time zcat $basedir/results/long/normfeatures_normc_loess_keepgnless53zeros_transposed.tsv,gz | awk -v fileRef1=$basedir/data/quantseq.wo27patients.cid23.lid.init.forde.tsv -v fileRef2=$basedir/data/622.subjects.metadata.tsv -f $pgm > normfeatures_normc_loess_keepgnless53zeros_transposed_withlid.cid.gender.age.center.subjid.diet.tsv
```

has produced a file like this:
```
# labExpId	cidno	gender	age	center	subjid	diet	ENSG00000000003	ENSG00000000005	ENSG00000000419	ENSG00000000457	...	ENSG00000283078	ENSG00000283632	ENSG00000283633
# 1-005-2-2	2	2	4	1	1-005-2	4	3.710517e+01	1.597701e+02	1.909600e+01	5.068725e+00	...	1.051689e+00	4.275128e+00	2.036942e+00
# 531 (13689 fields)
```

Note that some quantseq samples were not associated to clinical data and in this case:
- for diet I do not put NA but 6 like in the null diet found in the clinical file for 10 patients
- for age I put NA and even though in clinical analyses I put 0 


## Normalised delta expression between cid2 and cid3 for each gene

We want a matrix with patients as rows and as columns for each long gene, its normalised expression difference between cid2 and cid3 

This is the difference between expression at cid3 and expression at cid2 divided by expression at cid2 plus a 1e-3 pseudocount 
(computed within the script as the smaller possible non null value).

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
cd $basedir/results/long
pgm=$basedir/scripts/long/add_norm_delta_expr.awk
awk -v fileRef=normfeatures_normc_loess_keepgnless53zeros_transposed_withlid.cid.gender.age.center.subjid.diet.tsv 
-f $pgm $basedir/data/patients_with_quantseqexpr_cid23.txt > patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv
```

which produces a file like this:
```
# patient	ENSG00000000003	ENSG00000000005	ENSG00000000419	...	ENSG00000283078	ENSG00000283632	ENSG00000283633
# 2_001_2	0.309029	-0.407913	0.31892	...	1104.17	2.11297	-0.800016
# 144 (13683 fields)
```
