# Normalisation of long gene expression across all cid2 and cid3 quantseq experiments

Here the expressions of the initial 32k genes in all the cid2 and cid3 experiments for which we have quantseq data, i.e. 530, are normalised, starting from raw read counts (see previous [Imbert et al paper](https://hal.inrae.fr/hal-03540946v1/document), for details).


## Make a matrix of gene expression for the normalisation script

We need a gene expression with genes as rows and samples as columns that has a header formatted like this: `cid2_rep1 ...  cid3_repX`. A two column file will also be made to record the correspondance between the new and the old sample names

The input file is formatted like this:

```
# gnid	10052_2	10071_2	10302_2	...	91092_2	91112_2	91112_3
# ENSG00000000003	195	217	128	...	148	159	180
# 32042 (531 fields)
```


The procedure is the following:

```
cd $basedir/data
time zcat cleaned_count.patientsok.cid23.okheader.tsv.gz | awk 'NR==1{OFS="\t"; s=$1"\t"; for(i=2; i<NF; i++){split($i,a,"_"); nb[a[2]]++; newid="cid"a[2]"_rep"nb[a[2]]; s=(s)(newid)("\t"); print $i, newid > "../results/normalisation/quantseq.cid23.lid.init.tsv"} split($i,a,"_"); nb[a[2]]++; newid="cid"a[2]"_rep"nb[a[2]]; print (s)(newid); print $i, newid > "../results/normalisation/quantseq.cid23.lid.init.tsv"} NR>=2{print}' > ../results/normalisation/cleaned_count.patientsok.cid23.geneswithexpr.headerok.tsv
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
cd $basedir/results/normalisation
pgm=$basedir/scripts/normalisation/data_normalization.sh
rmd=$basedir/scripts/normalisation/data_normalization.Rmd
matrix=cleaned_count.patientsok.cid23.geneswithexpr.headerok.tsv
time $pgm --filepeaks $matrix --fileheaders $matrix --outdir $basedir/results/normalisation --fromcol 2 --outname normfeatures --metadata "1,2"  --metadata_names "cidno,indiv" --colored_metadata cidno --sep "_" --norm all --rmd $rmd 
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
- only the LOESS file is stored in this repository as a gzipped file called `normfeatures_normc_loess.tsv.gz` in the `$basedir/result/normalisation/` directory (worked better than TMM)
- this script has also produced a normalisation report in html format called `report.html` that can be found in `$basedir/results/normalisation`
