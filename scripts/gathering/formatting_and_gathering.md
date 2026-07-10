# Formatting and gathering long and small gene delta expressions and clinical data

## Ask for the necesary computing resources on the slurm cluster

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## `Tsv` file with header that has basic info, norm delta expr of long genes and small genes and scaled clinical data, for patients with no NA in any of those

Notes:
- take advantage of this process to replace `-` by `_` in the clinical file patient id
- need the initial clinical file in addition to the scaled clinical file, to have the non scaled anthropomorphic variables (sex, age, ...)

Input files are:
- a `tsv` file with header of unscaled anthropomorphic and clinical data about patients whose ids are in column 1 (`-` in id)
```
# subjid	center	sex	diet	age	cid2.sc2	cid3.sc2	norm.sc2.diff.23	cid2.fm	cid3.fm	norm.fm.diff.23	cid2.wstcir	cid3.wstcir	norm.wstcir.diff.23	cid2.matsuda	cid3.matsuda	norm.matsuda.diff.23	cid2.crp	cid3.crp	norm.crp.diff.23	cid2.adipo	cid3.adipo	norm.adipo.diff.23
# 5-018-2	5	2	1	44	0.9046712451030947	1.1306941983805552	0.24984	34.5	33.40000153	-0.031884	85.85	86.25	0.00465929	11.35015392	12.32283783	0.0856979	0.949999988	0.470999986	-0.504211	9.098378181	12.54714584	0.379053
# 216 (23 fields)
```
- a `tsv` file with header of patients (col1, `_` in id) with normalised long gene expression difference between cid2 and cid3 ((cid3-cid2)/(cid2+1e-3))
```
# patient	ENSG00000000003	ENSG00000000005	ENSG00000000419	...	ENSG00000283078	ENSG00000283632	ENSG00000283633
# 2_001_2	0.300355	-0.411881	0.309421	...	NA	2.12952	-0.799337
# 144 (13683 fields)
```
- a `tsv` file with header of patients (col1, `_` in id) with normalised small gene expression difference between cid2 and cid3 ((cid3-cid2)/cid2)
``` 
# patient	hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-2-3p.MIMAT0010195_st	...	gi:555853.gi555853_copy7_st	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 2_001_2	0.119966	0.00173605	-0.0171799	...	-0.0097605	-0.0524913	-0.0904286
# 164 (6610 fields)
```
- a main input `tsv` file with header that has the scaled clinical data for patients whose id is with `-` and in column 1
``` 
# SUBJID	center	sex	diet	age	cid2.sc2	cid3.sc2	norm.sc2.diff.23	cid2.fm	cid3.fm	norm.fm.diff.23	cid2.wstcir	cid3.wstcir	norm.wstcir.diff.23	cid2.matsuda	cid3.matsuda	norm.matsuda.diff.23	cid2.crp	cid3.crp	norm.crp.diff.23	cid2.adipo	cid3.adipo	norm.adipo.diff.23
# 5-018-2	0.262457143888782	0.737712347812099	-1.49870274429222	0.317715343088411	-0.531108172816617	-0.415469901153674	0.693037740366694	-0.20621546022137	-0.221290223789479	-0.094325032741949	-1.09405198982156	-1.03494160476201	0.0642783206057395	1.1031069033284	1.4750301076408	0.233850980752308	-0.716646859325442	-0.871354249622079	-0.454630672558315	0.0434144458381082	0.486907426321029	0.167906168851558
# 216 (23 fields) 
```  

And the process is the following (make sure to **gunzip** the two big long and small expression input files before running the process):
```
cd $basedir/results/gathering
gunzip $basedir/results/long/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv.gz
gunzip $basedir/results/small/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv.gz
pgm=$basedir/scripts/gathering/gather_quantseq_mirna_clinic.awk
time awk -v fileRef0=$basedir/results/clinical/subjid.center.sex.diet.age.sc2.fm.wstcir.matsuda.crp.adipo.cid2.3.normdiff23.tsv -v fileRef1=$basedir/results/long/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv -v fileRef2=$basedir/results/small/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv -f $pgm $basedir/results/clinical/215.subjects.cid2.3.23.phenotypes.centeredscaled.tsv > 66patients.baseclin.quantseq.mirna.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv
gzip $basedir/results/long/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv
gzip $basedir/results/small/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv
```

and has produced a file like this:
```
# SUBJID center sex diet age ENSG00000000003 ... ENSG00000283633 hsa-let-7a-5p.MIMAT0000062_st ... gi:555853.gi555853_copy9_st norm.fm.diff.23 norm.wstcir.diff.23 norm.matsuda.diff.23 norm.crp.diff.23 norm.adipo.diff.23 cid2.sc2 cid3.sc2 norm.sc2.diff.23
# 2_090_1 2 1 1 35 -0.278904 ... -0.20481 0.0853377 ... -0.0132179 -0.105433879748406 -0.131299842187894 0.249915190783208 0.229811134231047 0.189048763669598 -0.00209233573493544 0.265692935698436 0.718210527020228
# 67 (20304 fields) *** 5 anthrop + 13,682 long genes + 6609 small genes + 8 clinical = 20304
```


## Replace gene ids by gene names for long and remove MIMAT for small

Notes: 
- for the 122 long gene ids that do not have a gene name I keep the gene id
- for the small in order to keep probe id unicity when removing what is before the dot, I add a number in the id
- replace sex 1 and 2 by Men and Women for the plots

Input files are like this:
```
# ENSG00000000003	protein_coding	TSPAN6
# 13682 (3 fields)

# hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-5p
# hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-3p
# 6609 (2 fields)

# SUBJID center sex diet age ENSG00000000003 ... ENSG00000283633 hsa-let-7a-5p.MIMAT0000062_st ... gi:555853.gi555853_copy9_st norm.fm.diff.23 norm.wstcir.diff.23 norm.matsuda.diff.23 norm.crp.diff.23 norm.adipo.diff.23 cid2.sc2 cid3.sc2 norm.sc2.diff.23
# 2_090_1 2 1 1 35 -0.278904 ... -0.20481 0.0853377 ... -0.0132179 -0.105433879748406 -0.131299842187894 0.249915190783208 0.229811134231047 0.189048763669598 -0.00209233573493544 0.265692935698436 0.718210527020228
# 67 (20304 fields) *** 5 anthrop + 13,682 long genes + 6609 small genes + 8 clinical = 20304
```

And the process is the following:
```
cd $basedir/results/gathering
pgm=$basedir/scripts/gathering/gnid2gnname.and.clean.diogenes.matrix.awk
ouruniv=$basedir/data/block.spls.quant.allgn.id.bt.name.tsv
small=$basedir/data/smallrna.id.simpleid.tsv
time awk -v fileRef1=$ouruniv -v fileRef2=$small -f $pgm 66patients.baseclin.quantseq.mirna.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv > 66patients.baseclin.quantseqgnname.mirnasimpleid.fm.wstcir.matsuda.crp.adipo.normdiffcid23.sc2.cid2.cid3.delta.tsv
```

that has produced a file formatted like this for `mixomics`:
```
# SUBJID center sex diet age TSPAN6 ... ENSG00000283633 hsa-let-7a-5p ... gi:555853.10 Delta.FM Delta.WSTCIR Delta.MATSUDA Delta.CRP Delta.ADIPO CID2.SC2 CID3.SC2 Delta.SC2
# 2_090_1 2 Man 1 35 -0.278904 ... -0.20481 0.0853377 ... -0.0132179 -0.105433879748406 -0.131299842187894 0.249915190783208 0.229811134231047 0.189048763669598 -0.00209233573493544 0.265692935698436 0.718210527020228
# 67 (20304 fields)
```

which means that each patient is on a different row with its unique identifier first, then its center, its sex, its diet and its age, then the normalised delta expression `(expr(cid3)-expr(cid2))/(expr(cid2)+1e-3)` of each long gene, then the normalised delta expression of each small gene and finally the normalised difference of the fat mass, the waist circumference, the matsuda, the crp and the adiponectin, the score2 at cid2, the score2 at cid3 and the normalised difference of the score2.