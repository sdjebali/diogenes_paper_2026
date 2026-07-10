# Make small gene expression difference matrix for mixomics
Here we want a matrix with patients as rows and as columns for each small gene, its normalized expression difference between cid2 and cid3 ((cid3-cid2)/cid2)

## Ask for the necesary computing resources

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

## `Tsv` file with n-1 columns in header compared to body (to be used as rownames in `R`)

From the diogenes project we have a tsv file like this:
```
# Transcript.ID.Array.Design..Probe.Set.Name	1-003-1-1	1-056-2-1  ... 9-108-2-3	9-111-2-3
# hsa-let-7a-5p.MIMAT0000062_st	11.13922114	12.44959682 ... 11.5527409	10.59792355
# 6610 (1051 fields)
```

So the process to make the wanted tsv file for transposition is the following:
```
cd $basedir/results/small
zcat $basedir/data/DiOGenes_microRNA_Arrays_data_allcids.tsv.gz |  awk 'BEGIN{OFS="\t"} NR==1{for(i=2; i<NF; i++){s=(s)($i)("\t")} print (s)($i)} NR>=2{print}' > DiOGenes_microRNA_Arrays_data_allcids_ok.tsv
```

that produces a file like this:
```
# 1-003-1-1	1-056-2-1 ... 9-108-2-3	9-111-2-3
# hsa-let-7a-5p.MIMAT0000062_st	11.13922114	12.44959682 ... 11.5527409	10.59792355
# 1 (1050 fields)
# 6609 (1051 fields)
```

## Transpose the matrix for mixomics

In an `R` console do the following:
```
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
df=read.table(paste0(basedir,"/results/small/DiOGenes_microRNA_Arrays_data_allcids_ok.tsv"), sep="\t", h=TRUE, stringsAsFactors = FALSE)
head(df)
# ...
#                                 X9.092.1.3 X9.092.2.3 X9.093.2.3 X9.095.2.3
# hsa-let-7a-5p.MIMAT0000062_st    10.509778  11.437160  12.449597  11.221583
# hsa-let-7a-3p.MIMAT0004481_st     5.150113   5.213395   5.169718   5.092774
# hsa-let-7a-2-3p.MIMAT0010195_st   5.190618   5.130626   5.234662   5.128332
# hsa-let-7b-5p.MIMAT0000063_st    12.618735  12.803161  14.186600  13.774337
# hsa-let-7b-3p.MIMAT0004482_st     5.284314   5.213395   5.169718   5.340935
# hsa-let-7c-5p.MIMAT0000064_st    11.672861  12.618735  13.710290  13.710290
# ...
dim(df)
# [1] 6609 1050 
tdf=t(df)
head(tdf)
# ...
#            gi:555853.gi555853_copy6_st gi:555853.gi555853_copy7_st
# X1.003.1.1                    10.63506                    11.07660
# X1.056.2.1                    11.13922                    11.43716
# X1.066.1.1                    10.79321                    10.82738
# X1.066.2.1                    11.55274                    11.67286
# X1.075.2.1                    10.63506                    10.55958
# X1.131.1.1                    10.44442                    10.71575
# ...
dim(tdf)
# [1] 1050 6609
write.table(tdf, file = paste0(basedir, "/results/small/DiOGenes_microRNA_Arrays_data_allcids_ok_transposed.tsv"), dec = ".", sep = "\t", quote = FALSE)  
```

has made a file formatted like this (that we gzip and also the non transposed one since very big):
```
# hsa-let-7a-5p.MIMAT0000062_st hsa-let-7a-3p.MIMAT0004481_st hsa-let-7a-2-3p.MIMAT0010195_st gi:555853.gi555853_copy7_st gi:555853.gi555853_copy8_st gi:555853.gi555853_copy9_st
# X1.003.1.1 11.13922114 5.192119973 11.07660404 10.71574777 10.86141329
# ...
# X9.092.1.3 10.50977795 5.150112885 11.22158347 11.02303167 10.86141329
# ...
# 1 (6609 fields)
# 1050 (6610 fields) *** X9.092.1.3 means center 9, indiv 092, sex 1 (male) and at cid 3
```

## Fix identifier of subject id/time point and add basic patient info

Here we want to:

- have an identifier like in clinvar = 5-036-2-1 = in center 5, person 036 of female sex at cid 1 
- add one column for the cid no, the gender, the center, the subject id and the diet

We have several files as input.

One file has the basic non scaled information about that patient like this:
``` 
# labExpId	gender	age	diet	center
# 1-001-2	2	4	3	1
# 623 (5 fields)
```

Another one has the transposed matrix of small gene expression obtained above:
```
# X1.003.1.1 11.13922114 5.192119973 11.07660404 10.71574777 10.86141329
# ...
# X9.092.1.3 10.50977795 5.150112885 11.22158347 11.02303167 10.86141329
# ...
# 1 (6609 fields)
# 1050 (6610 fields) *** after the X is the center, then we have the indiv, then the gender and finally the center
```

So the process to obtain the file we want is the following:
```
cd $basedir/results/small
pgm=$basedir/scripts/small/fix.patientid.and.add.basic.info.forsmallexpr.awk
time zcat DiOGenes_microRNA_Arrays_data_allcids_ok_transposed.tsv.gz | awk -v fileRef=$basedir/data/622.subjects.metadata.tsv -f $pgm > DiOGenes_microRNA_Arrays_data_allcids_ok_transposed_withlid.cid.gender.center.subjid.diet.tsv
```

has produced a file like this (that we gzip since it is very big):
```
# labExpId	cidno	gender	center	subjid	diet	hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-2-3p.MIMAT0010195_st	hsa-let-7b-5p.MIMAT0000063_st	...	gi:555853.gi555853_copy7_st	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 1-003-1-1	1	1	1	1-003-1	3	11.13922114	5.192119973	5.335105051	12.80316121	...	11.07660404	10.71574777	10.86141329
# 1051 (6615 fields)  
```

Note that some small expression samples were not associated to clinical data and for them for diet I do not put NA but 6 like in the null diet found in the clinical file for 10 patients


## Make the wanted matrix

Here we have two input files.

One file has expression of all small genes (as columns) for all samples (including cid1, as rows, with `-` delimiters) with additional indication of cidno, gender, center, subjid and diet for each sample after its id in column 1:
```
# labExpId	cidno	gender	center	subjid	diet	hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-2-3p.MIMAT0010195_st	...	gi:555853.gi555853_copy7_st	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 1-003-1-1	1	1	1	1-003-1	3	11.13922114	5.192119973	5.335105051	...	11.07660404	10.71574777	10.86141329
# 1051 (6615 fields)
```

And another file with the ids (with `_` delimiters) of the patients that have small gene expression at cid2 or cid3:
```
# 2_001_2
# 2_002_2
# 163 (1 fields)
```

The procedure to obtain the wanted matrix is the following (need to gunzip the fileRef file beforehand):
```
cd $basedir/results/small
pgm=$basedir/scripts/small/make.norm.delta.small.gnexpr.awk
time awk -v fileRef=DiOGenes_microRNA_Arrays_data_allcids_ok_transposed_withlid.cid.gender.center.subjid.diet.tsv -f $pgm $basedir/data/patients_with_mirnaexpr_cid23.txt > patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv
```

and has produced a file formatted like this, which is the file we want (and that we gzip since it is very big):
```
# patient	hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-2-3p.MIMAT0010195_st	...	gi:555853.gi555853_copy7_st	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 2_001_2	0.119966	0.00173605	-0.0171799	...	-0.0097605	-0.0524913	-0.0904286
# 164 (6610 fields)  
``` 
