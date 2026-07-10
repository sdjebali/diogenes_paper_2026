# Make matrix of clinical variable difference between cid2 and cid3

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