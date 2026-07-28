# Score2 computation for each patient and each CID

This is to compute the score2 of each patient at each CID:
- cid1: inclusion
- cid2: after low calorie diet
- cid3: after dietary intervention

For this we will be using:
- the demographic data of the patient (region, sex, age)
- the clinical data of the patient (sytosolic blood pressure, fasting total and hdl cholesterols)
- the smoking status of the person (at cid1 since only time point where available)

## Ask for the necesary resources, set working directory and make python3 available

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load devel/python/Python-3.11.1
``` 

## Make a simple smoking status file for each patient across CIDs

The smoking status file is formatted like this:
```
;identifier;agender;partner;qdp0220;qdp0221;qdp0222;qdp0223;qdp0224;qdp0225;qdp0226;qdp0227;qdp0228;qdp0229;qdp0230;qdp0231;qdp0232
1;1-001-1;Male;1 UM - NL;No, I've never smoked;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA
1 (1 fields)
197 (4 fields)
899 (7 fields)
25 (8 fields)
```

so we use the following process to only keep Yes or No for each patient and to also replace identifier by SUBJID to match the clinical file later on:

```
cd $basedir/scripts/score2
python3 smoking_data_formatting.py | sed 's/identifier/SUBJID/g'  > ../../results/score2/smoking_data_simple.tsv
```

and a file like this is obtained:

```
SUBJID	qdp0220
1-001-1	No
1122 (2 fields)
```

## Make a simple clinical file for each patient across CIDs

Here we just want a clinical file with sbp and the two cholesterols of interest at the three cids.

And the main clinical file, `../../data/622.subjects.phenotypes.okheader.tsv`, is formatted like this:
```
# SUBJID        Age     cid1.bmi        cid1.mean.wstcir        cid1.sbp        cid1.dbp        wk8.total.loss.lcd      cid2.bmi        cid2.mean.wstcir   cid2.sbp        cid2.dbp        diet    cid3.bmi        cid3.mean.wstcir        cid3.sbp        cid3.dbp        cid1.fast.chol     cid1.fast.tg    cid1.fast.hdlc  cid1.fast.fructos       cid1.fast.adipo cid1.fast.crp   cid2.fast.chol  cid2.fast.tg    cid2.fast.hdlc     cid2.fast.fructos       cid2.fast.adipo cid2.fast.crp   cid3.fast.chol  cid3.fast.tg    cid3.fast.hdlc  cid3.fast.fructos       cid3.fast.adipo    cid3.fast.crp   cid1.fast.ldlc  cid2.fast.ldlc  cid3.fast.ldlc  scr.total.eintake       wk4.total.eintake       cid3.total.eintake cid1.matsuda    cid2.matsuda    cid3.matsuda    cid1.ffm        cid1.fm cid2.ffm        cid2.fm cid3.ffm        cid3.fm cid1.fast.insulin  cid1.fast.glucose       cid2.fast.insulin       cid2.fast.glucose       cid3.fast.insulin       cid3.fast.glucose       cid1.insulin.auc   cid2.insulin.auc        cid3.insulin.auc        cid1.glucose.auc        cid2.glucose.auc        cid3.glucose.auc        cid1.homa.ir       cid2.homa.ir    cid3.homa.ir    cid1.mets       cid2.mets       cid3.mets
# 1-001-2       42      30.6794419649824        110.75  120.5   81      10.69999981     27.3399706625886        105.45  103     75      3 26.0291501513686 104.3   122.5   71.5    2.884000063     0.860000014     0.629999995     132     9.880000114     0.418000013     4.4949998860.910000026     1.24000001      182     14.31461239     3.904999971     4.801000118     1.159999967     1.149999976     235     10.291921622.164999962     1.870000005     2.849999905     3.130000114     10385.09961     8351.099609     7903.600098     5.255000114     NA      8.37774086 58.89999771     40.1    55.19999695     37      54.29999924     34.90000153     11.85000038     4.400000095     6.420000076     NA7.279999733      4.199999809     5799.75 NA      4159.200195     711     NA      666     2.32    NA      1.36    0       0       0
# 623 (67 fields)
```

so use this simple `Awk` script to keep the columns of interest only:
```
cd $basedir/results/score2
awk 'BEGIN{OFS="\t"} {print $1, $2, $5, $10, $15, $17, $19, $23, $25, $29, $31}' ../../data/622.subjects.phenotypes.okheader.tsv > simple_clinical_data.tsv
# SUBJID        Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol  cid2.fast.hdlc  cid3.fast.chol     cid3.fast.hdlc
# 1-001-2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976
# 623 (11 fields)
```

## Make a file with both clinical and smoking status information across CIDs for each patient

The smoking status file being like this:
```
SUBJID	qdp0220
1-001-1	No
1122 (2 fields)
```

a simple join is made with the `clinical_smoking_data_merging.py` script:

```
cd $basedir/scripts/score2
python3 clinical_smoking_data_merging.py 
```

which has produced the file called `../../results/score2/clinical_and_smoking_data.tsv` that looks like this:

```
SUBJID	Age	cid1.sbp	cid2.sbp	cid3.sbp	cid1.fast.chol	cid1.fast.hdlc	cid2.fast.chol	cid2.fast.hdlc	cid3.fast.chol	cid3.fast.hdlc	qdp0220
1-001-2	42	120.5	103	122.5	2.884000063	0.629999995	4.494999886	1.24000001	4.801000118	1.149999976	No
623 (12 fields)
```

## Add the region of each patient and split the subjid into patient code and sex

```
cd $basedir/scripts/score2
python3 add_region_and_split_subjid.py
```

has produced a file called `/../../results/score2/demographic_clinical_smoking_data.tsv` that looks like this:
```
# region        code_patient    sex     Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol     cid2.fast.hdlc  cid3.fast.chol  cid3.fast.hdlc  qdp0220
# 1     001     2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976        0
# 623 (14 fields)
```

## Triplicate the demographic and smoking information of each patient


For the script to produce score2 at each cid for each patient, the demographic and smoking information of each patient is triplicated and for each cid the demographic, smoking and clinical information are always provided in the same order.

The command is the following:
```
cd $basedir/scripts/score2
python3 triplicate_demographic_smoking_info.py
```

has produced a file called `../../results/score2/patient_data_each_cid_for_score2.tsv` that looks like this:

```
# code_patient	sex	Age	region	qdp0220	cid1.sbp	cid1.fast.chol	cid1.fast.hdlc	sex_1	Age_1	region_1	qdp0220_1	cid2.sbp	cid2.fast.chol	cid2.fast.hdlc	sex_2	Age_2region_2	qdp0220_2	cid3.sbp	cid3.fast.chol	cid3.fast.hdlc
# 001	2	42	1	0	120.5	2.884000063	0.629999995	2	42	1	0	103	4.494999886	1.24000001	2	42	1	0	122.5	4.801000118	1.149999976
# 623 (22 fields) 
```

## Apply the score2 script to derive score2 for each patient and CID

The score2 script works on a patient file formatted like the above and is run like this:

```
cd $basedir/scripts/score2
python3 score2_final.py
```

has produced a file called `../../results/score2/patient_cid_score2.tsv` that looks like this:

```
# ID,CID,result
# 001,cid1,1.095968450285778
# 1867 (1 fields)
```

however this last file does not include all info about the patient since 001 is just part of the patient id and is not unique, so the sex and the center need to be added to make it unique (see next step)


## Make a `tsv` file with subjid, center, sex, diet and age information

Here and in order to plot score2 in multiple ways, we make a more complete `tsv` file with:
- complete patient id (subjid)
- cid no 
- center
- sex
- diet
- age 
- score2 

For this we will be using three files:
- the main and exhaustive clinical data file (see above)
- the score2 file we have generated above
- the simple clinical data file about each patient
```
# SUBJID	Age	cid1.sbp	cid2.sbp	cid3.sbp	cid1.fast.chol	cid1.fast.hdlc	cid2.fast.chol	cid2.fast.hdlc	cid3.fast.chol	cid3.fast.hdlc
# 1-001-2	42	120.5	103	122.5	2.884000063	0.629999995	4.494999886	1.24000001	4.801000118	1.149999976
# 623 (11 fields)
```

and the script is the following:
```
cd $basedir/results/score2
awk -v fileRef1=../../data/622.subjects.phenotypes.okheader.tsv -v fileRef2=patient_cid_score2.tsv 'BEGIN{OFS="\t";  while (getline < fileRef1 >0){diet[$1]=$12} while (getline < fileRef2 >0){n++; if(n>=2){split($1,a,","); split(a[2],b,"cid"); sc2[(n-1)]=a[3]}}} NR==1{print "subjid", "cidno", "center", "sex", "diet", "age", "score2"} NR>=2{split($1,a,"-"); for(i=1; i<=3; i++){print $1, i, a[1], a[3], diet[$1], $2, sc2[(NR-2)*3+i]}}' simple_clinical_data.tsv > subjid.cidno.center.sex.diet.age.score2.tsv
```

that has generated a file like this:

```
# subjid	cidno	center	sex	diet	age	score2
# 1-001-2	1	1	2	3	42	1.095968450285778
# 1867 (7 fields)
```
