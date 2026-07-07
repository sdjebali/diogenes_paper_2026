# gather_quantseq_mirna_clinic.awk

# this script reads in the quantseq and mirna array data first as fileRef1 and fileRef2,
# and stores the expression of the long and small gene expression in hash tables s1 and s2, respectively, with the patient id as key
# and then reads the clinical data and adds in the long and small gene normalised delta 
# expression between cid2 and cid3

# example
# srun --x11 --mem=8G --time=10:00:00 --pty bash
# cd ~/work/mixomics/Viguerie.Moro.Obesity/quantseq.mirna.clinic
# pgm=~/fragencode/tools/multi/Scripts/gather_quantseq_mirna_clinic.awk
# time awk -v fileRef1=../quantseq/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv 
# -v fileRef2=../mirna/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv -f $pgm 
# patientsok_clinical.tsv > patientsok.clinic.basic.fm.sc2.quantseq.mirna.normdiffexpr.cid23.tsv
# real	0m4.816s

# input file fileRef1=../quantseq/patients_with_quantseqexpr_cid23_normgnexprdiff23.tsv
# patient	ENSG00000000003	ENSG00000000005	ENSG00000000419	...	ENSG00000283078	ENSG00000283632	ENSG00000283633
# 2_001_2	0.300355	-0.411881	0.309421	...	NA	2.12952	-0.799337
# 144 (13683 fields)

# input file fileRef2=../mirna/patients_with_mirnaexpr_cid23_normgnexprdiff23.tsv 
# patient	hsa-let-7a-5p.MIMAT0000062_st	hsa-let-7a-3p.MIMAT0004481_st	hsa-let-7a-2-3p.MIMAT0010195_st	...	gi:555853.gi555853_copy7_st	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 2_001_2	0.119966	0.00173605	-0.0171799	...	-0.0097605	-0.0524913	-0.0904286
# 164 (6610 fields)

# main input file = patientsok_clinical.tsv
# subjid	center	sex	diet	age	cid1.sc2	cid2.sc2	cid3.sc2	cid1.fm	cid2.fm	cid3.fm	norm.sc2.diff.23	norm.fm.diff.23
# 2_001_2	2	2	3	47	2.939145883075689	1.8209450479017786	2.3648867793891304	44.7	44.90000153	41.40000153	0.298714	-0.077951
# 105 (13 fields)

# main output file = patientsok.clinic.basic.fm.sc2.quantseq.mirna.normdiffexpr.cid23.tsv
# subjid	diet1	diet2	diet3	diet4	diet5	age	male	female	center1	center2	center3	center4	center5	center6	center7	center9	fm2	fm3	norm.fm.diff.23	sc22	sc23	norm.sc2.diff.23	ENSG00000000003	ENSG00000000005	ENSG00000000419	ENSG00000000457	...	gi:555853.gi555853_copy8_st	gi:555853.gi555853_copy9_st
# 2_001_2	0	0	1	0	0	47	0	1	0	1	0	0	0	0	0	0	44.90000153	41.40000153	-0.077951	1.8209450479017786	2.3648867793891304	0.298714	0.300349	-0.411881	0.30941	-0.176437	...	-0.0524913	-0.0904286
# 100 (20314 fields) 


BEGIN{
    OFS="\t"; 
    n=0; 
    while (getline < fileRef1 >0)
    {
        n++; 
        if(n==1)
        {
            for(i=2; i<=NF; i++)
            {
                sh1=(sh1)($i)("\t");
            }
        }
        else
        {
            for(i=2; i<=NF; i++)
            {
                s1[$1]=(s1[$1])($i)("\t");
            }
        }
    }        
    n=0; 
    while (getline < fileRef2 >0)
    {
        n++; 
        if(n==1)
        {
            for(i=2; i<NF; i++)
            {
                sh2=(sh2)($i)("\t");
            } 
            sh2=(sh2)($i);
        }
        else
        {
            for(i=2; i<NF; i++)
            {
                s2[$1]=(s2[$1])($i)("\t");
            } 
            s2[$1]=(s2[$1])($i);
        }
    }
} 

NR==1{
    s=($1)("\t"); 
    for(i=1; i<=5; i++)
    {
    s=(s)("diet"i)("\t");
    } 
    s=(s)("age\tmale\tfemale\t"); 
    for(i=1; i<=7; i++)
    {
    s=(s)("center"i)("\t");
    } 
    s=(s)("center"9)("\t"); 
    s=(s)("fm2\tfm3\tnorm.fm.diff.23\tsc22\tsc23\tnorm.sc2.diff.23\t"); 
    print (s)(sh1)(sh2);
} 

NR>=2{
    s=($1)("\t"); 
    for(i=1; i<=5; i++)
    {
    s=(s)(idem($4,i))("\t");
    } 
    s=(s)($5)("\t")(idem($3,1))("\t")(idem($3,2))("\t"); 
    for(i=1; i<=7; i++)
    {
    s=(s)(idem($2,i))("\t");
    } 
    s=(s)(idem($2,9))("\t"); 
    s=(s)($10"\t"$11"\t"$13"\t"$7"\t"$8"\t"$12"\t"); 
    print (s)(s1[$1])(s2[$1]);
} 

function idem(x,y){
return (x==y ? 1 : 0);
}