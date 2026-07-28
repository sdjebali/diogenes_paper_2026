# score2_final.py 
# program to calculate score 2 from a TSV file of patients with demographic and smoking and clinical info at the 3 CIDs
# be careful: 
# - this script is not generic as it takes in the relative paths to the input and output files 
#  (relative to where the script is run)
# - this script is not optimal since it has a lot of duplicated code, for the 3 cids
#   (instead we could have a script that computes score2 at a single cid, which would have
#   meant to have an input file with 3 times more rows and with 3 times less columns)

# Example of usage
# basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
# module load devel/python/Python-3.11.1
# cd $basedir/scripts/score2
# python3 score2_final.py

# input file looks like this:
#############################
# code_patient	sex	Age	region	qdp0220	cid1.sbp	cid1.fast.chol	cid1.fast.hdlc	sex_1	Age_1	region_1	qdp0220_1	cid2.sbp	cid2.fast.chol	cid2.fast.hdlc	sex_2	Age_2region_2	qdp0220_2	cid3.sbp	cid3.fast.chol	cid3.fast.hdlc
# 001	2	42	1	0	120.5	2.884000063	0.629999995	2	42	1	0	103	4.494999886	1.24000001	2	42	1	0	122.5	4.801000118	1.149999976
# 623 (22 fields) 

# output file looks like this:
##############################
# ID,CID,result
# 001,cid1,1.095968450285778
# 1867 (1 fields)

import csv  
# to read the data and change the delimiter by tabs
with open ('../../results/score2/patient_data_each_cid_for_score2.tsv', newline='') as file:
    reader = csv.reader(file, delimiter = '\t')
    line = list(reader)
    data = line[1:]
    

from math import exp, log
# creation of 2 hash tables for the values ​​scale1 and scale2 associated with the region and gender
# 1, 2, 3, 4 correspond to the regions, low, moderate, high and very high
# the 2 values ​​of the tuple are male then female
# hash table for scale1
scale1 = {
    1: (-0.5699, -0.7380), 
    2: (-0.1565, -0.3143), 
    3: (0.3207, 0.5710), 
    4: (0.5836, 0.9412)
}

# hash table for scale2
scale2 = {
    1: (0.7476, 0.7019),
    2: (0.8009, 0.7701),
    3: (0.9360, 0.9369),
    4: (0.8294, 0.8329)
}

# Baseline survival values ​​are associated based on gender in a tuple
# 1 corresponds to males and 2 to females
baseline_survival = [('1', 0.9605), ('2', 0.9776)]

# hash table for β (risk_factor) values ​​with values ​​in tuples (male, female)
coefficient_factor = {
    'age': (0.3742, 0.4648),
    'smoking': (0.6012, 0.7744), 
    'SBP': (0.2777, 0.3131), 
    'tchol': (0.1458, 0.1002),
    'HDL': (-0.2698, -0.2606),
    'age_smoking': (-0.0755, -0.1088),
    'age_SBP': (-0.0255, -0.0277),
    'age_tchol': (-0.0281, -0.0226),
    'age_HDL': (0.0426, 0.0613) 
}
# a calcul_riskfactor function is defines that corresponds to the value of x which corresponds to x with all variables taken into account
def calcul_riskfactor (sex: int, age: int, smoking_: bool, SBP: float, tchol: float, HDL: float): #SBP is in mmhg, tchol and HDl in mmol/L
    # save variables that are not modified and used multiple times
    cage = (age-60)/5
    cSBP = (SBP-120)/20
    ctchol = tchol-6
    cHDL = (HDL-1.3)/0.5
    # calculation of β*(transformed variables)
    if sex == 1:
        n = 0
    else:
        n = 1
    age= ((age-60)/5)* coefficient_factor['age'][n]
    SBP=((SBP-120)/20)*coefficient_factor['SBP'][n]
    tchol=(tchol-6)*coefficient_factor['tchol'][n]
    HDL=((HDL-1.3)/0.5)*coefficient_factor['HDL'][n]
    if smoking_ == 1: 
        smoking = coefficient_factor['smoking'][n]
    else:
        smoking = 0

    age_smoking = cage * coefficient_factor['age_smoking'][n] * smoking_
    age_SBP = cage * coefficient_factor['age_SBP'][n] * cSBP
    age_tchol = cage * coefficient_factor['age_tchol'][n] * ctchol
    age_HDL = cage* coefficient_factor['age_HDL'][n] * cHDL

    # sum of β*(transformed variables) to find x i.e. here calcul_riskfactor
    return age + SBP + tchol + HDL + smoking + age_smoking + age_SBP + age_tchol + age_HDL  

# calculation of the final value, of the calibred 10-years risk here called score2
# we define a score2 function with all the necessary variables
def score2 (sex: int, age: int, smoking_: bool, SBP: float, tchol: float, HDL: float, region: int):
    # we first calculate the previous result of x i.e. calcul_riskfactor
    result = calcul_riskfactor (sex, age, smoking_, SBP, tchol, HDL)
    # print(result)
    # the 10-year risk is computed using calcul_riskfactor
    if sex == 1:
        ten_year_risk = 1-(baseline_survival[0][1]) ** (exp(result))
    else:
        ten_year_risk = 1-(baseline_survival[1][1]) ** (exp(result))
    # print(ten_year_risk)

    # the final result of score2 is computed in %
    percentage = (1-exp(-exp(scale1[region][sex-1] + scale2[region][sex-1] * log(-log(1-ten_year_risk)))))*100
    return percentage

results = {}
results ['cid1'] = []
for line in data: # cid1
    cols_cid1 = [1, 2, 3, 4, 5, 6, 7]
    if any(line[col] == 'NA' for col in cols_cid1):
        results['cid1'].append('NA')
        continue
    sex = int(line[1])
    age = int(line[2])
    smoking_ = line[4].strip().lower() == 'true'
    SBP = float(line[5])
    tchol = float(line[6])
    HDL = float(line[7])
    region = int(line[3])
    result_final = score2 (sex, age, smoking_, SBP, tchol, HDL, region)
    results['cid1'].append(result_final)

results ['cid2'] = []
for line in data: # cid2
    cols_cid2 = [8,9,10,11,12,13,14]
    if any(line[col] == 'NA' for col in cols_cid2):
        results['cid2'].append('NA')
        continue
    sex = int(line[8])
    age = int(line[9])
    smoking_ = line[11].strip().lower() == 'true'
    SBP = float(line[12])
    tchol = float(line[13])
    HDL = float(line[14])
    region = int(line[10])
    result_final = score2 (sex, age, smoking_, SBP, tchol, HDL, region)
    results['cid2'].append(result_final)

results ['cid3'] = []
for line in data: # cid3
    cols_cid3 = [15,16,17,18,19,20,21]
    if any(line[col] == 'NA' for col in cols_cid3):
        results['cid3'].append('NA')
        continue
    sex = int(line[15])
    age = int(line[16])
    smoking_ = line[18].strip().lower() == 'true'
    SBP = float(line[19])
    tchol = float(line[20])
    HDL = float(line[21])
    region = int(line[17])
    result_final = score2 (sex, age, smoking_, SBP, tchol, HDL, region)
    results['cid3'].append(result_final)

fin = []

for i in range(len(data)):
    id_col0 = data[i][0]
    
    cid1_res = results['cid1'][i] or 0
    cid2_res = results['cid2'][i] or 0
    cid3_res = results['cid3'][i] or 0
    fin.append((id_col0, 'cid1', cid1_res))
    fin.append((id_col0, 'cid2', cid2_res))
    fin.append((id_col0, 'cid3', cid3_res))


with open ("../../results/score2/patient_cid_score2.tsv", "w", newline = '') as outfile:
    writer = csv.writer(outfile)
    writer.writerow(['ID','CID', 'result'])

    for id_col0, cid_name, result_final in fin:
        writer.writerow([id_col0, cid_name, result_final])

