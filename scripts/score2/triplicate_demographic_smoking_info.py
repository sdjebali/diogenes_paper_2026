# triplicate_demographic_smoking_info.py
# triplicates the demographic and smoking related columns to have 3 blocks, one for each cid, 
# and also get the columns in the correct order
# be careful: this script is not generic as it takes in the relative paths to the input and output files 
# (relative to where the script is run)

# example of usage
# basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
# module load devel/python/Python-3.11.1
# cd $basedir/scripts/score2
# python3 triplicate_demographic_smoking_info.py

# input file is like this
# region	code_patient	sex	Age	cid1.sbp	cid2.sbp	cid3.sbp	cid1.fast.chol	cid1.fast.hdlc	cid2.fast.chol	cid2.fast.hdlc	cid3.fast.chol	cid3.fast.hdlc	qdp0220
# 1	001	2	42	120.5	103	122.5	2.884000063	0.629999995	4.494999886	1.24000001	4.801000118	1.149999976	0
# 623 (14 fields)

# output file is like this
# code_patient	sex	Age	region	qdp0220	cid1.sbp	cid1.fast.chol	cid1.fast.hdlc	sex_1	Age_1	region_1	qdp0220_1	cid2.sbp	cid2.fast.chol	cid2.fast.hdlc	sex_2	Age_2region_2	qdp0220_2	cid3.sbp	cid3.fast.chol	cid3.fast.hdlc
# 001	2	42	1	0	120.5	2.884000063	0.629999995	2	42	1	0	103	4.494999886	1.24000001	2	42	1	0	122.5	4.801000118	1.149999976
# 623 (22 fields)

import csv

# colums to mulplicate and how many copies to create
multiply_colums = {
    "region" : 2,
    "sex" : 2,
    "Age" : 2,
    "qdp0220" : 2
}

# open the original TSV file for reading
with open ("../../results/score2/demographic_clinical_smoking_data.tsv", "r", newline='', encoding= 'utf-8') as infile, \
open ("../../results/score2/patient_data_each_cid_for_score2.tsv", "w", newline = '') as outfile:
    reader = csv.DictReader(infile, delimiter = "\t")

    data= []
    # process each change of the TSV 
    for change in reader:
        # for each colums to duplicate
        for col, factor in multiply_colums.items():
            # create the number of copies
            for i in range (1, factor + 1):
                new_col = f"{col}_{i}" # change the name of the new colums copy
                change[new_col] = change[col] # copy the original colum value
        data.append(change) # store the new colums
    # define the order of the colums in output file
    new_order = ["code_patient", "sex", "Age", "region", "qdp0220", "cid1.sbp", "cid1.fast.chol", "cid1.fast.hdlc", "sex_1", "Age_1", "region_1", "qdp0220_1", "cid2.sbp", "cid2.fast.chol", "cid2.fast.hdlc", "sex_2", "Age_2", "region_2", "qdp0220_2", "cid3.sbp", "cid3.fast.chol", "cid3.fast.hdlc"]
    writer = csv.DictWriter (outfile, fieldnames = new_order, delimiter="\t")
    writer.writeheader()
    writer.writerows(data)
