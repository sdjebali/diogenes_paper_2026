# clinical_smoking_data_merging.py
# merges the clinical tsv file with the simple smoking status tsv file
# based on the patient id
# be careful: this script is not generic as it takes in the relative paths to the input and output files
# (relative to where the script is run)

# usage example
# basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
# module load devel/python/Python-3.11.1
# cd $basedir/scripts/score2
# python3 clinical_smoking_data_merging.py 

# smoking status tsv file is like this
# identifier    qdp0220
# 1-001-1       No
# 1122 (2 fields)

# simple clinical tsv file is like this
# SUBJID        Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol  cid2.fast.hdlc  cid3.fast.chol     cid3.fast.hdlc
# 1-001-2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976
# 623 (11 fields)

# output file will be like this
# SUBJID        Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol  cid2.fast.hdlc  cid3.fast.chol     cid3.fast.hdlc  qdp0220
# 1-001-2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976No
# 623 (12 fields)

import csv

# Dictionary to store data from smoking_data_simple.csv
donnees_f2 = {}
# read file 2 = simple smoking status file
with open ('../../results/score2/smoking_data_simple.csv', 'r', newline = '', encoding = 'utf-8') as f2:
    reader2 = csv.DictReader(f2, delimiter='\t')
    # removing unnecessary spaces
    reader2.fieldnames = [col.strip() for col in reader2.fieldnames]
    colums2 = reader2.fieldnames
    # traversal of the lines of file 2
    for line in reader2 :
        # Store each row in the dictionary with the key 'SUBJID'
        donnees_f2[line['SUBJID']] = line

# read file1 = simple clinical file and create a new file to store the merged values
with open ('../../results/score2/simple_clinical_data.tsv', 'r', newline = '', encoding = 'utf-8') as f1, \
open('../../results/score2/clinical_and_smoking_data.tsv', 'w', newline = '', encoding = 'utf-8') as outfile:
    reader1 = csv.DictReader (f1, delimiter = '\t')
    colums1 = reader1.fieldnames
    reader1.fieldnames = [col.strip() for col in reader1.fieldnames]
    # create the final column list for the merged file, all columns from file 1 + those from file 2 except the 'SUBJID' colums
    merged_columns = colums1 + [col for col in colums2 if col != 'SUBJID']
    # create the file for the merged lines
    writer = csv.DictWriter(outfile, fieldnames = merged_columns, delimiter='\t')
    # write the header
    writer.writeheader()
    for line1 in reader1:
        # retrieve the join key value
        id_val = line1['SUBJID']
        # if the value exists in the dictionary of file 2
        if id_val in donnees_f2:
            # merge the two dictionaries 
            merged_line = {**line1, **{item[0]: item[1] for item in donnees_f2[id_val].items() if item[0] != 'SUBJID'}}
            # write the merged line to the output file
            writer.writerow(merged_line)
