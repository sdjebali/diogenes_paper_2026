# add_region_and_split_subid.py
# separates the first column (subjid) of the table into 3 different columns, 
# name them distinctly and modify the contents of the region column to have 
# numbers between 1 and 4 which correspond to the risk of the region
# be careful: this script is not generic as it takes in the relative paths to the input and output files
# (relative to where the script is run)

# example of usage
# basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
# module load devel/python/Python-3.11.1
# cd $basedir/scripts/score2
# python3 add_region_and_split_subjid.py

# input file is like this
# SUBJID        Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol  cid2.fast.hdlc  cid3.fast.chol     cid3.fast.hdlc  qdp0220
# 1-001-2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976No
# 623 (12 fields)

# output file is like this
# region        code_patient    sex     Age     cid1.sbp        cid2.sbp        cid3.sbp        cid1.fast.chol  cid1.fast.hdlc  cid2.fast.chol     cid2.fast.hdlc  cid3.fast.chol  cid3.fast.hdlc  qdp0220
# 1     001     2       42      120.5   103     122.5   2.884000063     0.629999995     4.494999886     1.24000001      4.801000118     1.149999976        0
# 623 (14 fields)

import csv
import re

input_file = '../../results/score2/clinical_and_smoking_data.tsv'
output_file = '../../results/score2/demographic_clinical_smoking_data.tsv'

# Regex pattern to capture three groups separated by dash with optional spaces
pattern = r'^\s*(.*?)\s*-\s*(.*?)\s*-\s*(.*?)\s*$'

with open(input_file, 'r', newline='', encoding='utf-8') as infile, \
     open(output_file, 'w', newline='', encoding='utf-8') as outfile:
    
    reader = csv.DictReader(infile, delimiter='\t') # Create a CSV reader that reads each line as a dictionary
    header = reader.fieldnames # Retrieve the list of column names
    
    first_col = header[0] # Stores the name of the first column, the one you want to split
    last_col = header[11] # Stores the name of the last column
    # mame new columns to create
    new_cols = ['region', 'code_patient', 'sex']
    # create the final list of new columns
    new_fieldnames = new_cols + [col for col in header if col != first_col]

    writer = csv.DictWriter(outfile, fieldnames=new_fieldnames, delimiter='\t')
    # write the header to the output file
    writer.writeheader()
    # scan the lines of the file
    for colums_name in reader:
        valeur = colums_name[first_col] # Get the value of the first column to split
        # Apply regex to extract the three parts
        match = re.match(pattern, valeur)
        #change the region values ​​to have values ​​of 1-4 depending on the risk and smoking to have 0 or 1
        if match:
            parts = list(match.groups())
            if len(parts) > 0:
                if parts[0] in ['1', '2', '3', '6']:
                    parts[0] = '1'
                elif parts[0] in ['4', '5']:
                    parts[0] = '2'
                elif parts[0] == '9':
                    parts[0] = '3'
                elif parts[0] == '7':
                    parts[0] = '4'   
        else:
            # If no match, set empty default values
            parts = ['', '', '']
        # Read the last column
        val = colums_name[last_col].strip().lower()
        if val == 'yes':
            colums_name[last_col] = '1'
        elif val == 'no':
            colums_name[last_col] = '0'
                
        # Create a new dictionary by associating the names of the new columns with the extracted values
        new_colums_name = dict(zip(new_cols, parts))
        for col in header:
            if col != first_col:
                #adds the other columns of the dictionary into the table
                new_colums_name[col] = colums_name[col]
                
        # Write the new columns to the output file
        writer.writerow(new_colums_name)
      
       