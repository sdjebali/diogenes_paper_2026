# smoking_data_formatting.py
# keep only the column about smoking status for each patient
# be careful: this script is not generic as it takes in the relative paths to the input and output files
# (relative to where the script is run)

# usage
# basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
# module load devel/python/Python-3.11.1
# cd $basedir/scripts/score2
# python3 smoking_data_formatting.py > ../../results/score2/smoking_data_simple.tsv

# input file is like this
#########################
# ;identifier;agender;partner;qdp0220;qdp0221;qdp0222;qdp0223;qdp0224;qdp0225;qdp0226;qdp0227;qdp0228;qdp0229;qdp0230;qdp0231;qdp0232
# 1;1-001-1;Male;1 UM - NL;No, I've never smoked;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA;NA
# 1 (1 fields)
# 197 (4 fields)
# 899 (7 fields)
# 25 (8 fields)

# output file is like this
##########################
# identifier    qdp0220
# 1-001-1       No
# 1122 (2 fields)

# import csv library
import csv 

# define columns to keep
keep_colums = ['identifier','qdp0220'] 

# open the input file in read mode and the output file in write mode
# in fact does not work since what is written is on standard output
with open('../../data/smoking_data.csv', 'r', newline='', encoding='utf-8') as infile, \
open('../../results/score2/smoking_data_simple.tsv', 'w', encoding='utf-8') as outfile: #creating a new file in write mode
    line = infile.readlines() 
    #remove the header and separate the columns using tabs instead of semicolons
    header = line[0].strip().split(";")

    i = [] # indices of the columns to keep
    # traversing the columns one by one
    for name in keep_colums:
        if name in header:
            i.append(header.index(name)) #add the index to the column if it is present
        else:
            raise ValueError (f"column '{name}'does not exist")
    # display header     
    header_filtered = [header[indices] for indices in i]
    # rename the header to match the other file (apparently does not work)
    if header_filtered[0] == 'identifier':
        header_filtered[0] = 'SUBJID'
    outfile.write("\t".join(header_filtered) + '\n')

    # display only the columns to be selected   
    print("\t".join(keep_colums))
    # data path without header
    for line in line [1:]:
        values = line.strip().split(";")
        selection = [values[indices].split(',')[0] for indices in i ] # separation of the 2 given values ​​to keep only yes/no 
        # selection of values ​​relative to the kept headers
        outfile.write("\t".join(selection) + '\n') # redirect values ​​to a file

        print("\t".join(selection)) # display values ​​in a new file
    