This is a repository to reproduce the multiomics analyses done on the clinical and transcriptomic (long and small gene expression) data of the [diogenes](https://cordis.europa.eu/article/id/89187-a-multipronged-attack-on-obesity) project in 2026, at INSERM (I2MC, IRSD).

This is a collaboration between:
- the biologists Laurie Frances, Nathalie Viguerie, and Cédric Moro from I2MC
- the bioinformatician Sarah Djebali from IRSD
- the biostatistician Sébastien Déjean from Toulouse University and IMT

The diogenes project investigates the effect of a low-calorie diet (LCD) (from inclusion time called CID1, to end of LCD called CID2) followed by different kinds of diets (dietary intervention also called DI, from CID2 to CID3) on the metabolism of a cohort of obese people from 8 different centers in Europe. 

In particular this project generated at the three above mentionned time points CID1, CID2 and CID3:
- expression of long genes in adipose tissue using quantseq
- expression of small genes (including miRNAs) in adipose tissue using miRNA array
- clinical data (cholesterol level, CRP, blood pressure, Matsuda, adiponectin, fat mass, BMI, etc) 

On the other hand, a recent predictor of 10 year cardiovascular risk, called SCORE2, was developped taking into account anthropomorphic variables such as sex, age, region and smooking status, and clinical variables such as systolic blood pressure, fasting cholesterol and fasting HDL. Following the formula indicated [here](https://www.mdcalc.com/calc/10499/systematic-coronary-risk-evaluation-score2#when-to-use) we developed a python program to compute the SCORE2 for any individual (see this repo for the python code).

The idea of the diogenes project data re-analysis, is to see how the evolution of long and small gene expression in adipose tissue, and the evolution of different clinical variables (Fat Mass, Waist circonference, CRP, ISI-Matsuda, adiponectin) after LCD co-vary together and are associated to SCORE2 at CID3.

For this we used [mixomics](https://mixomics.org/) and in particular the block (sparse) PLS function to take as input three blocks of data:
- delta expression of long genes between CID2 and CID3
- delta expression of small genes between CID2 and CID3
- delta var for the 5 above variables and SCORE2 at CID2
and the SCORE2 at CID3 as the dependant variable.

Requiring all these data to be available for an individual led to a cohort of 66 patients, from 5 centers out of the 8 initial ones, and having followed the 5 possible diets between CID2 and CID3.

This analysis was done for all 66 patients.

More precisely the analyses were done in the following order:
- normalise CID2 and CID3 long gene expression using LOESS
- obtain a file with all the necesary information for `mixomics` block.PLS
- use mixomics block.PLS on these data and get variable and individual plots 
- use mixomics block.sPLS on these data asking for the 2000 most contributing long genes and the 20 most contributing small genes and all the clinical variables, on the two first components, and get the variable and individual plots as well as the loading and the network plots (connections between top contributing long and small genes)
- for each component, perform GO term enrichment analysis on the 2000 most contributing long genes and visualise the results with barplots
- for each component, perform GO term enrichment analysis on the expressed long genes that are targets of the 20 most contributing small genes and visualise the results with barplots
- for each component, compute the intersection between the 2000 most contributing long genes and the expressed long genes that are targets of the 20 most contributing small genes
- on this intersection
  - check whether this is more than expected by chance
  - perform GO term enrichment analysis
  - visualise the results with barplots


Note that: 
- patient ids are usually in the form: `center <delim> subjectid <delim> sex` where delim is either `-` or `_`
- sample ids are usually in the form : `patientid <delim> cidno` where delim is either `-` or `_`
- there are 13 files in the `data` directory that were obtained beforehand and that are needed for the whole process:
  - `patients_with_quantseqexpr_cid23.txt` which is a 1 column file without header that includes the ids (with `_`) of the patients with quantseq long gene expression at cid2 and cid3 
  - `patients_with_mirnaexpr_cid23.txt` which is a 1 column file without header that includes the ids (with `_`) of the patients with small rna array expression at cid2 and cid3
  - `cleaned_count.patientsok.cid23.okheader.tsv.gz` which is a `tsv.gz` file with header that has for each long gene (in row) and each cid2 and cid3 experiment (in column, provided with the patient id and the cid number), the raw quantseq read count for the gene in the experiment
  - `DiOGenes_microRNA_Arrays_data_allcids.tsv.gz` which is a `tsv.gz` file with header that has for each small gene (in row) its expression in the different samples (in columns, with `-` in id)
  - `quantseq.wo27patients.cid23.lid.init.forde.tsv` which is a `tsv` file of 2 columns without header that gives the correspondance between old (like `10052_2`) and new (like `cid2_rep1`) for quantseq samples at cid2 and cid3
  - `622.subjects.metadata.tsv` which is a `tsv` file with header that has basic information about the initial patients
  - `622.subjects.phenotypes.okheader.tsv` whis is a `tsv` file with header that has all initial clinical data on all the patients
  - `patientsok_clinical.tsv` which is a `tsv` file with header that has for each patient with all necessary clinical data as rows the different clinical data
  - `smallrna.id.simpleid.tsv` which is a tsv file of 2 columns without header that gives the correspondance between long and small small gene ids
  - `miRTarBase_MTI.tsv.gz` which is the mirtarbase mirna-gene links 
  - `block.spls.quant.allgn.txt` which is a 1 column file with the universe of 13k expressed long gene ids
  - `block.spls.quant.allgn.id.bt.name.tsv` which is the same but with ensid, biotype and gene name, to be used in the GO analysis of top spls long genes
  - `block.spls.mirna.allgn.targets.expr.gnid.txt` which is the the universe of 11k expressed long genes also found in mirtarbase (ensids in the 1 column file), to be used in the GO analysis of expressed targets of top spls small genes
  - `block.spls.mirna.allgn.targets.expr.gnname.txt` which is the same but with gene names
  - `smoking_data.csv` which is the smoking status of the patients at cid1

I am working on the genotoul slurm cluster, on an `R` environment managed by collaborators but the versions of the packages used are provided at the end of the R reports.

Here on the cluster, I am getting an interactive node for 10 hours with 8G of ram, setting the base directory (for instance this repository) and then loading the module to get `R` version 4.3.1:

```
srun --x11 --mem=8G --time=10:00:00 --pty bash
basedir=~/bridge/workspace/sdjebali/papers/diogenes_paper_2026
module load statistics/R/4.3.1
``` 

# Score2 computation for each patient and each cid

Look in:
- `$basedir/scripts/score2/score2.computation.md` for the score2 computation for each patient and each cid
- `$basedir/results/score2` for the result files

# Matrix of long gene expession difference between cid2 and cid3

This includes:
- normalisation of long gene expression across all cid2 and cid3 quantseq experiments
- filtering for genes with more than 10% zeros
- computing for each gene the normalised difference between its expression at cid2 and cid3 

Look in `$basedir/scripts/long/long.gene.matrix.md`

Results are stored in `$basedir/results/long`

# Matrix of small gene expression difference between cid2 and cid3

Look in `$basedir/scripts/small/small.gene.matrix.md`

Results are stored in `$basedur/results/small`

# Matrix of clinical variable difference between cid2 and cid3

It involves filtering, formatting, scaling and computing normalised delta of clinical variables

Look in `$basedir/scripts/clinical/clinical.data.matrix.md`

Results are stored in `$basedir/results/clinical`


# Formatting and gathering long and small gene delta expressions and clinical data

Look in `$basedir/scripts/gathering/formatting_and_gathering.md`

Results are stored in `$basedir/results/gathering`

# `mixomics block.(s)PLS` analyses 

Note: includes intersection between 2000 best long and expressed targets of 20 best small of comp1

Look in `scripts/mixomics/block.PLS.md` 

Results are stored in `results/mixomics`

# GO term enrichment for the 2000 sPLS comp1 top contributing long genes

Run `scripts/go.analysis/long/go.analysis.long.md`

Results are stored in `results/go.analysis/long`

Visualisation can be found at `results/go.analysis/visualisation`

# GO term enrichment for the expressed targets of the 20 sPLS comp1 top contributing small genes

Run `scripts/go.analysis/small/go.analysis.small.md`

Results are stored in `results/go.analysis/small`

Visualisation can be found at `results/go.analysis/visualisation`

# GO term enrichment for long genes common between the above two analyses

Run `scripts/go.analysis/common/go.analysis.common.md`

Results are stored in `results/go.analysis/common`

Visualisation can be found at `results/go.analysis/visualisation`





