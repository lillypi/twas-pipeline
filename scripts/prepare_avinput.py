'''
Prepare the input file for ANNOVAR from GWAS summary statistics.
Created by Lilly Shatford-Adams on 7/24/2025.

Changelog:
- 7/24/2025: Initial version.
- 7/28/2025: Modified script to save columns necessary for a SMR output file when running ANNOVAR. Added columns: A1_FREQ, P.
'''

# load libraries
import pandas as pd
import argparse

# set up arguments
parser = argparse.ArgumentParser(description='prepare_avinput.py: convert GWAS summary stats file to ANNOVAR input format to extract rsID and format for FUSION TWAS analysis.')
parser.add_argument('--input_file', help='GWAS summary statistics file')
parser.add_argument('--output_file', help='Output file name for annovar input')
parser.add_argument('--chr_of_interest', type=int, help='Chromosome of interest (single value int)')

# parse the arguments
args = parser.parse_args()

# prep using pandas to get annovar-ready input file
df = pd.read_csv(args.input_file, sep='\t')
df.head()

# extract CHROM, START, END, REF, ALT
avinput_df = df[['#CHROM', 'POS', 'REF', 'ALT', 'A1_FREQ', 'BETA', 'SE', 'P', 'ID']].copy()
avinput_df.head()

# manually impute Z-score (Beta/SE)
avinput_df['Z-SCORE'] = avinput_df['BETA']/avinput_df['SE']
avinput_df.head()

# only-Chr-of-interest
chrom_of_interest_subset_df = avinput_df[avinput_df['#CHROM'].astype(int) == args.chr_of_interest]
avinput_df = chrom_of_interest_subset_df.copy()
avinput_df

# set END = POS (it's the same because SNP)
avinput_df.insert(2, 'END', avinput_df['POS'])

# rename columns to match .avinput expectations
avinput_df.columns =  ['CHROM', 'POS', 'END', 'REF', 'ALT', 'A1_FREQ', 'BETA', 'SE', 'P', 'ID', 'Z-SCORE']
avinput_df.head()

# save as csv file - this is the FINAL input file for for annovar!
avinput_df.to_csv(args.output_file, sep='\t', header=True, index=False)
