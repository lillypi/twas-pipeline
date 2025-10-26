"""
To prepare the input for RMS/FUSION from GWAS summary statistics.
This script will reformat the output to assign the rsIDs and prepare them for FUSION/SMR prepped files.
For Fusion, the columns should be: SNP, A1, A2, Z-SCORE 
For SMR, the columns should be: SNP, A1, A2, freq (A1_freq), b, se, p, n
Created by Lilly Shatford-Adams on 7/28/2025.
"""

#import libraries
import pandas as pd
import argparse

# set up arguments
parser = argparse.ArgumentParser(description="prepare_analysis_input.py: Convert GWAS summary stats to FUSION TWAS input format.")
parser.add_argument('--annovar_df', help='GWAS summary statistics file with rsID')
parser.add_argument('--original_df', help='Original GWAS summary statistics file')
parser.add_argument('--hm3_snplist', help='HapMap3 SNP file (unzipped)')
parser.add_argument('--fusion_outfile', help='FUSION Output file name; ex. .tsv_walleles_fusion_ready')
parser.add_argument('--smr_outfile', help='SMR Output file name; ex. .tsv_walleles_smr_ready')
# parse the arguments
args = parser.parse_args()

# read the parsed arguments as dataframes
original_df = pd.read_csv(args.original_df, sep='\t', low_memory=False)
annovar_df = pd.read_csv(args.annovar_df, sep='\t', low_memory=False, header=1) # sets the "real" columns
hm3_df = pd.read_csv(args.hm3_snplist, sep='\t', low_memory=False)

# find the rsID automatically from the annovar columns
for col in annovar_df.columns:
    val = annovar_df.iloc[2][col]
    if isinstance(val, str) and val.startswith('rs'):
        annovar_df.rename(columns={col: 'rsID'}, inplace=True)
        break

# merged the original_df and the annovar_df based on the ID column (2:10610:G:A); keeping original_df columns
merged_df = pd.merge(original_df, annovar_df[['ID', 'rsID', 'Z-SCORE']], left_on='ID', right_on='ID', how='left')

# merge the two dataframes on their respective ID columns; use 'inner' join to keep only matching SNPs
merged_df = pd.merge(merged_df, hm3_df, left_on='rsID', right_on='SNP', how='inner')

# # drop the hm3-specific columns that are not needed (A1,A2) and the avsnp151 column because it is redundant
merged_df.drop(columns=['rsID', 'A1_y', 'A2'], inplace=True)

final_merged_df = merged_df.copy()

# ensure that there are only SNPs that are NOT na (hm3 validated SNPs kept)
final_merged_df=final_merged_df[final_merged_df.SNP.notna()]

###FUSION####
"""Prepare the dataframe for FUSION"""

# making the merged_df into the prep_FUSION_df
prep_FUSION_df = final_merged_df.copy()
prep_FUSION_df_clean = prep_FUSION_df[['SNP', 'ALT', 'REF', 'Z-SCORE']]

# rename the columns to match the FUSION association test expectations
prep_FUSION_df_clean = prep_FUSION_df_clean.rename(columns={'SNP':'SNP', 
                                                            'ALT':'A1', 
                                                            'REF':'A2', 
                                                            'Z-SCORE':'Z'})
# add the N column for the FUSION association test
prep_FUSION_df_clean['N'] = prep_FUSION_df_clean.shape[0] # total number of samples


# save the final file for the FUSION association test
fusion_df = prep_FUSION_df_clean.copy()
fusion_df.to_csv(args.fusion_outfile, sep='\t', index=False)

###SMR####
"""Prepare the dataframe for SMR"""
# making the merged_df into the prep_SMR_df
prep_SMR_df = merged_df.copy()
prep_SMR_df_clean = prep_SMR_df[['SNP', 'ALT', 'REF', 'A1_FREQ', 'BETA', 'SE', 'P']]

# rename the columns to match the FUSION association test expectations
prep_SMR_df_clean = prep_SMR_df_clean.rename(columns={'SNP':'SNP', 
                                                      'ALT':'A1', 
                                                      'REF':'A2',
                                                      'A1_FREQ':'freq',
                                                      'BETA':'b',
                                                      'SE':'se',
                                                      'P':'p'})
# add the N column
prep_SMR_df_clean['n'] = prep_SMR_df_clean.shape[0] # total number of samples

# # save the final file for SMR analysis test
smr_df = prep_SMR_df_clean.copy()
smr_df.head()
smr_df.to_csv(args.smr_outfile, sep='\t', index=False)