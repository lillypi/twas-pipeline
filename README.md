TWAS Snakemake Pipeline
========================
Created by LSA on 7/24/2025

For reproducible twas analyses using GTExv8 tissues; refactored code from the
[Gusev Lab FUSION Tutorial](http://gusevlab.org/projects/fusion).

This code will download the necessary files to run FUSION TWAS, modify the GWAS
summary stats, and then run the FUSION association and condition analyses
R scripts. It will also output a SMR (Summmary-data-based Mendelian Randomization) 
file that can be uploaded to the Yang Lab's Online Portal for eQTL analysis.

Quick Start
-----------

1) Create conda environment

`mamba env create -f twas_env.yaml`

2) Activate conda environment

`conda activate twas_env`

3) Modify the config.yaml script

- make sure to **add your gwas summary stats file** to the data/ directory. see below for example.
- add in URLs for downloadable files
- choose favorite chr and tissues of interest

4) Create a diretory and put your gwas summary stats in - see below example

`mkdir data/`
`cd data/`
*add data here*

5) Run snakemake (use `which snakemake`)

`snakemake -j 4`

- you can use the `snakemake -np` argument to check the rules

also you can check out the `filegraph.png` file to see what the inputs/outputs are in a slightly cooler DAG.

GWAS Summary Stats Example
--------------------------

```
    #CHROM	POS	ID	REF	ALT	PROVISIONAL_REF?	A1	OMITTED	A1_CASE_CT	A1_CTRL_CT	CASE_ALLELE_CT	CTRL_ALLELE_CT	A1_FREQ	A1_CASE_FREQ	A1_CTRL_FREQ	FIRTH?	BETA	SE	P	ERRCODE
    2	10610	2:10610:G:A	G	A	N	A	G	77.9164	2332.23	4426	131808	0.0176912	0.0176043	0.0176941	N	0.00600425	0.137212	0.965097	.
    2	10797	2:10797:C:T	C	T	N	T	C	61.0444	1734.05	4426	131808	0.0131765	0.0137922	0.0131558	N	0.0403127	0.135446	0.765985	.
    2	11336	2:11336:C:G	C	G	N	G	C	95.2361	2945.35	4426	131808	0.0223189	0.0215174	0.0223458	N	-0.0358174	0.109617	0.743858	.
```
