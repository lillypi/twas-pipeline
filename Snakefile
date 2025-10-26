 """
Snakemake workflow for FUSION TWAS analysis.
# Created by Lilly Shatford-Adams on 7/24/2025

Changelog:
- 07/24/2025: initial version
- 07/29/2025: optimized to output a smr_ready file to be uploaded into the Yang lab Portal for SMR analysis.
- 07/30/2025: cleanup and added a 'run' config to provide a named folder including all the analysis-generated data.
"""

# set global variables
configfile: "config.yaml"
tissues = config["tissues"]
run = config["run_name"]

# workflow
rule all:
        input:
                f"analysis-{run}" # run-specific directory holding all the outputs

                # expand("twas-output/{tissue}_association_results.dat", tissue=tissues), # association analysis
                # "twas-output/all_twas_nofilter_significant.dat.conditional", # conditional analysis
                # "data-wrangling/gwas_summary_stats.tsv_walleles_smr_ready", # smr-ready file

                # "fusion_twas-master", # FUSION package
                # "plink2r", # plink2R package
                # "ldref", # LD reference files
                # "data/w_hm3.snplist" # w_hm3.snplist file
                # expand("weights/{tissue}/.done", tissue=tissues)

                #"data-wrangling/gwas_summary_stats_test_chr2_only.avinput",
                #"data-wrangling/annotated_output.hg38_multianno.txt",
                #"data-wrangling/gwas_summary_stats_chr2.tsv_walleles_fusion_ready",

rule install_fusion:
        """
        To download the FUSION TWAS files from GitHub.
        Will include the association and conditional analyses scripts.
        Moving to remove the branch name.
        """
        output:
                fol=directory("fusion_twas-master"),
                fil="fusion_twas-master/.done" # hidden output
        log:
                "logs/downloads/fusion.log"
        params:
                fusion_url=config["fusion_url"]
        shell:
                """
                wget -q {params.fusion_url} -O fusion-master.zip
                unzip -q fusion-master.zip
                touch {output.fil}
                rm fusion-master.zip
                """

rule install_plink2r:
        """
        To download plink2R, a package for reading PLINK files in R.
        Necessary for FUSION TWAS.
        """
        output:
                fol=directory("plink2r"),
                fil="plink2r/.done" # hidden output
        log:
                "logs/downloads/plink2r.log"
        shell:
                """
                mkdir -p plink2r
                Rscript -e 'if (!requireNamespace("plink2R", quietly=TRUE)) devtools::install_github("gabraham/plink2R/plink2R")'
                touch {output.fil}
                """

rule download_ldref:
        """
        To download the LD reference files from the Broad Institute.
        Use tar -j flag for the .bz2 file.
        """
        output:
                fol=directory("ldref"),
                fil="ldref/.done" # hidden output
        log:
                "logs/downloads/ldref.log"
        params:
                ldref_url=config["ldref_url"]
        shell:
                """
                mkdir -p ldref
                wget -q {params.ldref_url} -O LDREF.tar.bz2
                tar -xjf LDREF.tar.bz2 -C ldref
                rm LDREF.tar.bz2
                touch {output.fil}
                """

rule download_hm3_snplist:
        output:
                "data/w_hm3.snplist"
        log:
                "logs/downloads/hm3_snplist.log"
        params:
                hm3_snplist_url=config["hm3_snplist_url"]
        shell:
                """
                mkdir -p data
                wget -q {params.hm3_snplist_url} -O data/tmp_w_hm3.snplist.gz
                gunzip -c data/tmp_w_hm3.snplist.gz > {output}
                rm data/tmp_w_hm3.snplist.gz
                touch {output}     
                """

rule download_weights:
        """
        Download all the GTEx v8 weights for FUSION TWAS.
        """
        output:
                fol=directory("weights/{tissue}"),
                fin="weights/{tissue}/.done", # hidden output
                pos="weights/{tissue}/{tissue}.nofilter.pos" # hidden output
        params:
                tissue_url=lambda wildcards: config["weight_url"].format(tissue=wildcards.tissue)

        log:
                "logs/download_weights/{tissue}.log"
        shell:
                """
                mkdir -p weights/{wildcards.tissue}
                wget -q {params.tissue_url} -O weights/tmp_{wildcards.tissue}.tar.gz
                tar -xzf weights/tmp_{wildcards.tissue}.tar.gz -C weights/{wildcards.tissue}
                rm weights/tmp_{wildcards.tissue}.tar.gz
                touch {output.fin} {output.fol} {output.pos}
                """

rule data_munging_gwas_for_annovar:
        """
        To create a subset of the GWAS summary stats for chromosome of interest only - configured in config.yaml.
        This will create an avinput file for ANNOVAR.
        The avinput file will contain the following columns:
        - CHROM
        - POS
        - END (same as POS)
        - REF
        - ALT
        - A1_FREQ (allele frequency of the effect allele)
        - BETA (effect size)
        - SE (standard error of the effect size)
        - P (p-value)
        - ID (SNP ID)
        - Z-SCORE (calculated as BETA/SE)
        """
        input:
                data=config["gwas_summary_stats_file"] # GWAS summary stats file (original)
        output:
                "data-wrangling/gwas_summary_stats.avinput"
        log:
                "logs/wrangling/subset_chr_only_gwas.log"
        shell:
                """
                python scripts/prepare_avinput.py \
                        --input_file {input.data} \
                        --output_file {output} \
                        --chr_of_interest {config[chromosome]} > {log} 2>&1
                """

rule run_annovar_on_gwas_sumstats:
        """ 
        To get the rsIDs and annotations for the GWAS summary stats.
        """
        input:
                "data-wrangling/gwas_summary_stats.avinput" # GWAS summary stats file formatted for AnnoVar
        output:
                "data-wrangling/annotated_output.hg38_multianno.txt",
        log: 
                "logs/wrangling/annovar.log"
        shell:
                """
                module load annovar
                /usr/local/apps/annovar/2020-06-08/table_annovar.pl {input} /fdb/annovar/current/hg38/ \
                                                                        --buildver hg38 \
                                                                        --remove --protocol refGene,avsnp151 \
                                                                        --operation g,f --nastring '.' --otherinfo \
                                                                        --outfile data-wrangling/annotated_output > {log} 2>&1
                """
                
rule data_munging_for_further_analysis:
        """
        To prepare the GWAS summary stats for the FUSION and SMR analyses.
        """
        input:
               annovar_df= "data-wrangling/annotated_output.hg38_multianno.txt", # annotated with rsID gwas file
               original_df= config["gwas_summary_stats_file"], # original GWAS summary stats
               hm3_snplist= "data/w_hm3.snplist" # hm3 snplist
        output:
                fusion="data-wrangling/gwas_summary_stats.tsv_walleles_fusion_ready",
                smr="data-wrangling/gwas_summary_stats.tsv_walleles_smr_ready"
        log:
                "logs/wrangling/prepare_analysis_input.log"
        shell:
                """
                python scripts/prepare_analysis_input.py \
                        --annovar_df {input.annovar_df} \
                        --original_df {input.original_df} \
                        --hm3_snplist {input.hm3_snplist} \
                        --fusion_outfile {output.fusion} \
                        --smr_outfile {output.smr} > {log} 2>&1
                """


rule twas_association_analysis:
        """
        Run the FUSION TWAS association analysis.
        Transcriptome-Wide Association Studies (TWAS) identifies gene-trait associations using eQTL data & gwas summary statistics.
        This version is configured to do a local sweep of your chromosome-of-interest (configurable).
        It works with GTExv8 expression weights.
        """
        input:
                weights_downloaded="weights/{tissue}/.done", # ensure weights are downloaded
                fusion_downloaded="fusion_twas-master/.done", # ensure FUSION package is downloaded
                ldref_downloaded="ldref/.done", # ensure LD reference files are downloaded
                plink2R_downloaded="plink2r/.done", # ensure plink2R package is downloaded
                gwas="data-wrangling/gwas_summary_stats.tsv_walleles_fusion_ready", # fusion-prepared tsv gwas file
                weights=lambda wildcards:f"weights/{wildcards.tissue}/{wildcards.tissue}.nofilter.pos", # pointing-to-weights file
                weights_dir=lambda wildcards: f"weights/{wildcards.tissue}", # weights directory
                ldref_dir='ldref'
        output:
                "twas-output/{tissue}_association_results.dat"
        log:
                "logs/twas_association_analysis/{tissue}.log"
        shell:
                """
                Rscript -e 'library(plink2R)'
                Rscript fusion_twas-master/FUSION.assoc_test.R \
                        --sumstats {input.gwas} \
                        --weights {input.weights} \
                        --chr {config[chromosome]} \
                        --weights_dir {input.weights_dir} \
                        --ref_ld_chr {input.ldref_dir}/LDREF/1000G.EUR. \
                        --out {output} > {log} 2>&1
                """

rule get_twas_significant_hits:
        """
        Get the significant TWAS hits from the association results.

        Will output all hits AND hits filtered to only include p<0.05.
        """
        input:
                files=expand("twas-output/{tissue}_association_results.dat", tissue=tissues) # each twas association results file
        output:
                unfiltered="twas-output/all_twas_nofilter_significant.dat",
                filtered="twas-output/all_twas_nofilter_significant_filtered.dat"
        log:
                "logs/get_twas_significant_hits.log"
        shell:
                """
                # make the unfiltered file
                head -n 1 {input.files[0]} > {output.unfiltered}
                tail -n +2 -q {input.files} | grep -v -x "$(head -n 1 {input.files[0]})" >> {output.unfiltered}

                # filter for significant hits with P-value < 0.05
                awk -F'\t' '$NF < 0.05 {{print $0}}' {output.unfiltered} > {output.filtered}
                
                # output the counts to the log file
                echo "Found $(wc -l < {output.unfiltered}) significant twas hits" > {log}
                echo "Found $(wc -l < {output.filtered}) significant twas hits with P-value < 0.05" >> {log}
                """

rule twas_conditional_analysis:
        """
        Run the FUSION TWAS conditional analysis.
        Conditional analysis, aka Joint analysis, identifies multiple associated features in a locus and then asks if they are conditionally independent.
        The analysis takes into consideration the correlation of nearby genes and identifies which is the MOST involved/strongest (due to LD) of the hits.
        """
        input:
                gwas="data-wrangling/gwas_summary_stats.tsv_walleles_fusion_ready", # fusion-ready file
                significant_twas_hits="twas-output/all_twas_nofilter_significant.dat", # significant twas results file
                ldref_dir='ldref'
        output:
                "twas-output/all_twas_nofilter_significant.dat.conditional"
        log:
                "logs/twas_conditional_analysis/twas_conditional_analysis.log"
        shell:
                """
                Rscript -e 'library(plink2R)'
                Rscript fusion_twas-master/FUSION.post_process.R \
                        --sumstats {input.gwas} \
                        --input {input.significant_twas_hits} \
                        --ref_ld_chr {input.ldref_dir}/LDREF/1000G.EUR. \
                        --chr {config[chromosome]} \
                        --plot \
                        --locus_win {config[locus_window_size]} \
                        --out {output} > {log} 2>&1
                        
                if [ ! -s {output} ]; then
                        echo "NO TISSUES FOUND TWAS CONDITIONAL HITS" > {output}
                fi
                if [ ! -s {output}.plot.pdf ]; then
                        echo "NO PLOT GENERATED" > {output}.plot.pdf
                fi
                """

rule move_all_output_to_final_dir:
        """
        Moving all the output into their own directory; easier for multi-run configuration.
        """
        input:
                hidden1="twas-output/all_twas_nofilter_significant.dat.conditional", # conditional analysis (hidden)
                hidden2="data-wrangling/gwas_summary_stats.tsv_walleles_smr_ready", # smr-ready file (hidden)
                hidden3=expand("twas-output/{tissue}_association_results.dat", tissue=tissues), # association analysis (hidden)
        output:
                directory(f"analysis-{run}")
        shell:
                """
                mkdir -p {output}
                mv data-wrangling/ twas-output/ logs/ {output}/
                """