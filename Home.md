# Background
This repository provides a phylogenomic pipeline to streamline file management and data preparation for evolutionary analysis. The methods below were used for the Apocynaceae paper (link to the DOI), and so the examples follow our folder/files setup. All the scripts and commands below are placed in the folder called [scripts](https://github.com/cassiabitencourt/Phylogenomics-of-Apocynaceae/tree/main/scripts) and mostly written as slurm job files for submission as required by the UKCropDiversity-HPC [see this link](https://doi.org/10.1002/ppp3.10607). To better understand the slurm job scheduling system, [please check here](https://slurm.schedmd.com/sbatch.html). Finally, for the memory and CPU setting up, we suggest you run each job as a test first - for example, five files. After the job is finished, you will receive an email showing how much memory you asked for and how much you used - so you will be able to adjust your slum settings. Remember, this quantity can vary between files and so it is better to extrapolate a little bit but only a little. The HPC community will thank you for the best practice!

## Raw data manipulation
The first step ensures consistent file naming based on mappings provided in an Excel file. Using Python, the script (rename_fastq.py):

* Reads the Excel file (Table_Apocynaceae_names.xlsx) containing columns old_names and new_names.
* Rename files in the specified folder (Apocynaceae_allraw_2024) to match the new naming conventions.

### Input:
* An Excel file with old_names and new_names columns.
* A folder containing R1 and R2 files to be renamed.

### Output:
* Just so you know - files in the target folder are renamed according to the Excel file mappings.

```
import os
import pandas as pd

### Replace this with the actual path to your Excel file
folder_path = "/path/Apocynaceae_allraw_2024"
excel_path = "/path/Apocynaceae_allraw_2024/Table_Apocynaceae_names.xlsx"

# Read the Excel file
df = pd.read_excel(excel_path)

# Ensure the columns exist
if "old_names" not in df.columns or "new_names" not in df.columns:
    raise ValueError("Excel file must contain 'old_names' and 'new_names' columns.")

# Create a dictionary for renaming files
rename_dict = dict(zip(df['old_names'], df['new_names']))

# Rename files in the specified folder
for old_name, new_name in rename_dict.items():
    old_file_path = os.path.join(folder_path, old_name)
    new_file_path = os.path.join(folder_path, new_name)

    # Check if the old file exists before renaming
    if os.path.exists(old_file_path):
        os.rename(old_file_path, new_file_path)
        print(f"Renamed: {old_name} -> {new_name}")
    else:
        print(f"File not found: {old_name}")
```

## Checking the number of reads in raw data
Before proceeding to downstream analyses, evaluating the number of reads in your raw data is essential to avoid rogue taxa. This step lets you determine which files meet your threshold for further processing. Files with more than 50,000 reads are retained for downstream quality checks. However, after making a dirty tree, including everything, you may be able to include files with at least 40,000 reads based on your tests and if they were placed in a reliable position. The provided Bash script performs the following (0Count_raw_reads.bash):

* Iterates through all raw FASTQ files (*_R*.fastq.gz) in the directory.
* Calculates the number of reads in each file (a single read corresponds to four lines in the FASTQ format).
* Outputs a summary of the file names and their respective read counts into a tab-separated file called raw_reads_summary_after_rename.txt.

```
#!/bin/bash
#
#SBATCH --partition=long

for f in *_R*.fastq.gz; do
   cat "$f" | awk -v fn="$f" -v OFS='\t' 'END{print fn, int(NR/4)}'
done > raw_reads_summary_after_rename.txt
```

# Pre-analysis and file preparation
## Quality control with FastQC and MultiQC
This script performs quality control (QC) checks on raw sequencing data using FastQC and summarises the results using MultiQC. The process ensures that data quality meets standards before proceeding with further analyses. The provided Bash script performs the following (1check_quality_sequencing.bash):

* FastQC ensures that sequencing data meets quality thresholds
* MultiQC simplifies QC review by compiling all individual reports into a unified document, aiding in identifying potential issues across samples

```
#!/bin/bash
#
#SBATCH --chdir=/path/Apocynaceae_allraw_2024  # Sets the working directory to where the input raw data files are located
#SBATCH --job-name=fastqc                      # Names the job as "fastqc"
#SBATCH --partition=long                       # Specifies the "long" partition for jobs requiring extended runtime
#SBATCH --ntasks=1                             # Allocates one task for the job (since FastQC runs as a single task per file)
#SBATCH --cpus-per-task=4                      # Allocates cores per task to speed up the FastQC analysis
#SBATCH --mem=4G                               # Allocates memory for the job
#SBATCH --export=ALL                           # Exports all environment variables to the job
#SBATCH --mail-user=email@kew.org              # Email address for notifications about job status
#SBATCH --mail-type=END,FAIL                   # Sends email notifications when the job finishes or fails

# Run FastQC on all FASTQ files in the current directory
for f in *.fastq.gz; 
do (fastqc $f); 
done
# Loops through all files ending with `.fastq.gz` in the working directory
# Executes FastQC on each file to generate quality reports (.zip and .html files)

# Create a directory to store the FastQC output
mkdir /path/Apocynaceae_allraw_2024/fastqc_pre_trim_all
# Creates a subdirectory named "fastqc_pre_trim_all" to organise FastQC reports

# Move FastQC output files to the newly created directory
mv *.zip /path/Apocynaceae_allraw_2024/fastqc_pre_trim_all
mv *.html /path/Apocynaceae_allraw_2024/fastqc_pre_trim_all
# Moves the .zip and .html files generated by FastQC to the "fastqc_pre_trim_all" directory

# Use MultiQC to aggregate and summarise FastQC reports
# https://protect-eu.mimecast.com/s/KNJjCJNR8HBXL6VuGJ4GB/
multiqc ./
# Aggregates all FastQC output files in the current directory into a single MultiQC report
# This provides a comprehensive summary of quality metrics for all sequencing files
```
## Read trimming
This script performs read trimming using Trimmomatic, a tool for removing low-quality sequences and adapters from paired-end sequencing data. The process optimises data quality for downstream analyses and generates a summary report using MultiQC. The provided Bash script performs the following (2trimmomatic_faster.bash):

* Trims all paired-end reads in the directory ([1] removes adapters and low-quality bases, [2] discards reads shorter than 36 bases and [3] outputs trimmed paired and unpaired reads)
* Organises trimmed files into a trimmed_files directory
* Runs MultiQC to collate QC reports into a single summary
* Leaves reviewing and further filtering of results for manual inspection

```
#!/bin/bash
#
#SBATCH --chdir=/path/Apocynaceae_allraw_2024  # Sets the working directory to where the raw data files are located
#SBATCH --job-name=trimmomatic                 # Names the job as "trimmomatic"
#SBATCH --partition=himem                      # Specifies the "himem" partition for jobs that require a large amount of memory
#SBATCH --ntasks=2                             # Allocates two tasks for the job (since Trimmomatic can run multiple tasks in parallel)
#SBATCH --cpus-per-task=4                      # Allocates cores per task to optimise processing (this matches with NUM_THREADS in the script)
#SBATCH --mem=24G                              # Allocates memory for the job
#SBATCH --mail-user=email@kew.org              # Email address for notifications about job status
#SBATCH --mail-type=END,FAIL                   # Sends email notifications when the job finishes or fails

# Define the number of threads to use for Trimmomatic
NUM_THREADS=4  # Adjust this based on the optimal performance observed during testing

# Run Trimmomatic in parallel for each pair of reads
for f in *R1.fastq.gz; do
    java -jar /path/to/trimmomatic-0.38-0/trimmomatic.jar PE \
        -phred33 \
        "$f" "${f/R1.fastq.gz}R2.fastq.gz" \
        "${f/R1.fastq.gz}R1_Tpaired.fastq.gz" "${f/R1.fastq.gz}R1_Tunpaired.fastq.gz" \
        "${f/R1.fastq.gz}R2_Tpaired.fastq.gz" "${f/R1.fastq.gz}R2_Tunpaired.fastq.gz" \
        ILLUMINACLIP:/path/to/trimmomatic-0.38-0/adapters/TruSeq3-PE-2.fa:1:30:6 \
        LEADING:28 TRAILING:28 SLIDINGWINDOW:4:30 MINLEN:36 -threads $NUM_THREADS
done

# Move trimmed files to a directory
mkdir -p /path/Apocynaceae_allraw_2024/trimmed_files
mv *Tpaired.fastq.gz *Tunpaired.fastq.gz /path/Apocynaceae_allraw_2024/trimmed_files

# Use MultiQC to generate a report for all samples after trimming
module load multiqc  # Adjust based on your HPC cluster setup
multiqc /path/Apocynaceae_allraw_2024/trimmed_files

# Look at the FastQC results and decide if further actions are needed
# This part is left to be implemented by you as it depends on your specific requirements
```
Note: If preferred, it may be helpful to repeat the quality checking after trimming (refer to "Quality Control with FastQC and MultiQC" above).

## List of files for downstream analyses
To obtain a list of all files in a folder using Linux, you can use the ls command with the -a option. This option lists all files, including hidden files, in the specified directory. Also, you can save the output of the ls command to a text file using output redirection. Here's how you can do it:
``` 
ls -a /path/folder
ls -a /path/folder > Apocynaceae_all_files.txt
```

To remove duplicate lines (names) from a text file in Linux, you can use the sort and uniq commands. However, please keep in mind that some manual editing, such as removing file extensions, will be necessary in advance. For example, delete all "_R1_Tpaired.fastq.gz" and "_R2_Tpaired.fastq.gz". After you make it, here’s how you can do it:

```
sort Apocynaceae_all_files.txt | uniq > Apocynaceae_all_uniquenames.txt
```
This final file will be required for the subsequent steps.

#  Using HybPiper
From this point onwards, you will need HybPiper to complete the subsequent steps. For detailed information on installation and usage, please take a look at the [HybPiper Wiki](https://github.com/mossmatters/HybPiper/wiki). This resource provides comprehensive guidance on setting up the software, running analyses and interpreting results.

## Assemble
This script runs a "hybPiper assemble" of targeted loci for a set of samples using the Angiosperms353 bait set (see https://academic.oup.com/sysbio/article/68/4/594/5237557). The workflow includes handling temporary data storage, processing each sample in parallel, and copying the results to a persistent directory. The provided Bash script performs the following (4assemble_HybPiper.bash):

* Each sample results in a folder containing subfolders for each gene, with concatenated exon sequences
* The results are successfully transferred to a permanent location to avoid deletion from the temporary scratch storage
* This script ensures efficient parallel processing of multiple samples, handles large volumes of temporary data, and ensures that results are saved before the job ends

```
#!/bin/bash
#
#SBATCH --chdir=/path/assembly     # Sets the working directory for the job to '/path/assembly'
#SBATCH --job-name=assemble        # Names the job as "assemble"
#SBATCH --partition=long           # Specifies the "long" partition for jobs that are expected to run for extended periods
#SBATCH --array=1-353%10           # Creates an array of jobs (1 to 353), with a maximum of 10 jobs running in parallel at once
#SBATCH --ntasks=1                 # Allocates task for each array job (each array element will be processed individually)
#SBATCH --cpus-per-task=10         # Allocates CPU cores per task to allow for parallel processing
#SBATCH --mem=28G                  # Allocates memory for the job to ensure adequate resources for memory-heavy tasks
#SBATCH --mail-user=email@kew.org  # Specifies the email address for receiving notifications about the job status
#SBATCH --mail-type=END,FAIL       # Sends email notifications when the job ends or fails


# Output the current task ID from the job array
echo $SLURM_ARRAY_TASK_ID

# Extract the sample name for the current task
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Apocynaceae_all_uniquenames.txt)

# Print the sample name to verify the correctness
echo $name

# Notes about temporary storage:
# HybPiper generates many temporary files and directories. These are stored in local scratch space ($TMPDIR), which is deleted after the job is completed.
# Results must be copied to a permanent directory before the job ends to prevent data loss.
# Documentation: https://help.cropdiversity.ac.uk/data-storage.html#local-scratch

# Change to the local scratch directory
cd $TMPDIR

# --- Optional Step: Unzipping Files ---
# If trimmed read files are compressed, they need to be unzipped first. Uncomment the following line if necessary:
# parallel -j12 "gunzip {}" ::: *.fastq.gz

# --- Run HybPiper ---
# HybPiper is used to assemble targeted loci for the current sample.
hybpiper assemble \
  -t_aa /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.pep \  # Input target sequences in protein format
  --readfiles /path/trimmed_file/"$name"_R1_Tpaired.fastq.gz /path/trimmed_file/"$name"_R2_Tpaired.fastq.gz \  # Input paired-end reads for the sample
  --prefix $name \                       # Prefix for output files, using the sample name
  --diamond \                            # Use DIAMOND aligner for protein-level alignment
  --diamond_sensitivity mid-sensitive \  # Sets the alignment sensitivity level
  --cov_cutoff 8 \                       # Minimum coverage threshold for including loci
  --run_intronerate \                    # Run Intronerate to identify intron-exon boundaries
  --cpu ${SLURM_CPUS_PER_TASK}           # Allocates CPU resources based on the SLURM configuration

# At this stage, HybPiper creates a folder for each sample, with subfolders containing concatenated exon sequences for each gene.

# --- Copy Results Back ---
# Copy folders and files from the local scratch directory to the permanent directory to avoid data loss
parallel 'cp -r {} /path/assembly/' ::: *  # Copy all folders
parallel 'cp {} /path/assembly/' ::: *    # Copy all files
```

## HybPiper stats
This step generates a summary of assembly statistics for the targeted genes, providing insights into the quality and completeness of the gene recovery process. The statistics can help identify any problematic samples or genes before proceeding to downstream analyses. The provided Bash script performs the following (5stats.bash):

```
#!/bin/bash
#
#SBATCH--chdir=/path/assembly          # Sets the working directory for the job
#SBATCH --job-name=stats               # Names the job "stats"
#SBATCH --partition=long               # Specifies the "long" partition for jobs requiring extended runtime
#SBATCH --ntasks=1                     # Allocates one task for the job
#SBATCH --cpus-per-task=10             # Allocates CPU cores for the task
#SBATCH --mem=24G                      # Allocates memory
#SBATCH --mail-user=email@kew.org      # Email address for job notifications
#SBATCH --mail-type=END,FAIL           # Sends notifications when the job ends or fails

# --- Generate Statistics Using HybPiper ---
# This step computes assembly statistics for the targeted genes using HybPiper.

hybpiper stats \
  -t_aa /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.pep \  # Path to the target amino acid reference sequences
  gene /path/scripts/Apocynaceae_all_uniquenames.txt                                     # Gene type and list of sample names

# Explanation of Key Commands:
# - `hybpiper stats`: A HybPiper command to generate assembly statistics for targeted genes.
# - `-t_aa`: Specifies the reference target sequences in amino acid format.
# - `gene`: Indicates that the statistics should be calculated for gene sequences.
# - `/path/scripts/Apocynaceae_all_uniquenames.txt`: Text file containing the list of unique sample names to include in the analysis.
```

## Retrieve genes
This step makes the retrieval of gene sequences assembled by the hybpiper assemble command. Hopefully, you will obtain a good retrieve for the 353 genes and all taxa in your sampling, but this is only sometimes the rule. You will often get fewer genes and fewer taxa, mainly when sampled from herbarium. This is because this script applies a recovery threshold to ensure high-quality data is used for downstream analyses. The output includes individual gene FASTA files and a summary of gene recovery statistics. The provided Bash script performs the following (6retrieve_sequences.bash):

```
#!/bin/bash
#
#SBATCH--chdir=/path/assembly          # Sets the working directory for the job
#SBATCH --job-name=recoverygenes       # Sets the name of the job as "recovery genes"
#SBATCH --partition=long               # Specifies the "long" partition for extended runtime jobs
#SBATCH --ntasks=1                     # Allocates one task for the job
#SBATCH --cpus-per-task=8              # Allocates CPU cores for the task
#SBATCH --mem=24G                      # Allocates memory
#SBATCH --mail-user=email@kew.org      # Email address for job notifications
#SBATCH --mail-type=END,FAIL           # Sends notifications when the job ends or fails

# --- Retrieve Gene FASTA Files with HybPiper ---
# This step uses HybPiper to extract assembled gene sequences in FASTA format for downstream analyses.

hybpiper retrieve_sequences dna \                       # Specifies the "dna" retrieval mode to get DNA sequences
  --targetfile_dna /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.fasta \  # Input file containing target DNA sequences
  --sample_names /path/scripts/Apocynaceae_all_uniquenames.txt \  # Text file listing all sample names
  --fasta_dir /path/scripts/Gene_files \               # Output directory for the retrieved gene FASTA files
  --stats_file /path/assembly/hybpiper_stats.tsv \     # Output file for statistical summary of the gene recovery process
  --filter_by GenesAt25pct "greater" 0.50              # Filter to include only genes with greater than 50% recovery in at least 25% of samples

# Explanation of parameters:
# - `retrieve_sequences`: A HybPiper command to extract sequences for the specified targets (e.g., DNA, protein).
# - `--targetfile_dna`: Path to the reference file containing target gene sequences in DNA format.
# - `--sample_names`: File containing sample names for retrieving sequences.
# - `--fasta_dir`: The directory where FASTA files are retrieved will be saved. Each gene will have its own FASTA file.
# - `--stats_file`: Generates a summary file containing recovery statistics for each gene and sample.
# - `--filter_by GenesAt25pct "greater" 0.50`: Filters genes to include only those with recovery greater than 50% in at least 25% of samples.
```

### Convert the `.FNA` files to `.fasta` format
Before proceeding to alignments and filtering them, you must convert the `.FNA` files to `.fasta` format. Thus, you avoid further troubleshooting! To convert `.FNA` files to `.fasta` format, you can use a simple Bash script (7FNAtoFASTA.bash). `.FNA` files are typically used to store DNA sequences in FASTA format, but if they're not recognised as .fasta files by certain tools, you can rename them to the .fasta extension. The conversion process typically involves just renaming the file extension, assuming the content is already in a valid FASTA format.

```
for file in *.FNA; do
    mv "$file" "${file%.FNA}.fasta"
done
```

# After the HybPiper: alignment and cleaning
This step in your phylogenomic analyses is critical and should be carried out carefully. It will affect all the rest of your downstream analyses and inferences.

## Alignment
This script is designed to perform multiple sequence alignments using MAFFT (specifically, the linsi algorithm; [MAFFT software](https://mafft.cbrc.jp/alignment/software/)) on each gene sequence file located in the directory /path/Gene_files. The linsi algorithm is chosen for its ability to provide an accurate alignment, with settings that adjust the sequence direction and allow for a maximum of 1000 iterations. The provided Bash script performs the following (8mafft.bash):

```
#!/bin/bash
#
#SBATCH --chdir=/path/Gene_files           # Changes the working directory to the folder containing gene files
#SBATCH --job-name=mafft                   # Assigns the job name as 'mafft' to track the task
#SBATCH --partition=medium                 # Specifies the job will run in the 'medium' partition of the cluster
#SBATCH --array=1-353%10                   # Array job configuration: processes 353 tasks, with 10 jobs running concurrently
#SBATCH --ntasks=1                         # Allocates one task per job (since we are processing one file at a time)
#SBATCH --cpus-per-task=10                 # Allocates CPU cores for each job to speed up the alignment process
#SBATCH --mem=7G                           # Allocates memory for each job to handle the sequence alignment
#SBATCH --mail-user=email@kew.org          # Specifies the email address for notifications about job status
#SBATCH --mail-type=END,FAIL               # Sends email notifications when the job finishes or fails

# Print the SLURM array task ID for debugging purposes
echo $SLURM_ARRAY_TASK_ID

# Extract the gene name corresponding to the current task index from the Gene_names.txt file
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

# Print the gene name for debugging purposes
echo $name

# Perform sequence alignment using MAFFT's linsi algorithm
# Adjusts direction and sets the maximum number of iterations to 1000
linsi --adjustdirectionaccurately --maxiterate 1000 /path/Gene_files/"$name".fasta > /path/mafft/"$name"_alM.fasta

# Output file with aligned sequences will be saved in the '/path/mafft/' directory with the suffix '_alM.fasta'
```

###  Cleaning the `_R_` (in front of the taxa name)
To address this step, you'll need to follow the below instructions to identify and remove the undesired `_R_` in front of the names of taxa in the wrong sequence direction after performing the alignment. The provided Python script performs the following (9clean_R_.py):

```
import os

def remove_R_from_header(header):
    return header.replace("_R_", "")

def process_fasta_file(file_name):
    modified_lines = []
    with open(file_name, 'r') as f:
        for line in f:
            if line.startswith(">"):
                modified_lines.append(remove_R_from_header(line))
            else:
                modified_lines.append(line)
    
    # Writing modified content back to the file
    with open(file_name, 'w') as f:
        for line in modified_lines:
            f.write(line)

def main():
    # List all files in the current directory
    files = os.listdir()
    fasta_files = [f for f in files if f.endswith('.fasta') or f.endswith('.fa')]
    
    for file_name in fasta_files:
        process_fasta_file(file_name)

if __name__ == "__main__":
    main()
```

## Cleaning the alignment output
### Step 1: optrimAl
This script is a wrapper for optrimAl, using trimAl 1.2 to generate sequence alignments trimmed at successively stricter thresholds and summarising alignment statistics with AMAS. It identifies an optimal trimming threshold that maximises parsimony-informative characters while limiting data loss to one median absolute deviation above the median data loss. Alignments exceeding a set data loss cap (default 30%) are excluded. This method considers missing data in each dataset, avoiding excessive trimming by using dynamic thresholds instead of a fixed gap cutoff (such as the parameter "-gt 0.60" in trimAl), reducing the risk of losing informativeness in certain datasets. Input requirements include the R script optrimal.R, a text file listing trimming thresholds (cutoff_trim.txt), correct paths for the working directory and trimAl, and appropriate file naming patterns for alignments. Then, place all of them (including PASTA_taster.bash) in the same folder as the alignments files. Outputs include optimally trimmed alignments, data loss summaries, graphs, and AMAS statistics, with temporary directories for threshold-specific results that should be deleted after use. For further details, please refer to the [documentation](https://github.com/keblat/bioinfo-utils/blob/master/docs/advice/scripts/optrimAl.txt). The provided Bash script performs the following (PASTA_taster.bash):

```
#!/bin/bash
# PASTA_taster.sh - run this first

# This script tests if the pasta is gluten-free.
# JK. This is a wrapper around optrimAl that generates trimmed alignments using trimAl 1.2 (Capella-Gutierrez et al, 2009) at successively stricter trimming thresholds then summarises statistics for these trimmed alignments using AMAS (Borowiec, 2016).
# It calls the optrimAl script, which then returns all alignment files trimmed to an optimum threshold defined as yielding the maximum proportion of parsimony informative characters but losing no more data than one median absolute deviation above the median data loss across the entire range of trimming thresholds being tested.
# Alignments that lose more than a set cap of data (default 30% in the script) after optimal trimming are not returned.
# Theoretically, I prefer this approach because it considers the amount of missing data in each data set and avoids excessive trimming, instead of setting an arbitrary fixed gap threshold, which DOES result in loss of informativeness in some data sets.
# Empirically, this approach has NOT been tested.
# If you find any bugs, please modify accordingly and let me know (totally optional). I will probably not have any time to troubleshoot in the near future (maybe when I'm finally retired). Good luck! ZQ

# This script produces A LOT of output.
# Alignment files (e.g. *.aln) returned to the working directory are the optimally trimmed alignments.
# overlost.txt lists the alignments where data loss exceeded the cap.
# dldp*.png are graphs showing the proportion of parsimony informative characters and data loss at each trimming threshold, as well as the selected trimming threshold, for each alignment.
# dldp*.csv are the raw data from which the graphs are produced.
# summary*.txt are the summary statistics produced by AMAS.
# Directories named with the specified trimming threshold values (e.g. 0.1) should be deleted immediately once done with analysis as they take up ALOT of space.

# Provide a text file with desired trimming threshold values, one per line (cutoff_trim.txt).
# Make sure to set the working directory and trimAl path correctly, that optrimal.R and cutoff_trim.txt are in the same directory, update the file name pattern for the alignment where required and provide a set of trimming thresholds (any number of thresholds from 0 to 1, one threshold per line, must include 0 and 1) in the cutoff_trim.txt input file.
# My working directory in this case was ‘~/zq/working/optrimal’, my trimAl path was ‘~/zq/bin/trimAl/source/trimal’ and my file name pattern was 'g*' so just change those accordingly.
# This script WILL generate non-fatal errors where alignments are missing - check if these alignments were intentionally omitted or went missing for some other reason.

while read cutoff_trim
do
        cd /path/mafft
        mkdir $cutoff_trim

        for alignment in g*
        do
          /path/trimal -in ${alignment}/output_alignment.fasta -out ${cutoff_trim}/${alignment}.aln -htmlout ${cutoff_trim}/${alignment}.htm -gt $cutoff_trim

                # check if the alignment was trimmed to extinction by trimAl

                if grep ' 0 bp' ${cutoff_trim}/${alignment}.aln
                then
                        rm -f ${cutoff_trim}/${alignment}.aln
                fi
        done

        cd /path/mafft/${cutoff_trim}
        python3 /path/amas/AMAS.py summary -f fasta -d dna -i *.aln

        mv summary.txt ../summary_${cutoff_trim}.txt

done < cutoff_trim.txt

xvfb-run Rscript –vanilla optrimal.R 
```
Note: if the final command does not work, run the following command separately: ```Rscript optrimal.R```

### Step 2: CIAlign
CIAlign is a tool designed to enhance sequence alignment quality by removing highly divergent sequences, ensuring that only sufficiently similar sequences remain in the alignment. It allows users to retain specific sequences, such as outgroups, even if they are divergent. CIAlign generates informative plots before and after divergence removal, providing a visual representation of sequence quality and the effects of the filtering process. The tool produces a cleaned alignment file, improving the reliability of downstream analyses like phylogenetic tree building by reducing the impact of divergent sequences. The provided Bash script performs the following (10.1CIalign.bash):

* Divergence removal based on a customisable percentage identity threshold (e.g. 85%)
* Retention of specified sequences (e.g., outgroups or specific taxa of interest) using a predefined list
* Plot the outputs to help visualise and assess alignment quality before and after processing (**[1] input plot:** create a plot representing the initial alignment data before any divergence removal; **[2] output plot:** the final, filtered alignment showing the effects of divergence removal and how the sequences look after processing; **[3] markup plot:** the plot shows the positions in the alignment where sequences have been removed or retained; **[4] output alignments:** an output file that includes the cleaned alignment)

```
#!/bin/bash
#
#SBATCH --chdir=/path/mafft/CIalign        # Set the working directory to where input and output files are located.
#SBATCH --job-name=CIAlign                 # Name the job "CIAlign".
#SBATCH --partition=long                   # Use the "long" partition for jobs that need extended runtime.
#SBATCH --array=1-353%10                   # Create a job array with task IDs from 1 to 353, running up to 10 tasks simultaneously.
#SBATCH --ntasks=1                         # Allocate one task per array job (CIAlign runs a single task per file).
#SBATCH --cpus-per-task=10                 # Assign CPU cores to each task for faster processing.
#SBATCH --mem=3G                           # Allocate memory for each task.
#SBATCH --mail-user=email@kew.org          # Email address to receive job notifications.
#SBATCH --mail-type=END,FAIL               # Send email notifications when the job ends or fails.

# Print the current task ID (useful for debugging and logging).
echo $SLURM_ARRAY_TASK_ID

# Extract the name of the gene file for the current task ID from the Gene_names.txt file.
# 'lineid' corresponds to the task ID, and the script retrieves the matching line.
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

# Print the name of the gene file being processed (useful for logging and debugging).
echo $name

# Run CIAlign with specified options.
CIAlign \
  --infile /path/mafft/CIalign/"$name"_alM.fasta \            # Specify the input alignment file for the current gene.
  --outfile_stem /path/mafft/CIalign/"$name".CIalign.fasta \  # Define the stem for the output files generated by CIAlign.
  --remove_divergent \                                        # Remove sequences that are too divergent.
  --remove_divergent_minperc 0.85 \                           # Set the minimum percentage identity threshold for divergence.
  --retain_str /path/scripts/outgroups.txt \                  # Specify sequences to retain, even if they are divergent.
  --plot_input --plot_output --plot_markup                    # Generate plots for the input, output, and alignment markups.
```

### Step 3: TAPER
In this step, we process a set of gene sequence files using TAPER to correct errors in multiple sequence alignments. The provided Bash script performs the following (10.2taper.bash):

```
#!/bin/bash
#
#SBATCH --chdir=/path/mafft/CIalign            # Sets the working directory to where the input files are located
#SBATCH --job-name=taper                       # Assigns the job name as "taper"
#SBATCH --partition=medium                     # Specifies the job will run on the "medium" partition
#SBATCH --array=1-353%20                       # Creates an array job to process 1 to 353 files, with 20 jobs running in parallel at once
#SBATCH --ntasks=1                             # Allocates task per job
#SBATCH --cpus-per-task=20                     # Allocates CPU cores per task to speed up the processing
#SBATCH --mem=2G                               # Allocates memory for the job
#SBATCH --mail-user=email@kew.org              # Specifies the email to receive notifications about job status
#SBATCH --mail-type=END,FAIL                   # Sends email notifications when the job finishes or fails

echo $SLURM_ARRAY_TASK_ID                      # Outputs the job array task ID to track which file is being processed

# Extracts the gene name from the file Gene_names.txt corresponding to the current task ID
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

echo $name                                    # Outputs the name of the gene being processed

# Path to the Julia script for TAPER (a tool for error correction in sequence alignments)
JULIA_EXEC=/path/apps/TAPER/correction_multi.jl

# Runs the TAPER tool on the cleaned CIAlign fasta file using Julia
# The command applies multiple corrections and outputs the corrected sequence to a new fasta file
/path/apps/conda/bin/julia $JULIA_EXEC -m N -a N "$name".CIalign.fasta_cleaned.fasta > "$name"_taper_r_cT.fasta
```

### Step 4: optrimAl (repeat the Step 1)
In the final step, you should repeat Step 1 before proceeding with the downstream analyses. To do this, make a copy of the TAPER output files in a new folder and run `PASTA_taster.bash` again. Note that you can follow the commands below:

```
mkdir optrimal_last
cp *_taper_r_cT.fasta optrimal_last/
```

**Run Step 1 again within the folder `optrimal_last/`**

# Building the phylogenetic tree: gene and species trees
Here, we estimate the gene trees by selecting an appropriate nucleotide substitution model using IQtree. Once the model is selected, the output from IQtree can be edited for use in RAxML-NG (in this case, the adaptive version; [Adaptive RAxML-NG](https://academic.oup.com/mbe/article/40/10/msad227/7296053)), which includes extracting and adjusting the best-fit model from IQtree log files. Gene tree estimation is then performed using maximum likelihood methods in RAxML-NG adaptive, with options to generate bootstrap replicates through [EBG](https://github.com/wiegertj/EBG) and implement machine learning techniques for processing large datasets. IQtree can also be used for gene and species tree estimation; in this case, I used it for comparison purposes. The output of all these steps comprises gene trees that are subsequently used for species tree estimation in [weighted ASTRAL](https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md). I used the wASTRAL-h method for species tree estimation, introducing a family of new weighting schemes for quartet-based analyses. These include weighting quartets by terminal branch length (wASTRAL-bl), internal branch support (wASTRAL-s), or a combination of both (wASTRAL-h). Among these, wASTRAL-h demonstrated the highest accuracy and consistently outperformed unweighted ASTRAL. This approach improved accuracy and provided insights into subtle patterns in the data, paving the way for further advancements in species tree estimation methods. For more information, see here [wASTRAL-h method](https://doi.org/10.1093/molbev/msac215).

## IQTree 
See here http://www.iqtree.org/doc/
### Estimate model of nucleotide substitution
In this example, the script automates the phylogenetic analysis of gene alignments using IQ-TREE2. Here, it processes 50 genes in parallel through an array job, with up to 10 tasks running simultaneously. Each gene identifies the input alignment file, selects the best-fit nucleotide substitution model using ModelFinder (based on AICc), and constructs a maximum-likelihood tree with 1000 ultrafast bootstrap replicates for branch support. It optimises resource usage by automatically determining the appropriate number of threads and overwriting existing outputs if necessary (you can delete them if you prefer not to overwrite them). Once the analysis is complete, all results are copied to a folder "IQtree" for downstream analyses. The provided Bash script performs the following (11IQtree.bash):

```
#!/bin/bash
#
#SBATCH --chdir=/path/IQtree             # Set the working directory to the specified path
#SBATCH --job-name=iqtree                # Assign a job name for the SLURM job scheduler
#SBATCH --partition=medium               # Specify the partition/queue to run the job
#SBATCH --array=1-50%10                  # Define an array job with 50 tasks, running a maximum of 10 simultaneously
#SBATCH --cpus-per-task=10               # Allocate CPUs per task for parallel processing
#SBATCH --mem=3G                         # Assign memory per task
#SBATCH --mail-user=email@kew.org        # Email address to notify upon job completion or failure
#SBATCH --mail-type=END,FAIL             # Email notifications will be sent when the job ends or fails

echo $SLURM_ARRAY_TASK_ID                # Print the current array task ID to the output log

# Extract the gene name corresponding to the current array task ID from a list
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

echo $name                               # Print the gene name to the output log

# Run IQ-TREE with the following options:
iqtree2 \
  -s "$name"_taper_r_cT.fasta.aln        # Input alignment file for the current gene
  -m MFP                                 # Perform model selection using ModelFinder Plus
  -AICc                                  # Use the corrected Akaike Information Criterion (AICc) for model selection
  --prefix "$name"                       # Set the prefix for output files
  -B 1000                                # Perform 1000 ultrafast bootstrap replicates for tree support values
  -T AUTO                                # Automatically determine the number of threads to use
  -redo                                  # Overwrite existing output files if they exist

# Copy all generated results to the desired directory
parallel 'cp -r {} /path/IQtree/' ::: *   # Copy all folders back to the specified directory
parallel 'cp {} /path/IQtree/' ::: *      # Copy all files back to the specified directory
```

## Extracting and formatting models from IQtree log files
### Step 1: extracting
In the directory containing the IQ-TREE output files, execute the following commands to extract the best-fit models for all alignments:

```
ls *.log > file_names.txt
while read f; do grep "Best-fit model" $f; done < file_names.txt >> models.txt
paste -d "\t" file_names.txt models.txt > All_models.txt
rm file_names.txt models.txt
```
Note: this creates a file, All_models.txt, containing the log file names and corresponding best-fit models.

### Step 2: format the model List
To retain only the alignment file names and their best-fit models, run the command below:

```
sed -e 's/.fasta.log//g' \
    -e 's/Best-fit model: //g' \
    -e 's/ chosen according to AICc//g' All_models.txt > All_models_2.txt
```

### Step 3: review model names
Extract and sort the models to check for any inconsistencies with RAxML-NG naming conventions:

```
cut -f2 All_models_2.txt > All_models_2_models.txt
sort -u All_models_2_models.txt > All_models_2_models_su.txt
```
Open the All_models_2_models_su.txt file in Excel to review the models manually. Identify any model names that need to be adjusted for compatibility with RAxML-NG.

### Step 4: edit model names for compatibility
Create a command to replace incompatible model names. For example:

```
sed -e 's/K2P+/K80+/g' \
    -e 's/K3P+/K81+/g' \
    -e 's/TIM2+/TIM2uf+/g' \
    -e 's/TIM3+/TIM3uf+/g' \
    -e 's/TN+/TN93+/g' All_models_2.txt > All_models_3.txt
```
If additional models require manual adjustments according to RAxML-NG, edit the All_models_3.txt file directly. Save the final formatted file as All_models_4.txt.

### Step 5: generate separate lists for models and gene names
Finally, split the formatted list into two separate files for use in RAxML-NG:

```
cut -f2 All_models_3.txt > All_models_4_models.txt
cut -f1 All_models_3.txt > All_models_4_names.txt
```
These files will map gene names to their respective models, enabling their use in downstream phylogenetic analyses. Now, we can copy these final files to the folder containing the alignments for the RAxML-NG adaptive analyses. Please, run:

```
cp All_models_4_models.txt raxml/
cp All_models_4_names.txt raxml/
```
Now, you'll be able to follow the next steps.

## RAxML-NG adaptive
I chose RAxML-NG adaptive for phylogenetic inference as it provides a notable improvement over the standard non-adaptive version. Phylogenetic analyses using maximum likelihood rely on heuristic tree searches across vast search spaces. These searches can produce multiple, topologically distinct trees with large differences in log-likelihood scores, depending on the dataset. The adaptive version of RAxML-NG addresses this by adjusting the search strategy based on the predicted difficulty of the dataset, a concept introduced by [Haag et al. 2022](https://doi.org/10.1093/molbev/msac254). For easy datasets, the non-adaptive version quickly converges, but the adaptive version can terminate the search earlier, saving time without compromising accuracy. For difficult datasets, the adaptive strategy avoids over-analysis and instead quickly identifies one of the multiple equally likely topologies, further reducing time. For intermediate datasets, where more extensive searches are needed, the adaptive approach adjusts the depth of the search only when necessary, ensuring efficiency.

For more information on RAxML-NG adaptive, visit the documentation [here](https://github.com/amkozlov/raxml-ng/wiki). The provided Bash script performs the following (12RAxML-NG-adaptive.bash):

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml               # Change working directory to /path/raxml
#SBATCH --job-name=RAxMLadaptive          # Set job name to "RAxMLadaptive"
#SBATCH --partition=long                  # Use the 'long' partition for longer jobs
#SBATCH --array=1-183                     # Job array from 1 to 183 (one job per gene)
#SBATCH --ntasks=4                        # Assign tasks per job
#SBATCH --cpus-per-task=4                 # Allocate CPUs per task for parallel processing
#SBATCH --mem=2G                          # Allocate memory per job
#SBATCH --mail-user=email@kew.org         # Send notifications to this email
#SBATCH --mail-type=END,FAIL              # Send notifications when job ends or fails


# Print the task ID for tracking purposes
echo "SLURM_ARRAY_TASK_ID: $SLURM_ARRAY_TASK_ID"

# Extract the gene name from Gene_names.txt
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_names.txt)
echo "Using gene name: $name"

# Extract the model from All_models_4_models.txt
model=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_models.txt)
echo "Using model: $model"

# Path to RAxML adaptive binary
RAxMLadaptive_EXEC=/path/apps/raxml-ng/bin/raxml-ng-adaptive

# Ensure both variables are not empty before running RAxML-NG
if [[ -z "$name" || -z "$model" ]]; then
    echo "Error: Gene name or model is empty. Please check the input files."
    exit 1
fi

# Ensure the input file exists
msa_file="${name}_taper_r_cT.fasta"
if [[ ! -f "$msa_file" ]]; then
    echo "Error: Alignment file not found: $msa_file"
    exit 1
fi

# Run RAxML-NG adaptive with the selected gene and model
$RAxMLadaptive_EXEC \
 --adaptive \                          # Use adaptive sampling for model selection
 --msa "$msa_file" \                   # Specify the MSA file
 --model "$model" \                    # Specify the substitution model
 --prefix "$name"                      # Set output file prefix based on gene name
```

## EBG: Educated Bootstrap Guesser
Here, we use the EBG tool to predict the nonparametric Felsenstein bootstrap support for phylogenies inferred using RAxML-NG. If you would like more information on EBG, please refer to the documentation [here](https://github.com/wiegertj/EBG/wiki). The following Bash script (13EBG_bootstrap.bash) performs the tasks outlined below:

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS       # Change directory to the specified path where the bootstrap results will be stored
#SBATCH --job-name=EBG               # Set the job name to 'EBG'
#SBATCH --partition=himem            # Use the 'himem' partition for high-memory tasks
#SBATCH --array=1-183                # Run as an array job, with 183 tasks
#SBATCH --ntasks=2                   # Request tasks
#SBATCH --cpus-per-task=2            # Allocate CPUs per task
#SBATCH --mem=4G                     # Allocate memory per task
#SBATCH --mail-user=email@kew.org    # Specify the email address to send notifications
#SBATCH --mail-type=END,FAIL         # Send notifications when the job ends or fails

# Output the task ID for reference
echo $SLURM_ARRAY_TASK_ID

# Extract the gene name corresponding to the current task ID from 'All_models_4_names.txt'
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_names.txt)
echo $name

# Extract the model corresponding to the current task ID from 'All_models_4_models.txt'
model=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_models.txt)
echo $model

# Set the path to the EBG tool and RAxML-NG binary
EBG_EXEC=/path/apps/conda/bin/ebg           # Path to the EBG executable
raxmlng_EXEC=/path/apps/raxml-ng-dev/bin/raxml-ng   # Path to the RAxML-NG executable

# Run the EBG tool for bootstrap analysis, providing input files and output locations
$EBG_EXEC -msa /path/raxml/"$name"_taper_r_cT.fasta \        # Input multiple sequence alignment (MSA) file
          -tree /path/raxml/raxml_"$name".raxml.bestTree \   # Input tree file with the best tree from RAxML
          -model /path/raxml/raxml_"$name".raxml.bestModel \ # Input the best model file for RAxML
          -t b \                                             # Bootstrap type (nonparametric Felsenstein bootstrap)
          -o /path/raxml/BS/"$name"_ebg \                    # Output directory for bootstrap results
          -redo \                                            # Option to overwrite existing output
          -raxmlng $raxmlng_EXEC                             # Specify the path to the RAxML-NG executable
```
## Extracting difficult-to-analyse genes from RAxML log files
Hard-to-analyse genes are defined by RAxML-NG Adaptive as those lacking sufficient phylogenetic signal based on several phylogenetic properties, as quantified through Pythia (see [PyPythia](https://github.com/tschuelia/PyPythia)). In this study, I chose to construct the species tree, both including and excluding these genes, to compare how they influence phylogenetic relationships. The following Bash script (14hard-to-analyse-genes-extraction.bash) performs the tasks outlined below:

```
#!/bin/bash
# We retained hard-to-analyze genes, using 'analyze' with a 'z' to match the spelling in the RAxML output log file
# List the files and save the names to hard-to-analyze.txt
ls raxml_*.raxml.log > hard-to-analyze.txt

# Clear genes.txt to ensure it's empty at the start
> genes.txt

# For each file listed in hard-to-analyze.txt
while read f; do
    # Check if the file contains "hard-to-analyze"
    if grep -q "hard-to-analyze" "$f"; then
        # Extract the "hard-to-analyze" line(s)
        hard_to_analyze_line=$(grep "hard-to-analyze" "$f")
        
        # Extract "Reading alignment from file" line if it exists
        alignment_line=$(grep "Reading alignment from file: .*\.fasta" "$f" | head -n 1)
        
        # Combine both lines into a single line with a tab delimiter
        echo -e "${hard_to_analyze_line}\t${alignment_line}" >> genes.txt
    else
        # Add an empty line if "hard-to-analyze" is not found
        echo -e "" >> genes.txt
    fi
done < hard-to-analyze.txt

# Combine the file names with the output in genes.txt using a tab delimiter
paste -d "\t" hard-to-analyze.txt genes.txt > All_genes.txt

# Remove the intermediate files
rm hard-to-analyze.txt genes.txt
```

Finally, you can use this list to exclude hard-to-analyse genes. It is better to create a new directory called `no-hard-to-analyse-genes` and copy all genes not targeted as hard-to-analyse or exclude all those. For example, from `raxml/`:

```
mkdir no-hard-to-analyse-genes
cd BS/
cp *_ebg_median_support_prediction.newick no-hard-to-analyse-genes/
cd ..
cd no-hard-to-analyse-genes/
```
Then, use `rm` to remove all genes specified in the file "All_genes.txt"
```
rm 4471_ebg_median_support_prediction.newick
```
In this case, this gene was targeted in the `All_genes.txt`

## Species tree using weighted ASTRAL
We implemented wASTRAL to estimate the species tree, employing the `-h` version to mitigate the influence of quartets with low support and long terminal branches. The following Bash script (15wastral_full.bash) performs the tasks outlined below:

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS             # Set the working directory for the job
#SBATCH --job-name=wastral                 # Name of the job ("wastral")
#SBATCH --partition=long                   # Specify the SLURM partition (queue) to use ("long")
#SBATCH --ntasks=1                         # Number of tasks (1 in this case; suitable for a single-threaded job)
#SBATCH --cpus-per-task=2                  # Number of CPU cores allocated to the task (2 cores)
#SBATCH --mem=8G                           # Memory allocation for the job (8 GB)
#SBATCH --mail-user=email@kew.org          # Email address to notify about job status
#SBATCH --mail-type=END,FAIL               # Send email notifications when the job ends or fails

WASTRAL_EXEC=/path/apps/ASTER-MacOS/bin/wastral
# Defines the path to the WASTRAL executable as a variable for convenience.

$WASTRAL_EXEC --mode 1 -R --support 3 -o /path/raxml/BS/NTraxml_allebg_wastral.full.tre -i /path/raxml/BS/gene-trees_RAxML_allebg.trees 2> NTraxml.allebg_wastral.log
# Executes WASTRAL with the following options:
# --mode 1: Specifies the execution mode (e.g., species tree reconstruction).
# -R: Requests rooted output.
# --support 3: Configures support threshold for the species tree.
# -o /path/raxml/BS/NTraxml_allebg_wastral.full.tre: Specifies the output file for the species tree.
# -i /path/raxml/BS/gene-trees_RAxML_allebg.trees: Inputs the gene trees for analysis.
# 2> NTraxml.allebg_wastral.log: Redirects standard error output to the file "NTraxml.allebg_wastral.log" for logging purposes.
```

We also run the wASTRAL to obtain a species tree without annotations for further tanglegram plots, for example. The following Bash script (15wastral_s0.bash) performs the tasks outlined below:

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS       # Set the working directory for the job.
#SBATCH --job-name=wastral           # Assign a descriptive job name.
#SBATCH --partition=long             # Use the "long" partition for extended runtime jobs.
#SBATCH --ntasks=1                   # Request a single task for execution.
#SBATCH --cpus-per-task=4            # Allocate CPU cores for this task.
#SBATCH --mem=24G                    # Request memory for the job.
#SBATCH --mail-user=email@kew.org    # Specify the email address for job notifications.
#SBATCH --mail-type=END,FAIL         # Send email alerts when the job ends or fails.

# Path to the wASTRAL executable
WASTRAL_EXEC=/path/apps/ASTER-MacOS/bin/wastral

# Run wASTRAL
$WASTRAL_EXEC \
 -o /path/raxml/BS/raxml_allebg_wastral.s0.full.tre \   # Output species tree file.
 -i /path/raxml/BS/gene-trees_RAxML_allebg.trees \      # Input gene trees for species tree estimation.
 2> raxml.allebg_wastral.s0.log                         # Redirect error log to a file.
 
```

## Species tree using ExaBayes
We implemented ExaBayes to estimate the species tree, employing Bayesian phylogenetic analyses. Please have a look at this website: https://cme.h-its.org/exelixis/web/software/exabayes/manual/index.html. It uses a Markov chain Monte Carlo sampling approach to determine the posterior probability of a species tree based on a concatenated matrix and various evolutionary model parameters, such as branch lengths and substitution rates. The following Bash script (16Exabayes_allcleanEBGgenes.bash) performs the tasks outlined below:

```
#!/bin/bash
#
#SBATCH --chdir=/path/ExaBayes_files  # Change to the directory containing ExaBayes input files
#SBATCH --job-name=ExaBayesConcat  # Set the job name to 'ExaBayesConcat'
#SBATCH --partition=himem          # Use the 'himem' partition for high-memory tasks
#SBATCH --array=1                  # Run as a single task (job array with only one task)
#SBATCH --ntasks=2                 # Request 2 tasks
#SBATCH --cpus-per-task=8          # Allocate CPUs per task
#SBATCH --mem=64G                  # Allocate memory for the job
#SBATCH --mail-user=your@email.org  # Specify the email address for notifications
#SBATCH --mail-type=END,FAIL        # Send notifications when the job ends or fails

# Set the path to the ExaBayes executable
ExaBayes_EXEC=/path/apps/conda/bin/yggdrasil  # Path to ExaBayes binary

# Run ExaBayes with the specified parameters
$ExaBayes_EXEC -f Concatenated_Alignment.phy \   # Input concatenated alignment file in PHYLIP format
             -m DNA \                            # Specify DNA as the molecular data type
             -q Data_Partitions.phy \            # Provide a partition scheme file
             -n out \                            # Set output file prefix to 'out'
             -s 400000 \                         # Define the number of MCMC generations
             -c config_F.nex \                   # Use a configuration file for ExaBayes settings
             -M 0                                # Specify the memory mode (0 fastest but more memory consumption)
```
Alternatively, you can run ExaBayes on CIPRES: https://www.phylo.org/

## Rooting the species tree
In this study, we used 14 species as outgroups. To achieve this, we employed the package phyx: https://github.com/FePhyFoFum/phyx.
Additional information about the current programmes and usage within phyx is available here: https://github.com/FePhyFoFum/phyx/wiki/Program-list.
Please find below the command used to date the Apocynaceae species tree.

```
/opt/homebrew/bin/pxrr -t Apocynaceae_final_RAxML_allcleanebg.tre -g Utania_racemosa_PAFTOL005230,Chironia_baccifera_PAFTOL005228,Gelsemium_elegans_SRR12009649,Psychotria_borbonica_PAFTOL021587,Schizocolea_linderi_PAFTOL005887,Plocama_calabrica_PAFTOL021615,Ophiorrhiza_winkleri_PAFTOL005263,Luculia_pinceana_PAFTOL005309,Didymosalpinx_norae_PAFTOL021419,Antonia_ovata_PAFTOL005873,Strychnos_splendens_PAFTOL005235,Neuburgia_corynocarpa_PAFTOL007837,Spigelia_pulchella_PAFTOL005874,Geniostoma_borbonicum_PAFTOL006558 > SpeciesTree_PxrrRooted_Apocynaceae_final_RAxML_allcleanebg.tre

```

## Author
Cassia Bitencourt

Kew Research Fellow, Priority 2 - Trait, Diversity and Function

Royal Botanic Gardens, Kew 

Feel free to get in touch: c.bitencourt@kew.org

Citation: xxxxx

I greatly appreciate the help and tips Sidonie Bellot, Mohammad Vatanparast, Oscar Perez Escobar, and Rowan Schley provided while debugging this workflow. Thank you, my friends!