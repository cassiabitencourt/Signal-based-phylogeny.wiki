# Introduction
This repository provides a phylogenomic pipeline to streamline file management and data preparation for evolutionary analysis. The methods below were used for the Apocynaceae paper (link to the DOI), and so the examples follow our folder/files setup. All the codes below are placed in the folder called scripts and mostly written as slurm job files for submission as required by the UKCropDiversity-HPC (see this link: https://doi.org/10.1002/ppp3.10607). To better understand the slurm job scheduling system, please check here: https://slurm.schedmd.com/sbatch.html. Finally, for the memory and CPU setting up, we suggest you run each job as a test first - for example, five files. After the job is finished, you will receive an email showing how much memory you asked for and how much you used - so you will be able to adjust your slum settings. Remember, this quantity can vary between files and so it is better to extrapolate a little bit but only a little. The HPC community will thank you for the best practice!

## From scratch, starting with raw input files:
The first step ensures consistent file naming based on mappings provided in an Excel file. Using Python, the script (rename_fastq.py):

* Reads the Excel file (Table_Apocynaceae_names.xlsx) containing columns old_names and new_names.
* Renames files in the specified folder (Apocynaceae_allraw_2024) to match the new naming conventions.

### Input:
* An Excel file with old_names and new_names columns.
* A folder containing files to be renamed.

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

## Checking the Number of Reads in Raw Data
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

## Quality Control with FastQC and MultiQC
This script performs quality control (QC) checks on raw sequencing data using FastQC and summarises the results using MultiQC. The process ensures that data quality meets standards before proceeding with further analyses. The provided Bash script performs the following (1check_quality_sequencing.bash):

* FastQC ensures that sequencing data meets quality thresholds
* MultiQC simplifies QC review by compiling all individual reports into a unified document, aiding in identifying potential issues across samples

```
#!/bin/bash
#
#SBATCH --chdir=/path/Apocynaceae_allraw_2024
#SBATCH --job-name=fastqc
#SBATCH --partition=long
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=4G
#SBATCH --export=ALL
#SBATCH --mail-user=email@kew.org
#SBATCH --mail-type=END,FAIL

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
This script performs read trimming using Trimmomatic, a tool for removing low-quality sequences and adapters from paired-end sequencing data. The process optimises data quality for downstream analyses and generates a summary report using MultiQC. The provided Bash script performs the following (2trimmomatic_faster.bash).

* Trims all paired-end reads in the directory ([1] removes adapters and low-quality bases, [2] discards reads shorter than 36 bases and [3] outputs trimmed paired and unpaired reads)
* Organises trimmed files into a trimmed_files directory
* Runs MultiQC to collate QC reports into a single summary
* Leaves reviewing and further filtering of results for manual inspection

```
#!/bin/bash
#
#SBATCH --chdir=/path/Apocynaceae_allraw_2024
#SBATCH --job-name=trimmomatic
#SBATCH --partition=himem
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=4  # Match NUM_THREADS
#SBATCH --mem=24G
#SBATCH --mail-user=email@kew.org
#SBATCH --mail-type=END,FAIL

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



## Author
Cassia Bitencourt

Future Leader Fellow, Priority 2 - Trait, Diversity and Function

Royal Botanic Gardens, Kew 

Feel free to get in touch: c.bitencourt@kew.org

Citation: xxxxx

I greatly appreciate the help and tips Sidonie Bellot, Mohammad Vatanparast, and Oscar Perez Escobar provided in debugging this workflow. Thank you, my friends!