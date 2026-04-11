# About
>The detailed methodology below was employed in the study entitled [Integrative phylogenomics illuminates underlying processes in stable recalcitrant nodes of the Apocynaceae backbone](link to DOI), published in the journal TAXON. All analyses can be implemented in HPC systems. [Here](LINK) you will find the necessary slurm files for the [UKCropDiversity-HPC](https://doi.org/10.1002/ppp3.10607). Alternatively, you can simply run these [bash scripts](LINK) locally on your computer.

>If you choose to implement this in an HPC environment, we recommend testing each Slurm task using only five if you are using arrays/threads, etc. After completing these initial tests, you will receive an email detailing the memory required so you can adjust it accordingly (comparing the requested amount with the amount actually used). Remember that memory usage can vary between files, so it's wise to extrapolate slightly, but only by a small margin (e.g., +2 GB). The HPC community appreciates ​​good practices [see](https://help.cropdiversity.ac.uk).

# How do I set up a job in Slurm?
>For more details about the slurm file scheduling system, [see here](https://slurm.schedmd.com/sbatch.html). Below there is an example you can use.
```
#!/bin/bash
#SBATCH --chdir=/path/to/my/working/directory 
# sets the working directory

#SBATCH --job-name=fastqc 
# assigns a name to the job

#SBATCH --partition=long 
# submit the job to a queue, which is defined according to 
# amount of memory and time/days to complete the job 

#SBATCH --array=1-353 
# it will launch multiple simultaneous tasks, useful for a 
# large number of files (e.g. 353 genes to align)   

#SBATCH --ntasks=1 
# number of processes per array (e.g. here requesting one)

#SBATCH --cpus-per-task=4 
# number of CPU cores to be allocated per task (e.g. here 4 CPUs). 
# Notice this is replaceable by `--threads`

#SBATCH --mem=12G 
# amount of memory reserved per task

#SBATCH --mail-user=email@kew.org 
# send status update for this email

#SBATCH --mail-type=END,FAIL 
# send status update for the email above if the slurm job fail or finish 

```

# 1. Raw data
  
>If you will use an older version of [hybpiper](https://github.com/mossmatters/HybPiper), you will need ensure your raw data is in the correct format to your script: e.g. **Adenium_obesum_PAFTOL_004037_R1.fastq.gz** and **Adenium_obesum_PAFTOL_004037_R2.fastq.gz**. Here we implemented the up-to-date version called [hybpiper-nf](https://github.com/chrisjackson-pellicle/hybpiper-nf) - so, this tool automatically recognise the names_list from your input format (i.e. `_R*.fastq.gz` or `.fastq.gz`). Notice the previous examples may be useful anyway.     
  
# 2. Checking the number of reads
>There are several steps that can provide insight into data quality control. The first step is to assess the number of reads in your raw data. This assessment helps identify which files meet your expectations for further processing. Usually, to avoid including unwanted taxa in your study, it is not useful to retain files with less than 20,000 reads for further quality checks. [Code]()

# 3. Quality Control
>Next step should conducts quality control (QC) checks on raw data  with FastQC and MultiQC, the latter is necessary to summarise the results into a single report. [Code]()

## Read trimming - Script (2trimmomatic_faster.bash):
This script uses Trimmomatic to perform read trimming on paired-end sequencing data, effectively removing low-quality sequences and adapters to optimise data quality for downstream analyses. 

* Trims all paired-end reads in the directory by:
  1. Removing adapters and low-quality bases
  2. Discarding reads shorter than 36 bases
  3. Outputting both trimmed paired and unpaired reads
* Organises the trimmed files into a directory named `trimmed_files`
* Runs MultiQC to compile quality control reports into a single summary
* Leaves the reviewing and further filtering of results for manual inspection.


```
#!/bin/bash
#
#SBATCH --chdir=/path/Apocynaceae_allraw_2024
#SBATCH --job-name=trimmomatic
#SBATCH --partition=himem
#SBATCH --ntasks=2
#SBATCH --cpus-per-task=4  
#SBATCH --mem=24G
#SBATCH --mail-user=email@kew.org
#SBATCH --mail-type=END,FAIL

# Define the number of threads to use for Trimmomatic
NUM_THREADS=4  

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

Note: If preferred, you may find it beneficial to repeat the quality checking after trimming, as outlined in the section "Quality Control with FastQC and MultiQC" above.

## List of files for downstream analyses
To obtain a list of all files in a folder using Linux, use the `ls` command with the `-a` option. This command lists all files, including hidden ones, in the specified directory. Additionally, you can save the output of the `ls` command to a text file by using output redirection. Here's how to do it:

``` 
ls -a /path/folder
ls -a /path/folder > Apocynaceae_all_files.txt
```

To remove duplicate lines (names) from a text file in Linux, you can use the `sort` and `uniq` commands. Before running these commands, ensure to edit the file manually to remove any file extensions, such as "_R1_Tpaired.fastq.gz" and "_R2_Tpaired.fastq.gz". Once you've made these edits, you can proceed with the commands.

```
sort Apocynaceae_all_files.txt | uniq > Apocynaceae_all_uniquenames.txt

```

This final file is essential for the subsequent steps.


# Using HybPiper

To proceed, you will need to utilise HybPiper. For comprehensive information on installation and usage, please refer to the [HybPiper Wiki](https://github.com/mossmatters/HybPiper/wiki). This resource offers detailed guidance on setting up the software, running analyses, and interpreting results.


## Assemble - Script (3assemble_HybPiper.bash):

The script executes a "hybPiper assemble" for targeted loci across a set of samples using the Angiosperms353 bait set (see https://academic.oup.com/sysbio/article/68/4/594/5237557). The workflow effectively manages temporary data storage, processes each sample in parallel, and transfers the results to a persistent directory. 

* Each sample generates a folder containing subfolders for each gene, complete with concatenated exon sequences.
* Results are successfully moved to a permanent location, ensuring they are not deleted from temporary scratch storage.
* The script guarantees efficient parallel processing of multiple samples, adeptly handles large volumes of temporary data, and secures results before the job concludes.

```
#!/bin/bash
#
#SBATCH--chdir=/path/assembly
#SBATCH --job-name=assemble
#SBATCH --partition=long
#SBATCH --array=1-353%10   
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=10
#SBATCH --mem=28G
#SBATCH --mail-user=email@kew.org
#SBATCH --mail-type=END,FAIL

# Output the current task ID from the job array
echo $SLURM_ARRAY_TASK_ID

# Extract the sample name for the current task
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Apocynaceae_all_uniquenames.txt)

# Print the sample name to verify correctness
echo $name

# Notes about temporary storage:
# HybPiper generates many temporary files and directories. These are stored in local scratch space ($TMPDIR), which is deleted after the job completes
# Results must be copied to a permanent directory before the job ends to prevent data loss
# Documentation: https://help.cropdiversity.ac.uk/data-storage.html#local-scratch

# Change to the local scratch directory
cd $TMPDIR

# If trimmed read files are compressed, they must be unzipped first. Uncomment the following line if necessary:
# parallel -j12 "gunzip {}" ::: *.fastq.gz

# HybPiper is used to assemble targeted loci for the current sample
hybpiper assemble \
  -t_aa /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.pep \  
  --readfiles /path/trimmed_file/"$name"_R1_Tpaired.fastq.gz /path/trimmed_file/"$name"_R2_Tpaired.fastq.gz \  
  --prefix $name \                       
  --diamond \                            
  --diamond_sensitivity mid-sensitive \ 
  --cov_cutoff 8 \                       
  --run_intronerate \                   
  --cpu ${SLURM_CPUS_PER_TASK}           

# At this stage, HybPiper creates a folder for each sample, with subfolders containing concatenated exon sequences for each gene

# Copy folders and files from the local scratch directory to the permanent directory to avoid data loss
parallel 'cp -r {} /path/assembly/' ::: *  
#parallel 'cp {} /path/assembly/' ::: *   

```

## HybPiper Stats - Script (4stats.bash):
This step generates a summary of assembly statistics for the targeted genes, offering insights into the quality and completeness of the gene recovery process. These statistics are essential for identifying any problematic samples or genes before proceeding to downstream analyses. 

```
#!/bin/bash
#
#SBATCH--chdir=/path/assembly          
#SBATCH --job-name=stats               
#SBATCH --partition=long               
#SBATCH --ntasks=1                    
#SBATCH --cpus-per-task=10             
#SBATCH --mem=24G                     
#SBATCH --mail-user=email@kew.org  
#SBATCH --mail-type=END,FAIL           

# This step computes assembly statistics for the targeted genes using HybPiper
hybpiper stats \
  -t_aa /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.pep \  
  gene /path/scripts/Apocynaceae_all_uniquenames.txt                                     

```

## HybPiper gene recovery - Script (5retrieve_sequences.bash):

```
#!/bin/bash
# 
#SBATCH--chdir=/path/assembly          
#SBATCH --job-name=recoverygenes       
#SBATCH --partition=long               
#SBATCH --ntasks=1                     
#SBATCH --cpus-per-task=8              
#SBATCH --mem=24G                     
#SBATCH --mail-user=email@kew.org      
#SBATCH --mail-type=END,FAIL           

# This step uses HybPiper to extract assembled gene sequences in FASTA format for downstream analyses

hybpiper retrieve_sequences dna \                       
  --targetfile_dna /path/scripts/Angiosperms353_targetSequences_organism-gene_format_corrected.fasta \  
  --sample_names /path/scripts/Apocynaceae_all_uniquenames.txt \  
  --fasta_dir /path/scripts/Gene_files \               
  --stats_file /path/assembly/hybpiper_stats.tsv \     
  --filter_by GenesAt25pct "greater" 0.50              

```

### Converting `.FNA` files to `.fasta` format allows for better compatibility with various tools. Script (6FNAtoFASTA.bash):

```
for file in *.FNA; do
    mv "$file" "${file%.FNA}.fasta"
done
```

# After the HybPiper: alignment and cleaning process
## (i) Alignment - Script (7mafft.bash):
This script performs multiple sequence alignments using the MAFFT linsi algorithm ([MAFFT software](https://mafft.cbrc.jp/alignment/software/)). It processes each gene sequence file located in the directory /path/Gene_files. The linsi algorithm is selected for its accuracy in alignment, with settings that adjust the sequence direction and permit a maximum of 1000 iterations. 

```
#!/bin/bash
#
#SBATCH --chdir=/path/Gene_files           
#SBATCH --job-name=mafft                   
#SBATCH --partition=medium                 
#SBATCH --array=1-353%10                   
#SBATCH --ntasks=1                         
#SBATCH --cpus-per-task=10                 
#SBATCH --mem=7G                           
#SBATCH --mail-user=email@kew.org          
#SBATCH --mail-type=END,FAIL               

# Print the SLURM array task ID for debugging purposes
echo $SLURM_ARRAY_TASK_ID

# Extract the gene name corresponding to the current task index from the Gene_names.txt file
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

# Print the gene name for debugging purposes
echo $name

# Align, adjusts direction and sets the maximum number of iterations to 1000
linsi --adjustdirectionaccurately --maxiterate 1000 /path/Gene_files/"$name".fasta > /path/mafft/"$name"_alM.fasta

# Output file with aligned sequences will be saved in the '/path/mafft/' directory with the suffix '_alM.fasta'

```

###  Ensure you verify and exclude `_R_` (preceding the taxa name) due to the reverse complement. Alternatively, use the correct MAFFT parameters to avoid these issues. For guidance on the appropriate commands, you can refer to the MAFFT help section by using the command: `mafft --help`.


## (ii) Cleaning the alignment output
### Step 1: optrimAl - Script (PASTA_taster.bash):
This script acts as a wrapper for optrimAl, utilising trimAl 1.2 to generate sequence alignments trimmed at progressively stricter thresholds. It summarises alignment statistics using AMAS and identifies the optimal trimming threshold that maximises parsimony-informative characters, while keeping data loss within one median absolute deviation above the median.

Alignments that exceed a data loss cap (default set at 30%) are excluded. This method effectively accounts for missing data in each dataset, avoiding excessive trimming by employing dynamic thresholds rather than a fixed gap cutoff (for example, the parameter "-gt 0.60" in trimAl). This approach reduces the risk of losing informative data in certain datasets.

**Input requirements:**  
- The R script `optrimal.R`  
- A text file listing trimming thresholds (`cutoff_trim.txt`)  
- Correct paths for the working directory and trimAl  
- Proper file naming patterns for alignment files  

All files, including `PASTA_taster.bash`, must be placed in the same folder as the alignment files. 

**Outputs include:**  
- Optimally trimmed alignments  
- Data loss summaries  
- Graphs  
- AMAS statistics  

Temporary directories for threshold-specific results should be deleted after use. For further details, please refer to the [documentation](https://github.com/keblat/bioinfo-utils/blob/master/docs/advice/scripts/optrimAl.txt). 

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

Note: if the final command does not work, please run the following command separately: ```Rscript optrimal.R```


### Step 2: CIAlign - Script (8CIalign.bash):

CIAlign is a tool designed to improve the quality of sequence alignments by removing highly divergent sequences. It retains specific sequences, such as outgroups, even if they are divergent, ensuring that only sufficiently similar sequences remain. 

The tool generates informative plots to visually represent sequence quality and the effects of the filtering process before and after divergence removal. The cleaned alignment file produced by CIAlign enhances the reliability of downstream analyses, such as phylogenetic tree building, by minimising the impact of divergent sequences.

**Key Features:**
- **Divergence removal** based on a customisable percentage identity threshold (e.g., 85%).
- **Retention of specified sequences** (e.g., outgroups or specific taxa of interest) using a predefined list.
- **Output plots** to visualise and assess alignment quality:
  - **Input plot:** Displays the initial alignment data before divergence removal.
  - **Output plot:** Shows the final, filtered alignment and the effects of divergence removal.
  - **Markup plot:** Highlights the positions in the alignment where sequences have been removed or retained.
  - **Output alignments:** Provides a file containing the cleaned alignment.


```
#!/bin/bash
#
#SBATCH --chdir=/path/mafft/CIalign        
#SBATCH --job-name=CIAlign                 
#SBATCH --partition=long                   
#SBATCH --array=1-353%10                   
#SBATCH --ntasks=1                        
#SBATCH --cpus-per-task=10                 
#SBATCH --mem=3G                           
#SBATCH --mail-user=email@kew.org          
#SBATCH --mail-type=END,FAIL              

# Print the current task ID (useful for debugging and logging).
echo $SLURM_ARRAY_TASK_ID

# Extract the name of the gene file for the current task ID from the Gene_names.txt file.
# 'lineid' corresponds to the task ID, and the script retrieves the matching line.
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

# Print the name of the gene file being processed (useful for logging and debugging).
echo $name

# Run CIAlign with specified options.
CIAlign \
  --infile /path/mafft/CIalign/"$name"_alM.fasta \           
  --outfile_stem /path/mafft/CIalign/"$name".CIalign.fasta \  
  --remove_divergent \                                        
  --remove_divergent_minperc 0.85 \                           
  --retain_str /path/scripts/outgroups.txt \                 
  --plot_input --plot_output --plot_markup                    

```

### Step 3: TAPER - Script (9taper.bash):

We use TAPER to process a set of gene sequence files, correcting errors in multiple sequence alignments. 

```
#!/bin/bash
#
#SBATCH --chdir=/path/mafft/CIalign            
#SBATCH --job-name=taper                       
#SBATCH --partition=medium                    
#SBATCH --array=1-353%20                       
#SBATCH --ntasks=1                             
#SBATCH --cpus-per-task=20                     
#SBATCH --mem=2G                               
#SBATCH --mail-user=email@kew.org              
#SBATCH --mail-type=END,FAIL                   

echo $SLURM_ARRAY_TASK_ID                      

# Extracts the gene name from the file Gene_names.txt corresponding to the current task ID
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

echo $name                                    

# Path to the Julia script for TAPER (a tool for error correction in sequence alignments)
JULIA_EXEC=/path/apps/TAPER/correction_multi.jl

# Runs the TAPER tool on the cleaned CIAlign fasta file using Julia
/path/apps/conda/bin/julia $JULIA_EXEC -m N -a N "$name".CIalign.fasta_cleaned.fasta > "$name"_taper_r_cT.fasta

```

### Step 4: repeat step 1
Before proceeding with the downstream analyses, repeat Step 1. To do this, create a copy of the TAPER output files in a new folder and run `PASTA_taster.bash` again. Follow the commands provided below:

```
mkdir optrimal_last
cp *_taper_r_cT.fasta optrimal_last/

```

**Run Step 1 again within the folder `optrimal_last/`**

### If necessary changing the alignment extension before the phylogenetic tree reconstruction
```
for file in *_taper.fasta.aln; do
    mv "$file" "${file%_taper.fasta.aln}.taper.fasta"
done
```

# Building the phylogenetic tree: gene and species trees

To estimate gene trees, we begin by selecting an appropriate nucleotide substitution model using IQtree. After selecting the model, the output from IQtree can be modified for use in RAxML-NG (specifically, the adaptive version; [Adaptive RAxML-NG](https://academic.oup.com/mbe/article/40/10/msad227/7296053)), which allows for the extraction and adjustment of the best-fit model from IQtree log files. Gene tree estimation is then conducted using maximum likelihood methods in adaptive RAxML-NG, with the option to generate bootstrap replicates through [EBG](https://github.com/wiegertj/EBG) and to implement machine learning techniques for handling large datasets.

IQtree is also applicable for estimating both gene and species trees; I employed it for comparative analysis. The culmination of these steps produces gene trees that are subsequently utilised for species tree estimation via [weighted ASTRAL](https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md). I applied the wASTRAL-h method for species tree estimation, introducing a novel family of weighting schemes for quartet-based analyses. These weighting schemes include:
- Weighting quartets by terminal branch length (wASTRAL-bl)
- Weighting by internal branch support (wASTRAL-s)
- A combination of both (wASTRAL-h)

Among these methods, wASTRAL-h demonstrated the highest accuracy and consistently outperformed unweighted ASTRAL. This approach not only enhanced accuracy but also revealed subtle patterns within the data, paving the way for further advancements in species tree estimation methods. For additional information, see [wASTRAL-h method](https://doi.org/10.1093/molbev/msac215).

## IQTree http://www.iqtree.org/doc/ - Script (10IQtree.bash)

### Estimate model of nucleotide substitution

This script automates the phylogenetic analysis of gene alignments using IQ-TREE2. It processes 50 genes in parallel through an array job, allowing up to 10 tasks to run simultaneously. For each gene, the script identifies the input alignment file, selects the best-fit nucleotide substitution model using ModelFinder (based on AICc), and constructs a maximum-likelihood tree with 1000 ultrafast bootstrap replicates to support the branches.

The script optimises resource usage by determining the appropriate number of threads automatically. It can overwrite existing outputs, although users may choose to delete them if they prefer not to overwrite. Once the analysis is complete, all results are copied to a folder named "IQtree" for downstream analyses.

```
#!/bin/bash
#
#SBATCH --chdir=/path/IQtree            
#SBATCH --job-name=iqtree                
#SBATCH --partition=medium               
#SBATCH --array=1-50%10                  
#SBATCH --cpus-per-task=10               
#SBATCH --mem=3G                         
#SBATCH --mail-user=email@kew.org       
#SBATCH --mail-type=END,FAIL             

echo $SLURM_ARRAY_TASK_ID                

# Extract the gene name corresponding to the current array task ID from a list
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/scripts/Gene_names.txt)

echo $name                               

# Run IQ-TREE with the following options:
iqtree2 \
  -s "$name"_taper_r_cT.fasta.aln        
  -m MFP                                 
  -AICc                                  
  --prefix "$name"                      
  -B 1000                               
  -T AUTO                                
  -redo                                  

# Copy all generated results to the desired directory
parallel 'cp -r {} /path/IQtree/' ::: *   
#parallel 'cp {} /path/IQtree/' ::: *      

```

## Extracting and formatting models from IQ-TREE log files

### Step 1: Extracting
To extract the best-fit models for all alignments, navigate to the directory containing the IQ-TREE output files and execute the following commands:

```
ls *.log > file_names.txt
while read f; do grep "Best-fit model" $f; done < file_names.txt >> models.txt
paste -d "\t" file_names.txt models.txt > All_models.txt
rm file_names.txt models.txt

```
or/and

```
ls *.log > file_names.txt
while read f; do grep "Corrected Akaike Information Criterion: " $f; done < file_names.txt >> models.txt
paste -d "\t" file_names.txt models.txt > All_models.txt
rm file_names.txt models.txt

```

This generates a file named All_models.txt, which includes the log file names along with their corresponding best-fit models.

### Step 2: Format the model list
To retain only the alignment file names along with their best-fit models, execute the command below:

```
sed -e 's/.fasta.log//g' \
    -e 's/Best-fit model: //g' \
    -e 's/ chosen according to BIC//g' All_models.txt > All_models_2.txt
```
or/and

```
sed -e 's/.fasta.log//g' \
    -e 's/Corrected Akaike Information Criterion: //g' \
    -e 's/ Corrected Akaike Information Criterion: //g' All_models.txt > All_models_2.txt
```

### Step 3: Review model names
Extract and sort the models to identify any inconsistencies with the RAxML-NG naming conventions.

```
cut -f2 All_models_2.txt > All_models_2_models.txt
sort -u All_models_2_models.txt > All_models_2_models_su.txt

```

To review the models manually, open the All_models_2_models_su.txt file in Excel. Identify any model names that require adjustment for compatibility with RAxML-NG.

### Step 4: Edit model names for compatibility

Create a command to replace any incompatible model names. For instance:

```
sed -e 's/GTR/GTR/g' \
    -e 's/HKY/HKY/g' \
    -e 's/K2P/K80/g' \
    -e 's/K3P/K81/g' \
    -e 's/K3Pu/K81uf/g' \
    -e 's/SYM/SYM/g' \
    -e 's/TIM2e/TIM2/g' \
    -e 's/TIM2/TIM2uf/g' \
    -e 's/TIM3e/TIM3/g' \
    -e 's/TIM3/TIM3uf/g' \
    -e 's/TIMe/TIM1/g' \
    -e 's/TIM/TIM1uf/g' \
    -e 's/TNe/TN93ef/g' \
    -e 's/TN/TN93/g' \
    -e 's/TPM2/TPM2/g' \
    -e 's/TPM2u/TPM2uf/g' \
    -e 's/TPM3/TPM3/g' \
    -e 's/TPM3u/TPM3uf/g' \
    -e 's/TVMe/TVMef/g' \
    -e 's/TVM/TVM/g' All_models_2.txt > All_models_3.txt
```

If additional models need manual adjustments in RAxML-NG, edit the All_models_3.txt file directly and save it as All_models_4.txt. More details, please check Sidonie Bellot's [GitHub](https://github.com/sidonieB/Workflows/blob/main/3_from_sequences_to_phylogenies.md#4-estimate-gene-trees)

### Step 5: Generate separate lists
Split the formatted list into two files: one for models and one for gene names, for use in RAxML-NG.

```
cut -f2 All_models_3.txt > All_models_4_models.txt
cut -f1 All_models_3.txt > All_models_4_names.txt

```

## RAxML-NG Adaptive - Script (11RAxML-NG-adaptive.bash):

I chose RAxML-NG adaptive for phylogenetic inference due to its significant advantages over the standard non-adaptive version. Maximum likelihood analyses in phylogenetics rely on heuristic tree searches across vast search spaces, which often yield multiple, topologically distinct trees with substantial differences in log-likelihood scores, depending on the dataset.

The adaptive version of RAxML-NG improves this process by adjusting the search strategy based on the dataset's predicted difficulty, as introduced by [Haag et al. 2022](https://doi.org/10.1093/molbev/msac254). For straightforward datasets, the non-adaptive version converges quickly, while the adaptive version can terminate earlier, saving time without sacrificing accuracy. In contrast, for challenging datasets, the adaptive strategy efficiently identifies one of the multiple equally likely topologies, thus reducing analysis time. For datasets of intermediate difficulty, the adaptive approach flexibly adjusts the search depth only when necessary, ensuring an efficient balance between thoroughness and speed.

For more information on RAxML-NG adaptive, visit the documentation [here](https://github.com/amkozlov/raxml-ng/wiki). 

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml               
#SBATCH --job-name=RAxMLadaptive          
#SBATCH --partition=long                  
#SBATCH --array=1-183                     
#SBATCH --ntasks=4                        
#SBATCH --cpus-per-task=4                 
#SBATCH --mem=2G                          
#SBATCH --mail-user=email@kew.org         
#SBATCH --mail-type=END,FAIL              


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

# Run RAxML-NG adaptive with the selected gene and model
$RAxMLadaptive_EXEC \
 --adaptive \                          
 --msa "$msa_file" \                   
 --model "$model" \                    
 --prefix "$name"                      

```

## EBG: Educated Bootstrap Guesser - Script (12EBG_bootstrap.bash):

The EBG tool predicts nonparametric Felsenstein bootstrap support for phylogenies from RAxML-NG. For more information on EBG, see the documentation [here](https://github.com/wiegertj/EBG/wiki). 

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS         
#SBATCH --job-name=EBG                
#SBATCH --partition=himem            
#SBATCH --array=1-183                
#SBATCH --ntasks=2                   
#SBATCH --cpus-per-task=2            
#SBATCH --mem=4G                     
#SBATCH --mail-user=email@kew.org    
#SBATCH --mail-type=END,FAIL         

# Output the task ID for reference
echo $SLURM_ARRAY_TASK_ID

# Extract the gene name corresponding to the current task ID from 'All_models_4_names.txt'
name=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_names.txt)
echo $name

# Extract the model corresponding to the current task ID from 'All_models_4_models.txt'
model=$(awk -v lineid=$SLURM_ARRAY_TASK_ID 'NR==lineid{print;exit}' /path/raxml/All_models_4_models.txt)
echo $model

# Set the path to the EBG tool and RAxML-NG binary
EBG_EXEC=/path/apps/conda/bin/ebg           
raxmlng_EXEC=/path/apps/raxml-ng-dev/bin/raxml-ng  

# Run the EBG tool for bootstrap analysis, providing input files and output locations
$EBG_EXEC -msa /path/raxml/"$name"_taper_r_cT.fasta \       
          -tree /path/raxml/raxml_"$name".raxml.bestTree \   
          -model /path/raxml/raxml_"$name".raxml.bestModel \ 
          -t b \                                           
          -o /path/raxml/BS/"$name"_ebg \                    
          -redo \                                           
          -raxmlng $raxmlng_EXEC                           

```

## Extracting difficult-to-analyse genes from RAxML log files - Script (13hard-to-analyse-genes-extraction.bash):

Hard-to-analyse genes, as defined by RAxML-NG Adaptive, are those that lack sufficient phylogenetic signal based on various phylogenetic properties, quantified through Pythia (see [PyPythia](https://github.com/tschuelia/PyPythia)). In this study, I constructed the species tree both with and without these genes to assess their impact on phylogenetic relationships. 

```
#!/bin/bash
#
# We retained hard-to-analyze genes, using 'analyze' with a 'z' to match the spelling in the RAxML output log file
# List the files and save the names to hard-to-analyze.txt
ls raxml_*.raxml.log > hard-to-analyze.txt

# Clear genes.txt to ensure it's empty at the start
> genes.txt

# For each file listed in hard-to-analyze.txt
while read f; do
    if grep -q "hard-to-analyze" "$f"; then
        hard_to_analyze_line=$(grep "hard-to-analyze" "$f")
        alignment_line=$(grep "Reading alignment from file: .*\.fasta" "$f" | head -n 1)
        
        # Combine both lines into a single line
        echo -e "${hard_to_analyze_line}\t${alignment_line}" >> genes.txt
    else
        # Add an empty line if "hard-to-analyze" is not found
        echo -e "" >> genes.txt
    fi
done < hard-to-analyze.txt

# Combine the file names with the output in genes.txt
paste -d "\t" hard-to-analyze.txt genes.txt > All_genes.txt

# Remove the intermediate files
rm hard-to-analyze.txt genes.txt

```

To exclude hard-to-analyse genes, create a new directory named `no-hard-to-analyse-genes`. Copy all genes that are not classified as hard-to-analyse into this directory. For instance, you can do this within the `raxml/` directory.

```
mkdir no-hard-to-analyse-genes
cd BS/
cp *_ebg_median_support_prediction.newick no-hard-to-analyse-genes/
cd ..
cd no-hard-to-analyse-genes/

```

To remove all genes specified in the file "All_genes.txt", use the command `rm`.

```
rm 4471_ebg_median_support_prediction.newick

```

In this case, the gene was targeted in the `All_genes.txt` file.

### Species Tree Using Weighted ASTRAL - Script (14wastral_full.bash):

We utilised wASTRAL to estimate the species tree, employing the `-h` version to reduce the influence of quartets with low support and long terminal branches. 


```

#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS             
#SBATCH --job-name=wastral                 
#SBATCH --partition=long                   
#SBATCH --ntasks=1                         
#SBATCH --cpus-per-task=2                  
#SBATCH --mem=8G                           
#SBATCH --mail-user=email@kew.org          
#SBATCH --mail-type=END,FAIL             

WASTRAL_EXEC=/path/apps/ASTER-MacOS/bin/wastral

$WASTRAL_EXEC --mode 1 -R --support 3 -o /path/raxml/BS/NTraxml_allebg_wastral.full.tre /
-i /path/raxml/BS/gene-trees_RAxML_allebg.trees 2> NTraxml.allebg_wastral.log

```

Now, with no wASTRAL annotation:

```
#!/bin/bash
#
#SBATCH --chdir=/path/raxml/BS       
#SBATCH --job-name=wastral           
#SBATCH --partition=long             
#SBATCH --ntasks=1                   
#SBATCH --cpus-per-task=4            
#SBATCH --mem=24G                    
#SBATCH --mail-user=email@kew.org   
#SBATCH --mail-type=END,FAIL         

# Path to the wASTRAL executable
WASTRAL_EXEC=/path/apps/ASTER-MacOS/bin/wastral

# Run wASTRAL
$WASTRAL_EXEC \
 -o /path/raxml/BS/raxml_allebg_wastral.s0.full.tre \   
 -i /path/raxml/BS/gene-trees_RAxML_allebg.trees \      
 2> raxml.allebg_wastral.s0.log                         
 
```

## Rooting the species tree

In this study, we utilised 14 species as outgroups to root the species tree. We employed the phyx package for this purpose. For more information on the current programmes and their usage within phyx, please visit: https://github.com/FePhyFoFum/phyx/wiki/Program-list. Below is the command used to date the Apocynaceae species tree.

```
/opt/homebrew/bin/pxrr -t Apocynaceae_final_RAxML_allcleanebg.tre -g Utania_racemosa_PAFTOL005230,Chironia_baccifera_PAFTOL005228,Gelsemium_elegans_SRR12009649,Psychotria_borbonica_PAFTOL021587,Schizocolea_linderi_PAFTOL005887,Plocama_calabrica_PAFTOL021615,Ophiorrhiza_winkleri_PAFTOL005263,Luculia_pinceana_PAFTOL005309,Didymosalpinx_norae_PAFTOL021419,Antonia_ovata_PAFTOL005873,Strychnos_splendens_PAFTOL005235,Neuburgia_corynocarpa_PAFTOL007837,Spigelia_pulchella_PAFTOL005874,Geniostoma_borbonicum_PAFTOL006558 > SpeciesTree_PxrrRooted_Apocynaceae_final_RAxML_allcleanebg.tre

```

## Author  
Cássia Bitencourt  
Kew Research Fellow, Priority 2 - Trait, Diversity and Function  
Royal Botanic Gardens, Kew  

Feel free to get in touch: c.bitencourt@kew.org  

Citation: xxxxx  

I would like to express my gratitude to Sidonie Bellot, Mohammad Vatanparast, Oscar A. Pérez-Escobar, and Rowan Schley for their kind assistance in debugging this workflow. Thank you, my friends!

For further detailed methods, please refer to the following links:
- Sidonie Bellot: [GitHub Link](https://github.com/sidonieB/Workflows/blob/main/3_from_sequences_to_phylogenies.md)
- Mohammad Vatamparast: [GitHub Link](https://github.com/Smithsonian/Fabaceae_Phylogenomics_workflow.git)