# About
>The detailed methodology below was employed in the study entitled [Integrative phylogenomics illuminates underlying processes in stable recalcitrant nodes of the Apocynaceae backbone](link to DOI), published in the journal [TAXON](https://onlinelibrary.wiley.com/journal/19968175?gad_campaignid=22806714602&gad_source=1&gbraid=0AAAAADoE1anD29BuH9lpQi1yu-FNCSF0I&gclid=CjwKCAjwhe3OBhABEiwA6392zBO0Mokbb1Dz8QpzswHGzFn6P4U_5h0QFKsSeSlf4903Z7iyXkbBYhoC0NQQAvD_BwE&utm_campaign=R3MR425&utm_content=LifeSciences&utm_medium=cpc&utm_source=google). All analyses can be implemented in HPC systems. [Here](https://github.com/cassiabitencourt/Signal-based-phylogeny/tree/main/Scripts/slurms) you will find the necessary slurm files for the [UKCropDiversity-HPC](https://doi.org/10.1002/ppp3.10607). Alternatively, you can simply run these [bash scripts](https://github.com/cassiabitencourt/Signal-based-phylogeny/tree/main/Scripts/local) locally on your computer.

>If you choose to implement this in an HPC environment, we recommend testing each Slurm task using only five if you are using arrays/threads, etc. After completing these initial tests, you will receive an email detailing the memory required so you can adjust it accordingly (comparing the requested amount with the amount actually used). Remember that memory usage can vary between files, so it's wise to extrapolate slightly, but only by a small margin (e.g., +2 GB). The HPC community appreciates ​​good practices [see](https://help.cropdiversity.ac.uk).

## How do I set up a job in Slurm?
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
## 1. Raw data
  
>If you will use an older version of [hybpiper](https://github.com/mossmatters/HybPiper), you will need ensure your raw data is in the correct format to your script: e.g. **Adenium_obesum_PAFTOL_004037_R1.fastq.gz** and **Adenium_obesum_PAFTOL_004037_R2.fastq.gz**. Here we implemented the up-to-date version called [hybpiper-nf](https://github.com/chrisjackson-pellicle/hybpiper-nf) - so, this tool automatically recognise the names_list from your input format (i.e. `_R*.fastq.gz` or `.fastq.gz`). Notice the previous examples may be useful anyway.     
  
## 2. Checking the number of reads
>There are several steps that can provide insight into data quality control. The first step is to assess the number of reads in your raw data. This assessment helps identify which files meet your expectations for further processing. Usually, to avoid including unwanted taxa in your study, it is not useful to retain files with less than 20,000 reads for further quality checks. Here we provide a code to run within a HPC environment. This is because usually the raw data is found in a folder within the cluster (except for small datasets). [Code](https://github.com/cassiabitencourt/Signal-based-phylogeny/blob/main/Scripts/slurms/2.raw.reads.count.sh)

## 3. Quality Control
>Next step should conducts quality control (QC) checks on raw data  with FastQC and MultiQC, the latter is necessary to summarise the results into a single report. As it depends on raw data, usually this step is more appropriated if run on a cluster. [Code](https://github.com/cassiabitencourt/Signal-based-phylogeny/blob/main/Scripts/slurms/3.data.quality.sequencing.sh)

## 4. Hybpiper-nf (_all-in-one-tool_)
>The developed pipeline of [hybpiper-nf](https://bsapubs.onlinelibrary.wiley.com/doi/full/10.1002/aps3.11532) is now implementing in a single command, from trimming to effectively removing low-quality sequences and adapters in the raw sequencing data to all hybpiper steps (i.e. assemble, stats and recover genes). [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/4.hybpiper_assembly.sh)

>A single Hybpiper-nf command will directly provide multiple folders as output (e.g., list of names, Trimmomatic outputs, directories of processed genes, statistics summary, and multiple unaligned sequences). A folder containing DNA sequences will have files with the `.FNA` extension for all genes retrieved during hybpiper-nf assembly. For further align them, it may be necessary to use files with the `.fasta` extension. To convert from one format to the other, you can use the following command:

```
for file in *.FNA; do
    mv "$file" "${file%.FNA}.fasta"
done
```

>**Rationale** We chose hybpiper-nf because it is an up-to-date and all-in-one tool, with very stable and easy-to-use code for assembling target capture data with accuracy. This nf version stands out for implementing all steps in a single command and the most appriatated tools in my opinion. CAPTUS is also an alternative option, but its main selling point is processing time — CAPTUS is faster. Furthermore, it allows the simultaneous assembly of different sequencing data (e.g., target capture, genome-skimming, and ribosomal), while also taking paralogy into account. I personally don't like mixing different data sources produced in distinct ways — but that's a topic for another discussion.

## 5. Alignments
> We recommend you use [MUSCLE5](https://www.nature.com/articles/s41467-022-34630-w) to align your recovered genes. This latest version of MUSCLE is the most up-to-date for large alignments very common in the phylogenomic era. In this study, I did not use ensemble mode to align the 353 loci and instead we implemented the Super5 parameter (i.e. recommended for large datasets), as a result we observed better resolution of sequence heterogeneity in our data. However, ensembles is highly recommended if possible, as it is a time-consuming and computationally demanding jobs. Besides that, it requires a higher `-ulimit` In the original article, the authors demonstrated that ensembles mode helped resolve topologies with low support according to standard tools, increasing bipartition support, which subsequently corrected phylogenetic relationships. [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/5.muscle.sh)

## 6. Cleaning
>This is a key step after the alignment process, as it allows for the automatic exclusion of gaps, as well as through a user-defined threshold; furthermore, spurious sequences and/or rogue species can be excluded at this stage. The degree of cleaning required will depend primarily on the taxonomic scale and the distance between taxa. At the order (e.g. Gentianales) and family level (e.g. Apocynaceae), cleaning tends to be more complex than between species within the same genus. Therefore, at the family level (as in our study here), we recommend four subsequent steps, as suggested by Sidonie Bellot [here](https://github.com/sidonieB/Workflows/blob/main/3_from_sequences_to_phylogenies.md#3-spot-alignment-issues-and-clean-alignments).  

* First, we ran [optrimal](https://github.com/keblat/bioinfo-utils/blob/master/docs/advice/scripts/optrimAl.txt), an updated script to prevent information loss during trimming. To do this, it tests different [trimal](https://vicfero.github.io/trimal/) thresholds based on parsimony informative sites and the amount of data loss. [Code 1](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/6.0.PASTA_taster.bash) & [following Command, in case it fails within the previous](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/6.1.optrimal.r)
* In the second step we implemented [CIAlign](https://github.com/KatyBrown/CIAlign), that removes noise sources from alignments (for example, removes sequences above a divergence threshold level relative to other samples, cuts off misaligned sequence ends, removes short sequences, and excludes columns that contain only gaps). [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/6.2.CIalign.sh)
* Then, we used [TAPER](https://github.com/chaoszhang/TAPER) that allows for error searching in small part of alignments for each species. It adjusts its null expectations by sites and species and, in doing so, attempts to distinguish real heterogeneity (signal) from errors (noise). In this way, it removes little data and finds useful to species scale comparison. [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/slurms/6.3.TAPER.sh)
* Finally, we recommend to run optrimal once again through TAPER output files.

>If necessary changing the aligned file extension before further phylogenetic inferences, use the following command:

```
for file in *_taper.fasta.aln; do
    mv "$file" "${file%_taper.fasta.aln}.taper.fasta"
done
```

## 7. Substitution model estimates

>We used IQ-TREE2 to estimate substitutions models for the A353 loci. As described in the article, the best-fit model for each gene was selected based on the AICc (i.e. Corrected Akaike Information Criterion) which reduce the loss of information. [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/IQtree.models.sh)

> After the estimates, we needed to create a list of genes and best-fit models from IQ-TREE log files before further phylogenetic inferences.

```
# extracting the information
ls *.log > file_names.txt
while read f; do grep "Corrected Akaike Information Criterion: " $f; done < file_names.txt >> models.txt
paste -d "\t" file_names.txt models.txt > All_models.txt
rm file_names.txt models.txt

```

```
# removing unwanted information from files
sed -e 's/.fasta.log//g' \
    -e 's/Corrected Akaike Information Criterion: //g' \
    -e 's/ Corrected Akaike Information Criterion: //g' All_models.txt > All_models_2.txt
```

```
# identify inconsistencies between IQTree and the RAxML-NG models
cut -f2 All_models_2.txt > All_models_2_models.txt
sort -u All_models_2_models.txt > All_models_2_models_su.txt

```

```
# replace incompatible models by allowing those supported by RAxML-NG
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

```
# split the file All_models_3.txt into models and gene names lists, for use in the next steps.
cut -f2 All_models_3.txt > All_models_4_models.txt # list of models
cut -f1 All_models_3.txt > All_models_4_names.txt # list of genes 
```
>Alternative option see this [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/getting.gene.models.sh)

## 8. Gene tree inferences with the Adaptive RAxML-NG

>I chose [the Adaptive RAxML-NG](https://academic.oup.com/mbe/article/40/10/msad227/7296053) for phylogenetic inference due to its advantages over the standard non-adaptive versions. Standard maximum likelihood inferences rely on heuristic tree searches across tree spaces, which often yield multiple distinct gene trees with a large range of differences in log-likelihood scores. The adaptive version of RAxML-NG implemented an adaptive search, which takes into account predicted difficulty score from the empirical data [see Haag et al. 2022](https://doi.org/10.1093/molbev/msac254) and the tree building rely on enough amount phylogenetic signal (= strength) to provide, validate and approve appropriated topology.

>The first advantage lies in simple datasets, where non-adaptive search converges anyway - here the adaptive search in datasets with rugged likelihood surfaces will be interrupted earlier—therefore, this version first saves time without penalizing accuracy (**AND** on the contrary, it improves it). The second and main advantage is related to the filtering of the phylogenetic signal, where adaptive search identifies the difficulty score and builds a fast NNI topology if the data does not contain what they call "enough" phylogenetic signal, in addition to issuing a warning to discard it (e.g. in the summary method step - ASTRAL). In cases of intermediate or easy scores (= containing higher phylogenetic signal), the gene tree will be built slowly, throughout an implementation of different methods (i.g., NNI + SPR refinement). For more information on adaptive RAxML-NG, see the documentation [here](https://github.com/amkozlov/raxml-ng/wiki). [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/RAxML-NG.sh)

## 9. Bootstrap support estimates

>The [EBG - Educated Bootstrap Guesser](https://github.com/wiegertj/EBG/wiki) was developed to predict nonparametric Felsenstein bootstrap support (FBS) in large datasets - we used FBS to quantify the support through gene tree branches produced by the Adaptive RAxML-NG. For more information on how to interpret EBG outputs, see [Results and Interpretation here](https://github.com/wiegertj/EBG/wiki/Results-and-Interpretation). [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/ebg.sh)

## 10. Extract _signal-bearing_ and _noise-bearing genes_
 
>In the log files originated from the Adaptive RAxML-NG run, we can get the list of genes lacking sufficient phylogenetic signal through the definition named "Hard-to-analyse genes". The latest version of the RAxML-NG already implements [Pythia](https://github.com/tschuelia/PyPythia) to find _signal-bearing_ versus _noise-bearing genes_. We used the WARNING, "This dataset is considered hard-to-analyze" as a hook to split _noise-genes_ from _signal-bearing genes_ into two different text files. [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/getting.signal.genes.sh)

## 11. Obtain and summarise the global and individual difficulty scores
>The Adaptive RAxML-NG provides directly in the log file a predicted difficulty score for each gene — here, in this study we used these scores to obtain the global average score for each of our datasets (i.e., _signal-bearing genes_ and _noise-bearing genes_). The following WARNING was used as a hook to obtain individual scores per gene: "Predicted Difficulty". We use loop function to extract this information from log files. Later, we using the average function on excel we estimated the glocal average score per dataset which is: `sum of scores/number of genes in the dataset = average scores per dataset` [Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/getting.gene.scores.sh)

## 12. Summary methods for species trees
>We builtd the species trees based on the coalescent model via [ASTRAL](https://arxiv.org/pdf/1904.03826) and latest versions implemented within the [ASTER PhyloSuite](https://github.com/chaoszhang/ASTER). We implemented the [weighted ASTRAL](https://github.com/chaoszhang/ASTER/blob/master/tutorial/wastral.md), which accounts for both, branch lengths and support (--mode 1) to improve accuracy. Alternativelly, it also allow for unweighted approach  which account only for branch length (--mode 4) See the comparisons [here](https://academic.oup.com/mbe/article/39/12/msac215/6750035). 

>**Rationale** Why don't we address the concatenated approach here? The main phylogenetic premise of the coalescent approach is to consider the individual evolutionary history of each gene (= heterogeneity). In the integrative phylogenomic approach, it is also necessary to be attentive to the phylogenetic signal contained in the data and biological processes affecting the nodes, and although the concatenated approach presents more signal when quantified in a supermatrix. Certainly, we will obtain greater support, but also incorrect phylogenetic relationships (or topology) in concatenated approaches. We need to consider that gene tree heterogeneity is prevalent in phylogenomic data. If gene heterogeneity is absent, this is the only way to consider statistical consistency for concatenation analyses; otherwise, the single tree will be inconsistent and may be positively misleading. Thus, in the phylogenomic era, we must account for **incongruences** as a new metric, as suggested in our integrative phylogenomic approach. 

>Although we have not considered branch lenghts in this study, it is important to known that ASTRAL-like methods estimate branch lengths in coalescence units (CULength) for all the internal branches. Thus, the lengths of the branches are proportional to the number of generations spanned by the branch and inversely proportional to the population size (please read this [paper](https://arxiv.org/pdf/1904.03826) and this [one](https://www.cell.com/trends/ecology-evolution/abstract/S0169-5347(09)00084-6?_returnURL=https%3A%2F%2Flinkinghub.elsevier.com%2Fretrieve%2Fpii%2FS0169534709000846%3Fshowall%3Dtrue)). The CUlength is important in the colacescent model approach because CULength is what identifies the amount of discordance/conflict in the topology. Short branches lead to more discordance, especially when adjacent to other long branch. However, [CASTLES](https://github.com/ytabatabaee/CASTLES) is the new tool within the ASTER Phylosuite that allows you to estimate branch length in substitution units (SULength).

>See below:

[Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/wastral.m1.bearing.sh) - weighted ASTRAL (--mode 1)

>Before running the next code, we need to collapse all branches in the tree.
[Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/phykit.collapse.branches.sh)

[Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/wastral.collall.m4.sh) - unweighted ASTRAL (--mode 4)

[Code](https://github.com/cassiabitencourt/Signal-based-phylogenomics/blob/main/Scripts/local/wastral.s0.sh) - s0 (no annotations)

>All scripts to run _wASTRAL_ with signal-bearing and all-genes datasets can be found [here](https://github.com/cassiabitencourt/Signal-based-phylogenomics/tree/main/Scripts).

## 13. Rooting the species tree

>Rooting species trees: here we use 19 outgroups to do so. If you would like to force the outgroups to be monophyletic, use phyx package for this purpose. See the [phyx option](https://github.com/FePhyFoFum/phyx/wiki/Program-list). Below is an example of command used:

```
/opt/homebrew/bin/pxrr -t Apocynaceae_final_RAxML_allcleanebg.tre -g Utania_racemosa_PAFTOL005230,Chironia_baccifera_PAFTOL005228,Gelsemium_elegans_SRR12009649,Psychotria_borbonica_PAFTOL021587,Schizocolea_linderi_PAFTOL005887,Plocama_calabrica_PAFTOL021615,Ophiorrhiza_winkleri_PAFTOL005263,Luculia_pinceana_PAFTOL005309,Didymosalpinx_norae_PAFTOL021419,Antonia_ovata_PAFTOL005873,Strychnos_splendens_PAFTOL005235,Neuburgia_corynocarpa_PAFTOL007837,Spigelia_pulchella_PAFTOL005874,Geniostoma_borbonicum_PAFTOL006558 > SpeciesTree_PxrrRooted_Apocynaceae_final_RAxML_allcleanebg.tre
```

>However, there is now an alternative option in [PhyKIT](https://jlsteenwyk.com/PhyKIT/usage/index.html#root-tree), but it does not force the outgroup to be monophyletic. Therefore, you may find them to be non-monophyletic. First, you need to create a plain text file with all the taxa you want to use as outgroups, to do so we used this command:

```
phykit tip_labels species_tre.tre > toroot
```

>After deleting all internal groups (in this case, Apocynaceae species), our toroot file looks like this:

```
Gelsemiaceae_Gelsemieae_na_Gelsemium_elegans_SRR_12009649
Gentianaceae_Chironieae_na_Chironia_baccifera_ERR_5033620
Gentianaceae_Helieae_na_Macrocarpaea_stenophylla_ERR_5033623
Gentianaceae_Potalieae_na_Utania_racemosa_ERR_5034753
Gentianaceae_na_na_Exacum_exiguum_ERR_5033621
Gentianaceae_na_na_Voyria_aurantiaca_ERR_5033624
Loganiaceae_Antonieae_na_Antonia_ovata_ERR_5033804
Loganiaceae_Loganieae_na_Geniostoma_borbonicum_ERR_5034022
Loganiaceae_Spigelieae_na_Spigelia_pulchella_ERR_5034794
Loganiaceae_Strychneae_na_Neuburgia_corynocarpa_ERR_5034931
Loganiaceae_Strychneae_na_Strychnos_splendens_ERR_5033625
Rubiaceae_Colletoecemateae_Rubioideae_Colletoecema_tortistilum_ERR_5033630
Rubiaceae_Luculieae_NA_Luculia_pinceana_ERR_5033658
Rubiaceae_Octotropideae_Dialypetalanthoideae_Didymosalpinx_norae_ERR_7622028
Rubiaceae_Ophiorrhizeae_Rubioideae_Ophiorrhiza_winkleri_ERR_5033642
Rubiaceae_Perameae_Rubioideae_Perama_dichotoma_ERR_5033646
Rubiaceae_Psychotrieae_Rubioideae_Psychotria_borbonica_ERR_7622107
Rubiaceae_Putorieae_Rubioideae_Plocama_calabrica_ERR_7622120
Rubiaceae_Schizocoleeae_Rubioideae_Schizocolea_linderi_ERR_5033809
```

>Then you need only to root the species tree. It will automatically save a tree with the extension .rooted:

```
phykit root_tree species_tree.tre -r toroot
```

## Contributions  
**Cássia Bitencourt | Kew Research Fellow** in the [Royal Botanic Gardens, Kew](https://www.kew.org/science) | [Trait, Diversity and Function Department](https://www.kew.org/science/our-science/departments/trait-diversity-and-function) | [Character Evolution Team](https://www.kew.org/science/our-science/departments/trait-diversity-and-function/character-evolution) | [Antonelli Lab](https://antonelli-lab.net)

**Any questions?** Feel free to get in touch via c.bitencourt@kew.org  

**Citation:** xxxxx  

I would like to dedicate my deepest thanks to the co-developers **Sidonie Bellot, Mohammad Vatanparast, Oscar A. Pérez-Escobar, and Rowan Schley** for their kind assistance and teachings in bioinformatics. Thank you very much, my friends!

For more phylogenomics, please refer to the following links:
- Sidonie Bellot: [GitHub Link](https://github.com/sidonieB/Workflows/blob/main/3_from_sequences_to_phylogenies.md)
- Mohammad Vatanparast: [GitHub Link](https://github.com/Smithsonian/Fabaceae_Phylogenomics_workflow.git)