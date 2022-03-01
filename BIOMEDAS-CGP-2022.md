## Introduction

Welcome to the practical exercises accompanying the lecture "**Comparative Genomics, Phylogenetics and other Sequence-based Analyses**". Below you will find a tutorial with code snippets which you are asked to follow and replicate. At some places you are asked to complete code or answer questions.

To record and potentially share your analyses, it is recommended to save and run your code in a notebook, for instance using [Jupyter](https://jupyter.org/install). Install instructions can be found on the Jupyter web site. Optionally, you may add the bash kernel as shown [here](https://github.com/takluyver/bash_kernel). Create a separate notebook for each exercise (day).
 

## Required software and computational resources

The minimal **resource requirements** are:
 * access to PC or remote machine with a UNIX operating system
 * 5 GB free disk space

The following **software** needs to be installed on your system:
 * [MMSeqs2](https://github.com/soedinglab/MMseqs2)
 * [PLASS](https://github.com/soedinglab/plass)
 * [HMMER](http://hmmer.org/)
 * [Megahit](https://github.com/voutcn/megahit)
 * [SRA Toolkit](https://github.com/ncbi/sra-tools)

You can install these tools using [Conda](https://conda.io/projects/conda/en/latest/user-guide/getting-started.html) as follows:

    conda install mmseqs2 plass megahit hmmer sra-tools

Or you create a specific environment for this exercise and activate it:

    conda create -n biomedas-exercise -c mmseqs2 plass megahit hmmer sra-tools
    conda activate biomedas-exercise

In addition, you need to install the following tool manually:
 * [NCBI's E-Utilities](https://www.ncbi.nlm.nih.gov/books/NBK179288/)

Instructions how to successfully complete the installation can be found on the web site that is reachable via the link about.


***

# **DAY 1 - Data, Homology search and Clustering**

Today we will work with a (small) sequencing data set of a (real) patient. The 61-year-old man was admitted with bilateral headache, gait instability, lethargy, and confusion in December 2016. Because of multiple tick bites in the preceding 2 weeks, he was prescribed the antibiotic doxycycline. Over the next 48 hours, he developed worsening confusion, weakness, and ataxia, and he returned to the hospital. He lived in a heavily wooded area in New Hampshire, had frequent tick exposures, and worked as a construction contractor in basements with uncertain rodent and bat exposures. His symptoms were diagnosed as Encephalitis with unknown causative agent.

You will get a link to the scientific publication at the end of the exercise.

Our **goal** is to identify the putatively causative agent in the sequencing data.


## The Data

Create a new directory for today's exercise where you save your data and code/notebook.

### Sequencing data

We will first download the raw sequencing data (accession **SRR5945842**) from the [Sequence Read Archive (SRA) repository](https://www.ncbi.nlm.nih.gov/sra) using the SRA Toolkit:

    prefetch SRR5945842                  # download data
    fastq-dump --split-files SRR5945842  # unpack data
    rm ~/ncbi/public/sra/SRR5945842.sra  # delete packed data

This should take about 20 seconds. Afterwards, you should have the files `SRR5945842_1.fastq` and `SRR5945842_2.fastq` containing the forward and reverse reads in your working directory.

### Pfam database

We also need the [Pfam](https://pfam.xfam.org/) database of known protein families. Let's download it:

    wget https://ftp.ebi.ac.uk/pub/databases/Pfam/current_release/Pfam-A.hmm.gz  # download
    gunzip Pfam-A.hmm.gz                                                         # unpack

This should take about 2.5 minutes. The unpacked Pfam database uses about 1.5 GB disk spaces. You can view the database, which contains one profile Hidden Markov Model (HMM) per protein family and comes in a text-based file format, with `more Pfam-A.hmm`. Also, you may want to try counting the included protein families using `grep` on the `NAME` field.

## Assemble at the protein level and compare with Pfam families

The standard NGS analysis approach would be to assemble the sequencing reads into contigs, extract open reading frames (ORFs) encoding predicted polypeptides, and run a homology search of these polypeptides against a protein reference database. We take a shortcut, and use [PLASS](https://pubmed.ncbi.nlm.nih.gov/31235882/) to assemble directly at the protein level. **Complete the following PLASS command**:

    plass assemble ... ... ... tmp_plass --threads 4

You can run the following commands to get a detailed help of how to use the program:

    plass -h
    plass assemble -h

After you have successfully executed PLASS, take a look at the resulting contig file in [FASTA format](https://en.wikipedia.org/wiki/FASTA_format). **How many contigs does it contain?** Note that PLASS produces many very similar protein sequences as it tries to uncover much of the variation in the data.

## Cluster protein sequences

In order to reduce redundancy in the assembled set of protein sequences, we can cluster the sequences and keep only one representative sequence per cluster. To do so, we can use MMSeqs2. **Take a look at the help of MMSeqs2 and complete the following MMSeqs2 clustering command**:

    mmseqs easy-cluster -h
    mmseqs easy-cluster ... ... tmp_mmseqs2 --threads 4

After executing MMseqs2 successfully, it will produce the following output files:

 * <result_name>_rep_seq.fasta: sequence file with one representative per cluster
 * <result_name>_all_seq.fasta: Fasta-like file with sequences group by cluster
 * <result_name>_cluster.tsv: adjacency list representing the clustering

### Analyzing the clustering results

Now do the following:

 * determine the number of clusters by counting the sequences in the representative file
 * determine the number of sequences for each cluster using the adjacency list file

You could do this by executing system commands from within Python / your Jupyter notebook. Alternatively, you could go to the console and inspect the files from there.

### Evaluating the impact of the choice of the coverage parameter on the clustering results

We will now analyze how the choice of clustering criteria / parameter values change the clustering results. We will start with the coverage parameter `-c`, e.g. the fraction of aligned (covered) residues. 

 * Repeat your MMSeqs2 clustering analysis with varying coverage values from 0.8 (default value) down to 0.2.
 * Count for each coverage value the number of clusters and the number of sequences for each cluster (you may want to write a small script in Python [or your preferred programming language] to do this)
 * Calculate the coefficient of variation of the number of sequences per cluster to assess evenness of the whole clustering. (you may use the `variation` function from the `scipy.stats` Python package)
 * Visualize / plot the relation of the coverage value and the number of clusters
 * Visualize / plot the relation of the coverage value and the coefficient of variation
 * Interpret the plots

### Evaluating the impact of the choice of the minimal sequence identity on the clustering results

Now we will analyze how the `--min-seq-id` impacts the clustering results. Do the same as above, but this time for `--min-seq-id` values from 0.0 (default value) to 1.0 with an increment of 0.1.


## Comparing assembled protein sequences against reference protein families

We will now return to the default clustering, corresponding to `-c=0.8` and `--min-seq-id=0.0`. We will compare all cluster representatives against the **Pfam** database using **HMMER**. Run the following command (adjust filenames if necessary):

    hmmsearch -o          SRR5945842_plass_clustered_rep_seq_vs_Pfam.out \
	          --domtblout SRR5945842_plass_clustered_rep_seq_vs_Pfam.tsv \
	          -E 0.001 \
	          Pfam-A.hmm  SRR5945842_plass_clustered_rep_seq.fasta

We specify the name of the standard human-readable output file with the `-o` parameter. In addition, we save the results in an easy-to-parse table format via the `--domtblout` parameter. We restrict the results with `-E 0.001` to the hits satisfying this E-value threshold. The last line in the command specifies the two major input parameters - the Pfam HMM profile database (which we downloaded above) and the cluster representative sequences in Fasta format. The HMMER search should take about 1 minute of runtime.

Now let's sort the result table by ascending E-value:

    (head -n 3 SRR5945842_plass_clustered_rep_seq_vs_Pfam.tsv && \
    tail -n +4 SRR5945842_plass_clustered_rep_seq_vs_Pfam.tsv | sort -n -r -k8) \
    > SRR5945842_plass_clustered_rep_seq_vs_Pfam_sorted.tsv

Take a look at the sorted HMMER result table. Find the Pfam accession numbers (5th table column) of the top 5 hits, go to the [Pfam home page](https://pfam.xfam.org/) and paste each accession into the search field to obtain further information about the the protein families that you found in the data. Did you identify any pathogen?


## Assemble at the nucleotide level

In order to obtain the actual genome sequence of the pathogen, we now assemble the data into nucleotide contigs using Megahit:

    megahit -1 SRR5945842_1.fastq -2 SRR5945842_2.fastq -o megahit

This should take about 1 minute of runtime. The major result file with the contig sequences is `megahit/final.contigs.fa`. **How many contigs does this Fasta file contain?**


## Compare pathogen genome to known references at the nucleotide level

By now you should know that we have identified a genome of an RNA virus from the *Flaviviridae* family in the data. Let's download all known flavivirus reference genome sequences from the RefSeq database. We will use NCBI's E-Utilities for that:

    taxid="11050" # taxonomy identifier of the flavivirus family
    esearch -db nucleotide -query "txid${taxid}[Organism:exp]" \
    | efilter -source refseq \
    | efetch -format fasta > flaviviridae_nt.fasta

This should take less than 20 seconds.

Now we run a simple nucleotide Blast of our assembled contig sequences against the flavivirus reference sequences. We first need to bring the reference database into a Blast-compatible format before we run the sequence homology search. **Complete the following two commands.** It might help to look at the help of the two programs first.

    makeblastdb -help
    blastn -help

    makeblastdb ... ...
    blastn ... ... -num_threads 4 -evalue 1e-5 > megahit_final.contigs-vs-flaviRefSeq.txt

We restrict the results to hits with an E-value of 1e-5 or better via the `-evalue` parameter. You can repeat the `blastn` command call with additionally specifying `-outfmt 6` to save the results in a tabular format. You can then use the accession number of a reference sequence in the hit table (2nd column) to find more information about that reference virus at [NCBI's GenBank website](https://www.ncbi.nlm.nih.gov/genbank/). 

Finally, you should be able to answer the following questions? 
 * **Which reference virus is most closely related to the assembled viral genome?**
 * **What sequence identity (percent of identical residues) do the two sequences share?**



## End of day 1

Today, we have seen how to assemble nucleotide and protein sequences using raw sequencing data and how to efficiently cluster sequences. Next week we will learn how to compute multiple sequence alignments and phylogenetic trees.

You can find the original publication [here](https://pubmed.ncbi.nlm.nih.gov/29020227).

***


# **DAY 2 - Alignment and Phylogeny**

Today, we will learn how to compute and analyze multiple sequence alignments. We will also perform a (small-scale) phylogenetic analysis. We will build on and use some of the results from previous week's exercise.

## Required software 

You need to have or install the following software on your UNIX machine:

 * [MMSeqs2](https://github.com/soedinglab/MMseqs2) (already installed during last week's exercise)
 * [HMMER](http://hmmer.org/) (already installed during last week's exercise)
 * [SeaView](http://doua.prabi.fr/software/seaview) alignment editor

Note that the **SeaView** package already included executables of programs for sequence alignment and phylogeny reconstruction. We will use them later today. To make all executables accessible under your UNIX system, either copy them to the working directory of today's exercise (not recommended) or add them to your `PATH` environmental variable (recommended).

 * [Modeltest-NG](https://github.com/ddarriba/modeltest)

In order install Modeltest-NG, go [here](https://github.com/ddarriba/modeltest/releases) and download the pre-compiled binary (executable program) for your operating system (Linux or OS). Then run the following commands under Linux (adjust filename under Mac):

    mv ~/Downloads/modeltest-ng-0.1.7-static.tar.gz . # move to current working directory
    tar -zxvf modeltest-ng-0.1.7-static.tar.gz        # unpack
    rm modeltest-ng-0.1.7-static.tar.gz               # delete downloaded archive
    mv modeltest-ng-static modeltest-ng               # rename program

 * [FigTree](https://github.com/rambaut/figtree)

In order install FigTree, go [here](https://github.com/rambaut/figtree/releases) and download the latest archive (FigTree_v1.4.4.tgz). Then run the following commands under Linux:

    mv ~/Downloads/FigTree_v1.4.4.tgz . # move to current working directory
    tar -zxvf FigTree_v1.4.4.tgz        # unpack
    rm FigTree_v1.4.4.tgz               # delete downloaded archive
    echo '#!/bin/sh' > figtree                                  # create
    echo 'java -jar FigTree_v1.4.4/lib/figtree.jar' >> figtree  # linked
    chmod +x figtree                                            # executable


## Sequence alignment

Let's recapitulate that we assembled a protein sequence of the flavivirus that was present in the patient's brain sample using **PLASS**. Have another look at the result file of the HMMER search against the **Pfam** reference database, named `SRR5945842_plass_clustered_rep_seq_vs_Pfam_sorted.tsv`. The top hit was against Pfam entry `Flavi_DEAD` with accession `PF07652`. The name of the top hit starts with `2049` in my analysis but it may be different in your analysis (in which case you need to change the sequence name accordingly in the following commands). 

Let's extract this sequence from the multi-Fasta file and save it into a separate file:

    grep -A 1 '>2049' ../Day1/SRR5945842_plass_clustered_rep_seq.fasta > 2049.fasta

We also extract the Flavi_DEAD HMM profile and save it into a separate file. Complete the following code (use the help of the `hmmfetch` tool to learn about its parameters):

    hmmfetch -h
    hmmfetch ... ... > Flavi_DEAD.hmm

In addition to the Flavi_DEAD HMM profile, we also need the original alignment that was used to compute the profile. Do the following: 

 * Go to the [Pfam website](https://pfam.xfam.org/) and enter the profile HMM's accession number into the search field.
 * Click on **Alignments** on the left side
 * Choose the **Seed** alignment version
 * Choose **FASTA** as format
 * Chose **Dashes** as gap symbols
 * Click on **Generate** to download the alignment
 * rename the alignment file to `Flavi_DEAD.fasta` and save it into your working directory of today's exercise

We can now use the Flavi_DEAD profile to add the protein sequence of your flavivirus to the Flavi_DEAD alignment:

    hmmalign --mapali Flavi_DEAD.fasta --outformat A2M Flavi_DEAD.hmm 2049.fasta > Flavi_DEAD_2049.fasta

With `--mapali` we tell **hmmalign** to include the original alignment into the result. With `--outformat` we save the sequence alignment in a FASTA-compatible format.

Let's now have a look at our newly generate sequence alignment. Open the **SeaView** alignment viewer and load the alignment. One way to do this under UNIX:

    seaview Flavi_DEAD_2049.fasta &

Inspect how our assembled flavivirus sequence `2049` aligns to the other sequences. **What do you notice?**

Let's now re-align all sequences. You can do this as follows:

 * Select all sequences by clicking on their names.
 * Go to **Align** and choose **Align all**
 * Then go to **File** and choose **Save** to save the adjusted alignment.

## Phylogenetic tree reconstruction

We need to further clean the alignment before running the phylogenetic analysis. In particular, we need to take care of poorly conserved sites (alignment columns) as well as of long stretches of insertions/deletions.

Let's extract conserved and informative alignment blocks using the Gblocks tool as follows:

 * Go to **Sites** and choose **Create set**.
 * Then click on **Gblocks** and select the first 3 (self-explanatory) options in the pop-up window.
 * Click **OK** and inspect the results.
 * Then save the alignment blocks as a new, concatenated alignment by going to **File** and choosing **Save selection**.
 * Name the new alignment file `Flavi_DEAD_2049_Gblocks.fasta`.

Now open a second SeaView Window and load the Gblocks alignment (don't close the first SeaView window). Compare the two alignments by eye. Then save the alignment in another format - the Phylip format - as follows:

 * Go to **File** and choose **Save as...**
 * At the bottom, select **Phylip (*.phy)** as output format.
 * Click on **Save** to create a file named `Flavi_DEAD_2049_Gblocks.phy`

We will need this file with the alignment in Phylip format later. But for now, we create a quick phylogenetic tree within SeaView as follows:

 * Go to **Trees** and choose **Distance methods**
 * Choose **NJ** and click on **Go** to construct a neighbor joining tree that will be shown to you in a pop-up window

Now we repeat the phylogenetic analysis, this time using a maximum likelihood framework, outside of SeaView. First, we will conduct a model selection analysis, that is, we will determine the evolutionary model that fits best to the data (sequence alignment) using the Modeltest-NG program. Complete the following command (use the help to learn about the parameters of the program call):

    ./modeltest-ng --help
    ./modeltest-ng -i ... -d ...

Execution of the command should take a few seconds. Once the calculations are completed, inspect the results in `Flavi_DEAD_2049_Gblocks.fasta.out`. **Which model fits best to the alignment?** 

Will will now use this model in **PhyML** to reconstruct a phylogenetic tree for our flavivirus alignment. Have a look at the help of PhyML and complete the program call:

    phyml -h
    phyml -i Flavi_DEAD_2049_Gblocks.phy -d ... -m ... -f m -a e -c ... -o tlr -b 100

Note that we specify a **bootstrap analysis with 100 replicates** via `-b 100`. The calculation may take a few minutes to complete. The reconstructed maximum likelihood phylogeny can then be found in the file `Flavi_DEAD_2049_Gblocks.phy_phyml_tree.txt` which stores the tree in [Newick format](https://en.wikipedia.org/wiki/Newick_format).

Now view the tree using the Figtree tool:

    figtree Flavi_DEAD_2049_Gblocks.phy_phyml_tree.txt &


***


***


# **DAY 3 - Natural Selection**

Today, we will conduct a natural selection analysis. We will look at the [CD45 protein](https://www.ncbi.nlm.nih.gov/gene/5788), encoded by the protein tyrosine phosphatase receptor type C (PTPRC) gene, which has previously been shown to positive selection in primates, see for instance [here](https://academic.oup.com/mbe/article/21/8/1504/1060608). In particular, **look at Fig. 3 in the Filip et al. publication**.


## Sequence Data

Download a set of sequences of the extracellular domain of CD45 from different primate species including human [here](https://cloudstore.zih.tu-dresden.de/index.php/s/PnPGJ9DKAyYTr7c). Open the sequences in **SeaView**. You will see, that these are coding nucleotide sequences. You can view the encoded protein sequences by going to **Probs** and selecting **View as proteins** in SeaView.


## Sequence Alignment

Now compute a multiple alignment of the CD45 sequences at the protein level. Note, that you can switch back and forth between the nucleotide and protein views.

You will see that some of the sequences show long stretches of missing sequence (gaps), corresponding to alternative splice variants. For the natural selection analysis we are only interested in the longest splice form. Now, select all sequences and then de-select the ones with long stretches of missing sequence. Export the alignment selection to save it to a new file in Fasta format. Importantly, we want to export coding nucleotide alignment so you have to switch back from protein to nucleotide view before doing the export. Then open the new alignment again using SeaView.

Now, switch again to protein view and extract conserved blocks using **Gblocks** to remove poorly conserved alignment regions including insertions in one/few sequence(s). Export the alignment selection again in nucleotide form.


## Phylogenetic analysis

Assess the sequence diversity in the alignment by constructing a phylogenetic tree at the nucleotide level within SeaView. Do you need to remove some additional sequences from the alignment? A **hint**: Zero lengths of branches leading to tips in the tree indicate that two or more sequences are identical. Such redundant information should be removed prior to the subsequent analyses.


## Natural Selection

We will now conduct a natural selection analysis using the [Datamonkey Adaptive Evolution Server](https://www.datamonkey.org/). 

### Site-specific analysis

We will first look for selection across **Sites**. We want to test for **Pervasive** selection in a **Large** data set using a **Bayesian** approach. This should bring you to the **FUBAR** method. Fun the FUBAR method by uploading your alignment file; don't forget to provide an E-mail address to receive a notification after the job has completed.

After job completion, browse the results at the Datamonkey website. Order the result table in decreasing order of probability of a site to be under **positive selection**. Compare the top ranking site with the results in [Fig.3 of Filip et al.](https://academic.oup.com/mbe/article/21/8/1504/1060608). Also identify the three top-ranking site in your alignment using SeaView and compare the Datamonkey results for these site with that if their neighboring sites.

### Branch-specific analysis

Now, run an additional analysis to look across **Branches** for **Episodic** selection. This should bring you to the **aBSREL** method.
