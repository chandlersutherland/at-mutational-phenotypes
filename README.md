# at-mutational-phenotypes
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24706200.svg)](https://doi.org/10.5281/zenodo.24706200)

This repository contains the code for the manuscript, "Mutational phenotyping reveals low pollen mutation rates and immune-associated mutagenesis in Arabidopsis thaliana," pre-printed at bioRxiv. This work includes calling somatic mutations from restriction enzyme duplex consensus sequencing libraries generated from Arabidopsis. It includes a snakemake workflow that reproduces the analysis presented in the manuscript, from raw reads to every main and supplementary figure and table.  
  
Authors
* **Chandler A. Sutherland**
<a itemprop="sameAs" content="https://orcid.org/0000-0001-5840-7661" href="https://orcid.org/0000-0001-5840-7661" target="orcid.widget" rel="me noopener noreferrer" style="vertical-align:top;"><img src="https://orcid.org/sites/default/files/images/orcid_16x16.png" style="width:1em;margin-right:.5em;" alt="ORCID iD icon"></a>   
* **Ksenia V. Krasileva**
<a itemprop="sameAs" content="https://orcid.org/0000-0002-1679-0700" href="https://orcid.org/0000-0002-1679-0700" target="orcid.widget" rel="me noopener noreferrer" style="vertical-align:top;"><img src="https://orcid.org/sites/default/files/images/orcid_16x16.png" style="width:1em;margin-right:.5em;" alt="ORCID iD icon"></a>[:e-mail:](mailto:kseniak@berkeley.edu)  
  
  
## Abstract 
----  
Plants lack a strictly segregated germline, so mutations arising in somatic stem cells may be passed on to the next generation. However, how mutation rates differ between somatic and germline-relevant tissues has not been tested at high resolution. Duplex consensus sequencing allows for mutations to be accurately measured from individual DNA molecules, unlocking newly arising mutations as a phenotype for testing genetic and developmental control of mutation rate and type. We applied NanoSeq, a highly accurate duplex consensus sequencing method, to Arabidopsis thaliana, identifying 7,180 single nucleotide variants (SNVs) and 4,303 small insertion-deletions (indels) across four tissues, two photoperiods, and seven mutant genotypes. Within the same plant, pollen showed 3.6-fold lower SNV and 8.4-fold lower indel rates than leaves and was not significantly different from mutation accumulation estimates, allowing for single generation measurement of the germline mutation rate. Long-day grown leaves had higher somatic mutation rates driven by C>T substitutions, showing photoperiod control of somatic mutation accumulation. Loss of the mismatch repair protein MSH2 increased SNV and indel rates 55- and 79-fold, respectively, producing a mutation spectrum highly similar to MMR disruption in experimental systems across kingdoms. Loss of the DNA damage response kinase ATM and transcription-coupled repair protein CSA1 showed smaller increases in distinct contexts. Three autoimmune lines showed modest but significant increases in the somatic SNV rate, indicating genomic instability is associated with immune system activation. With mutation as a newly accessible phenotype, we observe protection of the plant germline genome, conservation of repair signatures across kingdoms, and immune activation as a source of somatic mutation.

## Workflow overview
Each workflow step has a corresponding snakemake rule file, listed in `workflow/rules`. 
1. `download.smk`: Download duplex sequencing libraries from sra
2. `reference.smk`:  Builds indexes for bwa and DupCaller
3. `annotation.smk`: gene and region BEDs, expression atlas classes (Mergner et al. 2020, E-MTAB-7978), trinucleotide frequencies, TAIR10 BSgenome
2. `mapping.smk`: textract duplex barcodes with DupCaller trim, mapping reads to the reference with bwa mem -> sort -> duplex family aware duplicate marking
3.  `germline.smk`: identify the germline variants per genotype using GATK per plant and then joint genotyping to generate the DupCaller germline mask 
4. `pon.smk`: generate a panel of normals to identify suspicious sites by scanning all libraries for high alt calls, generating a per-plant mask
5. `uni_ws.smk`: because the *uni-1D/+* genotype was generated in Ws-4 before backcrossing to Col-0, generate a personalized reference with the Ws-4 block around the UNI gene as identified by sequencing. 
6. `calling.smk`:  Call somatic mutations using DupCaller with the additional --mate-merge, --fragment-key, --indel-context-trim flags. Includes a final recurrence filter, that masks sites with mutation calls across libraries.
8.  `ma_lines.smk`; `cross_species.smk`: Download and processing of publicly available mutation accumulation line and experimental mutation signature data re-analyzed in this manuscript 
9. `figures.smk`, `tables.smk`: generating the final figures and tables, copied here at `output/figures/final_figures` 

[![Core workflow](docs/core_rulegraph.svg)](docs/core_rulegraph.svg)

## Reproducing Figures 
The figures can either be reproduced from the intermediate files (available on zenodo), or end to end from the raw reads.  
  
### From intermediate files
To regenerate the figures from intermediate data provided here instead of from the raw reads, download this zenodo folder and unzip it to record/. Clone the figure code from this repository. Download the two Phytozome reference files (below), and install conda or mamba.  zenodo_restore.py unpacks the tables into the per-library layout the figure rules read, and Snakemake then runs only the figure rules (51 jobs). 

```
# 1. software: R 4.4, Bioconductor, Snakemake 8.18.2, samtools
conda env create -f record/environment.yml
conda activate duplex_figures
Rscript -e 'remotes::install_github("sfhart33/mutspecdist", ref = "a30d6fa5d2bc3079218264793aa0d4ecc6896791", upgrade = "never")'
R CMD INSTALL record/calling_inputs/reference/BSgenome.Athaliana.TAIR.TAIR10_1.0.0.tar.gz

# 2. code
git clone <REPO URL> code && cd code && git checkout <TAG>

# 3. Phytozome references into data/, BEFORE step 4
mkdir -p data
gunzip -c /path/to/Athaliana_447_TAIR10.fa.gz > data/Athaliana_447_TAIR10.fa
cp /path/to/Araport11_GTF_genes_transposons.current.gtf data/
md5sum data/Athaliana_447_TAIR10.fa data/Araport11_GTF_genes_transposons.current.gtf   # compare with the table below
samtools faidx data/Athaliana_447_TAIR10.fa
cut -f1,2 data/Athaliana_447_TAIR10.fa.fai > data/Athaliana_447_TAIR10.genome   # chromosome sizes, read at workflow load

# 4. unpack the tables into the repository layout
python workflow/scripts/figure_tables/zenodo_restore.py ../record

# 5. dry run: should list 51 jobs, all figure rules (fig*, figS*, fig_table_*, final_figures)
snakemake -n final_figures --workflow-profile none --rerun-triggers mtime --config zenodo_restore=True

# 6. build
snakemake --cores 4 final_figures --workflow-profile none --rerun-triggers mtime --config zenodo_restore=True

```

The only figure panel not re-generated here is Supp Fig 1B, because its coverage BED wasn't included for space. R 4.4.0 and Bioconductor 3.19 were used.   
  
### From Raw Reads
```
# 1. code + driver environment (Snakemake 8.18.2 + Slurm plugin); each rule's tools are
#    installed from workflow/envs/ on first use
git clone <REPO URL> at-mutational-phenotypes && cd at-mutational-phenotypes
conda env create -f environment.yml
conda activate at-mutational-phenotypes

# 2. Phytozome references into data/ (same files as above)
mkdir -p data
gunzip -c /path/to/Athaliana_447_TAIR10.fa.gz > data/Athaliana_447_TAIR10.fa
cp /path/to/Araport11_GTF_genes_transposons.current.gtf data/

# 3. dry run; reads are downloaded from NCBI SRA (BioProject PRJNA1153585)
snakemake -n --config reads_from_sra=True

# 4. run on Slurm: first fill in <ACCOUNT>/<PARTITION> in workflow/profiles/slurm/config.v8+.yaml
snakemake --profile workflow/profiles/slurm --config reads_from_sra=True
```
- reads_from_sra=True must be capitalised.
- Run from a shell without a cluster R module loaded, because R_HOME/R_LIBS* break the conda R installs.
- `tmpdir` in config should be set to scratch storage

## License 
----
Code is freely available under the MIT license  

## Contact 
Please feel free to contact me directly with any questions or issues with the code  
Chandler Sutherland  - chandlersutherland@berkeley.edu
