# at-mutational-phenotypes
[![Zenodo DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24706200.svg)](https://doi.org/10.5281/zenodo.24706200)

This repository contains the code for the manuscript, "Mutational phenotyping reveals low pollen mutation rates and immune-associated mutagenesis in *Arabidopsis thaliana*," pre-printed at bioRxiv (<PREPRINT DOI>). This work includes calling somatic mutations from restriction enzyme duplex consensus sequencing libraries generated from Arabidopsis. It includes a snakemake workflow that reproduces the analysis presented in the manuscript, from raw reads to every main and supplementary figure and table.  
  
## Authors
* **Chandler A. Sutherland**
<a itemprop="sameAs" content="https://orcid.org/0000-0001-5840-7661" href="https://orcid.org/0000-0001-5840-7661" target="orcid.widget" rel="me noopener noreferrer" style="vertical-align:top;"><img src="https://orcid.org/sites/default/files/images/orcid_16x16.png" style="width:1em;margin-right:.5em;" alt="ORCID iD icon"></a>   
* **Ksenia V. Krasileva**
<a itemprop="sameAs" content="https://orcid.org/0000-0002-1679-0700" href="https://orcid.org/0000-0002-1679-0700" target="orcid.widget" rel="me noopener noreferrer" style="vertical-align:top;"><img src="https://orcid.org/sites/default/files/images/orcid_16x16.png" style="width:1em;margin-right:.5em;" alt="ORCID iD icon"></a>[:e-mail:](mailto:kseniak@berkeley.edu)  
  
  
## Abstract
Plants lack a strictly segregated germline, so mutations arising in somatic stem cells may be passed on to the next generation. However, how mutation rates differ between somatic and germline-relevant tissues has not been tested at high resolution. Duplex consensus sequencing allows for mutations to be accurately measured from individual DNA molecules, unlocking newly arising mutations as a phenotype for testing genetic and developmental control of mutation rate and type. We applied NanoSeq, a highly accurate duplex consensus sequencing method, to Arabidopsis thaliana, identifying 7,180 single nucleotide variants (SNVs) and 4,303 small insertion-deletions (indels) across four tissues, two photoperiods, and seven mutant genotypes. Within the same plant, pollen showed 3.6-fold lower SNV and 8.4-fold lower indel rates than leaves and was not significantly different from mutation accumulation estimates, allowing for single generation measurement of the germline mutation rate. Long-day grown leaves had higher somatic mutation rates driven by C>T substitutions, showing photoperiod control of somatic mutation accumulation. Loss of the mismatch repair protein MSH2 increased SNV and indel rates 55- and 79-fold, respectively, producing a mutation spectrum highly similar to MMR disruption in experimental systems across kingdoms. Loss of the DNA damage response kinase ATM and transcription-coupled repair protein CSA1 showed smaller increases in distinct contexts. Three autoimmune lines showed modest but significant increases in the somatic SNV rate, indicating genomic instability is associated with immune system activation. With mutation as a newly accessible phenotype, we observe protection of the plant germline genome, conservation of repair signatures across kingdoms, and immune activation as a source of somatic mutation.

## Workflow overview
Each workflow step has a corresponding Snakemake rule file in `workflow/rules`.
1. `download.smk`: download the duplex sequencing libraries from NCBI SRA. Optional (`--config reads_from_sra=True`); otherwise FASTQs are read from `data/samples/`.
2. `reference.smk`: build the bwa and DupCaller indexes.
3. `annotation.smk`: gene and region BEDs, expression atlas classes (Mergner et al. 2020, E-MTAB-7978), trinucleotide frequencies, TAIR10 BSgenome.
4. `mapping.smk`: extract duplex barcodes with DupCaller trim, map reads to the reference with bwa mem, sort, and mark duplicates by duplex family.
5. `germline.smk`: call germline variants per plant with GATK, then joint-genotype each genotype to build the DupCaller germline mask.
6. `pon.smk`: build a panel of normals by scanning all libraries for recurrent alternative alleles, giving a per-plant mask.
7. `uni_ws.smk`: the *uni-1D/+* line was generated in Ws-4 before backcrossing to Col-0, so build a personalized reference with the Ws-4 block around the UNI gene, as identified by sequencing.
8. `calling.smk`: call somatic mutations with DupCaller with the additional `--mate-merge`, `--fragment-key` and `--indel-context-trim` flags, then mask positions called in more than one plant and count each site once per plant.
9. `ma_lines.smk`, `cross_species.smk`: download and process the publicly available mutation accumulation line and experimental mutation signature data re-analyzed in this manuscript.
10. `figures.smk`, `tables.smk`: generate the final figures and tables, copied to `output/figures/final_figures`.

[![Core workflow](docs/core_rulegraph.svg)](docs/core_rulegraph.svg)

## Reproducing Figures 
The figures can either be reproduced from the intermediate files (available on zenodo), or end to end from the raw reads.  
  
### From intermediate files
To regenerate the figures and tables from the intermediate files instead of the raw reads, download the Zenodo record and unzip it to `record/`. `zenodo_restore.py` unpacks its tables into the per-library layout the figure rules read, and Snakemake then runs only the figure and table rules (52 jobs). Every rule's R and Python packages are installed from `workflow/envs/` on first use.

```
# 1. code + driver environment (Snakemake 8.18.2, samtools, htslib)
git clone https://github.com/chandlersutherland/at-mutational-phenotypes.git code && cd code && git checkout pre-print
conda env create -f environment.yml
conda activate at-mutational-phenotypes

# 2. Phytozome references into data/, BEFORE step 3
mkdir -p data
gunzip -c /path/to/Athaliana_447_TAIR10.fa.gz > data/Athaliana_447_TAIR10.fa
cp /path/to/Araport11_GTF_genes_transposons.current.gtf data/
md5sum data/Athaliana_447_TAIR10.fa data/Araport11_GTF_genes_transposons.current.gtf   # compare with the table below
samtools faidx data/Athaliana_447_TAIR10.fa

# 3. unpack the record into the repository layout
python workflow/scripts/zenodo_restore.py ../record

# 4. dry run: 52 jobs, the figure and table rules (fig*, figS*, fig_table_*, final_figures) and bsgenome_tair10
snakemake -n final_figures

# 5. build
snakemake --cores 4 final_figures
```

| reference | source | md5 (uncompressed) |
|---|---|---|
| `Athaliana_447_TAIR10.fa` | [Phytozome](https://phytozome-next.jgi.doe.gov/info/Athaliana_TAIR10) (JGI), *A. thaliana* genome 447: TAIR10 assembly | `b09144721ffa8990f8662a357de0b0ef` |
| `Araport11_GTF_genes_transposons.current.gtf` | Phytozome (JGI), *A. thaliana* genome 447: Araport11 annotation | `d0590b621ed7f485d8e3e8df6c44f1f4` |

Phytozome downloads need a free JGI account. Supp Fig 1A and 1B are restored as finished panels, because the per-base coverage BED they are drawn from is not in the record. The paper's figures were drawn with R 4.4.0 and Bioconductor 3.19; the workflow environment uses R 4.4 and Bioconductor 3.20, because bioconda does not provide 3.19.

### From Raw Reads
```
# 1. code + driver environment (Snakemake 8.18.2 + Slurm plugin); each rule's tools are
#    installed from workflow/envs/ on first use
git clone https://github.com/chandlersutherland/at-mutational-phenotypes.git && cd at-mutational-phenotypes
conda env create -f environment.yml
conda activate at-mutational-phenotypes

# 2. Phytozome references into data/ (same files as above)
mkdir -p data
gunzip -c /path/to/Athaliana_447_TAIR10.fa.gz > data/Athaliana_447_TAIR10.fa
cp /path/to/Araport11_GTF_genes_transposons.current.gtf data/
md5sum data/Athaliana_447_TAIR10.fa data/Araport11_GTF_genes_transposons.current.gtf   # compare with the table above

# 3. dry run; reads are downloaded from NCBI SRA (BioProject PRJNA1153585)
snakemake -n --config reads_from_sra=True

# 4. run on Slurm: first fill in <ACCOUNT>/<PARTITION> in workflow/profiles/slurm/config.v8+.yaml
snakemake --profile workflow/profiles/slurm --config reads_from_sra=True
```
- `reads_from_sra=True` must be capitalised.
- NCBI serves these runs directly only as SRA Lite, which replaces base qualities with a constant; DupCaller filters on base quality, so calls from SRA Lite reads differ from the paper's. Use the original-quality reads (ENA FASTQ mirror of PRJNA1153585, or the full SRA files).
- Run from a shell without a cluster R module loaded, because `R_HOME`/`R_LIBS*` break the conda R installs.
- Point `tmpdir` in `config/config.yaml` at scratch storage.

## Citation
- the manuscript: <PREPRINT DOI>
- the intermediate files: Zenodo, [10.5281/zenodo.24706200](https://doi.org/10.5281/zenodo.24706200)
- DupCaller: [10.1101/2025.07.13.664565](https://doi.org/10.1101/2025.07.13.664565)

## License
Code is freely available under the MIT license  

## Contact 
Please feel free to contact me directly with any questions or issues with the code  
Chandler Sutherland  - chandlersutherland@berkeley.edu
