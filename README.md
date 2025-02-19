Cell Ranger ATAC (v2.1.0) is a set of analysis pipelines that process Chromium Single Cell ATAC data which align reads, generate count matrix for peaks and transcription factors, perform clustering and differential accessibility analysis. 

Steps:
  1. Cellranger-atac count takes FASTQ files from cellranger-atac mkfastq and performs ATAC analysis, including:
    -  Read filtering and alignment
    -  Barcode counting
    -  Identification of transposase cut sites
    -  Detection of accessible chromatin peaks
    -  Cell calling
    -  Count matrix generation for peaks and transcription factors
    -  Dimensionality reduction
    -  Cell clustering
    -  Cluster differential accessibility
  
Please check following web site for detailed information: <a href="https://support.10xgenomics.com/single-cell-atac/software/pipelines/latest/what-is-cell-ranger-atac" target="_blank">10x Genomics - Cell Ranger ATAC</a>

Inputs: 
  - R1, R2 and R3 reads as triple collection

**example ATACv2 dataset:**

```
10k_pbmc_ATACv2_nextgem_Chromium_X_S2_L001_I1_001.fastq.gz
10k_pbmc_ATACv2_nextgem_Chromium_X_S2_L001_R1_001.fastq.gz
10k_pbmc_ATACv2_nextgem_Chromium_X_S2_L001_R2_001.fastq.gz
10k_pbmc_ATACv2_nextgem_Chromium_X_S2_L001_R3_001.fastq.gz
```

- I1: Dual index i7 read   (these index files are not used in pipeline)
- R1: Read 1                     (use R1 pattern section while creating collection)
- R2: Dual index i5 read (use R2 pattern while creating collection)
- R3: Read 2                    (use R3 pattern while creating collection)

**example ATACv1 dataset:**

```
10k_pbmc_ATACv1_nextgem_Chromium_X_S2_L001_I1_001.fastq.gz
10k_pbmc_ATACv1_nextgem_Chromium_X_S2_L001_I2_001.fastq.gz
10k_pbmc_ATACv1_nextgem_Chromium_X_S2_L001_R1_001.fastq.gz
10k_pbmc_ATACv1_nextgem_Chromium_X_S2_L001_R2_001.fastq.gz
```

- I1: Dual index i7 read   (these index files are not used in pipeline)
- R1: Read 1                     (use R1 pattern while creating collection)
- R2: Read 2                    (use R2 pattern while creating collection)
- I2: Dual index i5 read  (use R3 pattern while creating collection)


**For GEO Datasets:**

Cell Ranger ATAC requires three read files (R1, R2, and R3). However, GEO often lists data as “paired-end.” To address this, download all technical and biological reads using the **Custom GEO Download ** pipeline and select **all_technical_and_biological_reads** as the **mode**. This will create four fastq files for each sample, typically named `_R1, _R2, _R3, _R4`.

GEO datasets may follow **ATACv1** or **ATACv2** formats. To identify which files correspond to Read 1, Read 2, and the i7/i5 index reads, follow these steps:

1. Go to the <a href="https://www.ncbi.nlm.nih.gov/sra" target="_blank">NCBI SRA</a> page and search for your SRA ID (e.g., GSM7677381).  
2. Click on an **SRR** link (e.g., <a href="https://trace.ncbi.nlm.nih.gov/Traces/?view=run_browser&acc=SRR25497973&display=metadata" target="_blank">SRR25497973</a> ) to open its metadata.  
3. In the metadata view, open the **reads** tab and enable **technical reads**.

An example might look like this:

```
>gnl|SRA|SRR25497973.1.1A00124:... Technical (Technical)
cctaccat
>gnl|SRA|SRR25497973.1.2A00124:... Biological (Biological)
NTCATTGGCTGTCGCTGTTCCAGGTCCCGCCCACAGCGACCTCAATCCTG
>gnl|SRA|SRR25497973.1.3A00124:... Technical (Technical)
cagacgcgccaacctgattccttc
>gnl|SRA|SRR25497973.1.4A00124:... Biological (Biological)
ATCCCATCCCGTCCCAGCCGCTCGCCCGCCAATCCTGACTCGAGAATAC
```

- **8–10 nt reads** = Dual index i7 (not used by Cell Ranger ATAC)  
- **~24 nt reads** = Dual index i5  
- **~80–100 nt reads** = Read 1 and Read 2 (in the order they appear)

After you download the dataset using **Custom GEO Download pipeline**,  this pipeline will create four fastq files for each sample, typically named `_R1, _R2, _R3, _R4`.
For this example dataset,
files that has _R1 pattern will be Dual index i7, 
files that has _R2 pattern will be read 1,
files that has _R3 pattern will be Dual index i5 ,
files that has _R4 pattern will be read 2.

so to enter this data in triple format, please enter following patterns at the collection creation step:

- **R1 Pattern**: `_R2`  
- **R2 Pattern**: `_R3`  
- **R3 Pattern**: `_R4`

These assignments ensure Cell Ranger ATAC can correctly process the triple-read format.



Program Versions:
  - Cell Ranger ATAC (v2.1.0)
