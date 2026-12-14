# *Klebsiella pneumoniae* Wzi Structural Features Alignment

### Overview
The README document presents a brief summary of the steps used to retrieve, align and generate *wzi* comparative genomics data.

### Repository Structure

```text
Wzi-Structural-Feature-Alignment/
├── README.md
├── R_scripts/
│   └── wzi_conservation_analysis.R
├── python_scripts/
│   ├── extract_KL.py
│   ├── extract_Wzi.py
│   └── align_wzi.py
├── reference_data/
│   └── Klebsiella_pneumoniae_Species_Complex_K.gbk
└── outputs/
    └── KL_reference_mapping.csv
```

### File descriptions

- [README.md](README.md) – Summary of code execution
- [wzi_conservation_analysis.R](R_scripts/wzi_conservation_analysis.R) – R scripts used for conservation analysis
- [extract_KL.py](python_scripts/extract_KL.py) – Extract KL-related information
- [extract_Wzi.py](python_scripts/extract_Wzi.py) – Extract Wzi-related information
- [align_wzi.py](python_scripts/align_wzi.py) – Align Wzi sequences
- [Klebsiella_pneumoniae_Species_Complex_K.gbk](reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk) – Reference genome data
- [KL_reference_mapping.csv](outputs/KL_reference_mapping.csv) – KL reference mapping output

### Analysis Execution Procedure
The following steps were followed to run the analysis.<br>
#### Step 1. Download reference capsule biosynthesis loci (K loci/KL) from Kaptive 3.0 github

The reference file [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) containg reference KL was accessed from [Kaptive 3.0 database](https://github.com/klebgenomics/KpSC_surface_antigen_loci/blob/main/Klebsiella_pneumoniae_Species_Complex_K.gbk) (*last accessed: 11/09/2026*) and downloaded.

#### [Optional] Step 2. Map out CDS of each K loci from the reference file

The python script, [extract_KL.py](<python_scripts/extract_KL.py>), was created to map out CDS within each reference KL from the downloaded reference file. The script uses [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) as input data and generates [KL_reference_mapping.csv](<outputs/KL_reference_mapping.csv>) as output with the following information: *record_id*, *KL_type*, *Genes* and *Length*.

#### Step 3. Extract *wzi* nucleotide sequence from each reference KL

The python script, [extract_Wzi.py](<python_scripts/extract_Wzi.py>), was created to map out KL and extract *wzi* CDS from the downloaded reference file. The script uses [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) as input data and generates [KL_Wzi_mapping.csv](<outputs/KL_Wzi_mapping.csv>) and [Wzi_reference_sequences.fasta](<outputs/Wzi_reference_sequences.fasta>). The csv file contains following information: *Record_ID*, *KL_type*, *Genes*, *Length*, *Wzi_start*, *Wzi_endv*, *Wzi-strand* and *Wzi_CDS*. The script searches for CDS features with name "wzi" in a case-insensitive manner and extracts the associated *wzi* nucleotide sequence. A total of 176 *wzi* sequences were retrieved out of the 185 record entry. A new *.csv* file [wzi_loci.csv](<outputs/wzi_loci.csv>) with the information from [KL_Wzi_mapping.csv](<outputs/KL_Wzi_mapping.csv>) and filtered to exclude any empty record. 

#### Step 4. Alignment of Wzi amino acid sequences using MAFFT

The python script, [align_wzi.py](<python_scripts/align_wzi.py>), was created to translate the retrieved *wzi* nucleotide sequence to its respective amino acid sequence and align using MAFFT. The script uses [wzi_loci.gbk](<outputs/wzi_loci.csv>) as input data. The output is generation of [wzi_proteins_unaligned.csv](<outputs/wzi_proteins_unaligned.faa>) and [wzi_aligned.csv](<outputs/wzi_aligned.faa>). The latter file contains alignment of Wzi amino acid sequences and used as input data in the final analysis. This script searches for CDS features with name "wzi" in a case-insensitive manner and extracts the associated *wzi* nucleotide sequence. All 176 Wzi amino acid sequences were properly aligned. A new *.csv* file [wzi_loci.csv](<outputs/wzi_loci.csv>) with the information from [KL_Wzi_mapping.csv](<outputs/KL_Wzi_mapping.csv>) and filtered to exclude any empty record. 

#### Step 5. Analyze and generate plots from the Wzi alignment data

The R script [wzi_conservation_analysis.R](<R_scripts/wzi_conservation_analysis.R>) was used to analyze the aligned output from the previous step.
