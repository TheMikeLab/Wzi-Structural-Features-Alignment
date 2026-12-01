# *Klebsiella pneumoniae* Wzi Structural Feature Alignment

### Overview
The README document presents a brief summary of the steps used to retrieve, align and generate *wzi* comparative genomics data.

### Repository Structure 
Wzi-Structural-Feature-Alignment/<br>
├── [README.md](<README.md>)/ - contains summary of code execution<br>
├── [R_scripts](<R_scripts>)/ - contains all R scripts used in the analysis<br>
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [wzi_conservation_analysis.R](<R_scripts/wzi_conservation_analysis.R>)<br>
├── [python_scripts](<python_scripts>)/ - contains all python scripts used in the analysis<br>
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [extract_KL.py](<python_scripts/extract_KL.py>)<br>
│&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [extract_Wzi.py](<python_scripts/extract_Wzi.py>)<br>
|&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [align_wzi.py](<python_scripts/align_wzi.py>)<br>
├── [reference_data](<reference_data>)/ - contains all data used as input<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>)<br>
├── [outputs](<outputs>)/ - contains all plots and data outputs<br>
&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;&nbsp;└── [KL_reference_mapping.csv](<outputs/KL_reference_mapping.csv>)<br>

### Analysis Execution Procedure
The following steps were followed to run the analysis.<br>
#### Step 1. Download reference capsule biosynthesis loci (K loci/KL) from Kaptive 3.0 github

The reference file [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) containg reference KL was accessed from [Kaptive 3.0 database](https://github.com/klebgenomics/KpSC_surface_antigen_loci/blob/main/Klebsiella_pneumoniae_Species_Complex_K.gbk) (last accessed: 11/09/2026) and downloaded.

#### [Optional] Step 2. Map out CDS of each K loci from the reference file

A Python script, [extract_KL.py](<python_scripts/extract_KL.py>), was created to map out CDS within each reference KL from the downloaded reference file. The script uses [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) as input data and generates [KL_reference_mapping.csv](<outputs/KL_reference_mapping.csv>) as output with the following information: *record_id*, *KL_type*, *Genes* and *Length*.

#### Step 3. Extract *wzi* nucleotide sequence from each reference KL

A Python script, [extract_Wzi.py](<python_scripts/extract_Wzi.py>), was created to map out KL CDS from the downloaded reference file. The script uses [Klebsiella_pneumoniae_Species_Complex_K.gbk](<reference_data/Klebsiella_pneumoniae_Species_Complex_K.gbk>) as input data and generates [KL_Wzi_mapping.csv](<outputs/KL_Wzi_mapping.csv>) as output with the following information: *Record_ID*, *KL_type*, *Genes*, *Length*, *Wzi_start*, *Wzi_endv*, *Wzi-strand* and *Wzi_CDS*. The script searches for CDS features with name "wzi" in case-insensitive manner and extracts the associated nucleotide sequence. A total of 176 *wzi* sequences were retrieved out of the 185 record entry.

#### Step 3. Alignment of Wzi amino acid sequences using MAFFT

A Python script was used to prepare the retrieved Wzi amino acid sequences for alignment using MAFFT.

#### Step 4. Analyze and generate plots from the Wzi alignment data

A Python script was used to prepare the retrieved Wzi amino acid sequences for alignment using MAFFT.
