# MODULE STATUS

**Developer:** DEEP developer team

**Scripts status:** Run when requested by the DEEP coordinating team.

**Prerequisites:** Imputed genotype data. The DEEP methylation pipeline does not need to have been run.

**Script:** `01b_PCAplot.sh` in `genetic_only` mode, on the `global_pca_v2` branch.

**Data upload method:** Upload to the Bristol SFTP server, as for the [Second-round global PCA projection](Second-round-global-PCA-projection).

**Issue report to:** Prachand Issarapu <prachand.issarapu@lshtm.ac.uk> and Haotian Tang <haotian.tang@bristol.ac.uk>

# Global PCA projection for cohorts with genotype data only

This page is for cohorts that have imputed genotype data but have not run QC stage 01 of the DEEP pipeline, for example because methylation data are not yet available. The `genetic_only` mode of `01b_PCAplot.sh` prepares your genotypes and projects them onto the same reference PCA that all other cohorts use (see [Second-round global PCA projection](Second-round-global-PCA-projection)).

No genotypes or sample IDs are uploaded. The upload contains PC1 to PC10 without sample IDs and in shuffled order, binned counts, summaries and plots. Cohorts that prefer not to share per-person scores can upload binned counts, summaries and density plots only (see [Sharing options](Second-round-global-PCA-projection#sharing-options)).

Starting from your imputed genotypes, the script:

1. keeps the samples in your sample list and removes SNPs with imputation quality below 0.8;
2. infers the genome build and lifts GRCh37 positions over to GRCh38;
3. keeps the reference SNP positions and applies the 01b SNP QC (MAF, Hardy-Weinberg equilibrium, SNP and sample missingness, autosomes only);
4. renames SNPs to `chr:pos_A1_A2` and removes SNPs with invalid alleles and duplicate SNPs;
5. projects the samples onto the reference PCA, checks the outputs for sample IDs and draws the plots.

This mode prepares data for the global PCA only. It does not replace the standard pipeline QC.

# 1. Install the software

## 1.1 Download the scripts

```bash
git clone -b global_pca_v2 https://github.com/MRCIEU/DEEP_mqtls DEEP_mqtls_globalpca
cd DEEP_mqtls_globalpca
```

The path of this folder is your `scripts_directory`.

## 1.2 Create the software environment

Create the `deep_env` environment as described in [System requirements](System-requirements), Step 1, Option 1. Skip this if `deep_env` already exists on your server.

```bash
mamba env create --file deep_env.yml
```

This module needs only one group of the R packages listed in Step 2 of [System requirements](System-requirements): the packages used to infer the genome build and lift over positions. The methylation packages (meffil, EpiDISH, EasyQC and others) and the `hase_py2` environment are not needed.

```bash
mamba activate deep_env
R
```

```r
library(BiocManager)
if (!requireNamespace("restfulr", quietly = TRUE)) {
  BiocManager::install("restfulr", update = FALSE, ask = FALSE)
}
BiocManager::install(c("rtracklayer", "biomaRt", "GenomeInfoDb"), update = FALSE, ask = FALSE)
remotes::install_github("MRCIEU/GwasDataImport", upgrade = "never")
```

If BiocManager reports a version error, see "Troubleshoot BiocManager" in [System requirements](System-requirements).

Check that the environment is complete:

```bash
Rscript -e 'suppressPackageStartupMessages({library(data.table); library(dplyr); library(rtracklayer); library(GwasDataImport)}); cat("R packages OK\n")'
python -c 'import hail, matplotlib, pandas; print("Python packages OK")'
```

If you use conda, replace `mamba` with `conda` in all commands.

## 1.3 Encryption and upload

You need `gpg` to encrypt the results (see Step 3 of [System requirements](System-requirements)) and an account on the Bristol SFTP server to upload them (see [Setting up a key for the Bristol sFTP server](Install-and-set-up#setting-up-a-key-for-the-bristol-sftp-server)). If you cannot use SFTP, the results can be prepared for manual transfer instead (step 6).

# 2. Prepare the input files

Create a home directory for this analysis, separate from `scripts_directory`, with an `input_data` folder:

```text
<home_directory>/
└── input_data/
    ├── data.bed  data.bim  data.fam   imputed genotypes
    ├── data.info                      imputation quality of each SNP
    └── pca_samples.txt                samples to project
```

The file names are examples; the paths are set in the config file (step 3).

## 2.1 Genotype files

The genotype files follow the requirements in [Imputed genetic data](Imputed-genetic-data):

- one PLINK `bed`/`bim`/`fam` fileset containing all autosomes (other chromosomes are ignored);
- positions in GRCh37 or GRCh38 (the build is detected from the data);
- best-guess genotypes without a probability threshold;
- unique SNP IDs in the second column of the `bim` file, identical to the IDs in the imputation quality file. Any ID format works, for example rsIDs or `chr:pos:ref:alt`.

> [!IMPORTANT]
> If you convert dosages to PLINK format with PLINK 2, add `--hard-call-threshold 0.499999`, which calls every dosage to its nearest genotype. With `--hard-call-threshold 0`, and to a lesser extent with the PLINK 2 default, uncertain genotypes are set to missing, and many SNPs then fail the 95% call rate filter.

Filtering on MAF ≥ 0.01 and imputation quality ≥ 0.8 beforehand is fine but not required, because the script applies both. The conversion pages show how to create these files from common imputation outputs:

- [Convert minimac3 imputed data to bestguess data (vcf files)](Convert-minimac3-imputed-data-to-bestguess-data-(vcf-files))
- [Convert impute2 imputed data to bestguess data](Convert-impute2-imputed-data-to-bestguess-data)
- [Convert mach/minimac imputed data to bestguess data](Convert-mach-minimac-imputed-data-to-bestguess-data-(.info-.dose-or-.mlinfo-.mldose-files))

To check that SNP IDs are unique (no output means they are):

```bash
cut -f2 input_data/data.bim | sort | uniq -d | head
```

If they are not, rename them with `plink2 --bfile input_data/data --set-all-var-ids @:#_\$1_\$2 --new-id-max-allele-len 500 --make-bed --out input_data/data_ids`, and create the imputation quality file with the same IDs.

## 2.2 Imputation quality file

Three columns separated by spaces or tabs: SNP ID (as in the `bim` file), MAF, and imputation quality (INFO or R²). A header line is allowed.

```text
SNP MAF R2
1:10583_A_G 0.14 0.91
1:13116_G_T 0.08 0.85
```

SNPs with a value below 0.8 in the third column are removed.

## 2.3 Sample list

A plain text file with two columns and no header: the family ID (FID) and individual ID (IID) of each participant to include, exactly as they appear in the first two columns of the `fam` file. The columns can be separated by a space or a tab. Include the participants selected for DNA methylation profiling in DEEP, unless the coordinating team has agreed a different set with you.

For example, if `data.fam` starts like this:

```text
ABC0001 ABC0001 0 0 2 -9
ABC0002 ABC0002 0 0 1 -9
ABC0003 ABC0003 0 0 2 -9
ABC0004 ABC0004 0 0 1 -9
```

and participants ABC0001, ABC0003 and ABC0004 are to be included, `pca_samples.txt` is:

```text
ABC0001 ABC0001
ABC0003 ABC0003
ABC0004 ABC0004
```

To create it from the `fam` file and a list of the IIDs to include (one per line, here `ids_to_include.txt`):

```bash
awk 'NR==FNR {keep[$1]; next} ($2 in keep) {print $1, $2}' ids_to_include.txt input_data/data.fam > input_data/pca_samples.txt
```

> [!NOTE]
> A list saved from Excel or another Windows program has Windows line endings, and then no sample matches the `fam` file. Remove them before creating or using the list with `sed -i 's/\r$//' ids_to_include.txt input_data/pca_samples.txt`.

To check how many of the listed samples are in the genotype data:

```bash
awk 'NR==FNR {k[$1" "$2]; next} ($1" "$2) in k' input_data/pca_samples.txt input_data/data.fam | wc -l
```

## 2.4 Common starting points

| Your data | What to do |
|---|---|
| Imputed VCF files from an imputation server | Create one fileset and the imputation quality file as in [Convert minimac3 imputed data to bestguess data (vcf files)](Convert-minimac3-imputed-data-to-bestguess-data-(vcf-files)). |
| A PLINK 2 fileset (`pgen`/`pvar`/`psam`) with dosages | `plink2 --pfile <prefix> --hard-call-threshold 0.499999 --make-bed --out input_data/data` |
| PLINK files split by chromosome | Merge them into one fileset, as shown at the end of the conversion pages. |
| Positions in GRCh37 | Nothing to do. The script lifts them over to GRCh38. |
| rsIDs or another SNP ID format | Nothing to do, provided the IDs are unique and match the imputation quality file. |
| An imputation quality file with other columns or another column order | Write a new file with the ID, MAF and quality columns in that order, for example `awk '{print $1, $5, $7}' old.info > input_data/data.info`, with the column numbers changed to match your file. |
| Genotypes for more participants than should be included | List only the participants to include in the sample list (2.3). |

# 3. Create the config file

In `scripts_directory`, copy the template:

```bash
cp config.example config_<study>_gpca
```

Set these entries. The methylation and phenotype entries are not used by this module and can stay as they are.

```bash
study_name="ABC"                       # letters, numbers and underscores only
analyst_name="Your Name"
analyst_email="you@example.org"
sftp_username="your_sftp_username"     # provided by the DEEP coordinating team
key="~/.ssh/id_ed25519"
genome_build="37"                      # 37 or 38; the build is also inferred from the data
home_directory="/full/path/to/ABC_globalpca"
scripts_directory="/full/path/to/DEEP_mqtls_globalpca"
bfile_raw="${home_directory}/input_data/data"
quality_scores="${home_directory}/input_data/data.info"
mem="20"
nthreads="16"
```

Near the end of the file, set:

```bash
pca_mode="genetic_only"
pca_sample_list="${home_directory}/input_data/pca_samples.txt"
pca_share_level="individual"           # or "aggregate" to upload binned counts only
```

The SNP QC thresholds (`snp_maf`, `snp_hwe`, `snp_miss`, `snp_imiss`) keep their default values.

# 4. Run the projection

From `scripts_directory`, run:

```bash
mamba activate deep_env
./01b_PCAplot.sh -c ./config_<study>_gpca
```

Run it as you would any other large job on your server, for example within a batch job that requests the memory and threads set in the config. Because the first steps process the whole genotype file, this mode takes longer than for cohorts that have completed 01b, up to an hour or so for a large imputed dataset.

Check these lines in the log (`<home_directory>/results/01b_pca/logs/`). The example is from a GRCh37 test dataset; the numbers will differ for your cohort.

```text
pca_sample_list: 596 samples, 596 found in .../input_data/data.fam
Liftover complete. 41412 SNPs were successfully converted to GRCh38.
Inferred build: 37
Genotypes for projection: 40917 SNPs, 596 samples
coverage: 0.9912304077133651
WARNING: 362 of 41279 reference SNPs are absent (coverage 99.123%); they contribute the reference mean
01b_pca results passed: expected files only, no sample IDs found
Successfully completed script 01b_PCAplot
```

Coverage slightly below 100% is expected, because the SNP QC is applied to your own samples. The script stops if fewer than 95% of the reference SNPs can be used.

# 5. Check the results

The results and plots are described in [Check the results](Second-round-global-PCA-projection#check-the-results) on the second-round page. Please look at `<home_directory>/results/01b_pca/<study_name>_globalPCA_v2.png` before uploading.

The PC scores with sample IDs, and the prepared genotypes, stay on your server in `<home_directory>/processed_data/genetic_data/global_pca_v2/`. They are never uploaded.

# 6. Check and upload the encrypted results

```bash
./check_upload.sh -c ./config_<study>_gpca 01b_pca check
./check_upload.sh -c ./config_<study>_gpca 01b_pca upload
```

When prompted, enter the encryption password provided by the DEEP coordinating team. If you cannot use SFTP, run the upload in manual mode. It encrypts the results in the same way and lists the files to send:

```bash
./check_upload.sh -c ./config_<study>_gpca 01b_pca upload manual
```

# Troubleshooting

| Message or problem | What to do |
|---|---|
| `ERROR: deep_env environment not found in mamba or conda.` | Create the environment (step 1.2), or set `R_directory`, `Python_directory` and `Python2_directory` in the config. |
| `there is no package called 'GwasDataImport'` (or `rtracklayer`) | Install the R packages in step 1.2 inside `deep_env`. |
| `Error: none of the samples in ... are in ...fam` | The sample list must use the same FID and IID as the `fam` file (step 2.3). A one-column list is matched on IID. |
| `Error: could not infer genome build` | The `bim` positions do not look like GRCh37 or GRCh38. Contact the coordinating team. |
| The script stops because coverage is below 95% | Usually a genome build, SNP ID or allele coding problem. Check the SNP counts after each step in the log and contact the coordinating team. |
| The script stops straight away with no error when run with `sudo` | Git refuses to read a folder owned by another user. Run `git config --global --add safe.directory "$PWD"` in `scripts_directory`, then `sudo env "PATH=$PATH" "HOME=$HOME" ./01b_PCAplot.sh -c ./config_<study>_gpca`. |
| Java warnings about "illegal reflective access" | These come from Spark, which Hail uses, and are harmless. |
