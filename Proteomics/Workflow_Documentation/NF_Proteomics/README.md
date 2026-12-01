# GeneLab Proteomics Processing Workflow

> GeneLab, part of [NASA's Open Science Data Repository (OSDR)](https://www.nasa.gov/osdr), has wrapped each step of the Proteomics processing pipeline ([PPP](https://github.com/nasa/GeneLab_Data_Processing/tree/master/Proteomics)) into a Nextflow workflow with validation and verification of output files built in after each step. This repository contains the Nextflow workflow code (NF_Proteomics) along with instructions for installation and usage. Exact workflow run info and PPP version used to process specific datasets that have been released are available in the *nextflow_processing_info.txt file on the [Open Science Data Repository (OSDR)](https://osdr.nasa.gov/bio/repo/), which can be found under 'Files' -> 'GeneLab Processed Proteomics Files' -> 'Supplemental Materials'.

<p align="center">
<a href="images/GL-proteomics-subwayplot.png"><img src="images/GL-proteomics-subwayplot.png" alt="GL proteomics subway plot"></a>
</p>

## General Workflow Information

### Implementation Tools

The current GeneLab Proteomics processing pipelines (PPP) for label-free quantification with match-between-runs ([GL-DPPD-[LFQ-MBR]](../../Pipeline_GL-DPPD-[LFQ-MBR]_Versions/GL-DPPD-[LFQ-MBR].md)), TMT10 ([GL-DPPD-[TMT10]](../../Pipeline_GL-DPPD-[TMT10]_Versions/GL-DPPD-[TMT10].md)), TMT16 ([GL-DPPD-[TMT16]](../../Pipeline_GL-DPPD-[TMT16]_Versions/GL-DPPD-[TMT16].md)), and TMT16 phosphoproteomics ([GL-DPPD-[TMT16-phospho]](../../Pipeline_GL-DPPD-[TMT16-phospho]_Versions/GL-DPPD-[TMT16-phospho].md)) are implemented as a single [Nextflow](https://nextflow.io/) DSL2 workflow that utilizes [Singularity](https://docs.sylabs.io/guides/3.10/user-guide/introduction.html) to run all tools in containers. This workflow (NF_Proteomics) is run using the command line interface (CLI) of any unix-based system. While knowledge of creating workflows in Nextflow is not required to run the workflow as is, [the Nextflow documentation](https://nextflow.io/docs/latest/index.html) is a useful resource for users who want to modify and/or extend this workflow.  

<br> 

# NF_Proteomics Workflow & Subworkflows

### NF_Proteomics Resource Requirements

The table below describes allocations in `conf/process_resources.config`, not a measured whole-workflow requirement. Concurrent processes can require more resources than any single row.

| Process | Initial CPU cores | Initial memory | Configured retry allocation |
|---------|-------------------|----------------|-----------------------------|
| Default | 1 | 2 GB | Unchanged |
| FRAGPIPE | 16 | 64 GB | Up to 22 cores / 256 GB on attempt 4 |
| RAWBEANS_QC_ALL | 8 | 64 GB | Unchanged |
| FRAGPIPEANALYSTR | 4 | 16 GB | Up to 12 cores / 48 GB on attempt 3 |
| MSSTATS / MSSTATSTMT / MSSTATSTMTPTM | 2 | 8 GB | Unchanged |
| PMULTIQC | 1 | 4 GB | Unchanged |
| GENERATE_MD5SUMS | 1 | 8 GB | 16 GB on attempt 2 |

These values describe existing configuration only; they are not new resource recommendations or evidence of successful full-scale runs.

> **Note:** These per-process resource allocations are defaults. They can be adjusted by modifying `cpus`, `memory`, and `time` in [`conf/process_resources.config`](workflow_code/conf/process_resources.config); executor settings in [`local.config`](workflow_code/conf/local.config), [`slurm.config`](workflow_code/conf/slurm.config), and [`pbspro.config`](workflow_code/conf/pbspro.config).

<br>

---
## Utilizing the Workflow

1. [Install Nextflow and Singularity](#1-install-nextflow-and-singularity)  
   1a. [Install Nextflow](#1a-install-nextflow)  
   1b. [Install Singularity](#1b-install-singularity)
2. [Download the Workflow Files](#2-download-the-workflow-files)  
3. [Fetch Singularity Images](#3-fetch-singularity-images)  
4. [Run the Workflow](#4-run-the-workflow)  
   4a. [Run the LFQ-MBR workflow on a GeneLab Proteomics dataset](#4a-run-the-lfq-mbr-workflow-on-a-genelab-proteomics-dataset)  
   4b. [Run the LFQ-MBR workflow with custom reference proteome](#4b-run-the-lfq-mbr-workflow-with-custom-reference-proteome)  
   4c. [Run the LFQ-MBR workflow on a custom dataset](#4c-run-the-lfq-mbr-workflow-on-a-custom-dataset)  
   4d. [Run the LFQ-MBR workflow with custom FragPipe workflow config](#4d-run-the-lfq-mbr-workflow-with-custom-fragpipe-workflow-config)  
   4e. [Run the TMT10 workflow on a custom dataset](#4e-run-the-tmt10-workflow-on-a-custom-dataset)  
   4f. [Resume a workflow from an existing FragPipe output folder](#4f-resume-a-workflow-from-an-existing-fragpipe-output-folder)
5. [Additional Output Files](#5-additional-output-files)
6. [Post-processing](#6-post-processing)  
<br>

---

### 1. Install Nextflow and Singularity 

#### 1a. Install Nextflow

Nextflow can be installed either through [Anaconda](https://anaconda.org/bioconda/nextflow) or as documented on the [Nextflow documentation page](https://www.nextflow.io/docs/latest/getstarted.html).

> Note: If you want to install Anaconda, we recommend installing a Miniforge version appropriate for your system, as documented on the [conda-forge website](https://conda-forge.org/download/), where you can find basic binaries for most systems. More detailed miniforge documentation is available in the [miniforge github repository](https://github.com/conda-forge/miniforge).
> 
> Once conda is installed on your system, you can install the latest version of Nextflow by running the following commands:
> 
> ```bash
> conda install -c bioconda nextflow
> nextflow self-update
> ```

<br>

#### 1b. Install Singularity

Singularity is a container platform that allows usage of containerized software. This enables the GeneLab PPP workflow to retrieve and use all software required for processing without the need to install the software directly on the user's system.

We recommend installing Singularity on a system wide level as per the associated [documentation](https://docs.sylabs.io/guides/3.10/admin-guide/admin_quickstart.html).

> Note: Singularity is also available through [Anaconda](https://anaconda.org/conda-forge/singularity).

> Note: Alternatively, Docker can be used in place of Singularity. See the [Docker CE installation documentation](https://docs.docker.com/engine/install/).

<br>

---

### 2. Download the Workflow Files

All workflow files are in the [workflow_code](workflow_code) directory of this repository. Use a reviewed checkout of the intended branch and record its commit before running. From the repository root:

```bash
cd Proteomics/Workflow_Documentation/NF_Proteomics
git rev-parse HEAD
```

The commands below assume this directory contains `workflow_code/`. Replace example `/path/to/...` values with real paths before execution.

**[STUB] Official release archive, release tag, and publication approval remain to be verified.** No downloadable release is asserted by these draft instructions.

<br>

---

### 3. Fetch Singularity Images

Although Nextflow can fetch Singularity images from a url, doing so may cause issues as detailed [here](https://github.com/nextflow-io/nextflow/issues/1210).

To avoid this issue, run the following command to fetch the Singularity images prior to running the NF_Proteomics workflow:
> Note: This command should be run in the location containing the `workflow_code` directory identified in [step 2](#2-download-the-workflow-files) above. Depending on your network speed, fetching the images will take ~20 minutes. Approximately 8GB of RAM is needed to download and build the Singularity images.

```bash
bash workflow_code/bin/prepull_singularity.sh workflow_code/conf/by_docker_image.config
```


Once complete, a `singularity` folder containing the Singularity images will be created. Run the following command to export this folder as a Nextflow configuration environment variable to ensure Nextflow can locate the fetched images:

```bash
export NXF_SINGULARITY_CACHEDIR=$(pwd)/singularity
```

<br>

---

### 4. Run the Workflow

While in the location containing the `workflow_code` directory identified in [step 2](#2-download-the-workflow-files), you are now able to run the workflow.

For organisms listed in the [GeneLab annotations table](https://github.com/nasa/GeneLab_Data_Processing/blob/master/GeneLab_Reference_Annotations/Pipeline_GL-DPPD-7110_Versions/GL-DPPD-7110-A/GL-DPPD-7110-A_annotations.csv), the workflow automatically stages the pinned reference proteome from the table `proteome` column (Figshare URL or local path) and resolves gene annotation files from `genelab_annots_link` using the `organism` field in the runsheet (LFQ) or sample sheet (TMT).

Below are examples of how to run the NF_Proteomics workflow:
> Note: Nextflow commands use both single hyphen arguments (e.g. -help) that denote general nextflow arguments and double hyphen arguments (e.g. --reference_version) that denote workflow specific parameters.  Take care to use the proper number of hyphens for each argument.

> Note: To use Docker or Podman instead of Singularity, use `-profile docker` or `-profile podman`. Nextflow will automatically pull images as needed.

> Note: The `-resume` parameter can be used to resume a previously interrupted workflow from where it left off (see [Nextflow documentation](https://www.nextflow.io/docs/latest/getstarted.html#modify-and-resume)) or to restart the workflow from a specific point by changing relevant parameters, which will re-execute that process and all downstream affected processes.

<br>

#### 4a. Run the LFQ-MBR workflow on a GeneLab Proteomics dataset

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --fragpipe_workflow LFQ-MBR \
   --accession OSD-581
```

<br>

#### 4b. Run the LFQ-MBR workflow with custom reference proteome

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --fragpipe_workflow LFQ-MBR \
   --runsheet "/path/to/runsheet" \
   --reference_proteome "/path/to/fasta"
```

> Note: Specifications for creating a runsheet manually are described [here](examples/runsheet/README.md).

<br>

#### 4c. Run the LFQ-MBR workflow on a custom dataset

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --fragpipe_workflow LFQ-MBR \
   --runsheet "/path/to/runsheet"
```

> Note: Specifications for creating a runsheet manually are described [here](examples/runsheet/README.md). The runsheet `organism` must match a `species` value in the [GeneLab annotations table](https://github.com/nasa/GeneLab_Data_Processing/blob/master/GeneLab_Reference_Annotations/Pipeline_GL-DPPD-7110_Versions/GL-DPPD-7110-A/GL-DPPD-7110-A_annotations.csv) unless you supply `--uniprot_id` or `--reference_proteome`.

<br>

#### 4d. Run the LFQ-MBR workflow with custom FragPipe workflow config

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --fragpipe_workflow LFQ-MBR \
   --fragpipe_workflow_config "/path/to/LFQ-MBR_edited.workflow" \
   --runsheet "/path/to/runsheet"
```

> Note: Use `--fragpipe_workflow_config` to override the default FragPipe workflow with a custom `.workflow` file. For example, `LFQ-MBR_edited.workflow` may have `msfragger.fragment_mass_tolerance=300` set (from the default value of 20).

<br>

#### 4e. Run the TMT10 workflow on a custom dataset

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --data_sheet "/path/to/data_sheet.csv" \
   --sample_sheet "/path/to/sample_sheet.csv" \
   --fragpipe_workflow TMT10
```

> Note: TMT workflows require both a data sheet and a sample sheet. See [runsheet examples](examples/runsheet/README.md) for OSD-514 TMT10 formats. Use `TMT10`, `TMT16`, or `TMT16-phospho` for `--fragpipe_workflow` as appropriate.

<br>

#### 4f. Resume a workflow from an existing FragPipe output folder

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --entry_point fragpipe_output \
   --fragpipe_output "/path/to/FragPipe" \
   --fragpipe_workflow LFQ-MBR \
   --runsheet "/path/to/runsheet"
```

<br>

#### Required Parameters For All Approaches:

* `workflow_code/main.nf` - Instructs Nextflow to run the NF_Proteomics workflow

* `-profile` - Container: `singularity` (or `docker` / `podman`). Executor: `local`, `slurm`, or `pbspro`. Combine them, e.g. `-profile singularity,slurm`.

> Note: The output directory will be named `GLDS-#` when using a OSD or GLDS accession as input, or `results` when running the workflow with only a runsheet as input.


<br>

**Additional Required Parameters For [4a](#4a-run-the-lfq-mbr-workflow-on-a-genelab-proteomics-dataset):**

* `--accession` - The OSD or GLDS ID for the dataset to be processed, eg. `GLDS-194` or `OSD-194`

* `--fragpipe_workflow` - FragPipe workflow configuration option: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho`

<br>

**Additional Required Parameters For [4b](#4b-run-the-lfq-mbr-workflow-with-custom-reference-proteome):**

* `--runsheet` - Path to the runsheet file containing data file paths and metadata required for processing

* `--reference_proteome` - Path to a custom reference proteome FASTA file

* `--fragpipe_workflow` - FragPipe workflow configuration option: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho`

<br>

**Additional Required Parameters For [4c](#4c-run-the-lfq-mbr-workflow-on-a-custom-dataset):**

* `--runsheet` - Path to the runsheet file containing data file paths and metadata required for processing

* `--fragpipe_workflow` - FragPipe workflow configuration option: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho`

<br>

**Additional Required Parameters For [4d](#4d-run-the-lfq-mbr-workflow-with-custom-fragpipe-workflow-config):**

* `--runsheet` - Path to the runsheet file containing data file paths and metadata required for processing

* `--fragpipe_workflow` - FragPipe workflow configuration option: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho`

* `--fragpipe_workflow_config` - Path to a custom FragPipe `.workflow` file

<br>

**Additional Required Parameters For [4e](#4e-run-the-tmt10-workflow-on-a-custom-dataset):**

* `--data_sheet` - Path to the data sheet containing the mzML files for each plex

* `--sample_sheet` - Path to the sample sheet containing sample level metadata and sample-to-channel mapping

* `--fragpipe_workflow` - FragPipe workflow configuration option: `TMT10`, `TMT16`, or `TMT16-phospho`

<br>

**Additional Required Parameters For [4f](#4f-resume-a-workflow-from-an-existing-fragpipe-output-folder):**

* `--entry_point` - `fragpipe_output`

* `--fragpipe_output` - Unzipped `fragpipe{assay_suffix}.zip` (default `fragpipe_GLProteomics.zip`) or the `FRAGPIPE` module `output/` folder

* `--fragpipe_workflow` - Must match the tables in that folder: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho`

* `--runsheet` (LFQ) or `--data_sheet` and `--sample_sheet` (TMT)

<br>

**Reference proteome (one of the following; default = annotations table lookup):**

* `--reference_table` - Path or URL to [GL-DPPD-7110-A_annotations.csv](https://github.com/nasa/GeneLab_Data_Processing/blob/master/GeneLab_Reference_Annotations/Pipeline_GL-DPPD-7110_Versions/GL-DPPD-7110-A/GL-DPPD-7110-A_annotations.csv). With runsheet/sample-sheet `organism`, resolves the pinned `proteome` FASTA and `genelab_annots_link` for DE_results. This is the default when `--uniprot_id` and `--reference_proteome` are unset.

* `--uniprot_id` - Optional override: UniProt proteome ID (e.g., `UP001231189`). Downloads via Philosopher `--id` instead of staging the table `proteome` column. Mutually exclusive with `--reference_proteome`.

* `--reference_proteome` - Optional override: path to a pre-formed reference proteome FASTA. Mutually exclusive with `--uniprot_id`.

> Note: For organisms not listed in the annotations table, or rows with an empty `proteome` column, specify `--uniprot_id` or `--reference_proteome`.

<br>

**Additional [Optional] Parameters For All Approaches**

> Note: See `nextflow run workflow_code/main.nf --help` and [Nextflow's CLI run command documentation](https://nextflow.io/docs/latest/cli.html#run) for more options and details on how to run Nextflow.

* `--entry_point` - `mzml` (default) or `fragpipe_output` (type: string, default: "mzml")
* `--fragpipe_output` - Unzipped `fragpipe{assay_suffix}.zip` (default `fragpipe_GLProteomics.zip`) or the `FRAGPIPE` module `output/` folder. Required when `--entry_point fragpipe_output` (type: string, default: null)
* `--isa_archive` - Path or URL to ISA.zip. If omitted, pulled from OSDR when runsheet (LFQ) or data sheet and sample sheet (TMT) are missing (type: string, default: null)
* `--tech_rep` - Technical replicate handling for FragPipe: `first` (default, keep the first technical replicate by runsheet order), `all` (search every technical replicate). LFQ: `Source Name` + Factor Value columns; TMT: plex + TechRepMixture + fraction. (type: string, default: "first")
* `--require_bioreplicate` - Require `Bioreplicate` in the input runsheet (LFQ) or sample sheet (TMT). If false, missing values are inferred within each condition from runsheet order. (type: boolean, default: true)
* `--drop_decoys_contams` - Drop Philosopher decoys (`rev_`) and contaminant-tagged IDs (`contam_`) before MSstats and FragPipeAnalystR. (type: boolean, default: true)
* `--keep_decoys_contams` - If true, the MSstats and FragPipeAnalystR inputs keep decoys and contaminants. (type: boolean, default: false)
* `--skip_vv` - Skip `VV_STEP` and `VV_CONCAT_FILTER`. End-of-run `VALIDATE_PROCESSING` still runs in post-processing. (type: boolean, default: false)
* `--fragpipe_tools` - Headless FragPipe `--config-tools-folder`: MSFragger / IonQuant / diaTracer JARs plus `ext/bruker/` and `ext/thermo/`. Unused when `--entry_point fragpipe_output` (type: string, default: "${projectDir}/conf/tools")
* `--fragpipe_workflow` - FragPipe workflow: `LFQ-MBR`, `TMT10`, `TMT16`, or `TMT16-phospho` (type: string, default: null)
* `--fragpipe_workflow_config` - Path to custom workflow config (type: string, default: null)
* `--uniprot_id` - UniProt proteome ID. Downloads a proteome from UniProt with Philosopher `--id` instead of the FASTA already listed in the annotations table. Mutually exclusive with `--reference_proteome`. Not needed when the organism row in `--reference_table` has a `proteome` URL or path. (type: string, default: null)
* `--reference_proteome` - Custom reference proteome FASTA path (type: string, default: null). Mutually exclusive with `--uniprot_id`.
* `--philosopher_reviewed` - If `--uniprot_id` downloads a proteome from UniProt instead of the FASTA already listed in the annotations table, pass Philosopher `--reviewed` (Swiss-Prot only). If this parameter is not set, `--reviewed` is used only for Arabidopsis (`UP000006548`), human (`UP000005640`), and mouse (`UP000000589`). Set `true` or `false` to override. (type: boolean, default: null)
* `--philosopher_isoforms` - Include protein isoforms in database when using `--uniprot_id` (type: boolean, default: false)
* `--philosopher_enzyme` - Enzyme for digestion: trypsin, lys_c, lys_n, glu_c, chymotrypsin (type: string, default: "trypsin")
* `--philosopher_spike_in` - Path to spike-in FASTA file to add to database (e.g., iRT peptides) (type: string, default: null)
* `--philosopher_contaminants` - Add cRAP protein sequences to database (type: boolean, default: true)
* `--philosopher_contaminants_prefix` - Philosopher `--contamprefix` (`contam_`). Empty/null = untagged. (type: string, default: "contam_")
* `--philosopher_decoy_prefix` - Prefix for decoy sequences (type: string, default: "rev_")
* `--philosopher_decoys` - Add decoy sequences to database (type: boolean, default: true)
* `--fp_analyst_levels` - Comma-separated levels: protein, peptide, gene, site. Default: protein,peptide (LFQ) or protein,gene,peptide,site (TMT) when null (type: string, default: null)
* `--fp_analyst_tmt_quant_type` - TMT only: abundance or ratio (type: string, default: "abundance")
* `--fp_analyst_lfq_type` - LFQ column type: Intensity, MaxLFQ, or Spectral Count. nonimputed_matrix/imputed_matrix assay: log2 for Intensity/MaxLFQ; raw for Spectral Count (type: string, default: "Intensity")
* `--fp_analyst_min_global_appearance` - Min % of samples in which a feature must be observed (0 = off) (type: integer, default: 0)
* `--fp_analyst_min_appearance_one_cond` - Min % observed in at least one condition before imputation (type: integer, default: 50)
* `--fp_analyst_normalization_method` - Normalization applied before DE: none, MD (median), GN (global) (type: string, default: "none")
<!-- vsn (Variance Stabilizing) is also available for LFQ/DIA only; not for TMT or Spectral Count -->
* `--fp_analyst_imputation_type` - Imputation: none, Perseus-type, knn, MLE, min, zero, bpca, QRILC, MinDet, MinProb, nbavg, mixed (type: string, default: "Perseus-type")
* `--fp_analyst_imputation_shift` - Perseus-type imputation shift in SD units (type: float, default: 1.8)
* `--fp_analyst_imputation_scale` - Perseus-type imputation scale factor (type: float, default: 0.3)
* `--fp_analyst_de_alpha` - Adjusted p-value threshold for DE significance (type: float, default: 0.05)
* `--fp_analyst_de_lfc` - Log2 fold change threshold for DE significance (type: float, default: 1.0)
* `--fp_analyst_de_fdr` - FDR correction: 'Benjamini Hochberg' or 'Local and tail area-based' (type: string, default: "Benjamini Hochberg")
* `--fp_analyst_enrichment_database` - Enrichr databases: `GO_Biological_Process_2021`, `GO_Cellular_Component_2021`, `GO_Molecular_Function_2021`, `MSigDB_Hallmark_2020`, `KEGG_2021_Human`, `Reactome_2022`. Comma-separated. '' = skip. ORA is always run on both the up- and down-regulated sets of features. (type: string, default: "Hallmark,GO_Biological_Process_2021")
* `--fp_analyst_gsea_database` - GSEA databases: Hallmark, GO_Biological_Process_2021, GO_Cellular_Component_2021, GO_Molecular_Function_2021, KEGG_2021_Human. Protein/gene/site only. '' = skip (type: string, default: "Hallmark,GO_Biological_Process_2021")
* `--fp_analyst_protein_feature_list` - Comma-separated protein IDs for feature plots. Empty = use top_n_protein (type: string, default: null)
* `--fp_analyst_gene_feature_list` - Comma-separated gene names for feature plots. Empty = use top_n_gene (type: string, default: null)
* `--fp_analyst_peptide_feature_list` - Comma-separated peptide IDs for feature plots. Empty = use top_n_peptide (type: string, default: null)
* `--fp_analyst_site_feature_list` - Comma-separated site IDs for feature plots. Empty = use top_n_site (type: string, default: null)
* `--fp_analyst_top_n_protein` - Plot top N most variable proteins when `fp_analyst_protein_feature_list` is empty. 0 = skip (type: integer, default: 10)
* `--fp_analyst_top_n_gene` - Plot top N most variable genes when `fp_analyst_gene_feature_list` is empty. 0 = skip (type: integer, default: 10)
* `--fp_analyst_top_n_peptide` - Plot top N most variable peptides when `fp_analyst_peptide_feature_list` is empty. 0 = skip (type: integer, default: 10)
* `--fp_analyst_top_n_site` - Plot top N most variable sites when `fp_analyst_site_feature_list` is empty. 0 = skip (type: integer, default: 10)
* `--fp_analyst_qc_plot_data` - Data for PCA, correlation, etc.: imputed or nonimputed (type: string, default: "nonimputed")
* `--fp_analyst_sample_cvs_full_range` - Sample CVs: full range or 0-1 (type: boolean, default: false)
* `--fp_analyst_volcano_display_names` - Display names on significant volcano points (type: boolean, default: true)
* `--fp_analyst_volcano_show_gene` - Show gene names (true) or protein/peptide ID (false) in volcano (type: boolean, default: true)
* `--multiqc_config` - Path to MultiQC config (type: string, default: conf/multiqc.config)
* `--reference_table` - Path or URL to GeneLab Reference Annotations table for organism lookup (type: string, default: [GL-DPPD-7110-A_annotations.csv](https://raw.githubusercontent.com/nasa/GeneLab_Data_Processing/refs/heads/master/GeneLab_Reference_Annotations/Pipeline_GL-DPPD-7110_Versions/GL-DPPD-7110-A/GL-DPPD-7110-A_annotations.csv)). Resolves pinned `proteome` FASTA and `genelab_annots_link` from runsheet/sample-sheet `organism` when `--uniprot_id` and `--reference_proteome` are unset.
* `--gene_annotations_file` - Override: direct path/URL to gene annotations table (type: string, default: null)
* `--assay_suffix` - Suffix to append to output filenames (type: string, default: "_GLProteomics")
* `--msstats_protein_csv` - Optional paired global-proteome Philosopher msstats.csv for MSstatsPTM adjustment on TMT16-phospho (type: string, default: null)
* `--msstats_protein_annotation` - MSstatsTMT annotation for that global-proteome assay. Required if `--msstats_protein_csv` is set (type: string, default: null)
* `--output_dir` - Parent path for workflow outputs (type: string, default: ".")
* `--results_dir` - Results directory name. If null, uses "results" (params.output_dir/results/) (type: string, default: null)
* `--publish_dir_mode` - Published outputs: copy, link, or symlink (type: string, default: "link")
* `--pbs_queue` - PBS Pro queue when using `-profile pbspro` (type: string, default: "normal")
* `--pbs_model` - PBS node model when using `-profile pbspro`. Adds `:model=<name>` (type: string, default: "")
* `--pbs_internet_queue` - PBS queue for fetch/download processes when using `-profile pbspro`. Empty uses `--pbs_queue` (type: string, default: "")
* `--walltime` - Default `process.time` on `-profile slurm` / `pbspro` (type: string, default: "2.h"). Ignored on `-profile local`
* `--errorStrategy` - Error handling strategy for Nextflow processes. Use "ignore" to allow workflow to continue on process failure (type: string, default: "terminate")

<br>

---

### 5. Additional Output Files

> Note: The outputs from the Proteomics Processing Pipeline are documented in the [GL-DPPD-[LFQ-MBR]](../../Pipeline_GL-DPPD-[LFQ-MBR]_Versions/GL-DPPD-[LFQ-MBR].md), [GL-DPPD-[TMT10]](../../Pipeline_GL-DPPD-[TMT10]_Versions/GL-DPPD-[TMT10].md), [GL-DPPD-[TMT16]](../../Pipeline_GL-DPPD-[TMT16]_Versions/GL-DPPD-[TMT16].md), and [GL-DPPD-[TMT16-phospho]](../../Pipeline_GL-DPPD-[TMT16-phospho]_Versions/GL-DPPD-[TMT16-phospho].md) processing protocols.

> **Interpretation:** MSstats (peptide/feature-level modeling summarized to proteins, without FragPipeAnalystR's Perseus-type imputation) and FragPipeAnalystR (limma on imputed intensities) are complementary and will not give identical hit lists. FPAR pathway analysis uses **human** Enrichr / MSigDB / `org.Hs.eg.db` libraries; matching non-human gene symbols does not establish orthology or species-native pathway validity. Non-human pathway support remains unresolved; no species-native pathway claim is made here. LFQ-MBR assumes one technically compatible cohort per OSDR assay.

> Note: All outputs are written to a subdirectory within `--output_dir`. If `--results_dir` is specified, its value is used as the subdirectory name. Otherwise, the subdirectory defaults to `results/` when `--accession` is not provided, or to the GLDS accession (`GLDS-X`) when `--accession` is provided.

**Processing Metadata**

- **LFQ-MBR**
   - **Metadata/sheets/\*\_proteomics\_v1_runsheet.csv** (table containing metadata required for processing, including the raw data files location)
   - Metadata/\*-ISA.zip (the ISA archive of the OSD datasets to be processed, downloaded from the OSDR)

- **TMT** (TMT10, TMT16, TMT16-phospho)
   - **Metadata/sheets/\*\_proteomics\_v1_data_sheet.csv** (table containing metadata required for processing, including the raw data files location)
   - **Metadata/sheets/\*\_proteomics\_v1_sample_sheet.csv** (table containing metadata required for processing, including the TMT channel and plex metadata)

**Version Capturing and Processed-Data Protocol Generation**

   - Output:
     - **GeneLab/software_versions_GLProteomics.md** (markdown table of software versions used in the workflow)
     - GeneLab/processed_data_protocol_GLProteomics.txt (processed-data protocol text)
     - VV_Logs/VV_log_fragpipe_GLProteomics.csv, VV_log_msstats_GLProteomics.csv (or VV_log_msstatstmt_GLProteomics.csv), VV_log_fpar_*_GLProteomics.csv, VV_log_final_GLProteomics.csv, VV_log_final_only_issues_GLProteomics.csv (between-step V&V + combine; skipped if `--skip_vv`)

<br>

Standard Nextflow resource usage logs are also produced as follows:
> Further details about these logs can also found within [this Nextflow documentation page](https://www.nextflow.io/docs/latest/tracing.html#execution-report).

**Nextflow Resource Usage Logs**

   - Output:
     - nextflow_info/execution_report_{timestamp}.html (an html report that includes metrics about the workflow execution including computational resources and exact workflow process commands)
     - nextflow_info/execution_timeline_{timestamp}.html (an html timeline for all processes executed in the workflow)
     - nextflow_info/execution_trace_{timestamp}.txt (an execution tracing file that contains information about each process executed in the workflow, including: submission time, start time, completion time, cpu and memory used, machine-readable output)
     - nextflow_info/pipeline_dag_{timestamp}.html (a visualization of the workflow process DAG)

<br>

---

### 6. Post-processing


The post-processing workflow is designed to validate processed data generated by the main workflow, package processing information, purge file paths when necessary, generate an md5sum table, and update the assay table for OSDR datasets.

To run the post-processing workflow, use the `--post_processing true` parameter in the Nextflow run command. Reuse the original `--output_dir` and `--results_dir` (or accession) so this targets the completed output directory, which must contain `processing_info/`. Post-processing can clean paths and create packaging/validation files; run it on a review copy when the original outputs must remain unchanged.

```bash
nextflow run workflow_code/main.nf \
   -profile singularity,local \
   --post_processing true
```

The outputs of the post-processing workflow are described below:

 **Processing Information Archive**

   - **GeneLab/processing_info_GLProteomics.zip** (Archive containing workflow execution metadata and FragPipeAnalystR R data objects)
     - processing_info/samples.txt (single column list of all sample or run names in the dataset)
     - processing_info/nextflow_processing_info_GLProteomics.txt (Nextflow execution logs captured via `nextflow log`)
     - processing_info/nextflow_run_command_GLProteomics.txt (Exact command line used to initiate the workflow)
     - processing_info/FragPipeAnalystR_*_GLProteomics.RData (SummarizedExperiment object `de_se` per FragPipeAnalystR level run: protein, gene, peptide, and site when applicable)

**Individual Output Files** 

 - GeneLab/updated_curation_tables/a*.txt (OSDR assay table with updated processed proteomics data columns)
 - GeneLab/<GLDS_accession>-validation_GLProteomics.log (Workflow output verification and validation log)
 - **GeneLab/processed_md5sum_GLProteomics.tsv** (md5sums for the processed data published on OSDR)


<br>

---

# Licenses

The software for the Proteomics pipeline and workflow is released under the [NASA Open Source Agreement (NOSA) Version 1.3](../../../Licenses/Proteomics_NOSA_License.pdf).


### 3rd Party Software Licenses

Licenses for the 3rd party open source software utilized in the Proteomics pipeline and workflow can be found in the [3rd_Party_Licenses sub-directory](License/3rd_Party_Licenses). 

<br>

---

## Notices

Copyright © 2026 United States Government as represented by the Administrator of the National Aeronautics and Space Administration.  All Rights Reserved. 

### Disclaimers

No Warranty: THE SUBJECT SOFTWARE IS PROVIDED "AS IS" WITHOUT ANY WARRANTY OF ANY KIND, EITHER EXPRESSED, IMPLIED, OR STATUTORY, INCLUDING, BUT NOT LIMITED TO, ANY WARRANTY THAT THE SUBJECT SOFTWARE WILL CONFORM TO SPECIFICATIONS, ANY IMPLIED WARRANTIES OF MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE, OR FREEDOM FROM INFRINGEMENT, ANY WARRANTY THAT THE SUBJECT SOFTWARE WILL BE ERROR FREE, OR ANY WARRANTY THAT DOCUMENTATION, IF PROVIDED, WILL CONFORM TO THE SUBJECT SOFTWARE. THIS AGREEMENT DOES NOT, IN ANY MANNER, CONSTITUTE AN ENDORSEMENT BY GOVERNMENT AGENCY OR ANY PRIOR RECIPIENT OF ANY RESULTS, RESULTING DESIGNS, HARDWARE, SOFTWARE PRODUCTS OR ANY OTHER APPLICATIONS RESULTING FROM USE OF THE SUBJECT SOFTWARE.  FURTHER, GOVERNMENT AGENCY DISCLAIMS ALL WARRANTIES AND LIABILITIES REGARDING THIRD-PARTY SOFTWARE, IF PRESENT IN THE ORIGINAL SOFTWARE, AND DISTRIBUTES IT "AS IS."

Waiver and Indemnity:  RECIPIENT AGREES TO WAIVE ANY AND ALL CLAIMS AGAINST THE UNITED STATES GOVERNMENT, ITS CONTRACTORS AND SUBCONTRACTORS, AS WELL AS ANY PRIOR RECIPIENT.  IF RECIPIENT'S USE OF THE SUBJECT SOFTWARE RESULTS IN ANY LIABILITIES, DEMANDS, DAMAGES, EXPENSES OR LOSSES ARISING FROM SUCH USE, INCLUDING ANY DAMAGES FROM PRODUCTS BASED ON, OR RESULTING FROM, RECIPIENT'S USE OF THE SUBJECT SOFTWARE, RECIPIENT SHALL INDEMNIFY AND HOLD HARMLESS THE UNITED STATES GOVERNMENT, ITS CONTRACTORS AND SUBCONTRACTORS, AS WELL AS ANY PRIOR RECIPIENT, TO THE EXTENT PERMITTED BY LAW.  RECIPIENT'S SOLE REMEDY FOR ANY SUCH MATTER SHALL BE THE IMMEDIATE, UNILATERAL TERMINATION OF THIS AGREEMENT. 

The GeneLab Proteomics Processing Pipeline and Workflow software also makes use of 3rd party Open Source software, released under the licenses indicated above.  A complete listing of 3rd Party software notices and licenses made use of in the GeneLab Proteomics Processing Pipeline and Workflow can be found in the [3rd Party Licenses README.md](License/3rd_Party_Licenses/README.md) file. 

<br>

---
**Developed by:**  
[STUB]

**Maintained by:**  
[STUB]

**Contributors:**  
[STUB]

## Conda and Mamba (optional)

Use `-profile conda,local` or `-profile mamba,local`. The core recipe covers Python and shell helpers. Override it with `--conda_core /absolute/environment/prefix` to reuse an existing environment. Use an absolute `conda.cacheDir` in a custom config for a shared cache.

Specialized processes require prepared environments, supplied as absolute prefixes or YAML files: `--conda_dp_tools`, `--conda_fragpipe`, `--conda_rawbeans`, `--conda_pmultiqc`, `--conda_fpar`, `--conda_msstats`, `--conda_msstatstmt`, and `--conda_msstatsptm`. Only environments for processes reached by the selected entry point are required. Match the versions in `conf/by_docker_image.config`; these profiles do not install vendor applications or change scientific parameters.

For FragPipe processes, also set `--fragpipe_home` to the installation containing `bin/fragpipe` and `tools/`, and supply `--fragpipe_tools` as usual. The environment must provide Java and the other required executables. Prepared environments must match the execution host architecture. Container profiles remain available; Conda is not the default.


## Review checkpoint

The [2026-11-06 comprehensive review](../../Review/REVIEW_2026-11-06.md) records the fixes, focused checks, historical output staging and unresolved release gates for this branch. This review is not scientific or NASA release approval.
