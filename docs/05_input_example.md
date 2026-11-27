<!---Example of input directory structure, delete and edit as appropriate per workflow.--->
The `--bam` input parameter for this workflow accepts a path to a single BAM file, or a folder containing multiple BAM files for the sample. A sample name can be supplied with `--sample_name`.

```
(i)                     (ii)    
input_reads.bam     ─── input_directory
                        ├── reads0.bam
                        └── reads1.bam
```

## FASTQ input
Reads can alternatively be provided as FASTQ (`.fastq`, `.fq`, optionally gzipped) with `--fastq`, as a single file or as a folder with all the FASTQ files for a single sample (use either `--bam` or `--fastq`, not both). The reads are aligned with minimap2 before the analysis.

```
input_reads.fastq.gz    ─── input_directory
(or)                        ├── reads0.fastq.gz
                            └── reads1.fastq.gz
```

FASTQ files do not carry the basecaller model or modified-base tags, so `--mod` cannot be used, and `--override_basecaller_cfg` (or `--clair3_model_path`) must be given for small variant calling.

### Optional preprocessing
With `--fastq`, the reads can be trimmed with [Cutadapt](https://cutadapt.readthedocs.io/) (`--cutadapt`, with the options given in `--cutadapt_args`, e.g. `--cutadapt_args "-g ADAPTER5 -a ADAPTER3 --revcomp -m 200"`) and QC reports can be created with [Sequali](https://github.com/rhpvorderman/sequali) (`--sequali`, before and, if also trimming, after trimming). Both are off by default.

## Multiple samples
> **Experimental.** The per-sample output layout (`<outdir>/<sample_name>/<stage>/`), the `--outdir` option, `run_samples.sh` and the ClinVar comparison report have not yet been run end to end with Nextflow, including Nextflow 23.10.0. Try one sample first and check its output folder and `<outdir>/.runs/<sample>/run.log` before starting a large batch. Please report anything that does not work as described here.

The workflow analyses one sample per run. To analyse several samples, list them in a CSV file with a header line `sample,bam` (or `sample,fastq`) and use `run_samples.sh`, which starts one independent run per sample, so samples can never mix:

```
sample,bam
patient_01,/data/patient_01/bams
patient_02,/data/patient_02/bams
```

```
./run_samples.sh --samples samples.csv --outdir results --parallel 2 -- \
    --ref hg38.fa --snp --annotation --override_basecaller_cfg <model>
```

If your installation needs a specific Nextflow version, set `NXF_VER` in front of the command. It is passed on to every sample's run:

```
NXF_VER=23.10.0 ./run_samples.sh --samples samples.csv --outdir results --parallel 2 -- \
    --ref hg38.fa --snp --annotation --override_basecaller_cfg <model>
```

Without the script, run each sample yourself with `NXF_VER=23.10.0 nextflow run . --sample_name <sample> --bam <path> --outdir results ...` and then build the comparison report as shown below.

Everything after `--` is passed to every run. `--sample_name`, `--bam`, `--fastq` and `--outdir` are set per sample by the script. Sample names may contain only letters, digits, `.`, `_` and `-`. Each sample's results are written to `<outdir>/<sample>/` (see Outputs), and Nextflow work directories and logs are kept in `<outdir>/.runs/<sample>/`. A failed sample does not stop the others.

When the runs finish, a ClinVar comparison report is created at `<outdir>/wf-human-clinvar-comparison.html`. It needs `--snp` and `--annotation` and a human genome build supported by the annotation (hg19/hg38). It can also be built, or rebuilt, at any time from existing output folders:

```
python3 bin/workflow_glue/report_clinvar_compare.py --outdir results
```

