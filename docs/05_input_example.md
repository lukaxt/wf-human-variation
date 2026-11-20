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
