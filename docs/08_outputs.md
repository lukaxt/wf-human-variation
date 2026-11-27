Output files may be aggregated including information for all samples or provided per sample. **Experimental:** this per-sample folder layout has not yet been run end to end with Nextflow. Please check the output folder of a first sample before relying on it.

Per-sample files are written to `<outdir>/{{ alias }}/`, in a numbered sub-folder per stage as shown below, and are prefixed with the respective alias.

| Title | File path | Description | Per sample or aggregated |
|-------|-----------|-------------|--------------------------|
| Sequali report of the input reads | {{ alias }}/00_preprocessing/{{ alias }}.raw.sequali.html | Sequali QC report of the input reads. Only with `--fastq` and `--sequali`. | per-sample |
| Sequali metrics of the input reads | {{ alias }}/00_preprocessing/{{ alias }}.raw.sequali.json | Sequali QC metrics of the input reads in JSON format. Only with `--fastq` and `--sequali`. | per-sample |
| Cutadapt report | {{ alias }}/00_preprocessing/{{ alias }}.cutadapt.txt | Summary of the adapter trimming. Only with `--fastq` and `--cutadapt`. | per-sample |
| Sequali report of the trimmed reads | {{ alias }}/00_preprocessing/{{ alias }}.trimmed.sequali.html | Sequali QC report after trimming. Only with `--fastq`, `--cutadapt` and `--sequali`. | per-sample |
| Sequali metrics of the trimmed reads | {{ alias }}/00_preprocessing/{{ alias }}.trimmed.sequali.json | Sequali QC metrics after trimming, in JSON format. Only with `--fastq`, `--cutadapt` and `--sequali`. | per-sample |
| Report of the alignment statistics | {{ alias }}/01_alignment/{{ alias }}.wf-human-alignment-report.html | Report summarising the results of the alignment statistics for the sample. | per-sample |
| JSON file of some base statistics | {{ alias }}/{{ alias }}.stats.json | This JSON file contains base statistics on the reads, mappings, SNPs and SVs for the sample. | per-sample |
| Report of the SNP workflow | {{ alias }}/02_snp/{{ alias }}.wf-human-snp-report.html | Report summarising the results of the SNP subworkflow for the sample. | per-sample |
| Report of the SV workflow | {{ alias }}/03_sv/{{ alias }}.wf-human-sv-report.html | Report summarising the results of the SV subworkflow for the sample. | per-sample |
| Report of the CNV workflow | {{ alias }}/05_cnv/{{ alias }}.wf-human-cnv-report.html | Report summarising the results of the CNV subworkflow for the sample. | per-sample |
| Report of the STR workflow | {{ alias }}/06_str/{{ alias }}.wf-human-str-report.html | Report summarising the results of the short tandem repeat subworkflow for the sample. | per-sample |
| Short variant VCF | {{ alias }}/02_snp/{{ alias }}.wf_snp.vcf.gz | VCF file with the SNPs for the sample. | per-sample |
| Structural variant VCF | {{ alias }}/03_sv/{{ alias }}.wf_sv.vcf.gz | VCF file with the SVs for the sample. | per-sample |
| Structural variant SNF | {{ alias }}/03_sv/{{ alias }}.wf_sv.snf | SNF file with the SVs for the sample, for onward multi-sample SV calling. | per-sample |
| Copy number variants VCF | {{ alias }}/05_cnv/{{ alias }}.wf_cnv.vcf.gz | VCF file with the CNV for the sample. | per-sample |
| ClinVar variant VCF | {{ alias }}/02_snp/{{ alias }}.wf_snp_clinvar.vcf.gz | VCF file with ClinVar annotations. | per-sample |
| Modified bases bedMethyl | {{ alias }}/04_mod/{{ alias }}.wf_mods.bedmethyl.gz | BED file with the aggregated modification counts for the sample. | per-sample |
| Modified bases bedMethyl (haplotype 1) | {{ alias }}/04_mod/{{ alias }}.wf_mods.1.bedmethyl.gz | BED file with the aggregated modification counts for haplotype 1 of the sample. | per-sample |
| Modified bases bedMethyl (haplotype 2) | {{ alias }}/04_mod/{{ alias }}.wf_mods.2.bedmethyl.gz | BED file with the aggregated modification counts for haplotype 2 of the sample. | per-sample |
| 5mC bigWig | {{ alias }}/04_mod/{{ alias }}.wf_mods.5mC.bw | bigWig for visualisation of aggregated 5mC modification counts. | per-sample |
| 5mC bigWig (haplotype 1) | {{ alias }}/04_mod/{{ alias }}.wf_mods.1-5mC.bw | bigWig for visualisation of aggregated 5mC modification counts for haplotype 1 of the sample. | per-sample |
| 5mC bigWig (haplotype 2) | {{ alias }}/04_mod/{{ alias }}.wf_mods.2-5mC.bw | bigWig for visualisation of aggregated 5mC modification counts for haplotype 2 of the sample. | per-sample |
| Short tandem repeat VCF | {{ alias }}/06_str/{{ alias }}.wf_str.vcf.gz | VCF file with the STR sites for the sample. | per-sample |
| Alignment file | {{ alias }}/01_alignment/{{ alias }}.cram | CRAM or BAM file with the aligned reads for the sample, generated when the input file is unaligned. | per-sample |
| Alignment file index | {{ alias }}/01_alignment/{{ alias }}.cram.crai | The index of the resulting CRAM or BAM file with the reads for the sample, generated when the input file is unaligned. | per-sample |
| Haplotagged alignment file | {{ alias }}/02_snp/{{ alias }}.haplotagged.cram | CRAM or BAM file of all input reads with haplotags added by phasing. | per-sample |
| Haplotagged alignment file index | {{ alias }}/02_snp/{{ alias }}.haplotagged.cram.crai | The index of the resulting CRAM or BAM file produced when haplotags have been added by phasing. | per-sample |
| Mean coverage for each region | {{ alias }}/01_alignment/{{ alias }}.regions.bed.gz | The mean coverage in the individual regions of the genome in BED format. | per-sample |
| Coverage per region above the given thresholds | {{ alias }}/01_alignment/{{ alias }}.thresholds.bed.gz | The BED reporting the number of bases in each region that are covered at or above each threshold values (1x, 10x, 20x and 30x). | per-sample |
| Distribution of the proportion of total bases covered by a given coverage value | {{ alias }}/01_alignment/{{ alias }}.mosdepth.global.dist.txt | The cumulative distribution indicating the proportion of total bases covered by a given coverage value, both genome-wide and by sequence. | per-sample |
| Mean coverage per sequence and target region | {{ alias }}/01_alignment/{{ alias }}.mosdepth.summary.txt | The summary of mean depths per chromosome and within specified regions per chromosome. | per-sample |
| BEDgraph of the single-base coverage | {{ alias }}/01_alignment/{{ alias }}.per-base.bedgraph.gz | The single-base coverage of the genome in BED graph format. | per-sample |
| BED summary | {{ alias }}/01_alignment/{{ alias }}.bed_summary.tsv | Tab separated table with the average coverage and percentage of positions that are covered to a given threshold, for each region specified in the `--bed` BED file. Only generated if the BED file has at least 4 columns, where the fourth column is the region label. | per-sample |
| Coverage BED summary | {{ alias }}/01_alignment/{{ alias }}.coverage_bed_summary.tsv | Tab separated table with the average coverage and percentage of positions that are covered to a given threshold, for each region specified in the `--coverage_bed` BED file. Only generated if the BED file has at least 4 columns, where the fourth column is the region label. | per-sample |
| Haplocheck contamination summary | {{ alias }}/01_alignment/{{ alias }}.haplocheck.tsv | A table generated by [haplocheck](https://mitoverse.readthedocs.io/haplocheck/haplocheck/), with estimate of contamination from the MT genome. | per-sample |
| FAI index of the reference FASTA file | {{ alias }}/01_alignment/{{ ref }}.fai | FAI Index of the reference FASTA file. | aggregated |
| GZI index of the reference FASTA file | {{ alias }}/01_alignment/{{ ref }}.gzi | GZI Index of the reference FASTA file. | aggregated |

## Comparison across samples
`run_samples.sh` (see "Multiple samples" in the input example) writes one extra aggregated file to the top of the output directory once all samples are done:

| Title | File path | Description | Per sample or aggregated |
|-------|-----------|-------------|--------------------------|
| ClinVar comparison report | wf-human-clinvar-comparison.html | Compares the ClinVar-annotated SNPs of all samples: counts per ClinVar class, sharing and concordance between samples, and a filterable variant-by-sample table. | aggregated |
