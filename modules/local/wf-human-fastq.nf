// Processes used by the FASTQ input route (see workflows/wf-human-fastq.nf):
//  - optional adapter/primer trimming with Cutadapt
//  - optional read QC with Sequali
//  - alignment of FASTQ reads with minimap2


// Trim adapters / primers from the reads. All options are provided by the user
// with `--cutadapt_args`, e.g. `--cutadapt_args "-g ADAPTER5 -a ADAPTER3 --revcomp -m 200"`.
process cutadapt {
    label "cutadapt"
    cpus { params.threads }
    memory 4.GB
    input:
        tuple val(meta), path(reads)
    output:
        tuple val(meta), path("${meta.alias}.trimmed.fastq.gz"), emit: reads
        path "${meta.alias}.cutadapt.txt", emit: report
    script:
    """
    # The Cutadapt report is written to stdout when the output is a file.
    cutadapt \
        -j ${task.cpus} \
        ${params.cutadapt_args} \
        -o ${meta.alias}.trimmed.fastq.gz \
        ${reads} > ${meta.alias}.cutadapt.txt
    """
}


// Create the Sequali QC report. `stage` is "raw" or "trimmed" and is only used to
// name the outputs, so that reports before and after trimming can be told apart.
process sequali {
    label "sequali"
    cpus { params.threads }
    memory 4.GB
    input:
        tuple val(meta), path(reads), val(stage)
    output:
        path "${meta.alias}.${stage}.sequali.{html,json}", emit: reports
    script:
    """
    sequali \
        --threads ${task.cpus} \
        --html ${meta.alias}.${stage}.sequali.html \
        --json ${meta.alias}.${stage}.sequali.json \
        ${reads}
    """
}


// Minimap2 mapping of FASTQ reads. This mirrors `minimap2_alignment` in
// `lib/_ingress.nf` (same preset, memory handling and mapped-reads check), but
// starts from FASTQ rather than from an unaligned BAM, so there is no BAM header
// to restore. A read group is added so that the sample name is present in the header.
process minimap2_alignment_fastq {
    cpus {params.ubam_map_threads + params.ubam_sort_threads}
    memory { (32.GB * task.attempt) - 1.GB }
    maxRetries 1
    errorStrategy {task.exitStatus in [137,140] ? 'retry' : 'finish'}
    input:
        path reference
        tuple val(meta), path(reads)
        tuple val(align_ext), val(index_ext) // either [bam, bai] or [cram, crai]
    output:
        tuple val(meta), env(has_maps), path("${meta.alias}.${align_ext}"), path("${meta.alias}.${align_ext}.${index_ext}"), emit: alignment
    script:
    """
    minimap2 -t ${params.ubam_map_threads} -a -x lr:hq --cap-kalloc 100m --cap-sw-mem 50m \
            -R '@RG\\tID:${meta.alias}\\tSM:${meta.alias}' \
            ${reference} ${reads} \
        | samtools sort -@ ${params.ubam_sort_threads} \
            --write-index -o ${meta.alias}.${align_ext}##idx##${meta.alias}.${align_ext}.${index_ext} \
            -O ${align_ext} --reference ${reference} -

    # Check that the first line is not unmapped
    REF_PATH=${reference} workflow-glue check_mapped_reads --xam ${meta.alias}.${align_ext} > env.vars
    source env.vars
    """
}
