/*
 * FASTQ input route. Produces the same `[xam, xai, meta]` channel as `ingress`
 * in `lib/_ingress.nf`, so everything downstream of ingress in `main.nf` is
 * unchanged:
 *   FASTQ -> (Sequali) -> (Cutadapt -> Sequali) -> minimap2 -> sorted CRAM/BAM
 * Sequali and Cutadapt are optional (`--sequali`, `--cutadapt`).
 */
include { fastq_ingress } from '../lib/ingress.nf'
include {
    cutadapt;
    sequali as sequali_raw;
    sequali as sequali_trimmed;
    minimap2_alignment_fastq;
} from '../modules/local/wf-human-fastq.nf'


workflow fastq_input {
    take:
        ref_file         // channel: reference FASTA
        alignment_exts   // [align_ext, index_ext]: either [bam, bai] or [cram, crai]
    main:
        // We do not need fastcat statistics here, they are computed downstream
        // from the alignments.
        ingressed_fastq = fastq_ingress([
            "input": params.fastq,
            "sample": params.sample_name,
            "sample_sheet": null,
            "analyse_unclassified": true,
            "analyse_fail": false,
            "stats": false,
            // Do not silently discard reads: the basecall model is not used on this route.
            "allow_multiple_basecall_models": true,
        ])
        | filter { meta, reads, stats -> reads }  // drop entries without reads
        | map { meta, reads, stats -> [meta, reads] }

        // Same restriction as the BAM route: a single sample per run.
        ingressed_fastq
            .count()
            .subscribe { int n_samples ->
                if (n_samples > 1) {
                    error "Too many samples found: (${n_samples}) in ${params.fastq}.\nPlease, ensure you provide a single file or folder with all the FASTQ files for a single individual."
                }
            }

        // QC and trimming
        preprocess_reports = Channel.empty()
        reads_to_align = ingressed_fastq

        if (params.sequali) {
            sequali_raw(ingressed_fastq.map { meta, reads -> [meta, reads, "raw"] })
            preprocess_reports = preprocess_reports.mix(sequali_raw.out.reports)
        }
        if (params.cutadapt) {
            cutadapt(ingressed_fastq)
            reads_to_align = cutadapt.out.reads
            preprocess_reports = preprocess_reports.mix(cutadapt.out.report)
            if (params.sequali) {
                sequali_trimmed(cutadapt.out.reads.map { meta, reads -> [meta, reads, "trimmed"] })
                preprocess_reports = preprocess_reports.mix(sequali_trimmed.out.reports)
            }
        }

        // Alignment. Add the meta keys that downstream code expects from `ingress`:
        // the output of the aligner is always a new file that has to be published
        // (`to_align`), and the BAM/CRAM check on mapped reads is in `has_mapped_reads`.
        bam_channel = minimap2_alignment_fastq(ref_file, reads_to_align, alignment_exts)
            .map { meta, has_maps, xam, xai ->
                [xam, xai, meta + [
                    to_align: true,
                    has_mapped_reads: has_maps == '1',
                    is_cram: xam.name.endsWith('.cram'),
                ]]
            }

    emit:
        bam_channel
        preprocess_reports
}
