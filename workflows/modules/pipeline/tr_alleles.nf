// Pipeline: one sample's gated reads turned into allele counts. Each read is cut to its first
// `max_read_length` bases, `alleles` finds every panel locus whose anchors it shows, and
// measures the repeat between them. The loci in the read's header are not used. See
// `hmp_project alleles` for what a spanning, flanking and ambiguous read is.
//
// The sample crosses as a value beside its reads, named by the workflow from the file's name
// minus `.loci.fastq.gz` and not its first dot's prefix: a spike sample is named for a
// genome, and a genome's accession has a dot in it.
//
// A few minutes of Python per sample over reads that are already a small slice of it, so
// one task per sample and no stream. Run for the HMP samples, and again by alias for the
// simulated spike-in reads, whose spanning fragments are kept as well (`fragments`): they
// are what SPIKE_MIX subsamples.
process TR_ALLELES {
    tag "${sample}"
    label 'filter'

    input:
    tuple val(sample), path(reads)   // <sample>.loci.fastq.gz
    path panel             // tr-panel.tsv
    val anchor             // anchor bases matched; '' for the panel's whole anchor
    val mismatches
    val max_read_length    // every read, each mate, is cut to this many bases
    val fragments          // true to also list each spanning fragment

    output:
    path "${sample}.alleles.tsv", emit: alleles
    path "${sample}.allele-stats.tsv", emit: stats
    path "${sample}.fragments.tsv.gz", optional: true, emit: fragments

    script:
    def anchor_option = anchor == '' ? '' : " --anchor ${anchor}"
    def fragments_option = fragments ? ' --fragments' : ''
    """
    ${params.cli} alleles ${reads} --panel ${panel} --sample ${sample} \\
        --mismatches ${mismatches} --max-read-length ${max_read_length}${anchor_option}${fragments_option}
    """

    stub:
    """
    printf 'sample\\tlocus_id\\tallele_bp\\treads\\n' > ${sample}.alleles.tsv
    printf '${sample}\\tL000001\\t26\\t1\\n' >> ${sample}.alleles.tsv
    printf 'sample\\treads_in\\tspanning\\tflanking\\tambiguous\\tunassigned\\tpairs_collapsed\\tpairs_discordant\\n' > ${sample}.allele-stats.tsv
    printf '${sample}\\t1\\t1\\t0\\t0\\t0\\t0\\t0\\n' >> ${sample}.allele-stats.tsv
    if [ '${fragments}' = 'true' ] ; then
        printf 'fragment\\tlocus_id\\tallele_bp\\nstub\\tL000001\\t26\\n' | gzip > ${sample}.fragments.tsv.gz
    fi
    """
}
