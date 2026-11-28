// Pipeline: the gate's reference with every record's repeat tract replaced by N.
//
// TR_SCREEN matches 25-mers anywhere in a record, so a k-mer lying wholly inside a tract
// such as (AT)n hits any genome with the same microsatellite, however unique the flanks.
// bbduk does not index k-mers that contain N, so against this reference only k-mers that
// touch a flank can hit. The result feeds TR_SCREEN in place of `tr-loci.fa`; the gate and
// the allele caller keep reading the unmasked reference. See `hmp_project mask-tracts`.
process TR_MASK {
    label 'filter'

    input:
    path reference         // tr-loci.fa
    path table             // tr-loci.tsv

    output:
    path 'tr-loci.masked.fa', emit: fasta

    script:
    """
    ${params.cli} mask-tracts ${reference} ${table} --out tr-loci.masked.fa
    """

    stub:
    """
    cp ${reference} tr-loci.masked.fa
    """
}
