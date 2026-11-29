// Pipeline: how far a clonal template's reads stray from its modal allele, by motif length
// and allele length. Measured on *S. bongori* in Salter's high-template runs, and from the
// spike-ins, flagged "stutter unmeasured", when those give too few informative
// locus-samples. The profile is the null for within-sample entropy. See
// `hmp_project entropy stutter` and docs/pipeline/entropy.md.
process STUTTER {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
    path spiked            // results/spike/alleles-spiked.tsv
    path labels            // results/spike/spike-labels.tsv
    path panel             // results/catalog/tr-panel.tsv
    path samples           // samples.tsv
    path filter_summary    // results/filter/filter-summary.tsv
    val min_reads
    val min_locus_samples  // informative locus-samples S. bongori must give
    val seed

    output:
    path 'stutter-profile.tsv', emit: profile

    script:
    """
    ${params.cli} entropy stutter --alleles ${alleles} --spiked ${spiked} --labels ${labels} \\
        --panel ${panel} --samples ${samples} --filter-summary ${filter_summary} \\
        --min-reads ${min_reads} --min-locus-samples ${min_locus_samples} --seed ${seed} \\
        --out stutter-profile.tsv
    """

    stub:
    """
    printf 'source\\tstutter_unmeasured\\tmotif_length\\tlength_bin\\tn_locus_samples\\tn_reads\\treads_m2\\treads_m1\\treads_0\\treads_p1\\treads_p2\\treads_other\\tp_m2\\tp_m1\\tp_0\\tp_p1\\tp_p2\\tp_other\\n' > stutter-profile.tsv
    """
}
