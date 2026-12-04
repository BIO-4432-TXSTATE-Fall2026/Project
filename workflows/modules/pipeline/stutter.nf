// Pipeline: how far a clonal template's reads stray from its modal allele, by motif length
// and allele length, measured on *S. bongori* in Salter's high-template runs; too few
// informative locus-samples fails the task. The profile is the stutter SPIKE_MIX adds to the
// spike-ins and the null for within-sample entropy, so it runs before both. See
// `hmp_project entropy stutter` and docs/pipeline/entropy.md.
//
// `--leave-one-out` adds a fit without each clone (`held_out` names it; `none` is the fit on
// every clone) to the same file, which `entropy hypotheses` reads for the per-clone nulls.
process STUTTER {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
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
    ${params.cli} entropy stutter --alleles ${alleles} \\
        --panel ${panel} --samples ${samples} --filter-summary ${filter_summary} \\
        --min-reads ${min_reads} --min-locus-samples ${min_locus_samples} --seed ${seed} \\
        --leave-one-out --out stutter-profile.tsv
    """

    stub:
    """
    printf 'held_out\\tmotif_length\\tlength_bin\\tn_locus_samples\\tn_reads\\treads_m2\\treads_m1\\treads_0\\treads_p1\\treads_p2\\treads_other\\tp_m2\\tp_m1\\tp_0\\tp_p1\\tp_p2\\tp_other\\n' > stutter-profile.tsv
    """
}
