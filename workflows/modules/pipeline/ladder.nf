// Pipeline: the ladder's table: for each arm and depth, whether the loci of the ladder species
// show a source shared across hosts (`jsd_excess` and its permutation p, combined per arm), the
// contrasts of the per-host arm against every other arm, and the no-spike arm's coverage of the
// same loci. Read from locus-entropy.tsv, which ENTROPY wrote with the ladder's mixed tables.
// See `hmp_project entropy ladder` and docs/pipeline/ladder.md.
process LADDER {
    label 'entropy'

    input:
    path locus_table       // results/entropy/locus-entropy.tsv, with ladder:<arm>@<depth> cohorts
    val n_boot             // bootstrap resamples of the contrasts' AUC
    val n_perm             // permutations behind the locus table's p_perm
    val seed

    output:
    path 'ladder.tsv', emit: ladder

    script:
    """
    ${params.cli} entropy ladder --locus-entropy ${locus_table} --n-boot ${n_boot} \\
        --n-perm ${n_perm} --seed ${seed} --out ladder.tsv
    """

    stub:
    """
    printf 'analysis\\tarm\\tarm_b\\tdepth\\tloci\\tbinned\\tn_loci\\tn_measurable\\tn_informative\\tmedian_reads\\tmedian_jsd_excess\\tmedian_informative_excess\\tfrac_p05\\tp_acat\\tmedian_within_median\\tmedian_within_excess\\tauc\\tauc_lo\\tauc_hi\\tu\\tp\\n' > ladder.tsv
    """
}
