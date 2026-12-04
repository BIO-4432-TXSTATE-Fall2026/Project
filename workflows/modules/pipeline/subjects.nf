// Pipeline: HMP within- against between-subject divergence. Samples of one subject share that
// person's strains, a real, multi-strain, shared source; samples of different subjects should
// not. Per body site and genus, each locus's pairs of samples are scored (`subjects-pairs.tsv`)
// and the within- and between-subject pairs compared, with a p value from shuffling subject
// labels across samples (`subjects.tsv`). Needs the `subject` column of samples.tsv. See
// `hmp_project entropy subjects` and docs/pipeline/ladder.md.
process SUBJECTS {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
    path samples           // samples.tsv, with its subject column
    path panel             // results/catalog/tr-panel.tsv
    path filter_summary    // results/filter/filter-summary.tsv
    val min_reads
    val n_perm             // per pair and locus
    val n_subject_perm     // subject-label shuffles
    val seed

    output:
    path 'subjects-pairs.tsv', emit: pairs
    path 'subjects.tsv', emit: summary

    script:
    """
    ${params.cli} entropy subjects --alleles ${alleles} --samples ${samples} --panel ${panel} \\
        --filter-summary ${filter_summary} --min-reads ${min_reads} --n-perm ${n_perm} \\
        --n-subject-perm ${n_subject_perm} --seed ${seed} \\
        --out-pairs subjects-pairs.tsv --out subjects.tsv
    """

    stub:
    """
    printf 'site\\tgenus\\tlocus_id\\tsample_a\\tsample_b\\tsubject_a\\tsubject_b\\tsame_subject\\treads_a\\treads_b\\tjsd\\tjsd_excess\\n' > subjects-pairs.tsv
    printf 'site\\tgenus\\tmetric\\tn_loci\\tn_within_pairs\\tn_between_pairs\\tmedian_within\\tmedian_between\\tauc\\tp_subject_perm\\n' > subjects.tsv
    """
}
