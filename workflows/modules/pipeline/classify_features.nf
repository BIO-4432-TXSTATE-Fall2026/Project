// Pipeline: the classifier's feature table, one row per cohort and locus. The headline
// features are the entropy tables' diversity and batch metrics, labelled by the spike-in
// truth, with a stutter-simulated null; the intrinsic ones come from the panel. See
// `hmp_project classify features` and docs/pipeline/classify.md.
process CLASSIFY_FEATURES {
    label 'classify'

    input:
    path locus             // results/entropy/locus-entropy.tsv
    path sample            // results/entropy/sample-locus-entropy.tsv
    path stutter           // results/entropy/stutter-profile.tsv
    path panel             // results/catalog/tr-panel.tsv
    path samples           // results/entropy/samples.tsv
    path labels            // results/spike/spike-labels.tsv
    val n_sim
    val seed

    output:
    path 'features.tsv', emit: features

    script:
    """
    ${params.cli} classify features --locus-table ${locus} --sample-table ${sample} \\
        --stutter-profile ${stutter} --panel ${panel} --samples ${samples} \\
        --labels ${labels} --n-sim ${n_sim} --seed ${seed} --out features.tsv
    """

    stub:
    """
    printf 'cohort\\tlocus_id\\tgenus\\trole\\tsplit\\tlabel\\twithin_median\\twithin_excess\\tjsd_excess\\tp_perm\\tmodal_entropy\\tlog_median_depth\\tn_samples\\tmotif_length\\tbatch_top_share\\tbatch_eta2\\tpurity\\trep_over_motif\\tmotif_gc\\n' > features.tsv
    """
}
