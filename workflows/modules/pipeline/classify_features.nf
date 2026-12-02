// Pipeline: the classifier's feature table, one row per cohort and locus. The headline
// features are the entropy tables' diversity and batch metrics, labelled by the spike-in
// and isolate-clone truth, with a stutter-simulated null; the intrinsic ones come from the
// panel. See `hmp_project classify features` and docs/pipeline/classify.md.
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
    printf 'cohort\\tlocus_id\\tgenus\\trole\\tpoly_status\\tsplit\\tlabel\\tlog_fragments\\twithin_excess\\tjsd_excess\\tp_perm\\tmodal_entropy\\tpurity\\trep_over_motif\\tmotif_gc\\tmotif_length\\n' > features.tsv
    """
}
