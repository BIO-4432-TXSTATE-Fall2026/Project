// Pipeline: the classifier's cross-validated training and what is read off it. A gradient-
// boosted model and an isolation forest are scored by leave-one-genus-out cross-validation,
// with SHAP attributions, a feature ablation and a per-genus call for every cohort. The calls
// are then tested against Gihawi's inflated and other genera (`classify transfer`). See
// `hmp_project classify train` and docs/pipeline/classify.md.
process CLASSIFY_TRAIN {
    label 'classify'

    input:
    path features          // features.tsv
    path gihawi            // data/derived/gihawi-labels.tsv
    val min_rows_per_class
    val min_genera_per_class
    val n_boot
    val seed

    output:
    path 'cv.tsv', emit: cv
    path 'scores.tsv', emit: scores
    path 'shap.tsv', emit: shap
    path 'shap-summary.tsv', emit: shap_summary
    path 'genus-calls.tsv', emit: genus_calls
    path 'ablation.tsv', emit: ablation
    path 'transfer.tsv', emit: transfer

    script:
    """
    ${params.cli} classify train --features ${features} \\
        --min-rows-per-class ${min_rows_per_class} \\
        --min-genera-per-class ${min_genera_per_class} --n-boot ${n_boot} \\
        --seed ${seed} --out-dir .
    ${params.cli} classify transfer --genus-calls genus-calls.tsv --gihawi ${gihawi} \\
        --seed ${seed} --out transfer.tsv
    """

    stub:
    """
    printf 'model\\tunit\\tgenus\\tlabel\\tn_rows\\tn_genera\\tmean_score\\tauroc\\tauroc_lo\\tauroc_hi\\tauprc\\tauprc_lo\\tauprc_hi\\theadline\\tnote\\n' > cv.tsv
    printf 'cohort\\tlocus_id\\tgenus\\trole\\tsplit\\tlabel\\tscore_gb\\tscore_if\\tscore\\tscore_kind\\n' > scores.tsv
    printf 'cohort\\tlocus_id\\tshap_within_median\\tshap_within_excess\\tshap_jsd_excess\\tshap_p_perm\\tshap_modal_entropy\\tshap_log_median_depth\\tshap_n_samples\\tshap_motif_length\\tshap_batch_top_share\\tshap_batch_eta2\\n' > shap.tsv
    printf 'feature\\tmean_abs_shap\\trank\\n' > shap-summary.tsv
    printf 'cohort\\tgenus\\trole\\tsplit\\tn_loci\\tmedian_score\\tthreshold\\tflagged\\tmodel\\n' > genus-calls.tsv
    printf 'variant\\tfeatures\\tn_rows\\tn_genera\\tauroc\\tauroc_lo\\tauroc_hi\\tauprc\\tauprc_lo\\tauprc_hi\\tauroc_gap\\tauprc_gap\\n' > ablation.tsv
    printf 'row_type\\tcohort\\tgenus\\tcancer\\tlabel\\tn_loci\\tmedian_score\\tflagged\\tn_inflated\\tn_other\\tmedian_inflated\\tmedian_other\\tu\\tp\\n' > transfer.tsv
    """
}
