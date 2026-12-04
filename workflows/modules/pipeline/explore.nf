// Pipeline: the exploratory comparison of contaminant and genuine loci by their tract features:
// the panel's loci, the per-sample points, the contrasts between the classes and their mutual
// information. Exploratory and confounded by depth, genus and source: it feeds no claim. See
// `hmp_project entropy explore` and docs/pipeline/ladder.md.
process EXPLORE {
    label 'entropy'

    input:
    path panel             // results/catalog/tr-panel.tsv
    path sample_locus      // results/entropy/sample-locus-entropy.tsv
    path samples           // samples.tsv
    path labels            // results/spike/spike-labels.tsv
    path profile           // results/entropy/stutter-profile.tsv
    val seed
    val n_boot

    output:
    path 'explore-panel.tsv', emit: panel
    path 'explore-points.tsv', emit: points
    path 'explore-contrasts.tsv', emit: contrasts
    path 'explore-mi.tsv', emit: mi

    script:
    """
    ${params.cli} entropy explore --panel ${panel} --sample-locus-entropy ${sample_locus} \\
        --samples ${samples} --spike-labels ${labels} --stutter-profile ${profile} \\
        --seed ${seed} --n-boot ${n_boot} --out-dir .
    """

    stub:
    """
    printf 'locus_id\\tgenus\\trole\\tclass\\trep_length\\tmotif_length\\tpurity\\trep_over_motif\\tmotif_gc\\tn_calls\\n' > explore-panel.tsv
    printf 'source\\tclass\\tby_construction\\tcohort\\tgenus\\tlocus_id\\tsample\\tdepth\\treads\\tmodal_allele\\trep_length\\tmotif_length\\tpurity\\trep_over_motif\\tmotif_gc\\tchao_shen_units\\twithin_null\\twithin_excess\\n' > explore-points.tsv
    printf 'source\\tfeature\\tstratum\\tn_contaminant\\tn_genuine\\tn_genera_c\\tn_genera_g\\tauc\\tauc_lo\\tauc_hi\\n' > explore-contrasts.tsv
    printf 'source\\tclass\\tfeature_a\\tfeature_b\\tnmi\\tn\\n' > explore-mi.tsv
    """
}
