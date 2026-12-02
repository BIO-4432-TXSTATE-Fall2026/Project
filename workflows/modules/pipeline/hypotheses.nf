// Pipeline: the two hypotheses and the sensitivity grid. H1 asks whether genuine taxa have
// higher entropy than contaminants (genus-median headline, mixed model, depth titration, with
// and without stutter binning, and the Salter measurability table); H2 asks whether
// contaminants cluster by kit or batch and genuine taxa by center (PERMANOVA, with a PCoA of
// each distance matrix). The sensitivity grid reruns the H1 headline over every pair of
// `min_reads` and `min_samples`.
// The thresholds are the pre-registered ones: see docs/pipeline/entropy.md. The table and
// the profile come from ENTROPY and STUTTER; the alleles are read again for the titration,
// the grid and H2.
process HYPOTHESES {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
    path spiked            // results/spike/alleles-spiked.tsv
    path labels            // results/spike/spike-labels.tsv
    path panel             // results/catalog/tr-panel.tsv
    path samples           // samples.tsv
    path filter_summary    // results/filter/filter-summary.tsv
    path concentration     // data/derived/salter-concentration.tsv
    path locus_table       // locus-entropy.tsv
    path profile           // stutter-profile.tsv
    val min_reads
    val min_samples
    val n_match
    val n_rep
    val n_perm
    val thin_fractions     // space-separated
    val grid_min_reads     // space-separated
    val grid_min_samples   // space-separated
    val seed

    output:
    path 'h1.tsv', emit: h1
    path 'h2.tsv', emit: h2
    path 'h2-pcoa.tsv', emit: h2_pcoa
    path 'sensitivity.tsv', emit: sensitivity

    script:
    def common = "--alleles ${alleles} --spiked ${spiked} --labels ${labels} --panel ${panel} " +
        "--samples ${samples} --filter-summary ${filter_summary} --min-reads ${min_reads} " +
        "--min-samples ${min_samples} --n-match ${n_match} --n-rep ${n_rep} " +
        "--n-perm ${n_perm} --seed ${seed}"
    """
    ${params.cli} entropy hypotheses ${common} --locus-table ${locus_table} \\
        --stutter-profile ${profile} --concentration ${concentration} \\
        --thin-fractions '${thin_fractions}' --out-h1 h1.tsv --out-h2 h2.tsv \\
        --out-h2-pcoa h2-pcoa.tsv

    ${params.cli} entropy sensitivity ${common} --grid-min-reads '${grid_min_reads}' \\
        --grid-min-samples '${grid_min_samples}' --out sensitivity.tsv
    """

    stub:
    """
    printf 'analysis\\tloci\\tmetric\\tother\\tbinned\\tfraction\\tmedian_depth\\tn_genuine\\tn_other\\tmedian_genuine\\tmedian_other\\tu\\tp\\tauc\\tauc_lo\\tauc_hi\\tn_loci\\tcoef_intercept\\tcoef_contaminant\\tp_contaminant\\tcoef_log_fragments\\tp_log_fragments\\tcoef_motif_length\\tp_motif_length\\tstatus\\tkit\\tgenus\\ttier\\tspike_depth\\tn_cohort_loci\\tn_measurable\\tn_genera_measurable\\tn_runs\\tn_runs_measurable\\tmeasurable\\tmin_input_cells\\tcohort\\tq\\tlog_fragments_genuine\\tlog_fragments_other\\n' > h1.tsv
    printf 'test\\tn\\tn_groups\\tloci\\tn_dropped\\tpseudo_f\\tr2\\tp\\twithin_mean\\tbetween_mean\\tgap\\tnote\\n' > h2.tsv
    printf 'test\\tsample\\tgroup\\tstratum\\tpc1\\tpc2\\tpc1_share\\tpc2_share\\n' > h2-pcoa.tsv
    printf 'min_reads\\tmin_samples\\tn_loci\\tmetric\\tother\\tn_genuine\\tn_other\\tmedian_genuine\\tmedian_other\\tu\\tp\\tauc\\tauc_lo\\tauc_hi\\n' > sensitivity.tsv
    """
}
