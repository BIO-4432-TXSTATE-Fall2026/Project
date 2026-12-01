// Pipeline: the premise gate (G2). Per species and body site, how far each HMP sample's alleles
// stray from the leave-one-out consensus of the other hosts, against the same measure on the
// clonal *S. bongori* Salter runs, and the verdict that follows. Optional pseudo-sample alleles
// score the method controls; without them the verdict stays pending. See
// `hmp_project entropy premise` and docs/pipeline/premise.md.
process PREMISE {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
    path panel             // results/catalog/tr-panel.tsv
    path taxa              // results/catalog/genome-taxa.tsv
    path samples           // results/entropy/samples.tsv
    path control_alleles   // pseudo-sample alleles of the method controls; [] if none
    path control_groups    // sample, control_group of each pseudo-sample; [] if none
    val n_loci
    val n_draws
    val min_samples
    val n_perm
    val n_boot
    val seed
    val alpha
    val min_cohorts
    val pass_share

    output:
    path 'premise-samples.tsv', emit: samples
    path 'premise-cohorts.tsv', emit: cohorts
    path 'premise-gate.tsv', emit: gate

    script:
    def controls = control_alleles
        ? "--control-alleles ${control_alleles} --control-groups ${control_groups}"
        : ''
    """
    ${params.cli} entropy premise --alleles ${alleles} --panel ${panel} --taxa ${taxa} \\
        --samples ${samples} ${controls} \\
        -L ${n_loci} -R ${n_draws} --min-samples ${min_samples} --n-perm ${n_perm} \\
        --n-boot ${n_boot} --seed ${seed} --alpha ${alpha} --min-cohorts ${min_cohorts} \\
        --pass-share ${pass_share} \\
        --out-samples premise-samples.tsv --out-cohorts premise-cohorts.tsv \\
        --out-gate premise-gate.tsv
    """

    stub:
    """
    printf 'cohort\\tkind\\tsample\\teligible_loci\\tD\\n' > premise-samples.tsv
    printf 'cohort\\tkind\\tn_samples\\tn_eligible\\tmedian_D\\tcontrol_median_D\\tdiff\\tci_low\\tci_high\\tp\\tq\\tevaluable\\n' > premise-cohorts.tsv
    printf 'verdict\\tgenuine_verdict\\tn_evaluable\\tn_significant\\tcontrols\\tcontrol_evaluable\\tn_control_eligible\\tn_loci_multispecies\\tL\\tR\\tmin_samples\\tn_perm\\tn_boot\\tseed\\talpha\\tmin_cohorts\\tpass_share\\n' > premise-gate.tsv
    printf 'not_evaluable\\tnot_evaluable\\t0\\t0\\tmissing\\tfalse\\t0\\t0\\t${n_loci}\\t${n_draws}\\t${min_samples}\\t${n_perm}\\t${n_boot}\\t${seed}\\t${alpha}\\t${min_cohorts}\\t${pass_share}\\n' >> premise-gate.tsv
    """
}
