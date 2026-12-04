// Pipeline: the entropy of every locus, per cohort and per sample. A cohort is a body site,
// a Salter kit (and all of Salter), the blanks, an isolate clone, or a spike-in batch; each
// locus gets its within-sample entropy and the between-sample Jensen-Shannon divergence
// calibrated against a permutation null, with a second set of rows that bins alleles within
// one motif unit of a sample's mode. With the ladder's mixed tables, its `ladder:<arm>@<depth>`
// cohorts are scored too, on the ladder species' loci (`--genome-taxa`). See `hmp_project entropy tables` and docs/pipeline/entropy.md.
process ENTROPY {
    label 'entropy'

    input:
    path alleles           // results/alleles/alleles.tsv
    path spiked            // results/spike/alleles-spiked.tsv
    path labels            // results/spike/spike-labels.tsv
    path panel             // results/catalog/tr-panel.tsv
    path samples           // samples.tsv
    path filter_summary    // results/filter/filter-summary.tsv, whose reads_seen is the depth
    path ladder_spiked     // results/ladder/ladder-alleles-spiked.tsv, or [] for no ladder
    path ladder_labels     // results/ladder/ladder-spike-labels.tsv, or []
    path genome_taxa       // results/catalog/genome-taxa.tsv, or [] for no ladder
    val min_reads
    val min_samples
    val n_match
    val n_rep
    val n_perm
    val seed
    val ladder_species

    output:
    path 'locus-entropy.tsv', emit: locus
    path 'sample-locus-entropy.tsv', emit: sample
    path 'depth-match.tsv', emit: depth_match

    script:
    // The simulated and the ladder mixes share their headers, so one table of each is their
    // concatenation; without a ladder the simulated tables go in unchanged.
    def ladder = ladder_spiked ? true : false
    def spiked_in = ladder ? 'spiked-all.tsv' : spiked
    def labels_in = ladder ? 'labels-all.tsv' : labels
    def ladder_option = ladder ? " --genome-taxa ${genome_taxa} --ladder-species '${ladder_species}'" : ''
    def merge = ladder ? """
    for pair in "${spiked} ${ladder_spiked} spiked-all.tsv" "${labels} ${ladder_labels} labels-all.tsv" ; do
        set -- \$pair
        [ "\$(head -n 1 "\$1")" = "\$(head -n 1 "\$2")" ] || { echo "\$1 and \$2 differ in header" >&2 ; exit 1 ; }
        cp "\$1" "\$3" && tail -n +2 "\$2" >> "\$3"
    done
    """ : ''
    """
    ${merge}
    ${params.cli} entropy tables --alleles ${alleles} --spiked ${spiked_in} --labels ${labels_in} \\
        --panel ${panel} --samples ${samples} --filter-summary ${filter_summary} \\
        --min-reads ${min_reads} --min-samples ${min_samples} --n-match ${n_match} \\
        --n-rep ${n_rep} --n-perm ${n_perm} --seed ${seed}${ladder_option} \\
        --out-locus locus-entropy.tsv --out-sample sample-locus-entropy.tsv \\
        --out-depth-match depth-match.tsv
    """

    stub:
    """
    printf 'cohort\\tlocus_id\\tgenera\\tgenus\\trole\\tshared\\tmotif_length\\ttier\\tpoly_status\\tmedian_depth\\tn_samples\\treads\\twithin_mean\\twithin_median\\tn_match\\tjsd_obs\\tjsd_null_mean\\tjsd_excess\\tp_perm\\tmodal_entropy\\tbinned\\n' > locus-entropy.tsv
    printf 'sample\\tlocus_id\\tdepth\\treads\\tn_alleles\\tmodal_allele\\tplugin\\tmiller_madow\\tchao_shen\\tchao_shen_units\\tcontaminant\\n' > sample-locus-entropy.tsv
    printf 'sample\\tcohort\\tmedian_fragments_before\\ttarget\\tfraction\\tmedian_fragments_after\\n' > depth-match.tsv
    """
}
