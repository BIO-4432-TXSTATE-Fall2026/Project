// Pipeline: kit-like batches of simulated genomes mixed into real samples' alleles, with a
// provenance label for every locus: how many fragments the spike contributed to it. These
// are the labelled contaminants the entropy stage and the contamination model use. See
// `hmp_project spike-mix` for the batch design and the independent draws: each host takes
// its own subsample, without replacement, of every genome's pool of fragments, so hosts
// share the clone but not its reads. The pools overlap, being finite; the command's
// documentation says by how much.
//
// Mixing after the gate equals mixing before it: the gate and the caller judge each read
// alone, so the pooled reads' calls are the host's plus the genomes'.
//
// Each drawn spike fragment is shifted by an offset from the S. bongori stutter profile, so
// the spike-ins carry a real clone's slippage, not only the simulator's substitutions. The
// entropy image, because reading the profile needs numpy.
process SPIKE_MIX {
    label 'entropy'
    label 'spike'

    input:
    path panel             // tr-panel.tsv
    path hosts             // results/alleles/alleles.tsv
    path fragments         // each genome's pool: <genome>@<pairs>.fragments.tsv.gz
    // genome-taxa.tsv tables: the panel's and the held-out genomes'
    path taxa, stageAs: 'taxa*.tsv'
    path stutter           // stutter-profile.tsv
    val host_samples       // comma-separated; '' for the samples matching host_pattern
    val host_pattern       // regex, used only when host_samples is ''
    val depths             // space-separated read pairs of contamination per host
    val seed
    val duplicates         // duplicate-kit batches
    val alpha              // Dirichlet concentration of a batch's genus weights
    val cross              // true puts every batch on every host

    output:
    path 'alleles-spiked.tsv', emit: alleles
    path 'spike-labels.tsv', emit: labels
    path 'spike-batches.tsv', emit: batches
    path 'spike-recruitment.tsv', emit: recruitment

    script:
    def hosts_option = host_samples == ''
        ? " --host-pattern '${host_pattern}'"
        : " --host-samples ${host_samples}"
    def cross_option = cross ? ' --cross' : ''
    """
    ${params.cli} spike-mix --panel ${panel} --hosts ${hosts} --taxa ${taxa} \\
        --fragments ${fragments}${hosts_option} --depths '${depths}' --seed ${seed} \\
        --stutter ${stutter} \\
        --duplicates ${duplicates} --alpha ${alpha}${cross_option} \\
        --out alleles-spiked.tsv --labels spike-labels.tsv --batches spike-batches.tsv \\
        --recruitment spike-recruitment.tsv
    """

    stub:
    """
    printf 'sample\\tlocus_id\\tallele_bp\\treads\\n' > alleles-spiked.tsv
    printf 'sample\\thost\\tbatch\\tdepth\\tlocus_id\\tgenome\\tspike_reads\\thost_reads\\tpanel_member\\ttier\\n' > spike-labels.tsv
    printf 'batch\\tgenome\\tgenus\\tweight\\ttier\\n' > spike-batches.tsv
    printf 'batch\\tgenome\\tgenus\\ttier\\tdepth\\thosts\\tpairs\\tcalls\\tcalls_per_mpairs\\tloci\\n' > spike-recruitment.tsv
    """
}
