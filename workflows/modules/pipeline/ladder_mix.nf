// Pipeline: the real-read mixing ladder, designed and mixed. Real reads of isolate runs of one
// species (*S. pyogenes*) are mixed into the same HMP hosts in four arms that differ only in how
// strains are arranged across hosts: one strain shared by every host, two shared in fixed
// proportions, a different strain per host, and none. See docs/pipeline/ladder.md for the
// design and the names, and `hmp_project ladder-design` for how hosts, runs and loads are
// chosen.
//
// LADDER_DESIGN writes the design table: which hosts, which pool, how many read pairs, for each
// arm and depth. LADDER_MIX hands it to `spike-mix --design`, which draws those pairs from each
// pool's fragments and adds them to the host's alleles, as the simulated spike-ins are, but
// with real reads that already carry their own stutter. Both read the HMP alleles, the hosts'.
// The entropy image, as for SPIKE_MIX.
process LADDER_DESIGN {
    label 'entropy'

    input:
    path clone_runs        // data/derived/clone-runs.tsv
    path host_strains      // data/derived/pyogenes-host-strains.tsv
    path alleles           // results/alleles/alleles.tsv
    path samples           // samples.tsv, for the host site
    path filter_summary    // results/filter/filter-summary.tsv; reads_seen is each pool's size
    val site               // body site of the hosts, as samples.tsv names it; '' for any
    val host_pattern       // regex that keeps other sources' samples from being hosts
    val n_hosts
    val depths             // comma-separated read pairs
    val sigma              // log-sd of the lognormal load multiplier
    val mix_weights        // A,B proportions in shared_mix
    val shared_a           // clone of strain A
    val shared_b           // clone of strain B
    val seed

    output:
    path 'ladder-design.tsv', emit: design

    script:
    def site_option = site == '' ? '' : " --site '${site}'"
    def depth_list = depths.toString().trim().replaceAll(/[\s,]+/, ',')
    """
    ${params.cli} ladder-design --clone-runs ${clone_runs} --host-strains ${host_strains} \\
        --alleles ${alleles} --samples ${samples} --filter-summary ${filter_summary} \\
        --host-pattern '${host_pattern}'${site_option} --n-hosts ${n_hosts} \\
        --depths '${depth_list}' --sigma ${sigma} --mix-weights '${mix_weights}' \\
        --shared-a ${shared_a} --shared-b ${shared_b} --seed ${seed} --out ladder-design.tsv
    """

    stub:
    """
    printf 'arm\\thost\\tdepth\\tpool\\tstrain\\trun\\tmultiplier\\tweight\\tpairs\\n' > ladder-design.tsv
    # One no_spike row for the first host the table has.
    awk -F'\\t' -v pattern='${host_pattern}' 'NR > 1 && \$1 ~ pattern { print \$1; exit }' ${alleles} \\
        | while read -r host ; do
            printf 'no_spike\\t%s\\t0\\t\\t\\t\\t1.000000\\t\\t0\\n' "\$host" >> ladder-design.tsv
        done
    """
}

process LADDER_MIX {
    label 'entropy'
    label 'spike'

    input:
    path design            // ladder-design.tsv
    path panel             // tr-panel.tsv, which sets each row's panel_member
    path hosts             // results/alleles/alleles.tsv
    path fragments         // each run's pool: <run>@<reads_seen>.fragments.tsv.gz
    val seed

    output:
    path 'ladder-alleles-spiked.tsv', emit: alleles
    path 'ladder-spike-labels.tsv', emit: labels

    script:
    """
    ${params.cli} spike-mix --design ${design} --panel ${panel} --hosts ${hosts} \\
        --fragments ${fragments} --seed ${seed} \\
        --out ladder-alleles-spiked.tsv --labels ladder-spike-labels.tsv
    """

    stub:
    """
    printf 'sample\\tlocus_id\\tallele_bp\\treads\\n' > ladder-alleles-spiked.tsv
    printf 'sample\\thost\\tbatch\\tdepth\\tlocus_id\\tgenome\\tspike_reads\\thost_reads\\tpanel_member\\ttier\\n' > ladder-spike-labels.tsv
    """
}
