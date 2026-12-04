// Pipeline: the sample metadata the entropy stage groups by, one row per sample: its source,
// body site, Salter kit and dilution or clone strain, and the sequencing center. See
// `hmp_project samples` for how each column is decided. The HMP samples come from the
// body-site lockfiles, Salter's from its read lockfile and the clone runs', when given, from
// theirs, so the table covers every sample the filter could have
// run, not only the ones that have alleles. The `subject` column of the HMP samples comes from
// the hmp/subjects table (`--subjects`).
process SAMPLE_TABLE {
    label 'entropy'

    input:
    path hmp_locks         // manifests/hmp/<site>.lock.json, one per body site
    path hmp_runs          // data/derived/hmp-sra-runs.tsv
    path salter_lock       // manifests/contaminants/salter-reads.lock.json
    path salter_runs       // data/derived/salter-runs.tsv
    path clone_lock        // manifests/reference/isolate-clones.lock.json, or [] for none
    path clone_runs        // data/derived/clone-runs.tsv, or [] for none
    path subjects          // the hmp/subjects table, or [] for each HMP sample its own subject

    output:
    path 'samples.tsv', emit: samples

    script:
    def clone = clone_lock ? "--clone-lock ${clone_lock} --clone-runs ${clone_runs}" : ''
    def subject_table = subjects ? "--subjects ${subjects}" : ''
    """
    ${params.cli} samples --hmp-lock ${hmp_locks} --hmp-runs ${hmp_runs} \\
        --salter-lock ${salter_lock} --salter-runs ${salter_runs} ${clone} ${subject_table} --out samples.tsv
    """

    stub:
    """
    printf 'sample\\tsource\\tsite\\tcenter\\tkit\\tdilution\\tsubject\\n' > samples.tsv
    """
}
