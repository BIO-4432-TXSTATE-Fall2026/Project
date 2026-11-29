// Pipeline: the sample metadata the entropy stage groups by, one row per sample: its source,
// body site or Salter kit and dilution, and the sequencing center. See `hmp_project samples`
// for how each column is decided. The HMP samples come from the body-site lockfiles and
// Salter's from its read lockfile, so the table covers every sample the filter could have
// run, not only the ones that have alleles.
process SAMPLE_TABLE {
    label 'entropy'

    input:
    path hmp_locks         // manifests/hmp/<site>.lock.json, one per body site
    path hmp_runs          // data/derived/hmp-sra-runs.tsv
    path salter_lock       // manifests/contaminants/salter-reads.lock.json
    path salter_runs       // data/derived/salter-runs.tsv

    output:
    path 'samples.tsv', emit: samples

    script:
    """
    ${params.cli} samples --hmp-lock ${hmp_locks} --hmp-runs ${hmp_runs} \\
        --salter-lock ${salter_lock} --salter-runs ${salter_runs} --out samples.tsv
    """

    stub:
    """
    printf 'sample\\tsource\\tsite\\tcenter\\tkit\\tdilution\\n' > samples.tsv
    """
}
