// Pipeline: the Salter dilution series as a genus abundance matrix, for the decontam
// baseline. Each run's spanning fragments are summed per genus over the non-shared panel loci,
// and the concentration table is cut down to the runs that have them. `input_cells` is a
// design proxy, not a measured concentration. See `hmp_project classify abundance`.
process SALTER_ABUNDANCE {
    label 'classify'

    input:
    path alleles           // results/alleles/alleles.tsv
    path panel             // results/catalog/tr-panel.tsv
    path samples           // results/entropy/samples.tsv
    path concentration     // data/derived/salter-concentration.tsv

    output:
    path 'salter-abundance.tsv', emit: abundance
    path 'salter-concentration-used.tsv', emit: concentration

    script:
    """
    ${params.cli} classify abundance --alleles ${alleles} --panel ${panel} \\
        --samples ${samples} --concentration ${concentration} \\
        --out-abundance salter-abundance.tsv --out-concentration salter-concentration-used.tsv
    """

    stub:
    """
    printf 'run\\n' > salter-abundance.tsv
    printf 'run\\tkit\\tinput_cells\\n' > salter-concentration-used.tsv
    """
}
