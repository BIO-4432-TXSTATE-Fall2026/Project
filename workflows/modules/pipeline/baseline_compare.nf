// Pipeline: the classifier against the decontam baseline on the Salter series. Each method's
// per-genus calls are scored against the truth (a kit genus is a contaminant, the cultured
// organism is not), with sensitivity and specificity. See `hmp_project classify compare`.
process BASELINE_COMPARE {
    label 'classify'

    input:
    path decontam          // decontam.tsv
    path genus_calls       // genus-calls.tsv
    path panel             // results/catalog/tr-panel.tsv

    output:
    path 'baseline.tsv', emit: baseline

    script:
    """
    ${params.cli} classify compare --decontam ${decontam} --genus-calls ${genus_calls} \\
        --panel ${panel} --out baseline.tsv
    """

    stub:
    """
    printf 'row_type\\tmethod\\tgenus\\ttruth\\tcalled\\tscore\\tn_contaminant\\tn_control\\ttp\\tfp\\ttn\\tfn\\tsensitivity\\tspecificity\\n' > baseline.tsv
    """
}
