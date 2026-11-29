// Pipeline: decontam's frequency-model contaminant calls on the Salter dilution series.
//
// The baseline the classifier is compared against: per genus, whether its share of a run
// falls as `input_cells` rises, pooled over all runs and with the kit as the batch. The
// image carries no repository source, so the script is staged as an input. `input_cells` is
// a design proxy, not a measured concentration. See src/R/decontam/frequency.R.
process DECONTAM {
    label 'decontam'

    input:
    path script            // src/R/decontam/frequency.R
    path abundance         // salter-abundance.tsv, runs x genera fragment counts
    path concentration     // salter-concentration-used.tsv: run, kit, input_cells
    val threshold

    output:
    path 'decontam.tsv', emit: calls

    script:
    """
    Rscript ${script} --abundance ${abundance} --concentration ${concentration} \\
        --threshold ${threshold} --out decontam.tsv
    """

    stub:
    """
    printf 'genus\\tfreq\\tprev\\tp\\tp_batch\\tcontaminant\\tmode\\n' > decontam.tsv
    """
}
