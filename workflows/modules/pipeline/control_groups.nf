// Pipeline: the premise gate's method controls told apart. One row per pseudo-sample,
// `sample, control_group`: a diverse genome is `diverse:<species>`, the species its taxa
// row names (as genome-taxa.tsv does for the panel's genomes), and a clonal replicate is
// `clonal`. Read by `hmp_project entropy premise --control-groups`.
process CONTROL_GROUPS {
    label 'filter'

    input:
    path taxa              // genome-taxa.tsv of the diverse control's spec
    val clonal             // space-separated names of the clonal pseudo-samples
    val groups_table

    output:
    path groups_table, emit: groups

    script:
    """
    printf 'sample\\tcontrol_group\\n' > ${groups_table}
    for name in ${clonal} ; do
        printf '%s\\tclonal\\n' "\$name"
    done >> ${groups_table}
    awk -F'\\t' 'NR > 1 { printf "%s\\tdiverse:%s\\n", \$1, \$4 }' ${taxa} | LC_ALL=C sort >> ${groups_table}
    """

    stub:
    """
    printf 'sample\\tcontrol_group\\n' > ${groups_table}
    for name in ${clonal} ; do
        printf '%s\\tclonal\\n' "\$name"
    done >> ${groups_table}
    awk -F'\\t' 'NR > 1 { printf "%s\\tdiverse:%s\\n", \$1, \$4 }' ${taxa} | LC_ALL=C sort >> ${groups_table}
    """
}
