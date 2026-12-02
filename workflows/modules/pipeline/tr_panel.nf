// Pipeline: the final panel -- the loci a read can be assigned to unambiguously -- and the
// gate's reference built from it.
//
// Joins the loci with both screens, the genome taxa and the genotypes. A locus the human screen hit is excluded; the mock
// screen only annotates, because most target genera and every kit genus are not in the
// mock community, so filtering on it would drop most of the panel. The taxa label each
// group with its genera, role and whether it is shared. It also labels each locus by whether
// it varies in length within a species, is multicopy, or is nonspecific (see
// `hmp_project panel`), and writes the per-species summary.
//
// Seconds of text processing, so it has its own task rather than riding along in
// TR_SCREEN: the screens run once per spec, the join once.
process TR_PANEL {
    label 'filter'

    input:
    path loci              // tr-loci.tsv
    path fasta             // tr-loci.fa
    path human             // chm13.screen.tsv
    path mock              // hmp-mock.screen.tsv
    path taxa              // genome-taxa.tsv
    path genotypes         // genotypes.<spec>.tsv of every panel spec
    val min_genomes
    val min_presence
    val min_alleles

    output:
    path 'tr-panel.tsv', emit: table
    path 'tr-gate.fa', emit: gate
    path 'tr-panel-species.tsv', emit: species

    script:
    """
    ${params.cli} panel ${loci} ${fasta} --human ${human} --mock ${mock} --taxa ${taxa} --genotypes ${genotypes} \\
        --min-genomes ${min_genomes} --min-presence ${min_presence} \\
        --min-alleles ${min_alleles} --species-summary tr-panel-species.tsv \\
        --table tr-panel.tsv --gate-out tr-gate.fa
    """

    stub:
    """
    cp ${loci} tr-panel.tsv
    cp ${fasta} tr-gate.fa
    printf 'species\\tgenomes\\teligible\\tloci_seen\\tcore_loci\\tpolymorphic_core_loci\\tnonspecific_loci\\tmulticopy_loci\\tkept\\n' > tr-panel-species.tsv
    """
}
