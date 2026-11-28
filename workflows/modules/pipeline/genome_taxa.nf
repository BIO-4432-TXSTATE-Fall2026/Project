// Pipeline: the taxon of every genome in the panel's specs -- species, genus and role --
// so the panel can say which genera each locus group spans. See `hmp_project taxa`.
//
// HMP genomes are named from the HMP reference listing and the rest from their FASTA
// headers, so the task syncs the listing and every spec's genomes, reads each genome's
// first header and deletes the genomes. Same sync, reduce, delete shape as TR_LOCI, and in
// its image, because it names genomes with the same `genomes --name-from auto` as the
// catalogs: the names are the `genome` column of tr-loci.tsv by construction.
process GENOME_TAXA {
    label 'catalog'

    // sync rewrites each spec's lockfile; the trap TR_CATALOG documents.
    stageInMode 'copy'

    input:
    path specs             // every panel spec
    path locks             // staged, never named: sync finds each beside its spec; none if never synced
    path hmp_list          // the HMP reference listing spec
    path hmp_list_lock     // [] if never synced

    output:
    path 'genome-taxa.tsv', emit: table

    script:
    def spec_list = specs instanceof Collection ? specs : [specs]
    def sync = spec_list.collect { spec -> "${params.cli} sync ${spec} --data-dir ." }.join('\n    ')
    def cleanup = spec_list.collect { spec -> "./${spec.simpleName}" }.join(' ')
    """
    # The container's home is read-only, and slacken specs cache their assembly index
    # under \$XDG_CACHE_HOME. Keep that cache in the task directory.
    export XDG_CACHE_HOME="\$PWD/.cache"

    ${params.cli} sync ${hmp_list} --data-dir .
    ${sync}

    ${params.cli} taxa ${specs} --hmp-list ${hmp_list} --data-dir . --out genome-taxa.tsv

    rm -rf ${cleanup} ./${hmp_list.simpleName} .cache
    """

    stub:
    """
    printf 'genome\\tspec\\torganism\\tspecies\\tgenus\\trole\\n' > genome-taxa.tsv
    printf 'stub\\tstub\\tStub organism\\tStub organism\\tStub\\ttarget\\n' >> genome-taxa.tsv
    """
}
