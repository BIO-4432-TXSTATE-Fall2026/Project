// Pipeline: the species of every genome in the panel's specs, by 95% ANI cluster rather
// than by name, so the panel's polymorphism filter and the premise gate group genomes by
// what they are and not by what a source called them. See `hmp_project species`.
//
// Names disagree across sources (HMP's "Prevotella copri" is NCBI's "Segatella copri", a
// draft is "Fusobacterium sp. 3_1_27"), so the task names each genome as GENOME_TAXA does,
// runs skani over every genome of the panel specs and of the premise gate's diverse
// control, and clusters the genomes at 95% ANI. The control's genomes are clustered with
// the panel's so a control species and a panel species of one ANI cluster share a name.
// Same sync, reduce, delete shape as GENOME_TAXA, and in its image.
//
// skani runs `triangle -E` (every pair as an edge list) with its defaults for the
// compression (-c 125, marker -m 1000), which are accurate above 95% ANI and take a draft
// assembly's contigs as one genome, the screen at 80% ANI (-s 80) and an aligned-fraction
// floor of 20% (--min-af 20) that only trims noise: the clustering rule applies its own
// 95% ANI and 50% aligned-fraction thresholds.
process GENOME_SPECIES {
    label 'catalog'
    cpus 4

    // sync rewrites each spec's lockfile; the trap TR_CATALOG documents.
    stageInMode 'copy'

    input:
    path specs             // every panel spec and the diverse control's spec
    path locks             // staged, never named: sync finds each beside its spec; none if never synced
    path hmp_list          // the HMP reference listing spec
    path hmp_list_lock     // [] if never synced

    output:
    path 'genome-taxa.tsv', emit: table              // the panel's genomes
    path 'control-taxa.tsv', emit: control_table     // the diverse control's genomes
    path 'species-clusters.tsv', emit: clusters
    path 'species-overlap.tsv', emit: overlap

    script:
    def spec_list = specs instanceof Collection ? specs : [specs]
    def sync = spec_list.collect { spec -> "${params.cli} sync ${spec} --data-dir ." }.join('\n    ')
    def list = spec_list.collect { spec ->
        "${params.cli} genomes ${spec} --data-dir . --name-from auto --out genomes.${spec.simpleName}.tsv"
    }.join('\n    ')
    def cleanup = spec_list.collect { spec -> "./${spec.simpleName}" }.join(' ')
    """
    # The container's home is read-only, and slacken specs cache their assembly index
    # under \$XDG_CACHE_HOME. Keep that cache in the task directory.
    export XDG_CACHE_HOME="\$PWD/.cache"

    ${params.cli} sync ${hmp_list} --data-dir .
    ${sync}

    # Names first: `taxa` lists each spec's files as the lock names them, and `genomes`
    # below converts GenBank to FASTA in place, removing the .gbk files it would look for.
    ${params.cli} taxa ${specs} --hmp-list ${hmp_list} --data-dir . --out names.tsv

    ${list}

    cat genomes.*.tsv > genomes.tsv
    cut -f2 genomes.tsv > genome-files.txt

    skani triangle -l genome-files.txt -E -t ${task.cpus} -s 80 --min-af 20 -o ani.tsv

    ${params.cli} species ${specs} --taxa names.tsv --ani ani.tsv --genomes genomes.tsv \\
        --out genome-taxa.tsv --control-out control-taxa.tsv \\
        --clusters species-clusters.tsv --overlap species-overlap.tsv

    rm -rf ${cleanup} ./${hmp_list.simpleName} genomes*.tsv genome-files.txt ani.tsv names.tsv .cache
    """

    stub:
    """
    printf 'genome\\tspec\\torganism\\tspecies\\tgenus\\trole\\tspecies_cluster\\n' > genome-taxa.tsv
    printf 'stub\\tstub\\tStub organism\\tStub organism\\tStub\\ttarget\\tStub organism\\n' >> genome-taxa.tsv
    printf 'genome\\tspec\\torganism\\tspecies\\tgenus\\trole\\tspecies_cluster\\n' > control-taxa.tsv
    printf 'stubc\\tstub\\tStub control\\tStub control\\tStub\\tcontrol\\tStub control\\n' >> control-taxa.tsv
    printf 'species_cluster\\tn_genomes\\tn_ncbi\\tmin_ani\\tchained\\tgenomes\\n' > species-clusters.tsv
    printf 'Stub organism\\t1\\t1\\tNA\\tfalse\\tstub\\n' >> species-clusters.tsv
    printf 'control\\tpanel\\tani\\taf_control\\taf_panel\\n' > species-overlap.tsv
    """
}
