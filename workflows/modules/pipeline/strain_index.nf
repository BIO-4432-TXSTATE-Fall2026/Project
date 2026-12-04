// Pipeline: the bowtie2 index and the scaffold-to-bin file (.stb) inStrain reads, built from
// one complete genome of a spec (`strain_reference` of `strain_spec`): an *S. pyogenes* genome
// that is not an arm strain, so the arms' strains all map to a reference outside them. See
// `hmp_project strain-map --build-index`. STRAIN_MAP maps each run onto it.
//
// Same sync, reduce, delete shape as SIMULATE_READS: the spec is synced into the task, the one
// genome is indexed and kept as the FASTA inStrain profile reads, and the rest are deleted. The strain image, which has bowtie2.
process STRAIN_INDEX {
    tag "${reference}"
    label 'strain'

    // sync rewrites the spec's lockfile; the trap TR_CATALOG documents.
    stageInMode 'copy'

    input:
    path spec
    path lock              // staged, never named: sync finds it beside the spec; [] if never synced
    val reference          // the genome's accession in the spec, e.g. GCF_001267805.1
    val prefix             // index prefix, e.g. pyogenes-ref

    output:
    path "${prefix}.*", emit: index
    path "${reference}.fna", emit: fasta     // the reference itself, which inStrain profile reads

    script:
    """
    export XDG_CACHE_HOME="\$PWD/.cache"

    ${params.cli} sync ${spec} --data-dir .
    genome=\$(find ./${spec.simpleName} -name '${reference}*.fna.gz' | head -n 1)
    [ -n "\$genome" ] || { echo "no genome ${reference} in ${spec}" >&2 ; exit 1 ; }
    gunzip -c "\$genome" > ${reference}.fna

    ${params.cli} strain-map --build-index ${reference}.fna --index ${prefix} --threads ${task.cpus}

    rm -rf ./${spec.simpleName} .cache
    """

    stub:
    """
    for part in 1.bt2 2.bt2 3.bt2 4.bt2 rev.1.bt2 rev.2.bt2 stb ; do touch ${prefix}.\$part ; done
    touch ${reference}.fna
    """
}
