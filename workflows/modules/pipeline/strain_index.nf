// Pipeline: the bowtie2 index and the scaffold-to-bin file (.stb) inStrain reads, built from
// one complete genome of a spec (`strain_reference` of `strain_spec`): an *S. pyogenes* genome
// that is not an arm strain, so the arms' strains all map to a reference outside them, plus
// the competitor genomes (`strain_competitors`): one genome of each other *Streptococcus*
// species of the spec, so a read from another streptococcus maps to its own genome rather than
// the reference. Every genome is its own .stb bin, named by its accession. With no competitors
// the index is the reference alone. See `hmp_project strain-map --build-index`. STRAIN_MAP maps
// each run onto it.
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
    val competitors        // comma-separated accessions of the competitor genomes; '' for none
    val prefix             // index prefix, e.g. pyogenes-ref

    output:
    path "${prefix}.*", emit: index
    path "${prefix}.fna", emit: fasta        // every genome, which inStrain profile reads

    script:
    """
    export XDG_CACHE_HOME="\$PWD/.cache"

    ${params.cli} sync ${spec} --data-dir .
    fastas=""
    for accession in ${reference} \$(echo '${competitors}' | tr ',' ' ') ; do
        genome=\$(find ./${spec.simpleName} -name "\${accession}*.fna.gz" | head -n 1)
        [ -n "\$genome" ] || { echo "no genome \$accession in ${spec}" >&2 ; exit 1 ; }
        gunzip -c "\$genome" > \${accession}.fna
        fastas="\$fastas \${accession}.fna"
    done

    ${params.cli} strain-map --build-index \$fastas --index ${prefix} --threads ${task.cpus}
    cat \$fastas > ${prefix}.fna

    rm -rf ./${spec.simpleName} .cache
    """

    stub:
    """
    for part in 1.bt2 2.bt2 3.bt2 4.bt2 rev.1.bt2 rev.2.bt2 stb ; do touch ${prefix}.\$part ; done
    touch ${prefix}.fna
    """
}
