// Pipeline: every locus read out of every genome of one panel spec from its two anchors.
//
// The finder's calls and the merged loci say which genomes a locus was *called* in, not how
// many copies a genome has or which other genomes carry its anchors. `hmp_project genotype`
// asks the genome directly, for every locus (no `--taxa`, so every locus is searched in every
// genome), and TR_PANEL uses the answer to mark loci that inflate allele diversity without
// real variation: a second copy in one genome, or anchors shared by other species.
//
// One task per spec, with the sync, reduce, delete shape of TR_CATALOG: the genomes never
// leave the task directory. The search sorts each genome's packed windows, about 1 to 1.6 s
// per Mbp, and holds one genome whole at about 110 bytes per base.
process GENOTYPE {
    tag "${spec.simpleName}"
    label 'catalog'     // genotype reads FASTA through inTRuder and needs numpy
    label 'genotype'

    // sync rewrites the spec's lockfile, so the task gets its own copy; the trap
    // TR_CATALOG documents.
    stageInMode 'copy'

    input:
    tuple path(spec),
          path(lock)       // staged, never named: sync finds it beside the spec; [] if never synced
    path loci              // tr-loci.tsv
    val anchor_mismatches

    output:
    path "genotypes.${spec.simpleName}.tsv", emit: genotypes
    path "genotype-genomes.${spec.simpleName}.tsv", emit: summary

    script:
    """
    export XDG_CACHE_HOME="\$PWD/.cache"

    ${params.cli} sync ${spec} --data-dir .
    # Named as TR_CATALOG, TR_LOCI and GENOME_SPECIES name them (`auto`), so the names join
    # the `genome` column of tr-loci.tsv and genome-taxa.tsv.
    ${params.cli} genomes ${spec} --data-dir . --name-from auto --out genomes.tsv

    ${params.cli} genotype ${loci} --genomes genomes.tsv --mismatches ${anchor_mismatches} \\
        --out genotypes.${spec.simpleName}.tsv --summary genotype-genomes.${spec.simpleName}.tsv

    rm -rf ./${spec.simpleName} genomes.tsv .cache
    """

    stub:
    """
    printf 'genome\\tlocus_id\\tcall\\tgaps\\n' > genotypes.${spec.simpleName}.tsv
    printf 'genome\\tloci\\tsingle\\tmulti\\tedge\\tabsent\\n' > genotype-genomes.${spec.simpleName}.tsv
    """
}
