// Pipeline: one SRA run or HMP sample streamed from S3 onto one reference genome with
// bowtie2, keeping only the mapped reads as a coordinate-sorted, indexed BAM for inStrain.
// One task per run or sample.
//
// As in TR_FILTER, the source arrives as values, never as a `path`: Nextflow would localise
// an s3:// path, and the reads are never to be downloaded in full. `strain-map` owns the
// stream and the mapper's pipe and checks every stage's exit status.
//
// The reference is the bowtie2 index files and the .stb that `strain-map --build-index`
// writes, all staged together; `index_prefix` names them, e.g. 'pyogenes-ref'.
process STRAIN_MAP {
    tag "${sample}"
    label 'strain'
    label 'stream'

    input:
    tuple val(sample), path(spec), path(lock), val(key), val(etag)
    path index_files       // <index_prefix>.*.bt2 and <index_prefix>.stb
    val index_prefix
    val min_mapq
    val layout             // auto, paired or single

    output:
    path "${sample}.bam", emit: bam
    path "${sample}.bam.bai", emit: bai

    script:
    """
    ${params.cli} strain-map ${spec} --source ${key} --index ${index_prefix} \\
        --out ${sample}.bam --threads ${task.cpus} --min-mapq ${min_mapq} --layout ${layout}
    """

    stub:
    """
    touch ${sample}.bam ${sample}.bam.bai
    """
}
