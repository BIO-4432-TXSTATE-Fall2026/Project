// Pipeline: mix subsampled isolate BAMs into the ladder hosts' BAMs at the design's pair
// loads, for the inStrain baseline. One task per arm x depth (all hosts of that cell).
//
// `strain-mix` derives each row's seed from (seed, host, arm, run, depth), so the fan-out
// does not change any draw. The BAMs are staged as directories of `<host>.bam` and
// `<run>.bam` plus their .bai files (collect them with `.collect()`).
process STRAIN_MIX {
    tag "${arm}@${depth}"
    label 'strain'

    input:
    tuple val(arm), val(depth)
    path design                                     // ladder-design.tsv
    path host_bams, stageAs: 'host-bams/*'          // <host>.bam and .bai
    path isolate_bams, stageAs: 'isolate-bams/*'    // <run>.bam and .bai
    val seed

    output:
    path "mixed/*.bam", emit: bam
    path "mixed/*.bam.bai", emit: bai

    script:
    """
    ${params.cli} strain-mix --design ${design} --host-bams host-bams --isolate-bams isolate-bams \\
        --out-dir mixed --arm ${arm} --depth ${depth} --seed ${seed} --threads ${task.cpus}
    """

    stub:
    """
    mkdir mixed
    for host in \$(awk -F'\\t' -v a=${arm} -v d=${depth} 'NR>1 && \$1==a && \$3==d {print \$2}' ${design} | sort -u); do
        touch "mixed/\${host}+ladder-${arm}@${depth}.bam" "mixed/\${host}+ladder-${arm}@${depth}.bam.bai"
    done
    """
}
