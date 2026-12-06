// Pipeline: the inStrain strain-sharing baseline on the mixed BAMs of STRAIN_MIX.
//
//   STRAIN_PROFILE  one mixed BAM -> an inStrain profile directory
//   STRAIN_COMPARE  one arm x depth: the hosts' profiles -> a one-row summary
//   STRAIN_BASELINE every summary -> baseline-ladder.tsv
//
// The reference is one FASTA of the S. pyogenes genome and its competitors, and its .stb
// (`strain-map --build-index` writes the .stb, one bin per genome). The profiles cover the
// whole BAM; STRAIN_COMPARE compares and summarises the reference genome's bin only.
// Thresholds are inputs, so the same-strain rule stays a parameter. inStrain's defaults:
// min_cov 5, min_freq 0.05, fdr 1e-6, min_read_ani 0.95 (the pipeline passes 0.98);
// strain-sharing convention: popani_threshold 0.99999, min_compared_frac 0.5.
process STRAIN_PROFILE {
    tag "${sample}"
    label 'strain'

    input:
    tuple val(sample), path(bam), path(bai)     // sample = <host>+ladder-<arm>@<D>
    path fasta
    path stb
    val min_cov
    val min_freq
    val fdr
    val min_read_ani
    val genome                                  // the stb bin profiled (the reference)

    output:
    tuple val(sample), path("${sample}.IS"), emit: profile

    script:
    """
    ${params.cli} strain-compare profile --bam ${bam} --fasta ${fasta} --stb ${stb} \\
        --out-dir ${sample}.IS --threads ${task.cpus} --min-cov ${min_cov} \\
        --min-freq ${min_freq} --fdr ${fdr} --min-read-ani ${min_read_ani} --genome ${genome}
    """

    stub:
    """
    mkdir -p ${sample}.IS/output
    """
}

process STRAIN_COMPARE {
    tag "${arm}@${depth}"
    label 'strain'

    input:
    tuple val(arm), val(depth), path(profiles)  // the arm x depth cell's profile dirs
    path stb
    val genome                                  // the stb bin compared: the reference genome
    val min_cov
    val min_freq
    val fdr
    val popani_threshold
    val min_compared_frac

    output:
    path "baseline-${arm}@${depth}.tsv", emit: table

    script:
    """
    ${params.cli} strain-compare compare --arm ${arm} --depth ${depth} --profiles ${profiles} \\
        --stb ${stb} --genome ${genome} --out baseline-${arm}@${depth}.tsv --threads ${task.cpus} \\
        --min-cov ${min_cov} --min-freq ${min_freq} --fdr ${fdr} \\
        --popani-threshold ${popani_threshold} --min-compared-frac ${min_compared_frac}
    """

    stub:
    """
    printf 'arm\\tdepth\\tn_pairs\\tn_pairs_compared\\tmedian_popANI\\tfrac_same_strain\\tmedian_compared_frac\\n' > baseline-${arm}@${depth}.tsv
    printf '${arm}\\t${depth}\\t0\\t0\\tNA\\tNA\\tNA\\n' >> baseline-${arm}@${depth}.tsv
    """
}

process STRAIN_BASELINE {
    label 'strain'

    input:
    path tables

    output:
    path 'baseline-ladder.tsv', emit: table

    script:
    """
    ${params.cli} strain-compare merge --tables ${tables} --out baseline-ladder.tsv
    """

    stub:
    """
    printf 'arm\\tdepth\\tn_pairs\\tn_pairs_compared\\tmedian_popANI\\tfrac_same_strain\\tmedian_compared_frac\\n' > baseline-ladder.tsv
    """
}
