#!/usr/bin/env nextflow

// PacBio branch: repeat size (TRGT) and 5mC (modkit), joined per molecule.

process SELECT_LOCUS {
    tag "${meta.sample}"

    input:
    tuple val(meta), path(bam), path(bai)
    path catalog

    output:
    tuple val(meta), path(bam), path(bai), path('locus.bed')

    script:
    """
    select_locus.py ${catalog} ${meta.locus} > locus.bed
    """
}

process TRGT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/trgt", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(locus)
    tuple path(genome), path(fai)

    output:
    tuple val(meta), path("${meta.sample}.spanning.bam"), emit: spanning
    path "${meta.sample}.vcf.gz", emit: vcf

    script:
    """
    trgt genotype --preset targeted --threads ${task.cpus} \\
        --genome ${genome} --reads ${bam} --repeats ${locus} \\
        --karyotype ${meta.karyotype} --max-depth ${params.max_depth} \\
        --sample-name ${meta.sample} --output-prefix ${meta.sample}
    """
}

process MODKIT {
    tag "${meta.sample}"
    publishDir "${params.outdir}/modkit", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(locus)

    output:
    tuple val(meta), path("${meta.sample}.mods.tsv.gz")

    // No --mapped-only: it drops bases inserted relative to the reference, which is
    // most of an expanded repeat.
    script:
    """
    modkit extract full --threads ${task.cpus} ${bam} - | gzip > ${meta.sample}.mods.tsv.gz
    """
}

process JOIN_READS {
    tag "${meta.sample}"
    publishDir "${params.outdir}/per_read", mode: 'copy'

    input:
    tuple val(meta), path(bam), path(bai), path(locus), path(spanning), path(mods)
    tuple path(genome), path(fai)

    output:
    path "${meta.sample}.per_read.tsv"

    script:
    """
    join_reads.py --sample ${meta.sample} --bam ${bam} --locus ${locus} --genome ${genome} \\
        --spanning ${spanning} --mods ${mods} --flank ${params.flank} \\
        --high ${params.meth_high} --low ${params.meth_low} > ${meta.sample}.per_read.tsv
    """
}

process SUMMARISE {
    publishDir params.outdir, mode: 'copy'

    input:
    path tables

    output:
    path 'per_read.tsv'
    path 'per_allele.tsv'

    script:
    """
    summarise.py ${tables}
    """
}

workflow {
    samples = channel.fromPath(params.samples, checkIfExists: true)
        .splitCsv(header: true, sep: '\t')
        .filter { row -> !params.only || row.sample == params.only }
        .map { row ->
            def bam = file("${params.bam_dir}/${row.bam}", checkIfExists: true)
            def bai = file("${params.bam_dir}/${row.bam}.bai", checkIfExists: true)
            tuple([sample: row.sample, locus: row.locus, karyotype: row.karyotype], bam, bai)
        }
        .ifEmpty { error "No samples left to run (check --only and ${params.samples})" }

    genome = channel.value([file(params.genome, checkIfExists: true),
                            file("${params.genome}.fai", checkIfExists: true)])

    located = SELECT_LOCUS(samples, file(params.catalog, checkIfExists: true))
    trgt    = TRGT(located, genome)
    mods    = MODKIT(located)
    joined  = JOIN_READS(located.join(trgt.spanning).join(mods), genome)
    SUMMARISE(joined.collect())
}
