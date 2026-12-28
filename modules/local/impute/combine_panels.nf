/*
 * One file per dataset and chromosome with, for each variant, the record from the
 * reference panel that imputed it with the highest R2. The per-panel results are kept.
 */
process COMBINE_PANELS {
    tag "$meta.id"
    label 'process_single'

    conda "bioconda::bcftools=1.20"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0':
        'quay.io/biocontainers/bcftools:1.20--h8b25389_0' }"

    input:
    // panel_names[i] is the panel of the i-th VCF
    tuple val(meta), val(panel_names), val(panel_order), path(vcfs), path(indexes)

    output:
    tuple val(meta), path("*.best_r2.dose.vcf.gz"), path("*.best_r2.dose.vcf.gz.tbi"), emit: vcf
    tuple val(meta), path("*.best_r2.counts.tsv")                                    , emit: counts
    path "versions.yml"                                                              , emit: versions

    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    def files = [vcfs].flatten()
    def tagged = files.indices.collect { i -> "tagged_${i}.vcf.gz" }
    def tag = files.indices.collect { i ->
        "bcftools view ${files[i]} | best_r2_per_variant.awk -v tag='${panel_names[i]}' - | bcftools view -Oz -o ${tagged[i]}\n    bcftools index -t ${tagged[i]}"
    }.join("\n    ")
    """
    set -o pipefail
    ${tag}

    bcftools concat -a ${tagged.join(' ')} \\
        | best_r2_per_variant.awk -v order='${panel_order.join(',')}' - 2> ${prefix}.best_r2.counts.tsv \\
        | bcftools view -Oz -o ${prefix}.best_r2.dose.vcf.gz
    bcftools index -t ${prefix}.best_r2.dose.vcf.gz
    cat ${prefix}.best_r2.counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //')
    END_VERSIONS
    """

    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.best_r2.dose.vcf.gz ${prefix}.best_r2.dose.vcf.gz.tbi ${prefix}.best_r2.counts.tsv

    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.20
    END_VERSIONS
    """
}
