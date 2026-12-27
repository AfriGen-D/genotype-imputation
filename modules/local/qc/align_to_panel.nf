process ALIGN_TO_PANEL {
    tag "$meta.id"
    label 'process_single'
    
    conda "bioconda::bcftools=1.20"
    container "${ workflow.containerEngine == 'singularity' && !task.ext.singularity_pull_docker_container ?
        'https://depot.galaxyproject.org/singularity/bcftools:1.20--h8b25389_0':
        'quay.io/biocontainers/bcftools:1.20--h8b25389_0' }"
    
    input:
    tuple val(meta), path(vcf), path(vcf_index), path(panel), path(panel_index)
    
    output:
    tuple val(meta), path("*.aligned.vcf.gz"), path("*.aligned.vcf.gz.tbi"), emit: vcf
    path "*.align.log"                                                     , emit: log
    path "versions.yml"                                                    , emit: versions
    
    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    set -o pipefail
    bcftools query -f '%CHROM\\t%POS\\n' ${vcf} > target.sites
    bcftools query -R target.sites -f '%CHROM\\t%POS\\t%REF\\t%ALT\\n' ${panel} > panel.tsv
    if [ ! -s panel.tsv ]; then
        echo "WARNING: the panel has none of this chunk's positions" >&2
        echo -e ".\\t0\\t.\\t." > panel.tsv
    fi
    
    bcftools view ${vcf} \\
        | align_to_panel.awk panel.tsv - 2> ${prefix}.align.log \\
        | bcftools view -Oz -o ${prefix}.aligned.vcf.gz
    bcftools index -t ${prefix}.aligned.vcf.gz
    cat ${prefix}.align.log
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //')
    END_VERSIONS
    """
    
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.aligned.vcf.gz ${prefix}.aligned.vcf.gz.tbi ${prefix}.align.log
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.20
    END_VERSIONS
    """
}
