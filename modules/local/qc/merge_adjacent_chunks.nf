process MERGE_ADJACENT_CHUNKS {
    tag "$meta.id"
    label 'process_medium'
    
    container 'mamana/vcf-processing:bcftools-1.20'
    
    input:
    tuple val(meta), path(main_vcf), path(failed_vcfs)
    
    output:
    tuple val(meta), path("*.merged.vcf.gz"), path("*.merged.vcf.gz.tbi"), emit: vcf
    path "*.merge.log"                                                    , emit: log
    path "versions.yml"                                                  , emit: versions
    
    when:
    task.ext.when == null || task.ext.when
    
    script:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    echo "Merging chunks that failed the overlap check into ${meta.id} (${meta.contig}:${meta.start}-${meta.end})" > ${prefix}.merge.log
    
    for vcf in ${main_vcf} ${failed_vcfs}; do
        [ -f "\$vcf.csi" ] || [ -f "\$vcf.tbi" ] || bcftools index "\$vcf"
        echo "\$vcf: \$(bcftools view -H "\$vcf" | wc -l) variants" >> ${prefix}.merge.log
    done
    
    # Merge the chunks, removing duplicates from the shared buffers
    bcftools concat \\
        ${main_vcf} \\
        ${failed_vcfs} \\
        --allow-overlaps \\
        --remove-duplicates \\
        --output-type z \\
        --output ${prefix}.merged.vcf.gz \\
        --threads ${task.cpus}
    
    # Index the output
    bcftools index -t ${prefix}.merged.vcf.gz
    
    echo "Variants after merge: \$(bcftools view -H ${prefix}.merged.vcf.gz | wc -l)" >> ${prefix}.merge.log
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: \$(bcftools --version 2>&1 | head -n1 | sed 's/^.*bcftools //')
    END_VERSIONS
    """
    
    stub:
    def prefix = task.ext.prefix ?: "${meta.id}"
    """
    touch ${prefix}.merged.vcf.gz
    touch ${prefix}.merged.vcf.gz.tbi
    touch ${prefix}.merge.log
    
    cat <<-END_VERSIONS > versions.yml
    "${task.process}":
        bcftools: 1.20
    END_VERSIONS
    """
}