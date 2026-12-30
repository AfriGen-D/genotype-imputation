// Run with: nextflow -C tests/test_chunk_buffer.config run tests/test_chunk_buffer.nf
// Needs bcftools and tabix on PATH.
nextflow.enable.dsl=2

include { SPLIT_TARGET_TO_CHUNK } from '../modules/subset_vcf'

// one site every 100 bases from 100 to 3000
process MAKE_TARGET {
    output:
    path "t.vcf.gz"

    script:
    """
    {
        printf '##fileformat=VCFv4.2\\n##contig=<ID=21>\\n#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\n'
        for i in \$(seq 1 30); do printf '21\\t%s\\t.\\tA\\tG\\t.\\t.\\t.\\n' \$((i * 100)); done
    } | bcftools view -Oz -o t.vcf.gz
    """
}

workflow {
    MAKE_TARGET()
    // chunk coordinates reach the process as text, as they do in the pipeline
    SPLIT_TARGET_TO_CHUNK(
        Channel.of(['1001', '2000'], ['1', '1000'])
            .combine(MAKE_TARGET.out)
            .map { start, end, vcf -> ['t', '21', start, end, "21_${start}_${end}", vcf] }
    )
    SPLIT_TARGET_TO_CHUNK.out
        .map { it -> [it[2], it[5]] }
        .toList()
        .subscribe { chunks ->
            def ranges = chunks.collectEntries { start, bcf ->
                def pos = ['bcftools', 'query', '-f', '%POS\\n', bcf.toString()].execute().text.readLines()
                [start, [pos.first(), pos.last()]]
            }
            assert ranges == ['1001': ['600', '2500'], '1': ['100', '1500']]
            println 'chunk buffer: all checks passed'
        }
}
