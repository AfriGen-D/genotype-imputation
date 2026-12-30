// Run with: PATH="$PWD/bin:$PATH" nextflow run tests/test_align_then_mismatch.nf
// Needs bcftools on PATH.
nextflow.enable.dsl=2

include { ALIGN_TO_PANEL } from '../modules/local/qc/align_to_panel'
include { CHECK_MISMATCH } from '../modules/local/qc/check_mismatch'

// 40 panel sites, all A>G. The first `good` target records carry the given alleles,
// the rest carry A>C, which no strand flip or swap can turn into A>G.
process MAKE_CHUNK {
    input:
    tuple val(name), val(ref), val(alt), val(good)

    output:
    tuple val(name), path("t.vcf.gz"), path("t.vcf.gz.tbi"), path("p.bcf"), path("p.bcf.csi")

    script:
    """
    make() {
        printf '##fileformat=VCFv4.2\\n##contig=<ID=21>\\n'
        printf '##FORMAT=<ID=GT,Number=1,Type=String,Description="GT">\\n'
        printf '#CHROM\\tPOS\\tID\\tREF\\tALT\\tQUAL\\tFILTER\\tINFO\\tFORMAT\\tS1\\n'
        for i in \$(seq 1 40); do
            if [ \$i -le \$3 ]; then r=\$1; a=\$2; else r=A; a=C; fi
            printf '21\\t%s\\t.\\t%s\\t%s\\t.\\t.\\t.\\tGT\\t0/1\\n' \$((i * 100)) \$r \$a
        done
    }
    make ${ref} ${alt} ${good} | bcftools view -Oz -o t.vcf.gz
    make A G 40 | bcftools view -Ob -o p.bcf
    bcftools index -t t.vcf.gz
    bcftools index p.bcf
    """
}

workflow {
    // name, target REF, target ALT, records that can be reconciled
    MAKE_CHUNK(Channel.of(
        ['other_strand', 'T', 'C', 40],
        ['swapped', 'G', 'A', 40],
        ['unreconcilable', 'A', 'G', 25],
    ))
    ch_input = MAKE_CHUNK.out.map { name, vcf, tbi, panel, csi ->
        [[id: name, contig: '21', start: '1', end: '5000'], vcf, tbi, panel, csi]
    }
    ALIGN_TO_PANEL(ch_input)
    CHECK_MISMATCH(
        ALIGN_TO_PANEL.out.vcf.map { meta, vcf, tbi -> [meta, vcf] }
            .join(ALIGN_TO_PANEL.out.log)
            .join(ch_input.map { meta, vcf, tbi, panel, csi -> [meta, panel, csi] })
    )
    CHECK_MISMATCH.out.mismatch
        .map { meta, txt, status -> [meta.id, status.text.trim()] }
        .toList()
        .subscribe { results ->
            // 15 of 40 removed by alignment is a mismatch rate of 0.375
            assert results.collectEntries() ==
                [other_strand: 'PASS', swapped: 'PASS', unreconcilable: 'FAIL']
            println 'align then mismatch: all checks passed'
        }
}
