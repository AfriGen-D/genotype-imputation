// Run with: nextflow run tests/test_chunk_merges.nf
nextflow.enable.dsl=2

include { planChunkMerges } from '../modules/local/qc/plan_chunk_merges'

def chunk(start, end, passed) {
    [[id: "t_21_${start}_${end}", sample: 't', contig: '21', start: "${start}", end: "${end}"], "v${start}", passed]
}

def summary(plan) {
    plan.collect { meta, vcf, extra -> "${meta.start}-${meta.end}:${vcf}+${extra}".toString() }
}

workflow {
    // each failed chunk goes to one neighbour only, and ranges never overlap
    assert summary(planChunkMerges([chunk(21, 30, true), chunk(1, 10, true), chunk(11, 20, false)])) ==
        ['1-20:v1+[v11]', '21-30:v21+[]']
    assert summary(planChunkMerges([chunk(1, 10, false), chunk(11, 20, true), chunk(91, 100, false), chunk(81, 90, true)])) ==
        ['1-20:v11+[v1]', '81-100:v81+[v91]']
    // widened chunks get a matching id
    assert planChunkMerges([chunk(1, 10, true), chunk(11, 20, false)])[0][0].id == 't_21_1_20'
    // nothing passed: nothing to merge into
    assert planChunkMerges([chunk(1, 10, false)]) == []
    println 'planChunkMerges: all checks passed'
}
