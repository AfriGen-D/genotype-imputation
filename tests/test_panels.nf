// Run with: nextflow run tests/test_panels.nf
nextflow.enable.dsl=2

include { fanOutPanels; panelOf; checkPanels } from '../modules/local/qc/panels'
include { planChunkMerges } from '../modules/local/qc/plan_chunk_merges'

def fails(List panels) {
    try { checkPanels(panels); return false } catch (Exception e) { return true }
}

workflow {
    def one = [['a', 'a.%s.msav', 'a.%s.bcf']]
    def two = one + [['b', 'b.%s.msav', 'b.%s.bcf']]
    def meta = [id: 't_21_1_10', sample: 't', contig: '21', start: '1', end: '10']

    // one panel: nothing about the chunk changes
    assert fanOutPanels(meta, one) == [meta]
    assert panelOf(meta, one) == one[0]

    def fanned = fanOutPanels(meta, two)
    assert fanned*.id*.toString() == ['t_21_1_10_a', 't_21_1_10_b']
    assert fanned.collect { m -> panelOf(m, two)[2] } == ['a.%s.bcf', 'b.%s.bcf']

    // widening a chunk keeps the panel in its id
    def next = meta + [id: 't_21_11_20_b', start: '11', end: '20', panel: 'b']
    def plan = planChunkMerges([[fanned[1], 'v1', true], [next, 'v11', false]])
    assert plan[0][0].id.toString() == 't_21_1_20_b'
    assert plan[0][0].panel == 'b'

    assert !fails(one)
    assert !fails(two)
    assert fails(one + one)
    assert fails(one + [['../x', 'm', 'b']])
    assert fails(one + [['combined', 'm', 'b']])
    println 'panels: all checks passed'
}
