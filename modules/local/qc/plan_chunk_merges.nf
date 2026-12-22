/*
 * Give every chunk that failed the overlap check to the nearest passing chunk of the
 * same chromosome, and widen that chunk so phasing and imputation cover both.
 *
 * chunks: [ [meta, vcf, passed], ... ] for one sample and chromosome
 * returns: [ [meta, vcf, failed_vcfs], ... ] with one entry per passing chunk
 */
def planChunkMerges(List chunks) {
    def inOrder = chunks.sort(false) { chunk -> chunk[0].start as long }
    def passed = inOrder.findAll { chunk -> chunk[2] }
    if (!passed) return []

    def gap = { a, b ->
        Math.max(0L, Math.max(a.start as long, b.start as long) - Math.min(a.end as long, b.end as long))
    }
    def absorbed = passed.collect { [] }
    inOrder.findAll { chunk -> !chunk[2] }.each { failed ->
        // ties go to the earlier chunk
        def nearest = (0..<passed.size()).min { i -> gap(passed[i][0], failed[0]) }
        absorbed[nearest] << failed
    }

    return (0..<passed.size()).collect { i ->
        def meta = passed[i][0]
        def extra = absorbed[i]
        if (extra) {
            def all = [meta] + extra.collect { chunk -> chunk[0] }
            def start = all.collect { m -> m.start as long }.min().toString()
            def end = all.collect { m -> m.end as long }.max().toString()
            def chunk = "${meta.contig}_${start}_${end}".toString()
            def id = [meta.sample, chunk, meta.panel].findAll().join('_')
            meta = meta + [id: id, chunk: chunk, start: start, end: end]
        }
        [meta, passed[i][1], extra.collect { it[1] }]
    }
}
