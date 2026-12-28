/*
 * Several reference panels: each chunk is processed once per panel, from strand
 * alignment to imputation. With one panel the chunk's meta is left exactly as it was.
 */

// One meta per panel. meta.panel and the id suffix exist only when there are several.
def fanOutPanels(Map meta, List panels) {
    if (panels.size() < 2) return [meta]
    return panels.collect { panel -> meta + [panel: panel[0], id: "${meta.id}_${panel[0]}".toString()] }
}

// The [name, msav_template, bcf_template] entry a chunk belongs to
def panelOf(Map meta, List panels) {
    return meta.panel ? panels.find { panel -> panel[0] == meta.panel } : panels[0]
}

// Panel names end up in file names and output folders
def checkPanels(List panels) {
    if (!panels || panels.size() < 2) return
    def names = panels.collect { panel -> panel[0].toString() }
    def unsafe = names.findAll { name -> !(name ==~ /[A-Za-z0-9._-]+/) || name == 'combined' }
    if (unsafe) error "Reference panel names may only use letters, digits, '.', '_' and '-', and 'combined' is reserved: ${unsafe.join(', ')}"
    if (names.unique(false).size() != names.size()) error "Reference panel names must be unique: ${names.join(', ')}"
}
