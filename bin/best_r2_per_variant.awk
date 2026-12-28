#!/usr/bin/awk -f
# Combine imputed results from several reference panels.
#   tag:  best_r2_per_variant.awk -v tag=NAME one_panel.vcf
#         writes INFO/PANEL=NAME on every record
#   pick: best_r2_per_variant.awk -v order=NAME1,NAME2 tagged_and_position_sorted.vcf
#         keeps one record per CHROM, POS, REF, ALT: the one with the highest R2.
#         Ties go to the panel listed first. Genotypes are written unphased,
#         because each panel was phased separately.

function info_value(info, key,   n, i, fields) {
    n = split(info, fields, ";")
    for (i = 1; i <= n; i++)
        if (index(fields[i], key "=") == 1) return substr(fields[i], length(key) + 2)
    return ""
}

function flush(   i, key) {
    for (i = 1; i <= count; i++) {
        key = keys[i]
        print best[key]
        kept[panel_of[key]]++
    }
    count = 0
    split("", best); split("", best_r2); split("", best_rank); split("", panel_of)
}

BEGIN {
    FS = OFS = "\t"
    n = split(order, names, ",")
    for (i = 1; i <= n; i++) rank[names[i]] = i
}

/^##INFO=<ID=PANEL,/ { next }

/^#CHROM/ {
    print "##INFO=<ID=PANEL,Number=1,Type=String,Description=\"Reference panel this record was imputed from\">"
    if (tag == "") print "##best_r2_per_variant=One record per variant from the panel with the highest R2. Not suitable for haplotype analysis: genotypes are unphased and neighbouring variants can come from different panels."
    print
    next
}

/^#/ { print; next }

tag != "" {
    $8 = ($8 == "." ? "" : $8 ";") "PANEL=" tag
    print
    next
}

{
    if (count && ($1 != chrom || $2 != pos)) flush()
    chrom = $1; pos = $2
    panel = info_value($8, "PANEL")
    r2 = info_value($8, "R2")
    r2 = (r2 == "" || r2 == ".") ? -1 : r2 + 0
    key = $4 SUBSEP $5
    if (!(key in best)) keys[++count] = key
    else if (r2 < best_r2[key] || (r2 == best_r2[key] && rank[panel] >= best_rank[key])) next
    for (i = 10; i <= NF; i++) gsub(/\|/, "/", $i)
    best[key] = $0; best_r2[key] = r2; best_rank[key] = rank[panel]; panel_of[key] = panel
}

END {
    if (tag != "") exit
    flush()
    for (i = 1; i <= n; i++) printf "%s\t%d\n", names[i], kept[names[i]] > "/dev/stderr"
}
