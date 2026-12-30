#!/usr/bin/awk -f
# Put target records on the reference panel's strand and REF/ALT order.
# Usage: align_to_panel.awk panel.tsv target.vcf
#   panel.tsv: CHROM POS REF ALT (ALT may be comma separated)
#   target.vcf: uncompressed, biallelic records, GT first in FORMAT
# Records at positions the panel does not have are passed through unchanged.

function complement(base) {
    return base == "A" ? "T" : base == "T" ? "A" : base == "C" ? "G" : base == "G" ? "C" : ""
}

# Exchange alleles 0 and 1 in every genotype and recount AC and AN
function swap_genotypes(   i, n, gt, rest, ac, an, parts, j, info) {
    for (i = 10; i <= NF; i++) {
        n = index($i, ":")
        gt = n ? substr($i, 1, n - 1) : $i
        rest = n ? substr($i, n) : ""
        gsub(/0/, "x", gt); gsub(/1/, "0", gt); gsub(/x/, "1", gt)
        $i = gt rest
        ac += gsub(/1/, "1", gt)
        an += gsub(/[01]/, "&", gt)
    }
    n = split($8, parts, ";")
    info = ""
    for (j = 1; j <= n; j++) {
        if (parts[j] ~ /^AC=/) parts[j] = "AC=" ac
        else if (parts[j] ~ /^AN=/) parts[j] = "AN=" an
        else if (parts[j] ~ /^(AF|MAF)=/) continue
        info = info (info == "" ? "" : ";") parts[j]
    }
    $8 = info == "" ? "." : info
}

BEGIN { FS = OFS = "\t" }

NR == FNR {
    positions[$1, $2] = 1
    n = split($4, alts, ",")
    for (i = 1; i <= n; i++) panel[$1, $2, $3, alts[i]] = 1
    next
}

/^#/ { print; next }

{
    if (!(($1, $2) in positions)) { print; next }
    if (($1, $2, $4, $5) in panel) { matched++; print; next }

    fref = complement($4); falt = complement($5)
    snp = fref != "" && falt != ""
    # A/T and C/G read the same on both strands, so a swap cannot be told from a flip
    ambiguous = snp && fref == $5

    if (snp && !ambiguous) {
        if (($1, $2, $5, $4) in panel) {
            ref = $5; $5 = $4; $4 = ref
            swap_genotypes(); swapped++; print; next
        }
        if (($1, $2, fref, falt) in panel) {
            $4 = fref; $5 = falt; flipped++; print; next
        }
        if (($1, $2, falt, fref) in panel) {
            $4 = falt; $5 = fref
            swap_genotypes(); flipped++; swapped++; print; next
        }
    }
    removed++
}

END {
    printf "matched=%d flipped=%d swapped=%d removed=%d\n", matched, flipped, swapped, removed > "/dev/stderr"
}
