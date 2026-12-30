#!/usr/bin/env python3
"""Filter the tab-delimited .info file written by vcf_to_info.py by R²."""

import argparse
import gzip
import sys

REQUIRED = ['SNP', 'REF(0)', 'ALT(1)', 'MAF', 'AvgCall', 'Rsq', 'Genotyped']
OUTPUT_HEADER = "SNP\tREF\tALT\tMAF\tAvgCall\tRsq\tGenotyped\n"


def main():
    parser = argparse.ArgumentParser(description='Filter an .info file by R² threshold')
    parser.add_argument('--input-file', required=True, help='Input .info file (can be gzipped)')
    parser.add_argument('--output-prefix', required=True, help='Output prefix for files')
    parser.add_argument('--ref-name', required=True, help='Reference panel name')
    parser.add_argument('--r2-threshold', type=float, default=0.3, help='R² threshold for well imputed variants')
    args = parser.parse_args()

    well_imputed, accuracy = [], []
    open_func = gzip.open if args.input_file.endswith('.gz') else open

    with open_func(args.input_file, 'rt') as f:
        header = f.readline().rstrip('\n').split('\t')
        missing = [name for name in REQUIRED if name not in header]
        if missing:
            sys.exit(f"ERROR: {args.input_file} has no column(s): {', '.join(missing)}")
        col = {name: header.index(name) for name in REQUIRED}

        for line in f:
            parts = line.rstrip('\n').split('\t')
            if len(parts) < len(header):
                continue
            try:
                rsq = float(parts[col['Rsq']])
            except ValueError:
                continue  # no R², e.g. a typed-only site
            typed = 'Genotyped' if parts[col['Genotyped']] == '1' else 'Imputed'
            row = '\t'.join([parts[col[n]] for n in REQUIRED[:5]] + [f"{rsq:.6f}", typed]) + '\n'
            accuracy.append(row)
            if rsq >= args.r2_threshold:
                well_imputed.append(row)

    for suffix, rows in (('filtered', well_imputed), ('acc', accuracy)):
        with open(f"{args.output_prefix}_{args.ref_name}.{suffix}.info", 'w') as f:
            f.write(OUTPUT_HEADER)
            f.writelines(rows)

    print(f"Well imputed variants (R² >= {args.r2_threshold}): {len(well_imputed)}")
    print(f"Total variants for accuracy: {len(accuracy)}")

    with open("versions.yml", "w") as f:
        f.write('"FILTER_INFO_BY_TARGET":\n')
        f.write(f'    python: {sys.version.split()[0]}\n')


if __name__ == "__main__":
    main()
