#!/usr/bin/env bash
set -euo pipefail

if ! command -v Rscript >/dev/null 2>&1; then
    printf '%s\n' 'Rscript is required. See the Quick start section in README.md.' >&2
    exit 127
fi

project_root=$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd -P)
demo_dir=$(mktemp -d "${TMPDIR:-/tmp}/p1-airway-demo.XXXXXXXX")
printf 'DESeq2 demonstration output: %s\n' "$demo_dir"

Rscript --vanilla "$project_root/scripts/airway_deseq2.R" \
    "$demo_dir/diagnostics" "$demo_dir/tables" 2>&1 | tee "$demo_dir/run.log"

printf 'Differential expression table: %s/tables/differential_expression.tsv\n' "$demo_dir"
printf 'PCA and other diagnostic plots: %s/diagnostics/\n' "$demo_dir"
