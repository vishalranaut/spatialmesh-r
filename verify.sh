#!/usr/bin/env bash
set -euo pipefail
root=$(cd "$(dirname "$0")" && pwd)
build=$(mktemp -d)
trap 'rm -rf "$build"' EXIT
cd "$build"
R CMD build "$root"
R CMD check --no-manual *.tar.gz
grep -q '^Status: OK' ./*.Rcheck/00check.log
mkdir lib
export R_LIBS_USER="$build/lib"
R CMD INSTALL --library="$R_LIBS_USER" *.tar.gz
Rscript --vanilla "$root/examples/demo.R"
Rscript --vanilla "$root/benchmarks/measure.R"
Rscript --vanilla "$root/examples/figure.R" "$build/chart.png"
test -s "$build/chart.png"
