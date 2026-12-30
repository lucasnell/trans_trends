#!/bin/bash
# Runs the stationary-style start fits on the truncated data (B_trunc,
# M_trunc, N_trunc; review/32-ext-helpers.R) in parallel lanes. From project root:
#   bash review/39-run-fits.sh
mkdir -p review/logs
lane() { for id in "$@"; do Rscript review/32-s2-s3-fits.R "$id" > "review/logs/32-fit-$id.log" 2>&1; done; }
lane M_trunc &
lane B_trunc N_trunc &
wait
echo "all fits done"
