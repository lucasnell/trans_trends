#!/bin/bash
# Runs the fits added after the collaborator's reply (H, I, A_trunc, H_trunc;
# review/32-ext-helpers.R) in two parallel lanes. From project root:
#   bash review/38-run-fits.sh
mkdir -p review/logs
lane() { for id in "$@"; do Rscript review/32-s2-s3-fits.R "$id" > "review/logs/32-fit-$id.log" 2>&1; done; }
lane H A_trunc &
lane I H_trunc &
wait
echo "all fits done"
