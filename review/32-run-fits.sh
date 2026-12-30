#!/bin/bash
# Runs the review/32 fits in two parallel lanes (4 chains each). From project root:
#   bash review/32-run-fits.sh
mkdir -p review/logs
lane() { for id in "$@"; do Rscript review/32-s2-s3-fits.R "$id" > "review/logs/32-fit-$id.log" 2>&1; done; }
lane A_pkg B D F &
lane A_ext C E G &
wait
echo "all fits done"
