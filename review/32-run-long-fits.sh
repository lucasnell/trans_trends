#!/bin/bash
# Long refits of C, D, and G (see long_ids in review/32-ext-helpers.R). From project root:
#   bash review/32-run-long-fits.sh
lane() { for id in "$@"; do Rscript review/32-s2-s3-fits.R "$id" > "review/logs/32-fit-$id.log" 2>&1; done; }
lane C_long G_long &
lane D_long &
wait
echo "long fits done"
