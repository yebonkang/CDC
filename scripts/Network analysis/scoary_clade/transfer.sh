#!/bin/bash
for item in ./traits/*/result.tsv; do
strain=$(echo $item | cut -d'/' -f3)
echo $strain
safe_clade=$(echo "$strain" | sed 's/ /_/g; s/[()]/_/g; s/\//_/g')
cp "$item" ./COMPILED/${safe_clade}_result.tsv
done