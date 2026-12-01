#!/bin/bash


output="recombination_output.tsv"  
echo "Clade\tR_theta\tdelta\tnu\tr_m" > ${output}

while IFS= read -r item; do
    input_file="clonalframe_output/${item}.em.txt"
    python calculate_rm.py ${item} ${input_file}

done < "./list.txt"