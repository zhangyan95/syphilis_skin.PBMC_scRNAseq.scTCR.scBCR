# Clonotypes are classified based on V/J and CDR3 distances

# conda activate immune_repertoire_analysis

#######  1.2.3. Clonal assignment using shazam
#DefineClones.py -d heavy_parse-select.tsv --act set --model ham \
#    --norm len --dist 0.09199638
# or use other models:
DefineClones.py -d res04-heavy_parse-select.tsv --act set --model hh_s5f --norm none \
--dist 4.89021598344383 --outname res06-heavy_parse-select --gf patient
# output is "heavy_parse-select_clone-pass.tsv"



#Correct clonal groups based on light chain data:
/mnt/dfc_data1/home/zhangyan/code/bulk_vdj/immcantation/scripts/light_cluster.py \
-d res06-heavy_parse-select_clone-pass.tsv -e res04-light_parse-select.tsv \
        -o res06-10X_clone-pass.tsv

# The algorithm will 
# (1) remove cells associated with more than one heavy chain and 
# (2) correct heavy chain clone definitions based on an analysis of the light chain partners associated with the heavy chain clone.