# Extract light chains and heavy chains: heavy chains are used for threshold estimation, and light chains are used for pairing analysis

#######################  1.2 Identifying clones from B cells in AIRR formatted 10X V(D)J data
#######  1.2.1. Splitting into separate light and heavy chain files. To group B cells into clones from AIRR Rearrangement data, the output from MakeDb must be parsed into a light chain file and a heavy chain file:
ParseDb.py select -d res03-skin.pbmc_filtered_contig_igblast_db-pass_filt.tsv \
           -f locus -u "IGH" --logic all --regex --outname res04-temp
#ParseDb.py select -d res04-temp_parse-select.tsv -f productive -u T --outname res04-temp2
ParseDb.py select -d res04-temp_parse-select.tsv -f v_call j_call c_call -u "IGH" \
    --logic all --regex --outname res04-heavy

ParseDb.py select -d res03-skin.pbmc_filtered_contig_igblast_db-pass_filt.tsv \
 -f locus -u "IG[LK]" \
        --logic all --regex --outname res04-temp
#ParseDb.py select -d res04-temp_parse-select.tsv -f productive -u T --outname res04-temp2
ParseDb.py select -d res04-temp_parse-select.tsv -f v_call j_call c_call -u "IG[LK]" \
    --logic all --regex --outname res04-light
# the outputs are "heavy_parse-select.tsv" and "light_parse-select.tsv". Non-productive sequences were removed.
# records with disagreements between the C-region primers and the reference alignment were removed too (vjc are both IGH or IGL/LGK).