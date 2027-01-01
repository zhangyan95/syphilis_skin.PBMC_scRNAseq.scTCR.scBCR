# Reconstruct the germline sequences of each clone type

#######################  1.3 Reconstructing germline sequences
CreateGermlines.py -d res06-10X_clone-pass.tsv -g dmask --cloned \
    -r /mnt/dfc_data2/project/zhangyan/data/Ref/Immcantation/germlines/imgt/human/vdj/imgt_human_*.fasta \
    --outname res07-10X_clone-pass
# The output is "10X_clone-pass_germ-pass.tsv".
# this will generate a single germline of consensus length for each clone
