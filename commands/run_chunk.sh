gdb --args ./commands/glimpse2/build/GLIMPSE2_chunk \
    --input /workspaces/imputation_blog/test_data/reference_panel/1000GP.chr22.noNA12878.sites.vcf.gz \
    --region chr22 \
    --sequential \
    --output /workspaces/imputation_blog/test_data/chunks.chr22.txt \
    --map /workspaces/imputation_blog/commands/glimpse2/GLIMPSE/maps/genetic_maps.b38/chr22.b38.gmap.gz
