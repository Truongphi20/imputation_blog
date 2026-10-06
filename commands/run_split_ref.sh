gdb --args ./commands/glimpse2/build/GLIMPSE2_split_reference \
    --reference /workspaces/imputation_blog/test_data/reference_panel/1000GP.chr22.noNA12878.bcf \
    --map /workspaces/imputation_blog/commands/glimpse2/GLIMPSE/maps/genetic_maps.b38/chr22.b38.gmap.gz \
    --input-region chr22:1-17316413 \
    --output-region chr22:1-16916453 \
    --output /workspaces/imputation_blog/test_data/1000GP