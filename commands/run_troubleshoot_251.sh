gdb --args ./commands/glimpse2/build/GLIMPSE2_concordance \
    --input /workspaces/imputation_blog/commands/troubleshoot_251.lst  \
    --output /workspaces/imputation_blog/test_data/concordance_251_out\
    --gt-val                    \
    --bins 0.0 0.016 0.03 0.05 0.06 0.083 0.1 0.116 0.13 0.15 0.16 0.183 0.2 0.216 0.23 0.25 0.26 0.283 0.3 0.316 0.33 0.35 0.36 0.38 0.4 0.416 0.43 0.45 0.46 0.48 0.5 \
    --af-tag MAF                   \
    --thread 4
