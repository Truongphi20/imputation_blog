gdb --args ./commands/glimpse2/build/GLIMPSE2_concordance \
    --input commands/concordance.lst \
    --min-val-dp 8 \
    --output test_data/concordance_out \
    --min-val-gl 0.9999 \
    --bins 0.00000 0.00100 0.00200 0.00500 0.01000 0.05000 0.10000 0.20000 0.50000 \
    --af-tag AF_nfe \
    --thread 1
