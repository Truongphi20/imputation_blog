---
numbering:
    math: true
---

# Reference splitting

## Introduction

:::{tip} Tutorial command

```bash
GLIMPSE2_split_reference \
    --reference reference_panel/1000GP.chr22.noNA12878.bcf \
    --map ../maps/genetic_maps.b38/chr22.b38.gmap.gz \
    --input-region chr22:1-17316413 \
    --output-region chr22:1-16916453 \
    --output 1000GP
```  

Command explanation:

- `--reference`: Haplotype reference panel
- `--map`: Genetic map file
- `--input-region`: Buffered region
- `--output-region`: Corresponding core region without buffers
- `--output`: Prefix of the output file

:::

## Sparse PBWT

![](./static/split-ref_sparse-PBWT.png)

## Summary