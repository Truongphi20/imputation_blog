---
numbering:
    math: true
---

# Genome chunking

## Introduction

:::{tip} Tutorial command

```bash
./GLIMPSE2_chunk --input reference_panel/1000GP.chr22.noNA12878.sites.vcf.gz \
                 --region chr22 \
                 --output chunks.chr22.txt \
                 --map ../maps/genetic_maps.b38/chr22.b38.gmap.gz \
                 --sequential
```

Command explanation:

- `--input`: The site file contains all variant postision without requiring genotype (GT)
- `--region`: Chromosome or region to be split
- `--output`: The output prefix
- `--map`: Genetic map file
- `--sequential`: Sequential algorithm (use `--recursive` for Recursive algorithm)

:::


:::{tip} Output format

The headerless output file `chunks.chr22.txt` containing chunk profiles includes 7 columns separated by tab:

- The chunk index
- The region
- `<region>:<buffered chunk start>:<buffered chunk end>`
- `<region>:<pre-buffered chunk start>:<pre-buffered chunk end>`
- The $\Delta$cM of the chunk
- The $\Delta$position of the chunk
- The $\Delta$count of variants in the chunk

:::

## Methods

### Recursive chunking

### Sequential chunking

## Summary