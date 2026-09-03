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

## Methods

### Recursive chunking

### Sequential chunking

## Summary