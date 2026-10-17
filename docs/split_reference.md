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

The variants in the genotype matrix are divided into segments of consecutive common and rare variants derived from the number of alternative allele (`AC` field), and the count of reference allele (`AN` field) on each variant. Specifically, a common variant is identified when its Minor Allele Frequency (MAF), Equation [](#maf-func), is equal or greater than the spare value (defined by `--sparse-maf` parameter, defaults 0.001). Reversely, it is determined as a rare variant.

```{math}
:label: maf-func
\text{MAF} = \min\left( \frac{\text{AC}}{\text{AN}}, \frac{\text{AN} - \text{AC}}{\text{AN}} \right)
```

On the haplotype (hap) axis, rare haps at a rare variant segment are haplotypes those obtain at least one rare allele from the beginning of the segment to the last variant in the genotype matrix. Rare alleles at a variant are either reference (`0`) or alternative (`1`) alleles, which occupied less proportion the other.      

## Summary