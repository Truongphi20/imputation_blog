---
numbering:
    math: true
---

# Reference splitting

## Introduction

To prepare for the subsequent imputation step, whose accuracy primarily relies on the reference panel, qualified haplotypes are selected for a custom panel. Here, identifying highly identical-by-descent (IBD) haplotypes for the imputed samples is crucial. This leads to reference preparation, where the reference panel is stored in a data structure that powers the search for highly matching haplotypes in computational linear complexity [@rubinacciGenotypeImputationMethods2020].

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
## Method

Overall, the reference panel and genetic map files are [read by GLIMPSE2](#reading-inputs) to initialize a data structure where variants in the panel are categorized and assigned genetic distances according to the map file. By that token, a [sparse Positional Burrows-Wheeler Transform (PBWT)](#sparse-pbwt) is prepared for querying a custom panel, in which variation from rare variants is alleviated, thereby enhancing accuracy for the subsequent imputation process.

Finally, the data structure including PBWT auxiliary data, genetic distances, and region information is written out to a binary format featuring accessibility in the next step.

(reading-inputs)=
### Reading inputs

All variants in the reference panel (`--reference`) are read. Variants are categorized as either common or rare, based on the number of alternative alleles (`AC` field) and the count of reference alleles (`AN` field) for each variant. Specifically, a variant is classified as common when its Minor Allele Frequency (MAF), see Equation [](#maf-func), is greater than or equal to the threshold defined by the `--sparse-maf` parameter (defaulting to 0.001). Conversely, it is designated as a rare variant.

```{math}
:label: maf-func
\text{MAF} = \min\left( \frac{\text{AC}}{\text{AN}}, \frac{\text{AN} - \text{AC}}{\text{AN}} \right)
```

Meanwhile, the map file provides genetic distances for variants in the panel. Initially, variants sharing the exact positions defined in the map file are directly assigned their genetic distances (in centimorgans, cM). Otherwise, depending on the variant position relative to the position range in the map file, genetic distances are interpolated respectively, as listed in [](#interpolate-geno-dis).

:::{table} Interpolate genetic distances
:label: interpolate-geno-dis
:align: center
| Position condition  |   Interpolation formula   |
| :---------------   | :--------------------   |
| $p_k < P_0$  |  $ \Large \frac{C_0 - c_k}{P_0 - p_k} = \frac{C_M - C_0}{P_M - P_0}$  |
| $P_0 < p_k < P_M$   |  $ \Large \frac{c_k - C_{(n-1)}}{p_k - P_{(n-1)}} = \frac{C_n - C_{(n-1)}}{P_n - P_{(n-1)}}$  |
| $P_M < p_k$ | $ \Large \frac{c_k - C_M}{p_k - P_M} = \frac{C_M - C_0}{P_M - P_0}$ |

:::

Notation:
- $p_k$, $c_k$: Current position and derived genetic distance of current variant $k$ in the panel.
- $P_0$, $C_0$: The first position and corresponding distance in the map file. 
- $P_M$, $C_M$: The last position and corresponding distance in the map file.
- $P_{(n-1)}$, $P_n$: The nearest left and right positions in the map file of current variant $k$.   
- $C_{(n-1)}$, $C_n$: The corresponding distances of the two nearest neighbours.  

(sparse-pbwt)=
### Sparse PBWT

The process of building PBWT for whole variants in the panel is based on [Algorithm 1](https://truongphi20.github.io/pbwt/posts/pbwt-core/algorithm_12.html) of genuine PBWT [@durbinEfficientHaplotypeMatching2014] with modifying on treating common and rare variants at different scale of haplotypes. The demo of sparse PBWT is illustrated by the following figure.  

![](./static/split-ref_sparse-PBWT.png)

Firstly, the variants in the genotype matrix are divided into segments of consecutive common and rare variants. On the haplotype (hap) axis, rare haps at a rare variant segment are haplotypes those obtain at least one rare allele from the beginning of the segment to the last variant in the genotype matrix. Rare alleles at a variant are either reference (`0`) or alternative (`1`) alleles, which occupied less proportion the other. For instance, hap $5,1,6$ at $k=2$ on the diagram.

The process for sparse PBWT is performed by sorting of haps at each variant while the cursor walks through all variants in the dataset. Simmilar to original PBWT algorithm, sorting is simply reordering current hap positions according to genotypes at the current variant, where haps possessing reference allele goes first and alternative allele carriers goes latter. Depending on variant-type (common or rare) zones, the sorting scale is different.

When the cursor performs sorting haps at variants in common zones, all haps are reordered, such as where $k=0,1,4,5$ on the diagram. However, sorting only performed on rare-hap position once the cursor moves into rare zones. Noticeably, rare haps at the start of rare-variant blocks ($k=2$) are previously repositioned by original indices before really conducting sorting. Once rare haps are sorted by the end of rare-variant segments, rare haps are separated and placed after common haps, for example $k=3$ on the diagram.

The comprehensive code of this process specifies in the script [sparse_pbwt.py](https://github.com/Truongphi20/imputation_blog/algorithms/sparse_pbwt.py). 

## Summary

In conclusion, indexing reference panel using spare PBWT frosters query ability and enhancing accuracy by able to mitigate effects of rare variants which contributes to uncertainty in the latter imputation process.

Noticeably, the regions provided in the command, and genetic distances do not directly affect the reference preparation. However, these are important information carried in the binary output to specify regions while performing imputation.