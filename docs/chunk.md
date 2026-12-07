---
numbering:
    math: true
---

(genome-chunking)=
# Genome chunking

## Introduction

One of the essential preparation steps for the genotype imputation process is chunking, where the set of target variants is broken down into smaller segments. Each chunk (window) acts as an independent imputation unit. This introduces a trade-off between accuracy and computational efficiency: while longer chunks generally yield higher imputation accuracy, they also significantly increase computational complexity and memory usage [@rubinacciGenotypeImputationMethods2020].

:::{tip} Tutorial command

```bash
./GLIMPSE2_chunk --input reference_panel/1000GP.chr22.noNA12878.sites.vcf.gz \
                 --region chr22 \
                 --output chunks.chr22.txt \
                 --map ../maps/genetic_maps.b38/chr22.b38.gmap.gz \
                 --sequential
```

Command explanation:

- `--input`: The site file contains all variant positions without requiring genotype information (GT field)
- `--region`: Chromosome or region to split
- `--output`: The output prefix
- `--map`: Genetic map file used to convert physical distances to genetic distances (cM).
- `--sequential`: Sequential algorithm (use `--recursive` for Recursive algorithm)

:::


## Methods

First and foremost, common variants in the site file are identified. These are defined as variants with a Minor Allele Frequency (MAF) exceeding the threshold specified by `--sparse-maf` (default: 0.001). MAF is estimated directly from `vAN` (total allele count) and `vAC` (observed alternate allele count) stored in the site file.

![](./static/chunk_overview.png)

Overall, the chunking process groups variants from the site file into distinct windows using either the [sequential algorithm](#sequential-chunk) or the [recursive algorithm](#recursively-chunking), depending on the specified flag. Both approaches handle primary chunking and extend buffer segments around each chunk. While the sequential algorithm generates chunks window by window and verifies the validity of the final window, the recursive algorithm repeatedly bisects the set of variants. Notably, the recursive algorithm serves as an automatic fallback if the sequential approach fails.

Once the chunking algorithm completes, the resulting chunk profiles are written to the output file. 

:::{tip} Output format

The headerless output file `chunks.chr22.txt` consists of 7 tab-separated columns detailing each chunk:

- The chunk index
- The target region
- \<region\>:\<buffered chunk start\>:\<buffered chunk end\>
- \<region\>:\<pre-buffered chunk start\>:\<pre-buffered chunk end\>
- The $\Delta$cM (centimorgan length) of the chunk derived from the genetic map
- The physical span ($\Delta$position) of the chunk derived from the site file
- The total variant count within the chunk

:::


(sequential-chunk)=
### Sequential chunking

![](./static/sequence_algo.png) 

Variants in the site file are chunked sequentially, where each new initialised window starts immediately after the core (unbuffered) segment of the previous window. Besides that, ensuring each chunk contains at least a specified number of common variants (defined by `--window-count`, default: 20,000) and overlaps with adjacent neighbors through extended buffer regions.

(initialising-chunk)=
#### Initialising chunk

For each window, the baseline size is determined by counting out the target number of common variants from the current start position. Subsequently, the end of the window is incrementally expanded variant-by-variant until all minimum threshold criteria are satisfied ([](#initialise-table)).

:::{table} Initialise-chunking checks 
:label: initialise-table

|  Check                                                    |  Defined by   |  Default value |
| :---------                                                | :----------   | :------------: |
| Minimum genetic distance ($\Delta$cM) of the window (derived from the genetic map)      |`--window-cm` | 2.5            |
| Minimum physical window length (according to variant position) | `--window-mb` | 2.0 (Mb)       |   

:::

(complement-buffer)=
#### Complementing buffer 

After initialising the core window, buffer segments are appended to both ends. Buffer boundaries are extended variant-by-variant until the left and right buffers independently satisfy the following minimum criteria:

:::{table} Complementing-buffer checks
:label: complementing-table

| Check              | Defined by       |  Default value  |
| :--------------    | :--------------- |  :------------: |
| Minimum genetic distance ($\Delta$cM) of the left/right buffer segment  | `--buffer-cm`    |   0.5     |
| Minimum physical length ($\Delta$position) of the left/right buffer segment | `--buffer-mb`   |  0.4 (Mb) |
| Minimum variant count within the left/right buffer segment | `--buffer-count`  |  2,000 |
:::

#### Checking the trailing window 

When the sequential algorithm reaches the final window of a chromosome or region, it verifies whether the unbuffered core window satisfies the criteria listed in [](#initialising-chunk). If the trailing window fails any check, the global target window variant count (`--window-count`) is incremented by 100, and the entire sequential process restarts from the beginning.

If the sequential algorithm fails to complete after 1,000 retry attempts, GLIMPSE2 automatically falls back to the [recursive algorithm](#recursively-chunking).

(recursively-chunking)=
### Recursively chunking

![](./static/recursive_algo.png)

To split a region, the algorithm first identifies the middle variant, defined as the median variant (ordered by physical position) within the current segment. If subsequent variants share the exact same physical position as the median, the split point is shifted to the next variant with a distinct position to avoid bisecting co-located sites.

Similar to [](#initialising-chunk), the binary recursive splitting continues until all resulting sub-segments fall below the maximum thresholds for genetic distance and physical span listed in [](#initialise-table). Additionally, the number of common variants within tail leaf sub-segments must be less than the threshold (defined by `--window-count`, default: 20,000).

Once the recursive stopping criteria are met for all chunks, buffer segments are appended to each window following exactly the procedure described in [](#complement-buffer).

## Summary

Chunking is a critical preparation step that directly impacts both the computational complexity and accuracy of the imputation process. GLIMPSE2 supports two chunking strategies: sequential step-by-step windowing and recursive binary bisection.

Although the recursive algorithm serves as an automated fallback, the sequential algorithm remains the primary recommended approach according to GLIMPSE2 documentation.