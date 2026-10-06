---
numbering:
    math: true
---

# Genome chunking

## Introduction

One of the important preparation steps for imputation process is chunking, where the pile of targeted variants is broken down. Each chunk (window) is an independant imputation unit. Therefore the trace-off between accuracy and computational resources comes, when the longer chunk, the more accurate imputation is, however, the complexity is eleverage and requires more resource as well [@rubinacciGenotypeImputationMethods2020].      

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

First and foremost, common variants in the site file are identified. They are defined as the variant possesses Minor Allele Frequency (MAF) (estimated from the `vAN` - the total allele, and `vAC` - the total observed alternative allele in the site file) is larger than the threshold (set by the option `--sparse-maf`, defaults to 0.001) 

![](./static/chunk_overview.png)

Overall, the chunking process groups variants in the site file into separated windows by either [sequential algorithm](#sequential-chunk) or [recursive algorithm](#recursively-chunking) depending on the command. Both approaches include chunking and extent buffer segments for chunks of variants. While sequential algorithm chunks variants window by window and checks whether the last window is valid, recursive algorithm halve the pipe of variants recursively. Noticeably, recursive algorithm acts like a fallback if the sequential approach is failed.

Aftter the algorithm finishes, the information of chunks is written out. 

:::{tip} Output format

The headerless output file `chunks.chr22.txt` containing chunk profiles includes 7 columns separated by tab:

- The chunk index
- The region
- `<region>:<buffered chunk start>:<buffered chunk end>`
- `<region>:<pre-buffered chunk start>:<pre-buffered chunk end>`
- The $\Delta$cM (centimorgan) of the chunk (cM read from the map file)
- The $\Delta$position of the chunk (position from the site file)
- The count of variants in the chunk

:::


(sequential-chunk)=
### Sequential chunking

![](./static/sequence_algo.png) 

Variants in the site file are chunked sequentially (the initialised window begins at the end of the previous buffered window), ensuring each buffered window (chunk) contains at least a number of common variants (defined by `--window-count`, default is 20,000 variants), and overlaping their left and right neighbors through buffer segments.  

(initialising-chunk)=
#### Initialising chunk

For each window, the original size is determined by the predefined number of common variant counted from the current one. Noticeably, the tail of the window is repeatedly expanded by each general variant to satisfy the lower-cap checks ([](#initialise-table)).

:::{table} Initialise-chunking checks 
:label: initialise-table

|  Check                                                    |  Defined by   |  Default value |
| :---------                                                | :----------   | :------------: |
| The minimum $\Delta$cM (centimorgan) of the current window <br> (derived from the map file)      |`--window-cm` | 2.5            |
| The minimum window length (according to variant position) | `--window-mb` | 2.0 (Mb)       |   

:::

(complement-buffer)=
#### Complementing buffer 

Subsequently, the new window is buffered in both ends. Simmilarly, buffer segments are expanded by general variant step to completely satisfy the following minimum criteria.

:::{table} Complementing-buffer checks 
:label: complementing-table

| Check              | Defined by       |  Default value  |
| :--------------    | :--------------- |  :------------: |
| The minimum $\Delta$cM of the initialised window conjugated with left/right buffer  | `--buffer-cm`    |   0.5     |
| The minimum total length of the initialised window and the left/right buffer | `--buffer-mb`   |  0.4 (Mb) |
| The minimum buffer size (#variants in left/right buffer) | `--buffer-count`  |  2,000 |
:::

#### Checking the trailing window 

When the sequential algorithm runs until the last window, if it (before buffering) violates the conditions mentioned as [](#initialising-chunk), the window size is added 100 and the algorithm is restarted.

The recursive algorithm is employed autonomously once the sequentialy algorithm fails to complete after 1,000 attempts.

(recursively-chunking)=
### Recursively chunking

![](./static/recursive_algo.png)

Firstly, the middle variant is the median of variants (ordered by variant position) in the current segment. Note that the middle variant will be updated by the next variant, if its position is the same as the current one. 

Likewise the [](#initialising-chunk) step of the sequential algorithm, the half-breaking recursion processes until the descend segments satisfy that their $\Delta$cM, and total length all belows the thresholds mentioned as [](#initialise-table). In addition, the number of common variants contained in a descendant must less than the variant-number threshold (defined by `--window-count`, defaults 20,000) as well. 

Once the recursive conditions are pleased, buffer segments are added similar as [](#complement-buffer).  

## Summary

Chunking is an essential step directedly related to the complexity and accuracy of imputation process. With GLIMPSE2, it offers either chunking step by step or breaking down by halves recursively.  

Hence the recursive algorithm is the backup by default, the usage of sequentially algorithm is more recommended by documentation.  