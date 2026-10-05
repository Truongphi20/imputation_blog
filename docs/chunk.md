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

First and foremost, common variants in the site file are identified. They are defined as the variant possesses Minor Allele Frequency (MAF) (estimated from the `vAN` - the total allele, and `vAC` - the total observed alternative allele in the site file) is larger than the threshold (set by the option `--sparse-maf`, defaults to 0.001) 

### Sequential chunking

![](./static/sequence_algo.png) 

Variants in the site file are chunked sequentially (the initialised window begins at the end of the previous buffered window), ensuring each buffered window (chunk) contains at least a number of common variants (defined by `--window-count`, default is 20,000 variants), and overlaping their left and right neighbors through buffer segments.  

#### Initialising chunk

For each window, the original size is determined by the predefined number of common variant counted from the current one. Noticeably, the tail of the window is repeatedly expanded by each general variant to satisfy the lower-cap checks.

|  Check                                                    |  Defined by   |  Default value |
| :---------                                                | :----------   | :------------: |
| The minimum $\Delta$cM (centimorgan) of the current window <br> (derived from the map file)      |`--window-cm` | 2.5            |
| The minimum window length (according to variant position) | `--window-mb` | 2.0 (Mb)       |  
| The minimum #variants in the window | `--window-count` | 20,000       |  

#### Complementing buffer 

Subsequently, the new window is buffered in both ends. Simmilarly, buffer segments are expanded by general variant step to satisfy the following minimum criteria.

| Check              | Defined by       |  Default value  |
| :--------------    | :--------------- |  :------------: |
| The minimum $\Delta$cM of the initialised window conjugated with left/right buffer  | `--buffer-cm`    |   0.5     |
| The minimum total length of the initialised window and the left/right buffer | `--buffer-mb`   |  0.4 (Mb) |
| The minimum buffer size (#variants in left/right buffer) | `--buffer-count`  |  2,000 |


### Recursive chunking

![](./static/recursive_algo.png)

## Summary