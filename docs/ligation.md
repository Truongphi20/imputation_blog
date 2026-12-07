---
numbering:
    math: true
---

# Ligation

## Introduction

:::{tip} Tutorial command

```bash
./GLIMPSE2_ligate --input list.txt \
                  --output NA12878_chr22_ligated.bcf
```

Command explanation:

- `--input`: A text file contains line-by-line all imputed files to ligate.
- `--output`: The output file

:::

## Method

![](./static/ligate_model.png)

The imputed chunks are ligated subsequently. In a ligation for two consecutive chunks, the genotypes of samples of the second chunk are able to be switched (e.g `1|0` $\leftrightarrow$ `0|1`), that is depended on the assessment in the buffered region which is the overlap region of variants between two imputed chunks. The overlap is occurred by [extending buffers](#complement-buffer) mentioned in the Chunking section.

In the buffered region, the number of matched and reverse-mismatched (`1|0` $\leftrightarrow$ `0|1`) variants between two chunks are counted independently for each sample. The genotypes of a sample in the next chunk are switched if the number of reverse mismatches is greater than the number of matches.

Moreover, the genotypes in the first half of the buffered region is followed the first chunk while assessed genotypes of the second chunk is applied in the second half of the buffered.

Simmilarly, the process continues to the next of chunks until achieving the completed output of chunk ligations. 

## Summary