---
numbering:
    math: true
---

(ligation)=
# Ligation

## Introduction

After separately performing [imputation](#imputation-section) on chunks, which were partitioned by genetic distance in the [Chunking](#genome-chunking) section, the final imputation output is obtained by assembling the imputed chunks together.

:::{tip} Tutorial command

```bash
./GLIMPSE2_ligate --input list.txt \
                  --output NA12878_chr22_ligated.bcf
```

Command explanation:

- `--input`: A text file containing all imputed chunk files to ligate, listed line by line.
- `--output`: The ligated output file.

:::

## Method

![](./static/ligate_model.png)

The imputed chunks are ligated sequentially. When ligating two consecutive chunks, sample genotypes in the second chunk can be switched (e.g., `1|0` $\leftrightarrow$ `0|1`), which depends on an assessment across the buffered region, which is the overlapping variant region between two imputed chunks. This overlap was created by [extending buffers](#complement-buffer), as described in the Chunking section.

In the buffered region, the number of matched and reverse-mismatched (`1|0` $\leftrightarrow$ `0|1`) variants between the two chunks is counted independently for each sample. The genotypes of a sample in the next chunk are switched if the number of reverse mismatches is greater than the number of matches.

Moreover, the genotypes and other attributes in the first half of the buffered region follow the first chunk, while the assessed genotypes and attributes of the second chunk are applied in the second half of the buffered region.

Similarly, the process continues across subsequent chunks until the complete ligated output is achieved.

## Summary

Overall, combining chunking and ligation reduces the computational burden of performing imputation on large datasets. In this approach, chunking divides the variant range into imputation units while retaining shared buffers between adjacent units. According to that, genotypes across samples from the imputation outputs can align and reconstruct the complete imputation.