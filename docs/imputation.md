---
numbering:
    math: true
---

# Imputation

## Introduction

:::{tip} Tutorial command

```bash
GLIMPSE2_phase \
    --bam-file ./commands/glimpse2/GLIMPSE/tutorial/NA12878_1x_bam/NA12878.bam \
    --reference ./test_data/1000GP_chr22_1_17316413.bin \
    --output ./test_data/imputed_chr22_1_17316413.bcf
```  

Command explanation:

- `--bam-file`: The mapped file contains low-coverage reads.   
- `--reference`: The data structure of reference panel prepared in binary format.  
- `--output`: The path of the imputed output (accompanied with a coverage stat). 

:::

## Method

### Genotype likelihood estimation 

![](./static/genotype_likelihood.png)

:::{math}
\begin{cases}
\begin{aligned}

\epsilon_k &= 10^{-0.1Q_k} \\
L_{(n,n)} &= \sum_{k \in \{n\} }{D_k \log(1-\epsilon_k)} + \sum_{k \notin \{n\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)} \\
L_{(n,m)} &= \sum_{k\in\{n,m\}}{D_k \log \left(\frac{1}{2} - \frac{\epsilon_k}{3} \right)} + \sum_{k\notin \{n,m\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)}

\end{aligned}
\end{cases}
:::

### Sparse PBWT selection

### Phasing loops

## Summary
