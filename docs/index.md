# GLIMPSE2 imputation algorithm

## Motivation

Low-pass whole-genome sequencing (lp-WGS, 0.1-2× coverage) paired with genotype imputation is emerging as a strong alternative to SNP arrays for calling variants in population cohorts. Benchmarks show that low-pass imputation can boost downstream analysis accuracy and uncover novel variation [@li2021low]. However, imputation accuracy depends heavily on the reference panel used to model and refine low-coverage data, while larger panels quickly become computationally expensive. To tackle this, GLIMPSE2 introduces algorithms designed for scalable imputation on massive reference panels [@rubinacciEfficientPhasingImputation2021]. Notably, GLIMPSE2 algorithms operate only on biallelic variants. 

Although the methods are well described in the paper and the authors provide a clear [tutorial](https://odelaneau.github.io/GLIMPSE/tutorial/getting-started/) to run the pipeline, the inner workings and intuition behind the algorithms have not always been friendly for newcomers who are intrigued with lowpass algorithms to pick up. I started this blog to document what I learnt while exploring low-pass imputation algorithms and to share that knowledge with others who share the same interest.

## Content

This series follows the core stages of the "Getting started" tutorial. For each step, I show the command used, unpack the intuition and mathematics behind the algorithm, and share isolated code prototypes to practically illustrate how the core algorithms work.

![](./static/overview.png)

At a high level, the reference panel undergoes [Chunking](#genome-chunking) to split variants on the panel into separate chunks, followed by [Panel Preparation](#panel-preparation) to index the panel data for [Imputation](#imputation-section). Imputation runs per chunk on the lp-WGS BAM file, and [Ligation](#ligation) stitches the imputed chunks back into a single ligated VCF. Finally, a truth VCF is used in [Concordance](#concordance-section) to evaluate imputed genotype accuracy.

## Methodology

All content in this blog is compiled by interpreting the source code (GLIMPSE2 v2.0.1, commit: `8671138`) and articles when running command lines following the tutorial.   