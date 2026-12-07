# GLIMPSE2 imputation algorithm

## Motivation

Low-pass whole genome sequencing (lp-WGS, 0.1-2x coverage) and imputation is emerging as an alternative method for calling variants in human population compared with the traditional approach by using SNP arrays. Many benchmarks show competitiveness of lowpass imputation on raising accuracy in downstream analysis and discovering novel variation [@li2021low]. However, the accuracy of lowpass imputation approach largely depends on the reference panel, which is used to estimate and correct lp-WGS data, while the scaling of the panel causes computational expensiveness for imputation. To address this challenge, GLIMPSE2 offers a set of algorithms for effective performing imputation on a large scaled imputation panel [@rubinacciEfficientPhasingImputation2021].

Although the algorithms are well introduced in the article and authors already provided a comprehensive [tutorial](https://odelaneau.github.io/GLIMPSE/tutorial/getting-started/) to start with computational pipeline, the behind works and intuition of algorithms have not been friendly for newcomers and people who are intrigued with lowpass algorithms. Thereby, I created this blog to save my knowledge while exploring novel algorithms of the lowpass imputation and share to people who have the same interest.   

## Content

The content of this blog follows the main steps in the "Getting started" tutorial. At each step, the executed command is shown and the algorithms used behind the command are introduced with algorithmic intuition and mathematical deriving. Moreover, isolated code prototypes are provided to demonstrate the core algorithms.     

![](./static/overview.png)

Overall, the reference panel undergoes the [Chunking](#genome-chunking) step, where variants on the panel are divided into separate chunks. Then, the reference panel is indiced in the [Panel Preparation](#panel-preparation) step preparing for [Imputation](imputation-section) section. Imputation is separately performed for the bam file obtaining lp-WGS data at individual chunk before going through [Ligation](#ligation) module to ligate all imputed chunks into a completed ligated VCF file. Finally, a true VCF file containing correct genotypes is ultilized to check the imputed genotypes in the [Concordance](#concordance-section) section.

## Methodology

Whole content in this blog is compiled from interpreting the source code and articles when running command lines following the tutorial.    