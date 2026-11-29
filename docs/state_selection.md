---
numbering:
    math: true
    figure: true
---

(state-selection)=
# State selection

## Querying haplotypes

```{figure} ./static/imputation_selection_rules.png
:label: imputation_selection_rules

The changes of query zones along reading the sparse PBWT structure across target haplotypes. (a) Transforming while reading through common variants (green bands), (b) being at the transition border between a common chunk and the next rare chunk (red bands), (c) query zones narrow down in rare variants, (d) Transformations go from a rare chunk to the next common chunk.  
```

Based on the data structure from [](#panel-preparation) section, the PBWT structure is cached while tracking query zones included selected reference haplotypes for each target haplotypes (estimated from the bam file reads). "query zone" is the group of selected reference haplotypes homologous with the target haplotype at an interval of the variants during querying, which is altered from [PBWT algorithm 5](https://truongphi20.github.io/pbwt/posts/pbwt-core/algorithm_25.html) [@durbinEfficientHaplotypeMatching2014].

:::{tip} How is sparse PBWT cached?
In the data structure from constructing of sparse PBWT, the information of allele type, length of intervals across haplotypes, and the numbers of rare haplotypes across rare variants are utilized to reconstruct sparse PBWT without finding the haplotype intervals. 

The length and allele type of haplotype intervals helps subsequently sent them to correct site (0s-site or 1s-site) while performing sorting with a certain number of haplotypes participate in.   
:::

The process is likewise the flow of performing of spare PBWT. Exeptionally, the narrow-down way of query zones is specified according to the stages throughout the variants, which shown in the [](#imputation_selection_rules).

**a. Travel through common variants**: When query process travels within common variants, the query zone narrows down to ensure happlotypes in the zone match with the target haplotype in the next common variant.     

**b. Reach a new rare variant chunk**: Once the cursor, where the sorting is going to happen, from a common chunk reaches the first rare variant, the rare haplotypes are reordered by original indices. By then, only zones of rare target haplotypes (contain at least one rare allele throughout variants) participate, where their zones are left merged with rare reference haplotypes.      

**c. Travel through rare variants**: Within the chunk of rare variants, by where rare target haplotypes carry minor allele, their zones shrink toward 1s carriers after rare-haplotype sorting. Otherwise, the query zones narrow down towards 0s for major allele carriers.  

**d. Reach a new common variant chunk**: When the cursor moves out of the rare variant chunk, rare reference haplotypes are ordered after common haplotypes. The query zones of rare target haplotypes are retained while the others (which was not be through the previous rare chunk) detach the part sticks to rare haplotypes.

Noticably, if the query zone collapsed and shrunk down to lengthen 1, it restarts again to the size of haplotype participants. 


(selecting-states)=
## Selecting states

Common variants are grouped according to frequency recombination (cM), which read from the binary file, with the accuracy level associated to  the parameter `--pbwt-modulo-cm` (default: 0.1). In each group, a variant is arbitrarily selected as a variant state.

The selections of haplotype states only happens on the stages of [](#imputation_selection_rules)a, [](#imputation_selection_rules)d, where the cursor hovering on common variants. The occurring conditions of haplotype selection are listed as the following table. 

| Stage       | Occurring conditions  |
| :-----      | :------------------   |
|  [](#imputation_selection_rules)a  |  Occurring either at the selected variant states, or the query zones width ($w$) horizontally collapse or shrink down to 1 ($w \le 1$) along with their genetic distance ($\Delta$cM) exceeds 0.05 cM (`pbwt-modulo-cm`/2)   |
|  [](#imputation_selection_rules)d  |  Occurring either when query zones shrink off with rare target haplotypes ($w = 0$), or $w \le 1$ along with their genetic distance ($\Delta$cM) exceeds 0.02 cM (`pbwt-modulo-cm`/5) with the other target haplotypes while reordering  |



The reference haplotypes had existed within the query zone right before the state selection occured are chosen ensuring the maximum number of selected haplotypes is 12 (defined by `--pbwt-depth`) and obtaining the allele matching with the target haplotype after the query zone adjustment.  

A comprehensive prototype for querying haplotypes and perform state selection is shown at [sparse_pbwt_selection.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/sparse_pbwt_selection.py).