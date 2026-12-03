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

How query zones change while scanning the sparse PBWT structure across target haplotypes: (a) zones update while reading through common variants (green bands); (b) the cursor reaches the boundary between a common chunk and the next rare chunk (red bands); (c) zones narrow down within rare variants; and (d) transitions move from a rare chunk to the next common chunk. 
```

Based on the data structure from the [](#panel-preparation) section, the PBWT structure is cached while tracking query zones containing selected reference haplotypes for each target haplotype (estimated from the BAM file reads). A "query zone" is the set of selected reference haplotypes sharing alleles with the target haplotype across a variant interval during querying, adapted from [PBWT algorithm 5](https://truongphi20.github.io/pbwt/posts/pbwt-core/algorithm_25.html) [@durbinEfficientHaplotypeMatching2014].

:::{tip} How is sparse PBWT cached?
During sparse PBWT construction, information on allele types, interval lengths across haplotypes, and the counts of rare haplotypes across rare variants is used to reconstruct the sparse PBWT without explicitly finding all haplotype intervals.

The lengths and allele types of haplotype intervals help route them to the right bucket (0-allele or 1-allele) while sorting over the participating haplotypes.
:::

The process follows the general flow of sparse PBWT traversal. However, how query zones narrow depends on the variant region being traversed, as illustrated in [](#imputation_selection_rules).

**a. Travel through common variants:** When querying across common variants, the query zone narrows down so that haplotypes in the zone match the target haplotype at the next common variant.

**b. Reach a new rare variant chunk:** Once the sorting cursor moves from a common chunk and reaches the first rare variant, the rare haplotypes are reordered by their original indices. At that point, only the query zones of rare target haplotypes (carrying at least one rare allele across the region) participate, and their zones remain merged with the rare reference haplotypes.

**c. Travel through rare variants:** Within a chunk of rare variants, where rare target haplotypes carry the minor allele, their zones shrink toward 1-allele carriers after rare-haplotype sorting. Otherwise, the query zones narrow toward 0-allele carriers when carrying the major allele.

**d. Reach a new common variant chunk:** When the cursor moves out of the rare variant chunk, rare reference haplotypes are ordered after common haplotypes. The query zones of rare target haplotypes are retained, while the other target haplotypes (that did not pass through the preceding rare chunk) detach the portion associated with the rare haplotypes.

Notably, if a query zone collapses or shrinks to length 1, it resets to the size of the participating haplotype pool.


(selecting-states)=
## Selecting states

Common variants are grouped according to frequency recombination (cM), which is read from the binary file, at a resolution governed by the `--pbwt-modulo-cm` parameter (default: 0.1). In each group, a variant is arbitrarily selected as a variant state.

Haplotype state selection occurs only in stages [](#imputation_selection_rules)a and [](#imputation_selection_rules)d, when the cursor is over common variants. The conditions triggering haplotype selection are listed in the following table.

| Stage       | Triggering conditions  |
| :-----      | :------------------   |
|  [](#imputation_selection_rules)a  |  Triggered either at selected variant states, or when the query zone width ($w$) collapses or shrinks to 1 ($w \le 1$) while the genetic distance ($\Delta\text{cM}$) exceeds 0.05 cM (`--pbwt-modulo-cm`/2)   |
|  [](#imputation_selection_rules)d  | Triggered either when query zones for rare target haplotypes collapse ($w = 0$), or when $w \le 1$ and the genetic distance ($\Delta\text{cM}$) measured from the last common variant exceeds 0.02 cM (`--pbwt-modulo-cm`/5) |



The reference haplotypes had existed within the query zone right before the state selection occured are chosen ensuring the maximum number of selected haplotypes is 12 (defined by `--pbwt-depth`) and obtaining the allele matching with the target haplotype after the query zone adjustment.  

Reference haplotypes that were inside the query zone immediately before state selection occurred are selected, up to a maximum of 12 haplotypes (set by `--pbwt-depth`), and added to the state collection if they match the target haplotype's allele after the query zone adjustment. After sorting, the collection is deduplicated to form the state set.

A comprehensive prototype for querying haplotypes and performing state selection is provided in [sparse_pbwt_selection.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/sparse_pbwt_selection.py).