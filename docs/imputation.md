---
numbering:
    math: true
    figure: true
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

(genotype-likelihood)=
### Genotype likelihood estimation 

```{figure} ./static/genotype_likelihood.png
:label: genotype_likelihood
:width: 80%
Genotype estimate based on sequencing reads
```

According to positions of variants in reference panel, base stacks are determined by base calls of reads in the bam file, which were already mapped on the same reference genome, at that positions. Each base call in the stack carrying quality score ([Phred score](https://en.wikipedia.org/wiki/Phred_quality_score)) through sequencing process. Both base calls and quality score are ultilized to estimate genotypes for sample at these variant positions.  

:::{math}
:label: geno-llh
\begin{cases}
\begin{aligned}

\log(\epsilon_k) &= -0.1Q_k \\
L_{(n,n)} &= \sum_{k \in \{n\} }{D_k \log(1-\epsilon_k)} + \sum_{k \notin \{n\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)} \\
L_{(n,m)} &= \sum_{k\in\{n,m\}}{D_k \log \left(\frac{1}{2} - \frac{\epsilon_k}{3} \right)} + \sum_{k\notin \{n,m\}}{D_k \log \left(\frac{\epsilon_k}{3} \right)}

\end{aligned}
\end{cases}
:::

The genotype likelihood scores of homogenous genotype - $L_{(n,n)}$, and heterogenous genotype - $L_{(n,m)}$, where $n,m \in \{\text{A},\text{T},\text{G},\text{C}\}$, are introduced by Equation [](#geno-llh). In each base stack, error probability of the base $k$ ($\epsilon_k$) representing the chance that the call of this base is wrong, is derived directly from its Phred score ($Q_k$). Similarly, both types of likelihood scores include two addends, the probability that base $k$ originates from this genotype and the chance that it originates from the other possible genotypes. Notably, $D_k$ is the frequency of base $k$ in the stack, which strengthens signal of highly frequent calls. Note that $L_{(n,m)} = L_{(m,n)}$.

Based on alleles (reference and alternative) of variants on the panel, genotype likelihood (GL) of three genotypes at each variant is called out. The completed prototype of this method can be found in [nu2genotype.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/nu2genotype.py).  

### Phasing loops


#### Querying haplotypes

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

(state-selection)=
#### State selection

Common variants are grouped according to frequency recombination (cM), which read from the binary file, with the accuracy level associated to  the parameter `--pbwt-modulo-cm` (default: 0.1). In each group, a variant is arbitrarily selected as a variant state.

The selections of haplotype states only happens on the stages of [](#imputation_selection_rules)a, [](#imputation_selection_rules)d, where the cursor hovering on common variants. The occurring conditions of haplotype selection are listed as the following table. 

| Stage       | Occurring conditions  |
| :-----      | :------------------   |
|  [](#imputation_selection_rules)a  |  Occurring either at the selected variant states, or the query zones width ($w$) horizontally collapse or shrink down to 1 ($w \le 1$) along with their genetic distance ($\Delta$cM) exceeds 0.05 cM (`pbwt-modulo-cm`/2)   |
|  [](#imputation_selection_rules)d  |  Occurring either when query zones shrink off with rare target haplotypes ($w = 0$), or $w \le 1$ along with their genetic distance ($\Delta$cM) exceeds 0.02 cM (`pbwt-modulo-cm`/5) with the other target haplotypes while reordering  |



The reference haplotypes had existed within the query zone right before the state selection occured are chosen ensuring the maximum number of selected haplotypes is 12 (defined by `--pbwt-depth`) and obtaining the allele matching with the target haplotype after the query zone adjustment.  

A comprehensive prototype for querying haplotypes and perform state selection is shown at [sparse_pbwt_selection.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/sparse_pbwt_selection.py).

#### Posterior 

##### Posterior emission

```{math}
:label: allele-likelihood
\begin{cases}
\begin{aligned}

p(x) &= 10^{-0.1x} \\
l_i  &= \frac{0.5 \cdot p(L_{i/\bar{i}}) + p(L_{i/i})}{p(L_{0/0})+p(L_{0/1})+p(L_{1/1})} \\
O(a)  &= (l_0-l_1)(2\delta_{\text{m}}a - a -\delta_{\text{m}}) + l_0 

\end{aligned}
\end{cases}
```

From [](#genotype-likelihood) section, allele emission - $O(a)$ of a certain site, are prepared as Equation [](#allele-likelihood) for the next posterior algorithms. In which, allele likelihood ($l_i$) ($i=0$, reference allele; or $i=1$, alternative allele) introduces allele frequency from its likelihood homogeneous and heterogeneous haplotypes, genotype likelihood is treated by unPred scaler $p(x)$. From that, $O(a)$ estimates the probability of observing allele $a$ ($a \in \{0,1\}$) from that base stack in the bam data. Noticeably, $\delta_{\text{m}}$ (default $10^{-12}$, clamped in $[10^{-12}, 10^{-3}]$) is imputation error rate whether the observe allele $a$ mismatches with the expected alleles. 

Especially, at flat sites (see the box [](#classifying-variants)), allele likelihood $l_i$ is contributed equally between alleles ($l_0=l_1=0.5$), and capped by a minimum threshold (defined by `--min-gl`, defaults to $10^{-10}$).  

(classifying-variants)=
:::{caution} Classifying variants
After [selecting states](#state-selection), polymorphic sites, including rare variants where any states carry rare alleles or common variants, are considered for the imputation algorithm. In which, they are classified according to the corresponding current likelihood genotype of the sample: heterogeneous sites where the sample genotype is heterogeneous (`1/0`); homogeneous sites pairs with homogeneous genotype (`1/1`, `0/0`); and flat sites where the genotype is indecisive as equal likelihood.

Reminding, rare and common variants are assigned according to MAF values performed when [preparing reference panel](#reading-inputs). 
:::

##### Posterior alpha algorithm

```{math}
:label: alpha_formula
\begin{cases}
\begin{aligned}

\rho_k &= 1 - \exp \left( \frac{-4N_e \Delta d_k}{M} \right) \\
\alpha_{i}^{(k+1)} &= \underbrace{\left[ \frac{\alpha_{i}^{(k)}}{\sum{\alpha_{i}^{(k)}}}(1-\bar{\rho}_{k}) + \frac{1}{N}\bar{\rho}_{k} \right]}_{\text{Transition probability}}O_{(k+1)}(a_{ki})

\end{aligned}
\end{cases}
```

Prosterior process starts with estimating $\alpha_{i}^{(k)}$ stands for forward probability of the sample allele at the site $k$ originated from reference state $i$. The recursion formula is introduced by Equation [](#alpha_formula) where the transition probability composites the component of prolonging on the same reference haplotype and the probability of swiching from the other states. 

Noticeably, $\bar{\rho}_k$ represents the likelihood of recombination event occuring between the site $k-1$ and $k$ (more detail in the box [](#explain-rho)), and $N$ is the number of states. Beside that, the posterior emission ($O$) of the next site $k+1$ is estimated by evaluating the corresponding allele ($a_{ki}$) in the reference panel with allele likelihood mentioned in Equation [](#allele-likelihood).

Notably, alpha recursion is primed with only included emission probability, and emission is 1 when occuring at flat sites.    

(explain-rho)=
:::{tip} Explain recombination probability ($\rho_k$)
The recombination probability $\rho_i$ derived from the probability mass function (PMF) of [Poisson distribution](https://en.wikipedia.org/wiki/Poisson_distribution), Equation [](#posson-pmf), which predicts the number of events $x$ happens in an interval time when there is $\lambda$ events occurs in average.

```{math}
:label: posson-pmf
P(X = x) = \frac{\lambda^{x}e^{-\lambda}}{x!}
```

Extendedly, in a population of $N_e$ individuals ($N_e$ is effective size, set by `--ne`, defaults $100,000$), there is $4N_e \Delta d$ recombination events happens within the range lengthening $\Delta d_k$ between the considered site $k$ and the next one $k+1$ ($\Delta d$ in Morgan unit). Notably, a loci recombinated from two corresponding locus of the parent ($2 \times 2=4$ recombination products). The likelihood number of recombination events for each haplotype gained by normalizing with the total number of haplotypes $M$.

By substituting the likelihood to $\lambda$ and 0 to $x$, which expects recombination does not occur in the considered range to Poisson PMF complement, the probability of the chance recombination occur at least once in between the two continuous sites on a haplotype is described by $\rho_k$ clamped in $[0,1]$. 

Similarly, $\bar{\rho}_k$ represents for recombination probability in the range of the previous site $k-1$ to the current site $i$. 
:::

##### Posterior beta algorithm

#### Backward algorithm

```{figure} ./static/intro_fb.png
:label: intro_fb

Introduction of the imputation model.
```

Entire polymorphic sites excepting flat sites conjugating with homogenous genotype and position-duplicate sites (named valid sites) participate in the the imputation model ([](#intro_fb)) where valid sites are discreted into consecutive segments. In each of which, three heterogeneous sites are contained. In the backward algorithm, the order of processing is from the last to the first site. 

Within a segment, there are eight hypothetical peaks which represent for eight possible strings of alleles at the three heterogeneous sites ($2^{3}=8$). Noticeably, hypothetical peaks are numbered after applying nested sorting (1s first, 0s after) for convenience to identify two complement peak which position symmetrically.

Along the segment, the likelihood of each pseudo chunks comprising possible alleles of hypothetical peaks and homogeneous sites (genotypes of flat sites are not regarded) is derrived utilizing the set of state haplotypes according to Equation [](#bw-algorithm).     

```{math}
:label: bw-algorithm
B_{ij}^{(k-1)} = \frac{1}{\sum{B^{(k)}}} \underbrace{\left[ B_{ij}^{(k)}(1-\rho_i) + \frac{b_{j}}{N}\rho_i \right]}_{\text{Transition probability}} E_{ij}
```

Particularly, the backward probability $B_{ij}^{(k)}$ represents the likelihood that the allele at the site $k$ of the $j$-th pseudo chunk comes from the $i$-th state, with $1 \le j \le 8$ and $1\le i \le N$ ($N$ is the number of states). Hence $\rho_k$ accounts for the chance that recombination events happens at the range from current site $k$ to $k+1$, the transition probability component includes two addends: the likelihood of extending on the current state obtaining the recursion element, and of the switch from any other state. Note, $b_j = \sum_{i=1}^{N}{B_{ij}}$ represents the likelihood of current pseudo chunk $j$. The backward probability is the product of transition and emission probability ($E_{ij}$) and normalised by the total sum of backward probability ($\sum{B^{(k)}}$). 

Especially, emission probability ($E_{ij}$) in Equation [](#bw-algorithm) is the dedicator when comparing allele between pseudo chunk $j$ and state $i$ at a certain valid site $k$. The estimation of $E_{ij}$ depending on the type of valid site is shown in the following table.  

|  Valid site type |   Emission ($E_{ij}$)  |
| :----------- | :------------------  |
| Heterogeneous | Compare corresponding alleles between the state $i$ and the hypothetical peak $j$: <br> - Match: $E_{ij}=1-\delta_{\text{p}}$; <br> - Mismatch:  $E_{ij}=\delta_{\text{p}}$  |
| Homologous   | Compare state allele with the allele of sample genotype: <br> - Match: $E_{ij}=1$; <br> - Mismatch: $E_{ij}=\delta_{\text{p}}/(1-\delta_{\text{p}})$    |
| Heterogenous flat |  $E_{ij}=1$         |

Noticeably, $\delta_{\text{p}}$ is the phasing error rate, defined by `--err-phase` with defaults `0.001`. At the beginning of computing backward probability, only emission probability is accounted. Additionally, the total backward probability of pseudo chunks across states ($r_i = \sum_{j=1}^{8}{B_{ij}}$) when finishing a segment is utilized to prime the recursion for the next segment.       

#### Forward algorithm

```{math}
:label: fw-algorithm
F_{ij}^{(k+1)} = \frac{1}{\sum{F^{(k)}}}\left[ F_{ij}^{(k)}(1-\bar{\rho}_k) + \frac{f_{j}}{N}\bar{\rho}_k \right] E_{ij}
```

In constrast, forward probability ($F_{ij}^{(k)}$) for the likelihood allele of pseudo chunk $j$ at the site $k$ originating from the state $i$ is calculated in ascending order of valid sites, following Equation [](#fw-algorithm). The method is the same as backward probability excepting $\bar{\rho}_k$ measures the recombination probability between site $k$ and $k-1$, and $f_j = \sum_{i=1}^{N}{F_{ij}}$.   

```{math}
:label: trans-hap
H_{pq}^{(t)} = \frac{1}{\sum{F^{(e)}}} \sum_{i=1}^{N}{ \left[ F^{(e)}_{ip} (1-\rho_{e}) + \frac{f_{p}}{N}\rho_{e} \right] B^{(e+1)}_{iq} } 
```

By performing forward probability, the segment-transiting probability ($H_{pq}^{(t)}$) collected at the last valid site $e$ of segment $t$ ($ 1 \le t \le (S-1)$, $S$ is the number of segments) describes the transition likelihood of pseudo chunk $p$ to $q$ ($1 \le \{p,q\} \le 8$) from the segment $t$ to the segment $t+1$. Which is defined as Equation [](#trans-hap). 

```{math}
:label: dip-sample
D_o = \frac{H_{ro}H_{\bar{r}\bar{o}}}{(\sum{H})^2}
```

Additionally, the likelihood of the pseudo chunk $o$ ($D_o$) in the next segment is also computed as Equation [](#dip-sample), which measures the possibility the current pseudo chunk $r$ switch to chunk $o$ at the joint to next next segment, ($1 \le \{o,r\} \le 8$). Noticeably, $\bar{r}$ and $\bar{o}$ are complements of chunk $r$ and $o$. Before the fist segment, $D_o$ is computed by the likelihood of chunk $o$ ($s_o$) at the end of fist segment from the backward performance.  

```{math}
:label: impute-flat-het
\begin{cases}
\begin{aligned}

T_{uv} &= \sum_{i=1}^{N} { \left( \frac{B_{iv}}{b_{v}} + \frac{F_{iv}}{f_{v}} \right)\left( \frac{1+(-1)^{s_i+u}}{2} \right) } \\
I_v &= \frac{T_{1v}}{T_{0v}+T_{1v}}  

\end{aligned}
\end{cases}
```

While following along the right track of valid sites, the alternative-allele likelihood ($I_v$) of pseudo chunk $v$ ($1 \le v \le 8$) is estimated according to Equation [](#impute-flat-het) whenever a heterogeneous flat site is hit. The sum of allele probability ($T_{uv}$) accounts for the probability contribution across states of the pseudo chunk $v$ classified by their alleles ($s_i$) at that heterogeneous flat site, $\{u,s_i\} \in \{0,1\}$. The $I_v$ is estimated by the ratio of alternative-allele probability over total allele probabilities.    

#### Re-estimate alleles

The recalibration of sample alleles at sites is processed according to their category. With heterogeneous sites, the new genotype are depended on the most likelihood of the next pseudo chunk ($\max\{D_o\}$) recorded when jumping to the next segment. While the genotypes of homogeneous sites are retained, heterogeneous flat sites are applied Equation [](#het-flat-genotype-prob) to estimate the new genotype.    

```{math}
:label: het-flat-genotype-prob
\begin{cases}
\begin{aligned}

e(u,i) &= \frac{1+(1-2\delta)(-1)^{u+i}}{2} \\ 
p_{u\bar{u}} &= \prod_{k \in \{v,\bar{v}\}} {\left[ (1-I_k)e(u,0) + I_k e(u,1) \right]}

\end{aligned}
\end{cases}
```

The probability of heterogenous genotype $u\bar{u}$ ($p_{u\bar{u}}$) is calculated the product of allele probability on the pair of complement haplotype $v,\bar{v}$ ($1 \le v \le 8$) at the heterogeneous flat sites. In which, function $e(u,i)$ expresses emission probability when collating allele $u$ and $i$, $\{u,i\} \in \{0,1\}$. Subsequently, the current genotype is updated by the more likelihood genotype.

At the end, heterogeneous genotypes of monomorphic sites, where genotypes is dominated by one allele type and none of states carrying rare allele, is suffled while homogenous genotypes are retained. 

A comprehesive prototype from forward-backward algorithms to allele recalibration is coded in [imputate.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/imputate.py).

## Summary
