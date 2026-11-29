---
numbering:
    math: true
    figure: true
---

(rephasing-haplotypes-content)=
# Rephasing haplotypes

## Backward algorithm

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

## Forward algorithm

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

## Allele recalibration

The recalibration of sample alleles at sites is processed according to their category. With heterogeneous sites, the new genotype are assigned by using weighted sampling which randomly selects the next pseudo chunk depending on the $D_o$ values as weights recorded when jumping to the next segment. A small illustration for weighted sampling can be seen in [randomness.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/randomness.py).  

While the genotypes of homogeneous sites are retained, heterogeneous flat sites are applied Equation [](#het-flat-genotype-prob) to estimate the new genotype.    

```{math}
:label: het-flat-genotype-prob
\begin{cases}
\begin{aligned}

e(u,i) &= \frac{1+(1-2\delta_{\text{p}})(-1)^{u+i}}{2} \\ 
p_{u\bar{u}} &= \prod_{k \in \{v,\bar{v}\}} {\left[ (1-I_k)e(u,0) + I_k e(u,1) \right]}

\end{aligned}
\end{cases}
```

The probability of heterogenous genotype $u\bar{u}$ ($p_{u\bar{u}}$) is calculated the product of allele probability on the pair of complement haplotype $v,\bar{v}$ ($1 \le v \le 8$) at the heterogeneous flat sites. In which, function $e(u,i)$ expresses emission probability when collating allele $u$ and $i$, $\{u,i\} \in \{0,1\}$. Subsequently, the current genotype is updated by the more likelihood genotype.

At the end, heterogeneous genotypes of monomorphic sites, where genotypes is dominated by one allele type and none of states carrying rare allele, is suffled while homogenous genotypes are retained. 

A comprehesive prototype from forward-backward algorithms to allele recalibration is coded in [imputate.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/imputate.py).