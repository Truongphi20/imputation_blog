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

All polymorphic sites, excluding flat sites paired with homozygous genotypes as well as duplicate-position sites (referred to as valid sites), enter the imputation model ([](#intro_fb)), which partitions valid sites into consecutive segments. Each segment contains three heterozygous sites. In the backward algorithm, processing runs in reverse order from the last site to the first.

Within a segment, there are eight hypothetical peaks representing the eight possible allele configurations across the three heterozygous sites ($2^3 = 8$). Notably, hypothetical peaks are indexed using a nested ordering (1s before 0s) to make it easy to identify complementary pairs that sit symmetrically.

Across a segment, the likelihood of each pseudo-chunk, formed by combining allele assignments from the hypothetical peaks and homozygous sites (ignoring flat-site genotypes), is computed using the selected reference haplotype states according to Equation [](#bw-algorithm).

```{math}
:label: bw-algorithm_
B_{ij}^{(k-1)} = \frac{1}{\sum\limits_{j}{b^{(k)}_j}} \underbrace{\left[ B_{ij}^{(k)}(1-\rho_i) + \frac{b^{(k)}_{j}}{N}\rho_i \right]}_{\text{Transition probability}} E_{ij}
```

Specifically, the backward probability $B_{ij}^{(k)}$ represents the likelihood that the allele at site $k$ in pseudo-chunk $j$ originates from state $i$, with $1 \le j \le 8$ and $1 \le i \le N$ ($N$ is the number of states). Since $\rho_k$ represents the probability that recombination occurs over the interval from site $k-1$ to site $k$, the transition term combines two parts: staying on the current state (the recursive term) and switching from another state. Here, $b^{(k)}_j = \sum_{i=1}^{N} B_{ij}^{(k)}$ is the probability associated with pseudo-chunk $j$. The backward probability equals the product of the transition probability and the emission probability ($E_{ij}$), normalized by the total backward sum ($\sum\limits_{j}{b^{(k)}_j}$).

In particular, the emission probability ($E_{ij}$) in Equation [](#bw-algorithm) scores the allele match between pseudo-chunk $j$ and state $i$ at valid site $k$. How $E_{ij}$ is set for each valid site type is summarized in the table below.

|  Valid site type |   Emission ($E_{ij}$)  |
| :----------- | :------------------  |
| Heterozygous | Compare the allele of state $i$ with that of hypothetical peak $j$: <br> - Match: $E_{ij}=1-\delta_{\text{p}}$; <br> - Mismatch:  $E_{ij}=\delta_{\text{p}}$  |
| Homozygous   | Compare the state allele with the sample genotype allele: <br> - Match: $E_{ij}=1$; <br> - Mismatch: $E_{ij}=\delta_{\text{p}}/(1-\delta_{\text{p}})$    |
| Heterozygous flat |  $E_{ij}=1$         |

Notably, $\delta_{\text{p}}$ is the phasing error rate, set by `--err-phase` (default: `0.001`). At the start of the backward recursion, the probabilities are initialized using only the emission term. Additionally, when finishing a segment, the marginal backward probability summed over pseudo-chunks ($r_i = \sum_{j=1}^{8} B_{ij}$) is used to initialize the recursion for the next segment.

## Forward algorithm

```{math}
:label: fw-algorithm
F_{ij}^{(k+1)} = \frac{1}{\sum\limits_{j}{f^{(k)}_j}}\left[ F_{ij}^{(k)}(1-\bar{\rho}_k) + \frac{f^{(k)}_{j}}{N}\bar{\rho}_k \right] E_{ij}
```

In contrast, the forward probability ($F_{ij}^{(k)}$) that the allele at site $k$ in pseudo-chunk $j$ originates from state $i$ is computed in ascending order of valid sites according to Equation [](#fw-algorithm). This procedure is similar to the backward recursion, except that $\bar{\rho}_k$ is the recombination probability between sites $k$ and $k+1$, and $f_j^{(k)} = \sum_{i=1}^{N} F_{ij}^{(k)}$.

```{math}
:label: trans-hap
H_{pq}^{(t)} = \frac{1}{\sum{F^{(e)}}} \sum_{i=1}^{N}{ \left[ F^{(e)}_{ip} (1-\rho_{e}) + \frac{f_{p}}{N}\rho_{e} \right] B^{(e+1)}_{iq} } 
```

From the forward pass, the segment-transition probability ($H_{pq}^{(t)}$) evaluated at the last valid site $e$ of segment $t$ ($1 \le t \le S - 1$, where $S$ is the total number of segments) gives the transition probability from pseudo-chunk $p$ in segment $t$ to pseudo-chunk $q$ in segment $t+1$ ($1 \le p, q \le 8$), as defined in Equation [](#trans-hap).

```{math}
:label: dip-sample
D_o = \frac{H_{ro}H_{\bar{r}\bar{o}}}{(\sum{H})^2}
```

In addition, the probability $D_o$ of pseudo-chunk $o$ in the next segment is given by Equation [](#dip-sample), which measures the probability that the current pseudo-chunk $r$ transitions to pseudo-chunk $o$ across the boundary into the next segment (for $1 \le o, r \le 8$). Here, $\bar{r}$ and $\bar{o}$ denote the complementary pseudo-chunks to $r$ and $o$. Before the first segment, $D_o$ is initialized from the probability of chunk $o$ at the end of the first segment ($b^{(0)}_o$) from the backward pass.

```{math}
:label: impute-flat-het
\begin{cases}
\begin{aligned}

T_{uv} &= \sum_{i=1}^{N} { \left( \frac{B_{iv}}{b_{v}} + \frac{F_{iv}}{f_{v}} \right)\left( \frac{1+(-1)^{s_i+u}}{2} \right) } \\
I_v &= \frac{T_{1v}}{T_{0v}+T_{1v}}  

\end{aligned}
\end{cases}
```

While scanning along the sequence of valid sites, the alternative-allele probability ($I_v$) for pseudo-chunk $v$ ($1 \le v \le 8$) is computed according to Equation [](#impute-flat-het) whenever a heterozygous flat site is encountered. The accumulated allele score $T_{uv}$ sums the state contributions within pseudo-chunk $v$ for states where the state allele $s_i$ matches allele $u$ at that heterozygous flat site ($u, s_i \in \{0, 1\}$). $I_v$ is then given by the ratio of the alternative-allele term to the sum of both allele terms.

## Allele recalibration

Allele recalibration at each site proceeds according to site category. At heterozygous sites, new genotypes are assigned via weighted sampling, which draws the next pseudo-chunk using the $D_o$ values recorded across the segment boundary as weights. A minimal example of weighted sampling is shown in [randomness.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/randomness.py).

While genotypes at homozygous sites are retained, heterozygous flat sites use Equation [](#het-flat-genotype-prob) to estimate the updated genotype probabilities.

```{math}
:label: het-flat-genotype-prob
\begin{cases}
\begin{aligned}

e(u,i) &= \frac{1+(1-2\delta_{\text{p}})(-1)^{u+i}}{2} \\ 
p_{u\bar{u}} &= \prod_{k \in \{v,\bar{v}\}} {\left[ (1-I_k)e(u,0) + I_k e(u,1) \right]}

\end{aligned}
\end{cases}
```

The probability of the heterozygous genotype $u\bar{u}$ ($p_{u\bar{u}}$) is computed as the product of expected allele probabilities across the complementary pseudo-chunk pair $(v, \bar{v})$ ($1 \le v \le 8$) at heterozygous flat sites. Here, the emission function $e(u, i)$ gives the probability of matching allele $u$ to state allele $i$ (with $u, i \in \{0, 1\}$). The current genotype (`0|1` or `1|0`) is then drawn via weighted sampling using $p_{0\vert{}1}$ and $p_{1\vert{}0}$.

Finally, heterozygous genotypes at monomorphic sites, where the site is dominated by a single allele and no selected state carries the rare allele, are shuffled, whereas homozygous genotypes are retained.

A complete prototype covering the forward–backward passes through allele recalibration is provided in [imputate.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/imputate.py).