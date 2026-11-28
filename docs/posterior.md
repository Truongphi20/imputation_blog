---
numbering:
    math: true
    figure: true
---

# Posterior 

## Emission

```{math}
:label: allele-likelihood
\begin{cases}
\begin{aligned}

p(x) &= 10^{-0.1x} \\
l_i  &= \frac{0.5 \cdot p(L_{i/\bar{i}}) + p(L_{i/i})}{p(L_{0/0})+p(L_{0/1})+p(L_{1/1})} \\
\mathcal{E}(a)  &= (l_0-l_1)(2\delta_{\text{m}}a - a -\delta_{\text{m}}) + l_0 

\end{aligned}
\end{cases}
```

From [](#genotype-likelihood) section, allele emission - $\mathcal{E}(a)$ of a certain site, are prepared as Equation [](#allele-likelihood) for the next posterior algorithms. In which, allele likelihood ($l_i$) ($i=0$, reference allele; or $i=1$, alternative allele) introduces allele frequency from its likelihood homogeneous and heterogeneous haplotypes, genotype likelihood is treated by unPred scaler $p(x)$. From that, $\mathcal{E}(a)$ estimates the probability of observing allele $a$ ($a \in \{0,1\}$) from that base stack in the bam data. Noticeably, $\delta_{\text{m}}$ (default $10^{-12}$, clamped in $[10^{-12}, 10^{-3}]$) is imputation error rate whether the observe allele $a$ mismatches with the expected alleles. 

Especially, at flat sites (see the box [](#classifying-variants)), allele likelihood $l_i$ is contributed equally between alleles ($l_0=l_1=0.5$), and capped by a minimum threshold (defined by `--min-gl`, defaults to $10^{-10}$).

```{math}
:label: update-allele-likelihood
l_i = \frac{p(L_{i/t})}{p(L_{0/t}) + p(L_{1/t})}
```

Moreover, in next iterations of the phasing loops, allele likelihood $l_i$ is updated according to allele $t$ ($t \in \{0,1\}$) of the complement strand at the site exclusively accounting for homogeneous $i$ and heterogenous genotypes (Equation [](#update-allele-likelihood)).

(classifying-variants)=
:::{caution} Classifying variants
After [selecting states](#state-selection), polymorphic sites, including rare variants where any states carry rare alleles or common variants, are considered for the imputation algorithm. In which, they are classified according to the corresponding current likelihood genotype of the sample: heterogeneous sites where the sample genotype is heterogeneous (`1/0`); homogeneous sites pairs with homogeneous genotype (`1/1`, `0/0`); and flat sites where the genotype is indecisive as equal likelihood.

Reminding, rare and common variants are assigned according to MAF values performed when [preparing reference panel](#reading-inputs). 
:::

## Alpha algorithm

```{math}
:label: alpha_formula
\begin{cases}
\begin{aligned}

\rho_k &= 1 - \exp \left( \frac{-4N_e \Delta d_k}{M} \right) \\
\alpha_{i}^{(k+1)} &= \underbrace{\left[ \frac{\alpha_{i}^{(k)}}{\sum\limits_{i}^{N}{\alpha_{i}^{(k)}}}(1-\bar{\rho}_{k}) + \frac{1}{N}\bar{\rho}_{k} \right]}_{\text{Transition probability}}\mathcal{E}_{(k+1)}(a_{(k+1)i})

\end{aligned}
\end{cases}
```

Prosterior process starts with estimating $\alpha_{i}^{(k)}$ stands for forward probability of the sample allele at the site $k$ inheritedly prolonged from reference state $i$. The recursion formula is introduced by Equation [](#alpha_formula) performed across polymorphic sites, the transition probability composites the component of prolonging on the same reference haplotype and the probability of swiching from the other states. 

Noticeably, $\bar{\rho}_k$ represents the likelihood of recombination event occuring between the site $k-1$ and $k$ (more detail in the box [](#explain-rho)), and $N$ is the number of states. Beside that, the posterior emission ($\mathcal{E}$) of the next site $k+1$ is estimated by evaluating the corresponding allele ($a_{(k+1)i}$) at the next site $k+1$ on the state $i$ in the reference panel with allele likelihood mentioned in Equation [](#allele-likelihood).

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

## Beta algorithm

```{math}
:label: beta-formula
\beta^{(k-1)}_i = \left[ \frac{\beta^{(k)}_i}{\sum\limits_{i}^{N}{\beta^{(k)}_i}}(1-\rho_k) + \frac{1}{N} \rho_k \right] \mathcal{E}_{(k-1)}(a_{(k-1)i})
```

Subsequently, beta algorithm is performed in the reverse order of polymorphic sites. Likewise alpha algorithm, beta algorithm estimates prolonging probability of inheritting a next allele from state reference haplotypes (recombination events may happen) in reverse direction. Particularly, $\beta^{(k)}_i$ measures the change chance that allele at polymorphic site $k$ originated from state $i$. The transition probability is operated by ahead recombination probability $\rho_k$, and emission is evaluated based on the next backward allele ($a_{(k-1)i}$).

Similar to alpha algorithm, standalone emission is utilized to primed beta probability and set equal to 1 at flat sites. 

```{math}
:label: hidden-probability
\begin{cases}
\begin{aligned}

\mathbb{S}(s,u) &= \frac{1+(-1)^{s+u}}{2} \\
H_u &= \frac{1}{\mathcal{E}(u)} \sum_{i}^{N}{\mathbb{S}(s_i,u) \alpha_i \beta_i}

\end{aligned}
\end{cases}
```

Next, hidden probability $H_u$ integrates alpha and beta probability across states to estimate the overall likelihood of allele $u$ obtained on the sample haplotype at a certain polymorphic site. Described in Equation [](#hidden-probability), where selector function $\mathbb{S}$ helps to sort out states whose allele $s_i$ matching with considering allele $u$, $\{u,s\} \in \{ 0,1\}$.

```{math}
:label: observed-posterior-probability
\begin{cases}
\begin{aligned}

e(u,i) &= \frac{1+(1-2\delta_{\text{m}})(-1)^{u+i}}{2} \\ 
O_u    &=  \left[ H_0 e(u,0) + H_1 e(u,1) \right] l_u \\
P_u    &= \frac{O_u}{O_0 + O_1}

\end{aligned}
\end{cases}
```

Finally, observe likelihood $O_u$ provides the general apperance probability of allele $u$ at a polymorphic site, accounting for the prolonging hidden probability and the occuring likelihood from bam reads. The normalise of $O_u$ is represented by $P_u$, both shown in Equation [](#observed-posterior-probability). Noticeably, $\delta_{\text{m}}$ is the imputation error rate that observe and expected alleles mismatch, set by `--err-imp` (default: $10^{-12}$ clamped in $[10^{-12}, 10^{-3}]$).  

```{math}
:label: monomorphic_observe_prob
O_u = 
    \begin{cases}
        \delta_{\text{m}}l_u   & (a_m \neq u) \\
        (1-\delta_{\text{m}})l_u & (a_m = u)
    \end{cases}
```

At monomorphic sites, observe likelihood is determined according the major allele ($a_m \in \{0,1\}$), which holds the greatest allele proportion of that site, shown in Equation [](#monomorphic_observe_prob).

## Sampling haplotype

```{math}
:label: sampling-allele
\begin{cases}
\begin{aligned}

X &\sim \mathcal{U}(0, 1) \\
h &= 
    \begin{cases}
        0 & (X > P_0) \\
        1 & (X \le P_0)
    \end{cases}

\end{aligned}
\end{cases}
```

Ultimately, allele ($h$) on a sample haplotype at a certain site is determined following Equation [](#sampling-allele). In which, an allele dosage $X$ is sampled from uniform distribution ($\mathcal{U}$) in range $[0,1]$. The allele is assigned reference (`0`) if the random dosage exceed the normalised observe likelihood for reference allele $P_0$. Otherwise, alternative allele (`1`) is labelled.

A completed code prototype of posterior process can be found in [posteriors.py](https://github.com/Truongphi20/imputation_blog/blob/main/algorithms/posteriors.py). 