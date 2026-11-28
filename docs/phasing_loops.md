---
numbering:
    math: true
    figure: true
---

# Phasing loops

![](./static/phase_loop_overview.png)


The phasing loops constitutes three consecutive stages: (1) initial stage priming the loops with early parameters; (2) burn-in stage running many iterations to converge the result and reduce errors; (3) main stage recording the output when the loops are quite stable. By default, the numbers of iterations in each stage are 1, 5, 15 correspondingly. In which, the iteration counts of burn-in and main stages can be set by parameters `--burnin`, and `--main`.       
