import numpy as np

# commands/glimpse2/GLIMPSE/phase/src/io/genotype_bam_caller.cpp:422
class Nu2genotype:
    def __init__(self, base_stack, q_scores):
        self.base_stack = base_stack
        self.q_scores = q_scores
        self.allele_num = 4
        self.brc = np.zeros((self.allele_num, self.allele_num))        # contingency table

        self.log10_one_minus_err = lambda x: np.log10(1-10**(-0.1*x)) if x != 0 else 0.99999
        self.log10_err_div_three = lambda x: np.log10(10**(-0.1*x)/3)
        self.log10_one_div_two_minus_err_div_three = lambda x: np.log10(1/2 - 10**(-0.1*x)/3)

    def read_base_stack(self):
        
        for base, qual in zip(self.base_stack, self.q_scores):
            n_identical_reads = self.base_stack.count(base)

            self.brc[base,base] += self.log10_one_minus_err(qual)*n_identical_reads # HOM_BB
            
            for k in range(self.allele_num):
                if k == base:
                    continue
                self.brc[base,k] += self.log10_one_div_two_minus_err_div_three(qual)*n_identical_reads # HET B
                self.brc[k,base] = self.brc[base,k]
            
            for ii in range(self.allele_num):
                if ii == base:
                    continue
                for m in range(ii, self.allele_num):
                    if m == base:
                        continue
                    self.brc[ii, m] += self.log10_err_div_three(qual)*n_identical_reads
                    self.brc[m,ii] = self.brc[ii, m]

    def genotype_likelihood(self, ref_allele, alt_allele):
        ref_homo = self.brc[ref_allele, ref_allele]
        het = self.brc[ref_allele, alt_allele]
        alt_homo = self.brc[alt_allele, alt_allele]

        return {"ref_homo": ref_homo, "het": het, "alt_homo": alt_homo}

    


if __name__ == "__main__":
    base_stack = [2,1,2,0,3]     # 0: A, 1: C, 2: G, 3: T
    q_scores = [20,10,30,10,20]  # corresponding Phred scores

    base_handler = Nu2genotype(base_stack, q_scores)
    base_handler.read_base_stack()
    print("Contingency table: \n", base_handler.brc)

    ## Estimate genotype likelihood (GL)
    ref_allele = 2
    alt_allele = 1
    res = base_handler.genotype_likelihood(ref_allele, alt_allele)
    
    print("GL of G/G: ", res["ref_homo"])
    print("GL of G/C: ", res["het"])
    print("GL of C/C: ", res["alt_homo"])

