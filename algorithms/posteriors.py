import numpy as np
from nu2genotype import Nu2genotype
import random

np.random.seed(42)
random.seed(42)

# Assume:
# - Each site has unique position 
class Posteriors:
    def __init__(self):
        self.ed_imp = 1e-12
        self.ee_imp = 1 - self.ed_imp
        self.n_tot_sites = 10
        self.base_stacks = [
            [2,3,1,2,0],
            [0,0,1,2],
            [1,1,1,2,3],
            [2,1,1,3,2],
            [0,3,3,2,3],
            [1,2,0,0],
            [3,2,1,2,2],
            [0,2,1],
            [2,1,1,2,0],
            [0,1,1,0,2,2]
        ]
        self.q_stacks = [
            [10,20,30,12,20],
            [20,10,30,10],
            [30,10,20,20,30],
            [10,20,30,30,10],
            [30,20,10,10,20],
            [10,10,20,20],
            [25,10,30,30,10],
            [15,10,20],
            [30,10,10,20,30],
            [20,10,20,20,20]
        ]
        self.monomorphic_sites = [6,7]
        self.polymorphic_sites = [0,1,2,3,4,5,8,9]
        self.ref_genotypes = [[1,2],[0,1],[3,1],[1,0],[2,1],[0,1],[2,1],[0,1],[1,1],[3,3]]
        self.n_states = 9
        self.cm_pos = [1.55, 2.03, 2.33, 3.02, 3.56, 4.22, 4.33, 5.02, 5.22, 5.66]
        self.Hvar = np.random.randint(0, 2, size=(self.n_tot_sites, self.n_states))

        self._GL = np.array([])
        self._HL = np.array([])
        self.unphred = lambda x: 10**(-0.1*x)
        self.min_gl = 10**(-10)
        self.Emissions = np.zeros((self.n_tot_sites, 2))
        self.ed_phs = 0.0001
        self.ee_phs = 1 - self.ed_phs
        self.AlphaSum = np.zeros(len(self.polymorphic_sites))
        self.Alpha = np.zeros((self.n_tot_sites, self.n_states))
        self.n_eff_haps = 100
        self.n_ref_haps = 20
        self.t = np.zeros(len(self.polymorphic_sites)-1)
        self.nt = np.zeros(len(self.polymorphic_sites)-1)
        self.updateTransitions()
        self.Beta = np.zeros(self.n_states)
        self.HP = np.zeros((self.n_tot_sites, 2))
        self._major_alleles = None
    
    @property
    def major_alleles(self):
        if not self._major_alleles:
            self._major_alleles = []
            for v in self.Hvar:
                values, counts = np.unique(v, return_counts=True)
                common = values[counts.argmax()]
                self._major_alleles.append(common)
        return self._major_alleles
    
    @property 
    def GL(self):
        if self._GL.size == 0:
            self._GL = []
            for base_stack, q_stack, ref_genotype in zip(self.base_stacks, self.q_stacks, self.ref_genotypes):
                gt = Nu2genotype(base_stack, q_stack)
                gt.read_base_stack()
                gt_dict = gt.genotype_likelihood(*ref_genotype)
                self._GL.append([gt_dict["ref_homo"], gt_dict["het"], gt_dict["alt_homo"]])
            
            self._GL = np.array(self._GL)
        
        return self._GL
    
    @property
    def flat(self):
        flat = np.zeros(self.n_tot_sites)
        for i, g in enumerate(self.GL):
            if all(x == g[0] for x in g):
                flat[i] = True
        
        return flat


    # commands/glimpse2/GLIMPSE/phase/src/objects/genotype.cpp:56
    @property
    def HL(self):
        if self._HL.size == 0:
            self._HL = np.zeros((self.n_tot_sites, 2))
            tmp = [0,0,0]
            for l in range(self.n_tot_sites):
                if not self.flat[l]:
                    tmp[0] = self.unphred(self.GL[l,0])
                    tmp[1] = self.unphred(self.GL[l,1])
                    tmp[2] = self.unphred(self.GL[l,2])

                    suma = tmp[0] + tmp[1] + tmp[2]
                    tmp[0] /= suma
                    tmp[1] /= suma
                    tmp[2] /= suma

                    self._HL[l,0] = 0.5 * tmp[1] + tmp[0]
                    self._HL[l,1] = 0.5 * tmp[1] + tmp[2]

                else:
                    self._HL[l,0] = 0.5
                    self._HL[l,1] = 0.5
                
                if self._HL[l,0] < self.min_gl:
                    self._HL[l,0] = self.min_gl 
                    self._HL[l,1] = 1-self.min_gl
                
                if self._HL[l,1] < self.min_gl:
                    self._HL[l,0] = 1-self.min_gl 
                    self._HL[l,1] = self.min_gl
        
        return self._HL

    # commands/glimpse2/GLIMPSE/phase/src/containers/conditioning_set.cpp:184
    def updateTransitions(self):
        nrho = (-0.04 * self.n_eff_haps) // self.n_ref_haps
        for l in range(1,len(self.polymorphic_sites)):
            self.t[l-1] = max(1e-7, 
                            min(
                                1 - np.exp(nrho*(self.cm_pos[self.polymorphic_sites[l]]-self.cm_pos[self.polymorphic_sites[l-1]])), 
                                1-1e-7
                            ))
            self.nt[l-1] = 1-self.t[l-1]



    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:174
    def backward(self):
        betaSum = 0
        betaSumNext = 0
        prob_hid = [0,0]
        prob_obs = [0,0]

        for l in range(len(self.polymorphic_sites)-1, -1, -1):
            betaSum = 0
            prob_hid[0] = 0
            prob_hid[1] = 0

            if self.flat[self.polymorphic_sites[l]]:
                if l == len(self.polymorphic_sites)-1:
                    fact1 = 1/self.n_states
                    
                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        prob_hid[ah] += self.Alpha[l,s]
                        self.Beta[s] = fact1
                    betaSum = 1

                else:
                    fact1 = self.t[l]/self.n_states
                    fact2 = self.nt[l] / betaSumNext

                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        self.Beta[s] = self.Beta[s]*fact2 + fact1
                        prob_hid[ah] += self.Alpha[l,s] * self.Beta[s]
                    
                    betaSum = self.Beta.sum()
                
                prob_obs[0] = prob_hid[0]*self.ee_imp + prob_hid[1]*self.ed_imp
                prob_obs[1] = prob_hid[0]*self.ed_imp + prob_hid[1]*self.ee_imp
            
            else:
                emiss = [self.Emissions[self.polymorphic_sites[l],0], self.Emissions[self.polymorphic_sites[l],1]]
                if l == len(self.polymorphic_sites)-1:
                    fact1 = 1/self.n_states

                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        prob_hid[ah] += self.Alpha[l,s]
                        self.Beta[s] = emiss[ah] * fact1
                        betaSum += self.Beta[s]
                
                else:
                    fact1 = self.t[l] / self.n_states
                    fact2 = self.nt[l] / betaSumNext

                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        self.Beta[s] = self.Beta[s] * fact2 + fact1
                        prob_hid[ah] += self.Alpha[l,s] * self.Beta[s]
                        self.Beta[s] *= emiss[ah]
                        betaSum += self.Beta[s]
                
                prob_hid[0] /= emiss[0]
                prob_hid[1] /= emiss[1]
                prob_obs[0] = (prob_hid[0]*self.ee_imp + prob_hid[1]*self.ed_imp) * self.HL[self.polymorphic_sites[l],0]
                prob_obs[1] = (prob_hid[0]*self.ed_imp + prob_hid[1]*self.ee_imp) * self.HL[self.polymorphic_sites[l],1]
            
            self.HP[self.polymorphic_sites[l],0] = prob_obs[0] / (prob_obs[0] + prob_obs[1])
            self.HP[self.polymorphic_sites[l],1] = prob_obs[1] / (prob_obs[0] + prob_obs[1])
            betaSumNext = betaSum
        
        for l in range(len(self.monomorphic_sites)):
            prob_obs[self.major_alleles[self.monomorphic_sites[l]]] = self.ee_imp
            prob_obs[1-self.major_alleles[self.monomorphic_sites[l]]] = self.ed_imp

            if not self.flat[self.monomorphic_sites[l]]:
                prob_obs[0] *= self.HL[self.monomorphic_sites[l],0]
                prob_obs[1] *= self.HL[self.monomorphic_sites[l],1]
            
            self.HP[self.monomorphic_sites[l],0] = prob_obs[0] / (prob_obs[0] + prob_obs[1])
            self.HP[self.monomorphic_sites[l],1] = prob_obs[1] / (prob_obs[0] + prob_obs[1])

    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:80
    def forward(self):
        for l in range(len(self.polymorphic_sites)):
            self.AlphaSum[l] = 0
            if self.flat[self.polymorphic_sites[l]]:
                if l == 0:
                    self.Alpha[0,:] = 1/self.n_states
                    self.AlphaSum[l] = 1
                else:
                    fact1 = self.t[l-1] / self.n_states
                    fact2 = self.nt[l-1] / self.AlphaSum[l-1]

                    for s in range(self.n_states):
                        self.Alpha[l, s] = self.Alpha[l-1,s] * fact2 + fact1 
            else:
                emiss = [self.Emissions[self.polymorphic_sites[l],0], self.Emissions[self.polymorphic_sites[l],1]]
                if l == 0:
                    fact1 = 1/self.n_states
                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        self.Alpha[l, s] = emiss[ah] * fact1
                
                else:
                    fact1 = self.t[l-1] / self.n_states
                    fact2 = self.nt[l-1] / self.AlphaSum[l-1]
                    for s in range(self.n_states):
                        ah = self.Hvar[l,s]
                        self.Alpha[l, s] = (self.Alpha[l-1, s] * fact2 + fact1) * emiss[ah]
                    
            self.AlphaSum[l] = self.Alpha[l, :].sum()

    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:61
    def init(self):
        for l in range(self.n_tot_sites):
            p0 = self.HL[l,0] * self.ee_imp + self.HL[l,1] * self.ed_imp
            p1 = self.HL[l,0] * self.ed_imp + self.HL[l,1] * self.ee_imp

            self.Emissions[l,0] = p0 / (p0+p1)
            self.Emissions[l,1] = p1 / (p0+p1)
    
    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:73
    def computePosteriors(self):
        self.init()
        self.forward()
        self.backward()


if __name__ == "__main__":

    p = Posteriors()
    p.computePosteriors()

    ## Sampling alleles
    # commands/glimpse2/GLIMPSE/phase/src/objects/genotype.cpp:118
    alleles = []
    for k in p.HP:
        x = random.uniform(0, 1)
        if x > k[0]:
            alleles.append(0)
        else:
            alleles.append(1)
    
    print("Allele sampling: ", alleles)

