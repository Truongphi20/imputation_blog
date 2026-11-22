import numpy as np
from .nu2genotype import Nu2genotype


class Posteriors:
    def __init__(self):
        self.n_tot_sites = 6
        self.base_stacks = [
            [2,3,1,2,0],
            [0,0,1,2],
            [1,1,1,2,3],
            [2,1,1,3,2],
            [0,3,3,2,3],
            [1,2,0,0]
        ]
        self.q_stacks = [
            [10,20,30,12,20],
            [20,10,30,10],
            [30,10,20,20,30],
            [10,20,30,30,10],
            [30,20,10,10,20],
            [10,10,20,20]
        ]
        self.ref_genotypes = [[1,2],[0,1],[3,1],[1,0],[2,1],[0,1]]

        self._GL = None
        self._HL = None
        self.unphred = lambda x: 10**(-0.1*x)
        self.min_gl = 10**(-10)
        self.Emissions = np.zeros((self.n_tot_sites, 2))
        self.ed_phs = 0.0001
        self.ee_phs = 1 - self.ed_phs
    
    @property 
    def GL(self):
        if not self._GL:
            self._GL = []
            for base_stack, q_stack, ref_genotype in zip(self.base_stacks, self.q_stacks, self.ref_genotypes):
                self._GL.append(
                    Nu2genotype(base_stack, q_stack).genotype_likelihood(*ref_genotype).values()
                )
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
        if not self._HL:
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

                    HL[l,0] = 0.5 * tmp[1] + tmp[0]
                    HL[l,1] = 0.5 * tmp[1] + tmp[2]

                else:
                    HL[l,0] = 0.5
                    HL[l,1] = 0.5
                
                if HL[l,0] < min_gl:
                    HL[l,0]=min_gl 
                    HL[l,1]=1-min_gl
                
                if HL[l,1] < min_gl:
                    HL[l,0]=1-min_gl 
                    HL[l,1]=min_gl
        
        return self._HL



    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:174
    def backward(self):
        pass

    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:80
    def forward(self):
        pass

    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:61
    def init(self):
        for l in range(self.n_tot_sites):
            p0 = self.HL[l,0] * self.ee_imp + self.HL[l,1] * self.ed_imp
            p1 = self.HL[l,0] * self.ed_imp + self.HL[l,1] * self.ee_imp

            Emissions[l,0] = p0 / (p0+p1)
            Emissions[l,1] = p1 / (p0+p1)
    
    # commands/glimpse2/GLIMPSE/phase/src/models/imputation_hmm.cpp:73
    def computePosteriors(self):
        self.init()
        self.forward()
        self.backward()


if __name__ == "__main__":

    p = Posteriors()
    p.computePosteriors()
