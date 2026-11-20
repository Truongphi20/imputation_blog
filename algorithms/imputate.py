import numpy as np 
import random

np.random.seed(42)
random.seed(42)

class Impute:
    def __init__(self):
        self.ed_phs = 0.0001
        self.ee_phs = 1 - self.ed_phs

        self.EMIT0 = np.array([
            [self.ed_phs, self.ed_phs, self.ed_phs, self.ed_phs, self.ee_phs, self.ee_phs, self.ee_phs, self.ee_phs],
            [self.ed_phs, self.ed_phs, self.ee_phs, self.ee_phs, self.ed_phs, self.ed_phs, self.ee_phs, self.ee_phs],
            [self.ed_phs, self.ee_phs, self.ed_phs, self.ee_phs, self.ed_phs, self.ee_phs, self.ed_phs, self.ee_phs]
        ])

        self.EMIT1 = np.array([
            [self.ee_phs, self.ee_phs, self.ee_phs, self.ee_phs, self.ed_phs, self.ed_phs, self.ed_phs, self.ed_phs],
            [self.ee_phs, self.ee_phs, self.ed_phs, self.ed_phs, self.ee_phs, self.ee_phs, self.ed_phs, self.ed_phs],
            [self.ee_phs, self.ed_phs, self.ee_phs, self.ed_phs, self.ee_phs, self.ed_phs, self.ee_phs, self.ed_phs]
        ])

        self.VAR_TYP = [1, 2, 0, 2, -1, 2, -2]
        self.VAR_ABS = [0, 2, 3, 4,  5, 7,  9]
        self.H0 = [0,0,1,1,0,1,0,1,1,0,1,1,0,0,1]
        self.H1 = [1,1,0,0,1,1,1,0,0,1,0,0,1,1,0]
        self.monomorphic_sites = [1,6,8,10,11,12,13,14]
        self.segments = [3, 2, 2]
        self.cm_pos = [1.55, 2.03, 2.33, 3.02, 3.56, 4.22, 4.62, 4.88, 5.02, 5.42]

        self.VAR_ALT = [self.H0[k] for k in self.VAR_ABS]
        self.VAR_REL = list(range(len(self.VAR_TYP)))
        self.n_segs = len(self.segments)
        self.n_eff_haps = 100
        self.n_ref_haps = 20
        self.n_states = 11
        self.n_polymorphic_sites = len(self.VAR_TYP)
        self.Hvar = np.random.randint(0, 2, size=(self.n_polymorphic_sites, self.n_states))
        self.HAP_NUMBER = 8
        self.prob = np.zeros((self.n_states, self.HAP_NUMBER))
        self.probSumH = np.zeros(self.HAP_NUMBER)
        self.probSumT = 0
        self.probSumK = np.zeros(self.n_states)
        self.phasingProb = np.zeros((self.n_segs*self.n_states, self.HAP_NUMBER))
        self.HProbs = np.zeros((self.HAP_NUMBER, self.HAP_NUMBER))
        self.dip_sampled = [-1 for _ in range(self.n_segs)]
        self.DProbs = np.zeros(self.HAP_NUMBER)
        self.sumHProbs = 0
        self.sumDProbs = 0
        self.n_miss = sum([1 for i in self.VAR_TYP if i == -2])
        self.imputeProbSum = np.zeros((self.n_miss, self.HAP_NUMBER))
        self.imputeProb = np.zeros((self.n_miss*self.n_states, self.HAP_NUMBER))
        self.imputeProbOf1s = np.zeros((self.n_miss, self.HAP_NUMBER))
        self.phasingProbSum = np.zeros((self.n_segs, self.HAP_NUMBER))
        self.phasingProbSumSum = np.zeros(self.n_segs)
        self.imputeProbSumSum = np.zeros(self.n_miss)

    # commands/glimpse2/GLIMPSE/phase/src/containers/conditioning_set.h:102
    def getTransition(self, prev_abs_idx, next_abs_idx):
        nrho = (-0.04 * self.n_eff_haps) // self.n_ref_haps
        return max(1e-7, min(1 - np.exp(nrho*(self.cm_pos[next_abs_idx]-self.cm_pos[prev_abs_idx])), 1-1e-7))

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:140
    def INIT_PEAK_HET(self, curr_het, curr_rel_locus):
        emits = [self.EMIT0[curr_het], self.EMIT1[curr_het]]

        for k in range(self.n_states):
            ah = self.Hvar[curr_rel_locus, k]
            self.prob[k,:] = emits[ah]

        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH) 

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:203
    def RUN_PEAK_HET(self, curr_het, yt, nt, curr_rel_locus):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT
        emits = [self.EMIT0[curr_het], self.EMIT1[curr_het]]

        for k in range(self.n_states):
            ah = self.Hvar[curr_rel_locus, k]
            self.prob[k,:] = (_nt * self.prob[k,:] + _tFreq)*emits[ah] 
        
        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:287
    def COLLAPSE_PEAK_HET(self, curr_het, yt, nt, curr_rel_locus):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT
        emits = [self.EMIT0[curr_het], self.EMIT1[curr_het]]

        for k in range(self.n_states):
            ah = self.Hvar[curr_rel_locus, k]
            self.prob[k,:] = (_nt * self.probSumK[k] + _tFreq)*emits[ah]

        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:168
    def INIT_PEAK_HOM(self, ag):
        emits = [1 * np.ones(self.HAP_NUMBER), self.ed_phs/self.ee_phs * np.ones(self.HAP_NUMBER)]

        for k in range(self.n_states):
            ag_ah = 0 if self.Hvar[curr_rel_locus, k] != ag else 1
            self.prob[k,:] = emits[ag_ah]

        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:235
    def RUN_PEAK_HOM(self, ag, yt, nt, curr_rel_locus):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT
        _mism = (self.ed_phs/self.ee_phs) * np.ones(self.HAP_NUMBER)
        for k in range(self.n_states):
            ah = self.Hvar[curr_rel_locus, k]
            self.prob[k,:] = (_nt * self.prob[k,:] + _tFreq)
            if ah != ag:
                self.prob[k,:] = self.prob[k,:] * _mism

        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:319
    def COLLAPSE_PEAK_HOM(self, ag, yt, nt, curr_rel_locus):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT
        _mism = (self.ed_phs/self.ee_phs) * np.ones(self.HAP_NUMBER)
        for k in range(self.n_states):
            ah = self.Hvar[curr_rel_locus, k]
            self.prob[k,:] = (_nt * self.probSumK[k] + _tFreq)
            if ah != ag:
                self.prob[k,:] = self.prob[k,:] * _mism

        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:196
    def INIT_FLAT_HET(self):
        self.prob.fill(1/(self.HAP_NUMBER * self.n_states))
        self.probSumH.fill(1/self.HAP_NUMBER)
        self.probSumT = 1
    
    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:271
    def RUN_FLAT_HET(self, yt, nt):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT

        for k in range(self.n_states):
            self.prob[k,:] = _nt * self.prob[k,:] + _tFreq
        
        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:353
    def COLLAPSE_FLAT_HET(self, yt, nt):
        _tFreq = self.probSumH * yt / (self.n_states*self.probSumT)
        _nt = nt / self.probSumT

        for k in range(self.n_states):
            self.prob[k,:] = _nt * self.probSumK[k] + _tFreq
        
        self.probSumH = np.sum(self.prob, axis=0)
        self.probSumT = sum(self.probSumH)

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:370
    def SUMK(self):
        for k in range(self.n_states):
            self.probSumK[k] = sum(self.prob[k,:])

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:376
    def TRANS_HAP(self, curr_idx_locus, curr_segment_index):
        self.sumHProbs = 0
        yt = self.getTransition(self.VAR_ABS[curr_idx_locus], self.VAR_ABS[curr_idx_locus+1])
        nt = 1-yt
        _fact2 = nt / self.probSumT

        for h1 in range(self.HAP_NUMBER):
            _fact1 = (self.probSumH[h1]/self.probSumT)*yt/self.n_states
            _sum = np.zeros(self.HAP_NUMBER)
            for k in range(self.n_states):
                _sum += (self.prob[k,h1]*_fact2+_fact1) * self.phasingProb[(curr_segment_index+1)*self.n_states+k,:]
            self.HProbs[h1, :] = _sum
            self.sumHProbs += sum(_sum)

        is_invalid = (
            np.isnan(self.sumHProbs)
            or np.isinf(self.sumHProbs)
            or self.sumHProbs < np.finfo(np.float32).tiny
        )

        return is_invalid

    # commands/glimpse2/GLIMPSE/common/src/utils/random_number.h:89
    def sample(self, vec, suma):
        csum = vec[0]
        u = random.uniform(0, 1) * suma
        for i in range(len(vec)-1):
            if u <= csum:
                return i
            csum += vec[i+1]
        return len(vec) - 1

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:400
    def SAMPLE_DIP(self, curr_segment_index):
        self.sumDProbs = 0
        for d in range(self.HAP_NUMBER):
            prev_h0 = self.dip_sampled[curr_segment_index]
            prev_h1 = self.HAP_NUMBER - self.dip_sampled[curr_segment_index] - 1
            self.DProbs[d] = (self.HProbs[prev_h0, d] / self.sumHProbs) * (self.HProbs[prev_h1, (self.HAP_NUMBER - d - 1)] / self.sumHProbs)
            self.sumDProbs += self.DProbs[d]
        
        is_invalid = (
            np.isnan(self.sumDProbs)
            or np.isinf(self.sumDProbs)
            or self.sumDProbs < np.finfo(np.float32).tiny
        )
        self.dip_sampled[curr_segment_index+1] = self.sample(self.DProbs, self.sumDProbs)
        return is_invalid

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.h:414
    def IMPUTE_FLAT_HET(self, curr_missing_locus, curr_rel_locus):
        _scaleR = 1/self.imputeProbSum[curr_missing_locus,:]
        _scaleL = 1/self.probSumH
        sums = [np.zeros(self.HAP_NUMBER),np.zeros(self.HAP_NUMBER)]

        for k in range(self.n_states):
            ah =  self.Hvar[curr_rel_locus, k]
            sums[ah] += sums[ah] \
                            + (self.imputeProb[curr_missing_locus*self.n_states + k,:] * _scaleR) \
                            + (self.prob[k,:] * _scaleL)
        
        _norm_sum = sums[1] / (sums[0] + sums[1])
        self.imputeProbOf1s[curr_missing_locus,:] = np.maximum(0, np.minimum(1, _norm_sum))
        
    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.cpp:142
    def forward(self):

        curr_segment_index = 0
        curr_segment_locus = 0
        curr_missing_locus = 0

        for curr_idx_locus in range(len(self.VAR_TYP)):
            curr_abs_locus = self.VAR_ABS[curr_idx_locus]
            curr_rel_locus = self.VAR_REL[curr_idx_locus]

            yt = 0
            if curr_idx_locus:
                yt = self.getTransition(self.VAR_ABS[curr_idx_locus-1], self.VAR_ABS[curr_idx_locus])
            nt = 1.0 - yt

            if (self.VAR_TYP[curr_idx_locus] >= 0):  # heterogeneous genotype (0, 1, 2)
                if curr_idx_locus == 0:
                    self.INIT_PEAK_HET(self.VAR_TYP[curr_idx_locus], curr_rel_locus)
                elif curr_segment_locus != 0:
                    self.RUN_PEAK_HET(self.VAR_TYP[curr_idx_locus], yt, nt, curr_rel_locus)
                else:
                    self.COLLAPSE_PEAK_HET(self.VAR_TYP[curr_idx_locus], yt, nt, curr_rel_locus)
            elif self.VAR_TYP[curr_idx_locus] == -1: # homogenous genotype
                if curr_idx_locus == 0:
                    self.INIT_PEAK_HOM(self.VAR_ALT[curr_idx_locus])
                elif curr_segment_locus != 0:
                    self.RUN_PEAK_HOM(self.VAR_ALT[curr_idx_locus], yt, nt, curr_rel_locus)
                else:
                    self.COLLAPSE_PEAK_HOM(self.VAR_ALT[curr_idx_locus], yt, nt, curr_rel_locus)
            elif self.VAR_TYP[curr_idx_locus] == -2: # flat heterogeneous genotype
                if curr_idx_locus == 0:
                    self.INIT_FLAT_HET()
                elif curr_segment_locus != 0:
                    self.RUN_FLAT_HET(yt, nt)
                else:
                    self.COLLAPSE_FLAT_HET(yt, nt)

            if curr_segment_locus == (self.segments[curr_segment_index] - 1):
                self.SUMK()

            # PHASE COMMON HETS
            if (curr_segment_locus == (self.segments[curr_segment_index] - 1)) and (curr_idx_locus != len(self.VAR_TYP)-1):
                ret1 = self.TRANS_HAP(curr_idx_locus, curr_segment_index)
                assert ~ret1
                ret2 = self.SAMPLE_DIP(curr_segment_index)
                assert ~ret2

            # PHASE RARE HETS
            if (self.VAR_TYP[curr_idx_locus] == -2):
                self.IMPUTE_FLAT_HET(curr_missing_locus, curr_rel_locus)
                curr_missing_locus += 1

            # UPDATE ITERATORS
            curr_segment_locus += 1
            if (curr_segment_locus >= self.segments[curr_segment_index]):
                curr_segment_index += 1
                curr_segment_locus = 0
    
    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.cpp:193
    def backward(self):
        curr_segment_index = self.n_segs - 1
        curr_segment_locus = self.segments[-1] - 1
        curr_missing_locus = self.n_miss - 1

        for curr_idx_locus in range(len(self.VAR_TYP)-1, -1, -1):
            curr_abs_locus = self.VAR_ABS[curr_idx_locus]
            curr_rel_locus = self.VAR_REL[curr_idx_locus]

            yt = 0
            if curr_idx_locus < len(self.VAR_TYP)-1:
                yt = self.getTransition(self.VAR_ABS[curr_idx_locus], self.VAR_ABS[curr_idx_locus+1])
            nt = 1.0 - yt

            if (self.VAR_TYP[curr_idx_locus] >= 0):  # heterogenous genotype (0, 1, 2)
                if curr_idx_locus == len(self.VAR_TYP)-1:
                    self.INIT_PEAK_HET(self.VAR_TYP[curr_idx_locus], curr_rel_locus)
                elif curr_segment_locus != (self.segments[curr_segment_index]-1):
                    self.RUN_PEAK_HET(self.VAR_TYP[curr_idx_locus], yt, nt, curr_rel_locus)
                else:
                    self.COLLAPSE_PEAK_HET(self.VAR_TYP[curr_idx_locus], yt, nt, curr_rel_locus)
            elif self.VAR_TYP[curr_idx_locus] == -1: # homogenous genotype
                if curr_idx_locus == len(self.VAR_TYP)-1:
                    self.INIT_PEAK_HOM(self.VAR_ALT[curr_idx_locus])
                elif curr_segment_locus != (self.segments[curr_segment_index]-1):
                    self.RUN_PEAK_HOM(self.VAR_ALT[curr_idx_locus], yt, nt, curr_rel_locus)
                else:
                    self.COLLAPSE_PEAK_HOM(self.VAR_ALT[curr_idx_locus], yt, nt, curr_rel_locus)
            elif self.VAR_TYP[curr_idx_locus] == -2: # flat heterogenous genotype
                if curr_idx_locus == len(self.VAR_TYP)-1:
                    self.INIT_FLAT_HET()
                elif curr_segment_locus != (self.segments[curr_segment_index]-1):
                    self.RUN_FLAT_HET(yt, nt)
                else:
                    self.COLLAPSE_FLAT_HET(yt, nt)

            if curr_segment_locus == 0:
                self.SUMK()
                self.phasingProb[curr_segment_index*self.n_states:(curr_segment_index+1)*self.n_states, 0:self.HAP_NUMBER] = self.prob
                self.phasingProbSum[curr_segment_index,:] = self.probSumH
                self.phasingProbSumSum[curr_segment_index] = self.probSumT

            # STORE PROBS FOR PHASING RARE HETS
            if self.VAR_TYP[curr_idx_locus] == -2:
                self.imputeProb[curr_missing_locus*self.n_states:(curr_missing_locus+1)*self.n_states, 0:self.HAP_NUMBER] = self.prob
                self.imputeProbSum[curr_missing_locus,:] = self.probSumH
                self.imputeProbSumSum[curr_missing_locus] = self.probSumT
                curr_missing_locus -= 1
            
            curr_segment_locus -= 1
            if (curr_segment_locus < 0) and (curr_segment_index > 0):
                curr_segment_index -= 1
                curr_segment_locus = self.segments[curr_segment_index] - 1

    def ALLELE(self, hap, pos):
        """
        (7 - peak-index), 0-basse index from the right, is the value of 3-bits het (down to up).
        Implement AND operate with 1-trailing of allele position to get the allele.
        """
        return int(bool(hap & (1 << pos)))

    # commands/glimpse2/GLIMPSE/phase/src/models/phasing_hmm.cpp:247
    def rephaseHaplotypes(self):
        self.backward()
        self.sumDProbs = 0
        for d in range(self.HAP_NUMBER):
            self.DProbs[d] = (self.phasingProbSum[0,d] / self.phasingProbSumSum[0]) * (self.phasingProbSum[0,self.HAP_NUMBER - d - 1] / self.phasingProbSumSum[0])
            self.sumDProbs += self.DProbs[d]

        self.dip_sampled[0] = self.sample(self.DProbs, self.sumDProbs)
        self.forward()

        curr_segment_index = 0
        curr_segment_locus = 0
        curr_missing_locus = 0
        for curr_idx_locus in range(len(self.VAR_TYP)):
            if self.VAR_TYP[curr_idx_locus] >= 0:
                idx_h0 = self.dip_sampled[curr_segment_index]
                idx_h1 = self.HAP_NUMBER - self.dip_sampled[curr_segment_index] - 1
                a0 = self.ALLELE(self.HAP_NUMBER - idx_h0 - 1, 2 - self.VAR_TYP[curr_idx_locus])
                a1 = self.ALLELE(self.HAP_NUMBER - idx_h1 - 1, 2 - self.VAR_TYP[curr_idx_locus])
                self.H0[self.VAR_ABS[curr_idx_locus]] = a0
                self.H1[self.VAR_ABS[curr_idx_locus]] = a1
            elif self.VAR_TYP[curr_idx_locus] == -2:
                idx_h0 = self.dip_sampled[curr_segment_index]
                idx_h1 = self.HAP_NUMBER - self.dip_sampled[curr_segment_index] - 1
                h0a0 = 1 - self.imputeProbOf1s[curr_missing_locus,idx_h0]
                h0a1 = self.imputeProbOf1s[curr_missing_locus,idx_h0]
                h1a0 = 1 - self.imputeProbOf1s[curr_missing_locus,idx_h1]
                h1a1 = self.imputeProbOf1s[curr_missing_locus,idx_h1]
                p01 = (h0a0*self.ee_phs + h0a1*self.ed_phs) * (h1a1*self.ee_phs + h1a0*self.ed_phs)
                p10 = (h0a1*self.ee_phs + h0a0*self.ed_phs) * (h1a0*self.ee_phs + h1a1*self.ed_phs)
                sumk = p01+p10
                p01 = min(0,max(1,p01/sumk))
                p10 = min(0,max(1,p10/sumk))
                rf = int(random.uniform(0, 1)*sumk < p01)
                self.H0[self.VAR_ABS[curr_idx_locus]] = rf
                self.H1[self.VAR_ABS[curr_idx_locus]] = 1-rf
                curr_missing_locus += 1
            
            curr_segment_locus += 1
            if curr_segment_locus >= self.segments[curr_segment_index]:
                curr_segment_index += 1
                curr_segment_locus = 0
        
        # Shuffling het at monomorphic
        for l in range(len(self.monomorphic_sites)):
            if self.H0[self.monomorphic_sites[l]] != self.H1[self.monomorphic_sites[l]]:
                rf = int(random.uniform(0, 1) < 0.5)
                self.H0[self.monomorphic_sites[l]] = rf
                self.H1[self.monomorphic_sites[l]] = 1-rf



if __name__ == "__main__":
    f = Impute()
    print("original H0: ", f.H0)
    print("original H1: ", f.H1)
    
    f.rephaseHaplotypes()
    print("updated  H0: ", f.H0)
    print("updated  H1: ", f.H1)