import numpy as np

class Sparse_PBWT:
    def __init__(self):
        self.HvarRef = np.array([
            [0,1,1,0,0,1,1,1,0],
            [0,1,0,0,0,1,0,0,0],
            [1,1,1,0,0,0,1,1,0],
            [1,1,0,0,0,0,1,1,1],
            [0,1,1,0,0,1,0,0,0]
        ])

        self.flag_common = [True, False, True, True, False]

        self.row, self.col = self.HvarRef.shape
        self.pbwt_array_A = np.arange(self.col)
        self.pbwt_array_B = np.zeros(self.col, dtype=int)
        self.pbwt_ref_idx = np.arange(self.col)
        self.ref_counts = np.sum(self.HvarRef == 0, axis=1)

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:105
    def update_full_pbwt_ay(self, ref_rac_l, l):
        m = 0
        occ = [0, ref_rac_l]
        
        while m < self.col:
            z = self.HvarRef[l, self.pbwt_array_A[m]]
            m0 = m
            
            # Equivalent to C++: while (++m < n_ref_haps && HvarRef.get(l, pbwt_array_A[m]) == z);
            m += 1
            while m < self.col and self.HvarRef[l, self.pbwt_array_A[m]] == z:
                m += 1
                
            self.pbwt_array_B[occ[z]:occ[z] + m - m0] = self.pbwt_array_A[m0:m]
            occ[z] += m - m0
        
        self.pbwt_array_A = self.pbwt_array_B.copy()

        for h in range(self.col):
            self.pbwt_ref_idx[self.pbwt_array_A[h]] = h

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:166
    def init_small_rare(self):
        pass

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:47
    def build_sparsePBWT(self):
        for l in range(self.row):
            if self.flag_common[l]:
                self.update_full_pbwt_ay(self.ref_counts[l], l)

        print("Final pbwt_ref_idx:", self.pbwt_ref_idx)

if __name__ == "__main__":
    s_pbwt = Sparse_PBWT()
    s_pbwt.build_sparsePBWT()