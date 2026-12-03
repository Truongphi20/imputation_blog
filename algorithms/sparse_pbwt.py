import numpy as np

class Sparse_PBWT:
    def __init__(self, HvarRef, sparse_maf):
        self.HvarRef = HvarRef
        self.sparse_maf = sparse_maf

        self.n_tot_sites, self.n_ref_haps = self.HvarRef.shape

        self.initialise()
        self.pbwt_array_A = np.arange(self.n_ref_haps)
        self.pbwt_array_B = np.zeros(self.n_ref_haps, dtype=int)
        self.pbwt_ref_idx = np.arange(self.n_ref_haps)
        self.ref_counts = np.sum(self.HvarRef == 0, axis=1)

        self.n_com_sites_hq = sum(self.flag_common)
        self.A_small_idx = [[] for _ in range(self.n_com_sites_hq + 1)]
        self.pbwt_small_A = []
        self.pbwt_small_B = []
        self.map_big_small = [-1 for _ in range(self.n_ref_haps)]
        self.Ypacked = []
    
    def initialise(self):
        self.rare_allele = []
        self.major_alleles = []
        self.SvarRef = []
        self.flag_common =[]

        for variant in self.HvarRef:
            values, counts = np.unique(variant, return_counts=True)
            common = values[counts.argmax()]
            rare = 1 - common
            self.major_alleles.append(common)
            self.rare_allele.append(rare)
            self.SvarRef.append(np.where(variant == rare)[0])

            cref = counts[0]
            calt = counts[1]
            MAF = min(cref/(cref+calt), calt/(cref+calt))
            self.flag_common.append(MAF >= self.sparse_maf)

    @property
    def vec_pos(self):
        zeros_counts = np.sum(self.HvarRef == 0, axis=1)
        ones_counts = np.sum(self.HvarRef == 1, axis=1)
        return np.column_stack((zeros_counts, ones_counts))


    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:105
    def update_full_pbwt_ay(self, ref_rac_l, l):
        m = 0
        occ = [0, ref_rac_l]
        
        while m < self.n_ref_haps:
            z = self.HvarRef[l, self.pbwt_array_A[m]]
            m0 = m
            
            m += 1
            while m < self.n_ref_haps and self.HvarRef[l, self.pbwt_array_A[m]] == z:
                m += 1
                
            self.pbwt_array_B[occ[z]:occ[z] + m - m0] = self.pbwt_array_A[m0:m]
            self.Ypacked.append([z,m - m0])
            occ[z] += m - m0
        
        self.pbwt_array_A = self.pbwt_array_B.copy()

        for h in range(self.n_ref_haps):
            self.pbwt_ref_idx[self.pbwt_array_A[h]] = h

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:166
    def init_small_rare(self, k, l):
        rare_ref_haps = []
        pbwt_small_ref_idx_map = {}
        if l > 0:
            for htr in range(len(self.A_small_idx[l-1])):
                self.map_big_small[self.A_small_idx[l-1][htr]] = -1
        
        for kk in range(k, self.n_tot_sites):
            if self.flag_common[kk]:
                break
            rare_ref_haps.extend(self.SvarRef[kk])
        
        rare_ref_haps = sorted(list(set(rare_ref_haps)))

        for h in range(len(rare_ref_haps)):
            pbwt_small_ref_idx_map[self.pbwt_ref_idx[rare_ref_haps[h]]] = rare_ref_haps[h]

        kk2 = 0
        for key, value in pbwt_small_ref_idx_map.items():
            self.map_big_small[value] = kk2
            self.A_small_idx[l].append(key)
            kk2 += 1

        self.pbwt_small_A = list(range(len(self.A_small_idx[l])))
        self.pbwt_small_B = [0 for _ in range(len(self.A_small_idx[l]))]
        self.ref_small_haps = [0 for _ in range(len(self.A_small_idx[l]))]

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:128
    def update_small_pbwt_ay(self, ref_rac_l):
        occ = [0, ref_rac_l]
        size_a = len(self.pbwt_small_A)
        m = 0

        while m < size_a:
            z = self.ref_small_haps[self.pbwt_small_A[m]]
            m0 = m
            
            m += 1
            while m < size_a and self.ref_small_haps[self.pbwt_small_A[m]] == z:
                m += 1

            self.pbwt_small_B[occ[z]:occ[z] + m - m0] = self.pbwt_small_A[m0:m]
            self.Ypacked.append([z,m - m0])
            occ[z] += m - m0
        
        self.pbwt_small_A = self.pbwt_small_B.copy()

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:150
    def build_init_common(self, l_hq):
        set_big_small = [True for _ in range(self.n_ref_haps)]
        small_idx = self.A_small_idx[l_hq]

        for htr in range(len(small_idx)):
            set_big_small[small_idx[htr]] = False
        
        n_zeros = 0
        for htr in range(self.n_ref_haps):
            if set_big_small[htr]:
                self.pbwt_array_B[n_zeros] = self.pbwt_array_A[htr]
                n_zeros += 1
        
        for htr in range(len(self.pbwt_small_A)):
            self.pbwt_array_B[n_zeros] = self.pbwt_array_A[small_idx[self.pbwt_small_A[htr]]]
            n_zeros += 1

        self.pbwt_array_A = self.pbwt_array_B.copy()

    # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:47
    def build_sparsePBWT(self):
        last_k = -1
        l_hq = 0
        for k in range(self.n_tot_sites):
            if self.flag_common[k]:
                if (len(self.pbwt_small_A) > 0) and not (last_k >= 0 and self.flag_common[last_k]):
                    self.build_init_common(l_hq)
                
                self.update_full_pbwt_ay(self.ref_counts[k], k)
                l_hq += 1
            else:
                if (last_k < 0) or (self.flag_common[last_k]):
                    self.init_small_rare(k, l_hq)
                self.ref_small_haps = [self.major_alleles[k] for _ in range(len(self.ref_small_haps))]
                
                for j in range(len(self.SvarRef[k])):
                    self.ref_small_haps[self.map_big_small[self.SvarRef[k][j]]] = 1 - self.major_alleles[k]
                
                # major_allele == 1 -> haps containing 0 are rare haps -> #0s in rare haps = #0s in row
                # major_allele == 0 -> haps containing 1 are rare haps -> #0s in rare haps = #rare haps - #1s in row  
                if self.major_alleles[k]:
                    ref_rac_l = (self.n_ref_haps - self.vec_pos[k][1])
                else:
                    ref_rac_l = len(self.pbwt_small_A) - self.vec_pos[k][1]
                
                self.update_small_pbwt_ay(ref_rac_l)
            
            last_k = k
        

if __name__ == "__main__":

    HvarRef = np.array([
        [0,1,1,0,0,1,1,1,0],
        [1,1,1,0,0,0,1,1,0],
        [0,1,0,0,0,1,0,0,0],
        [0,0,0,0,0,0,1,0,0],
        [1,1,0,0,0,0,1,1,1],
        [0,1,1,0,0,1,0,0,0]
    ])

    sparse_maf = 0.3

    s_pbwt = Sparse_PBWT(HvarRef, sparse_maf)
    s_pbwt.build_sparsePBWT()

    print("The final PBWT indices: ", s_pbwt.pbwt_array_A)
    print("Caching tokens: ", *s_pbwt.Ypacked )