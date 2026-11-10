import numpy as np
import bisect
import random

random.seed(42)

class Selection:
    def __init__(self, spbwt_struct, n_tar_samples, tar_hapid2ind):
        self.A_small_idx = spbwt_struct.A_small_idx
        self.flag_common = spbwt_struct.flag_common
        self.n_tot_sites = len(self.flag_common)
        self.vec_pos = spbwt_struct.vec_pos

        self.default = {
            "pbwt_modulo_cm": 0.1,
            "K": 12 
        }

        self.n_tar_samples = n_tar_samples
        self.n_tar_haps = self.n_tar_samples * 2
        self.n_ref_haps = spbwt_struct.n_ref_haps
        self.major_alleles = spbwt_struct.major_alleles
        self.rareTarHaps = []
        self.pbwt_array_A = list(range(self.n_ref_haps))
        self.pbwt_array_B = [0 for _ in range(self.n_ref_haps)]
        self.pbwt_array_V = [0 for _ in range(self.n_ref_haps+1)]
        self.pbwt_small_A = []
        self.pbwt_small_B = []
        self.pbwt_small_V = []
        self.pbwt_small_index = [0 for _ in range(self.n_tar_haps)]

        self.SvarTar = spbwt_struct.SvarTar
        self.f_k = [0 for _ in range(self.n_tar_haps)]
        self.g_k = [self.n_ref_haps for _ in range(self.n_tar_haps)]
        self.last_reset = [0 for _ in range(self.n_tar_haps)]
        self.pbwt_index = [random.randint(0, self.n_ref_haps-1) for _ in range(self.n_tar_haps)]
        self.f_k_small = [0 for _ in range(self.n_tar_haps)]
        self.g_k_small = [0 for _ in range(self.n_tar_haps)]
        self.counter_sel_gf = 0
        self.counter_gf=0

        self.common2tot = spbwt_struct.common2tot
        self.cm_pos = spbwt_struct.cm_pos
        self.length_sel_gf = []
        self.length_sel_mod = []

        self.tar_hap = [0 for _ in range(self.n_tar_haps)]
        self.tar_hapid2ind = tar_hapid2ind
        self.n_com_sites = sum(self.flag_common)

        self._pbwt_grp = []
        self.nstored = len(self.pbwt_grp)
        self._pbwt_states = None
        self.Ypacked = spbwt_struct.Ypacked
        self.HvarTar = np.zeros((self.n_com_sites, self.n_tar_haps))
        self._pbwt_stored = None
        self.last_rare = [0 for _ in range(self.n_tar_haps)]
        self.counter_rare_restarts = 0
    
    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:306
    @property
    def pbwt_states(self):
        if not self._pbwt_states:
            self._pbwt_states = []
            for i in range(self.n_tar_samples):
                self._pbwt_states.append([])
                for j in range(self.default["K"]):
                    self._pbwt_states[i].append([])
        
        return self._pbwt_states

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:289
    @property
    def pbwt_grp(self):
        if not self._pbwt_grp:
            src = 0
            for l_all in range(self.n_com_sites):
                k = self.common2tot[l_all]
                tmp = round(self.cm_pos[k] / self.default["pbwt_modulo_cm"])
                if src != tmp:
                    src = tmp
                    if l_all > 0:
                        self._pbwt_grp.append(l_all)
            
            if self._pbwt_grp[-1] < self.n_com_sites:
                self._pbwt_grp.append(self.n_com_sites)
        
        return self._pbwt_grp

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:335
    @property
    def pbwt_stored(self):
        if not self._pbwt_stored:
            self._pbwt_stored = [0 for _ in range(self.n_com_sites)]
            loffset = 0
            for idx in range(len(self.pbwt_grp)):
                state = random.randint(loffset, self.pbwt_grp[idx]-1)
                self._pbwt_stored[state] = 1
                loffset=self.pbwt_grp[idx]
        
        return self._pbwt_stored


    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:632
    def init_rare(self, k, l):
        A_small_idx_size = len(self.A_small_idx[l])

        self.pbwt_small_A = [0 for _ in range(A_small_idx_size)]
        for i in range(len(self.A_small_idx[l])):
            self.pbwt_small_A[i] = self.pbwt_array_A[self.A_small_idx[l][i]]
        
        self.pbwt_small_B = [0 for _ in range(A_small_idx_size)]
        self.pbwt_small_V = [0 for _ in range(A_small_idx_size+1)]

        if A_small_idx_size <= 0:
            return
        
        self.rareTarHaps = []
        for kk in range(k, self.n_tot_sites):
            if (self.flag_common[kk]):
                break
            self.rareTarHaps.extend(self.SvarTar[kk])

        self.rareTarHaps = sorted(list(set(self.rareTarHaps)))
        
        for id_rare in range(len(self.rareTarHaps)):
            htr = self.rareTarHaps[id_rare]

            f_dash = bisect.bisect_left(self.A_small_idx[l], self.f_k[htr])
            g_dash = bisect.bisect_left(self.A_small_idx[l], self.g_k[htr])

            if g_dash <= f_dash:
                f_dash = 0
                g_dash = len(self.A_small_idx[l])
                self.last_reset[htr] = k
            
            self.pbwt_small_index[htr] = bisect.bisect_left(self.A_small_idx[l], self.pbwt_index[htr])

            self.f_k_small[htr] = f_dash
            self.g_k_small[htr] = g_dash

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:682
    def selectK(self, htr, ref_rac_l, k0, pbwt_array, a):
        sample = self.tar_hapid2ind[htr]
        pbwt_idx = self.pbwt_index[htr]
        nh_up = 0
        nh_down = 0
        d_up = self.pbwt_index[htr]-self.f_k[htr]
        d_down = self.g_k[htr]-self.pbwt_index[htr]

        k1 = self.default["K"] if k0<=0 else k0

        if (d_up < k1) and (d_down < k1):
            nh_up = d_up
            nh_down = d_down
        
        elif (d_up >= k1) and (d_down >= k1):
            nh_up = k1
            nh_down = k1
        
        elif d_up < k1:
            nh_down += k1-d_up
        elif d_down < k1:
            nh_up += k1-d_down

        max_hh = max(nh_up, nh_down)
        
        od=0
        ou=0
        for o in range(int(max_hh)):
            if od < nh_down:
                idx = pbwt_idx + od
                if (idx < self.n_ref_haps) and ((idx >= ref_rac_l) == a):
                    self.pbwt_states[sample][o].append(pbwt_array[int(idx)])
                    od += 1
            
            if ou < nh_up:
                idx = pbwt_idx-(ou+1)
                if idx >= 0 and ((idx >= ref_rac_l) == a):
                    self.pbwt_states[sample][o].append(pbwt_array[int(idx)])
                    ou += 1

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:562
    def init_common(self, k, l, prev_ref_rac_l_com):
        j = 0
        for htr in range(self.n_tar_haps):
            f_dash = 0
            g_dash = 0
            idx = 0
            if (j < len(self.rareTarHaps)) and (htr == self.rareTarHaps[j]):
                idx = self.n_ref_haps - len(self.A_small_idx[l]) + self.pbwt_small_index[self.rareTarHaps[j]]
                f_dash = 0 if (self.last_reset[htr] >= self.last_rare[htr]) else (self.n_ref_haps - len(self.A_small_idx[l]) + self.f_k_small[self.rareTarHaps[j]])
                g_dash = self.n_ref_haps - len(self.A_small_idx[l]) + self.g_k_small[self.rareTarHaps[j]]

                if g_dash < f_dash:
                    self.counter_sel_gf += 1
                    self.selectK(htr, prev_ref_rac_l_com, self.default["K"], self.pbwt_array_A, self.tar_hap[htr])  # Fixed: self.tar_hap & argument order
                    self.length_sel_gf.append(self.cm_pos[self.common2tot[l-1]] - self.cm_pos[self.last_reset[htr]])

                    f_dash = 0
                    g_dash = self.n_ref_haps  # Fixed: self.n_ref_haps
                    self.last_reset[htr] = k-1
                
                j+=1
            else:
                idx = self.pbwt_index[htr] - bisect.bisect_left(self.A_small_idx[l], self.pbwt_index[htr])
                f_dash = self.f_k[htr] - bisect.bisect_left(self.A_small_idx[l], self.f_k[htr])
                g_dash = self.g_k[htr] - bisect.bisect_left(self.A_small_idx[l], self.g_k[htr])

                if g_dash <= f_dash:
                    self.counter_sel_gf += 1
                    if (self.cm_pos[self.common2tot[l-1]] - self.cm_pos[self.last_reset[htr]]) > self.default["pbwt_modulo_cm"]/5.0:
                        self.counter_sel_gf += 1
                        self.selectK(htr, prev_ref_rac_l_com, self.default["K"], self.pbwt_array_A, self.tar_hap[htr])  # Fixed: self.tar_hap & argument order
                        self.length_sel_gf.append(self.cm_pos[self.common2tot[l-1]] - self.cm_pos[self.last_reset[htr]])
                    
                    f_dash = 0
                    g_dash = self.n_ref_haps - len(self.A_small_idx[l])
                    self.last_reset[htr] = self.common2tot[l-1]

        map_big_small = [True for _ in range(self.n_ref_haps)]
        small_idx = sorted(self.A_small_idx[l])
        for htr in range(len(small_idx)):
            map_big_small[small_idx[htr]] = False
        
        n_zeros = small_idx[0]
        for htr in range(n_zeros+1,self.n_ref_haps):
            if map_big_small[htr]:
                self.pbwt_array_A[n_zeros] = self.pbwt_array_A[htr]
                n_zeros += 1
        for htr in range(len(self.pbwt_small_A)):
            self.pbwt_array_A[n_zeros] = self.pbwt_small_A[htr]
            n_zeros += 1


    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:396
    def read_full_pbwt_av(self, ref_rac_l, t):
        occ = [0, ref_rac_l]
        m = 0
        self.pbwt_array_V[0]=0
        while m < self.n_ref_haps:
            z = self.Ypacked[t][0]
            n = self.Ypacked[t][1]
            t+=1

            mm = n + m
            self.pbwt_array_B[occ[z]:occ[z]+mm-m] = self.pbwt_array_A[m:mm]
            if z:
                self.pbwt_array_V[m+1:mm+1] = range(occ[1]-ref_rac_l+1, occ[1]-ref_rac_l+1 + (mm-m))
            else:
                self.pbwt_array_V[m+1:mm+1] = [(occ[1]-ref_rac_l) for _ in range(mm-m)]

            m = mm
            occ[z] += n
        
        self.pbwt_array_A, self.pbwt_array_B = self.pbwt_array_B.copy(), self.pbwt_array_A.copy()

        return t

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:445
    def select_common_pd_fg(self, k, l_all, ref_rac_l, prev_ref_rac_l):
        for htr in range(self.n_tar_haps):
            reset = False
            prev_hap = self.tar_hap[htr]
            self.tar_hap[htr] = self.HvarTar[l_all,htr]

            idx = self.tar_hap[htr] * (ref_rac_l + self.pbwt_array_V[int(self.pbwt_index[htr])]) + (1-self.tar_hap[htr]) * (self.pbwt_index[htr] - self.pbwt_array_V[int(self.pbwt_index[htr])])
            f_dash = self.tar_hap[htr] * (ref_rac_l + self.pbwt_array_V[int(self.f_k[htr])]) + (1-self.tar_hap[htr]) * (self.f_k[htr] - self.pbwt_array_V[int(self.f_k[htr])])
            g_dash = self.tar_hap[htr] * (ref_rac_l + self.pbwt_array_V[int(self.g_k[htr])]) + (1-self.tar_hap[htr]) * (self.g_k[htr] - self.pbwt_array_V[int(self.g_k[htr])])
        
            if g_dash <= f_dash:
                self.counter_gf+=1
                if (self.pbwt_stored[l_all]) or ((self.cm_pos[k-1] - self.cm_pos[self.last_reset[htr]]) > self.default["pbwt_modulo_cm"]/2.0):
                    self.counter_sel_gf += 1
                    self.selectK(htr, k-1, prev_ref_rac_l, self.pbwt_array_B, prev_hap)
                    self.length_sel_gf.append(self.cm_pos[k-1] - self.cm_pos[self.last_reset[htr]])
                f_dash = self.tar_hap[htr] * ref_rac_l
                g_dash = self.tar_hap[htr] * self.n_ref_haps + (1-self.tar_hap[htr])*ref_rac_l

                self.last_reset[htr] = k
                reset = True

            self.pbwt_index[htr] = idx 
            self.f_k[htr] = f_dash
            self.g_k[htr] = g_dash

            if (not reset) and (self.pbwt_stored[l_all]):
                self.selectK(htr, k, ref_rac_l, self.pbwt_array_A, self.tar_hap[htr])
                self.length_sel_mod.append(self.cm_pos[k] - self.cm_pos[self.last_reset[htr]])
                self.f_k[htr] = self.tar_hap[htr] * ref_rac_l
                self.g_k[htr] = self.tar_hap[htr] * self.n_ref_haps + (1-self.tar_hap[htr])*ref_rac_l
                self.last_reset[htr] = k

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:421
    def read_small_pbwt_av(self, ref_rac_l, update_v, t):
        m = 0
        size_a = len(self.pbwt_small_A)
        occ = [0, ref_rac_l]
        self.pbwt_small_V[0] = 0
        while m < size_a:
            z = self.Ypacked[t][0]
            n = self.Ypacked[t][1]
            t += 1

            mm = m + n
            self.pbwt_small_B[occ[z]:occ[z] + (mm - m)] = self.pbwt_small_A[m:mm]

            if update_v:
                if z:
                    self.pbwt_small_V[m+1:mm+1] = range(occ[1] - ref_rac_l + 1, occ[1] - ref_rac_l + 1 + (mm - m))
                else:
                    self.pbwt_small_V[m+1:mm+1] = [occ[1] - ref_rac_l] * (mm - m)

            m = mm
            occ[z] += n

        self.pbwt_small_A, self.pbwt_small_B = self.pbwt_small_B.copy(), self.pbwt_small_A.copy()

        return t

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:492
    def select_rare_pd_fg(self, k, ref_rac_l):
        if len(self.rareTarHaps) == 0:
            return

        id_rare = 0
        n_tar_rare = len(self.rareTarHaps)
        n_haps_small = len(self.pbwt_small_A)
        
        for j in range(len(self.SvarTar[k])):
            htr = self.SvarTar[k][j]
            self.last_rare[htr] = k
            
            small_idx = ref_rac_l + self.pbwt_small_V[self.pbwt_small_index[htr]]
            f_dash = ref_rac_l + self.pbwt_small_V[self.f_k_small[htr]]
            g_dash = ref_rac_l + self.pbwt_small_V[self.g_k_small[htr]]

            if g_dash <= f_dash:
                f_dash = ref_rac_l
                g_dash = n_haps_small
                self.last_reset[htr] = k
                self.counter_rare_restarts += 1

            self.pbwt_small_index[htr] = small_idx
            self.f_k_small[htr] = f_dash
            self.g_k_small[htr] = g_dash

            while id_rare < n_tar_rare and self.rareTarHaps[id_rare] < htr:
                htr2 = self.rareTarHaps[id_rare]
                small_idx2 = self.pbwt_small_index[htr2] - self.pbwt_small_V[self.pbwt_small_index[htr2]]
                f_dash2 = self.f_k_small[htr2] - self.pbwt_small_V[self.f_k_small[htr2]]
                g_dash2 = self.g_k_small[htr2] - self.pbwt_small_V[self.g_k_small[htr2]]

                if g_dash2 <= f_dash2:
                    f_dash2 = 0
                    g_dash2 = ref_rac_l
                    self.last_reset[htr2] = k
                    self.counter_rare_restarts += 1

                self.pbwt_small_index[htr2] = small_idx2
                self.f_k_small[htr2] = f_dash2
                self.g_k_small[htr2] = g_dash2
                id_rare += 1

            if id_rare < n_tar_rare and self.rareTarHaps[id_rare] == htr:
                id_rare += 1

        while id_rare < n_tar_rare:
            htr2 = self.rareTarHaps[id_rare]
            small_idx2 = self.pbwt_small_index[htr2] - self.pbwt_small_V[self.pbwt_small_index[htr2]]
            f_dash2 = self.f_k_small[htr2] - self.pbwt_small_V[self.f_k_small[htr2]]
            g_dash2 = self.g_k_small[htr2] - self.pbwt_small_V[self.g_k_small[htr2]]

            if g_dash2 <= f_dash2:
                f_dash2 = 0
                g_dash2 = ref_rac_l
                self.last_reset[htr2] = k
                self.counter_rare_restarts += 1

            self.pbwt_small_index[htr2] = small_idx2
            self.f_k_small[htr2] = f_dash2
            self.g_k_small[htr2] = g_dash2
            id_rare += 1

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:317
    def select(self):
        ref_rac_l_com = 0
        prev_ref_rac_l_com = 0
        ref_rac_l_rare=0
        prev_ref_rac_l_rare=0
        l_hq = 0
        last_k = -1
        t = 0
        for k in range(self.n_tot_sites):
            if self.flag_common[k]:
                if (len(self.A_small_idx[l_hq]) > 0) and (not (last_k>=0 and self.flag_common[last_k])):
                    self.init_common(k, l_hq, prev_ref_rac_l_com)
                ref_rac_l_com = self.vec_pos[k]["cref"]
                t = self.read_full_pbwt_av(ref_rac_l_com, t)
                self.select_common_pd_fg(k, l_hq, ref_rac_l_com, prev_ref_rac_l_com)
                prev_ref_rac_l_com = ref_rac_l_com
                l_hq += 1

            else:
                if (last_k<0) or self.flag_common[last_k]:
                    self.init_rare(k,l_hq) 
                ref_rac_l_rare = self.vec_pos[k]["cref"] if self.major_alleles[k] else (len(self.A_small_idx[l_hq]) - self.vec_pos[k]["calt"])
                t = self.read_small_pbwt_av(ref_rac_l_rare, len(self.rareTarHaps), t)
                self.select_rare_pd_fg(k, ref_rac_l_rare)
                prev_ref_rac_l_rare = ref_rac_l_rare
            
            last_k = k

if __name__ == "__main__":
    # Reference panel (6 variants x 9 haps):

    # [0,1,1,0,0,1,1,1,0],
    # [1,1,1,0,0,0,1,1,0],
    # [0,1,0,0,0,1,0,0,0],
    # [0,0,0,0,0,0,1,0,0],
    # [1,1,0,0,0,0,1,1,1],
    # [0,1,1,0,0,1,0,0,0]


    # Haplotypes of 2 samples:
    # [0, 1, 0, 0],
    # [1, 0, 0, 0],
    # [0, 0, 1, 1],
    # [1, 1, 0, 1],
    # [1, 0, 0, 0],
    # [0, 0, 1, 0]

    n_tar_samples = 2
    tar_hapid2ind = [0, 0, 1, 1]

    ## Cached from a sparse PBWT structure 
    class spbwt_struct:
        A_small_idx = [[], [], [5,3,7], [], []]
        flag_common = [True,True,False,False,True,True]
        vec_pos = [
            {"cref": 4, "calt": 5},
            {"cref": 4, "calt": 5},
            {"cref": 7, "calt": 2},
            {"cref": 8, "calt": 1},
            {"cref": 4, "calt": 5},
            {"cref": 6, "calt": 3},
        ]
        n_ref_haps = 9
        major_alleles = [1, 1, 0, 0, 1, 0]
        SvarTar = [[],[],[2,3],[0,1,3],[],[]]
        common2tot = [0, 1, 4, 5]
        cm_pos = [1.55, 2.03, 2.33, 3.02, 3.56, 4.22]
        Ypacked = [
            [0, 1], [1, 2], [0, 2], [1, 3], [0, 1], 
            [1, 1], [0, 3], [1, 2], [0, 1], [1, 2], 
            [1, 2], [0, 1], 
            [1, 1], [0, 2], 
            [0, 2], [1, 2], [0, 1], [1, 2], [0, 1], [1, 1], 
            [0, 2], [1, 2], [0, 3], [1, 1], [0, 1]
        ]

    struct = spbwt_struct
    s = Selection(struct, n_tar_samples, tar_hapid2ind)
    s.select()
    print("The final PBWT indices: ", s.pbwt_array_A)