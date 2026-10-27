import numpy as np

class Selection:
    def __init__(self):
        self.A_small_idx = [[], [], [5,3,7], [], []]
        self.flag_common = [True,True,False,False,True,True]
        self.n_tot_sites = 6
        self.vec_pos = [
            {"cref": 4, "calt": 5},
            {"cref": 4, "calt": 5},
            {"cref": 7, "calt": 2},
            {"cref": 8, "calt": 1},
            {"cref": 4, "calt": 5},
            {"cref": 6, "calt": 3},
        ]

        self.n_tar_haps = 2

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:562
    def init_common(self, k, l, prev_ref_rac_l_com):
        j = 0
        for htr in range(self.n_tar_haps):
            f_dash = 0
            g_dash = 0
            idx = 0
        pass

    # commands/glimpse2/GLIMPSE/phase/src/containers/haplotype_set.cpp:317
    def select(self):
        ref_rac_l_com = 0
        prev_ref_rac_l_com = 0
        l_hq = 0
        last_k = -1
        for k in range(self.n_tot_sites):
            if self.flag_common[k]:
                if (len(A_small_idx[l_hq]) > 0) and (not (last_k>=0 and flag_common[last_k])):
                    self.init_common(k, l_hq, prev_ref_rac_l_com)
                ref_rac_l_com = self.vec_pos[k]["cref"]
                # read_full_pbwt_av(pY, ref_rac_l_com)
                # select_common_pd_fg(k, l_hq, l_all, ref_rac_l_com,prev_ref_rac_l_com)
                prev_ref_rac_l_com = ref_rac_l_com
                l_hq += 1

            else:
                pass
            
            last_k = k






if __name__ == "__main__":
    # Reference panel (6 variants x 9 haps):
    # [0,1,1,0,0,1,1,1,0],
    # [1,1,1,0,0,0,1,1,0],
    # [0,1,0,0,0,1,0,0,0],
    # [0,0,0,0,0,0,1,0,0],
    # [1,1,0,0,0,0,1,1,1],
    # [0,1,1,0,0,1,0,0,0] 


    # Bam reads for 1 sample:
    #   |      |    |       |       |         |      <--- variants
    #  ----------------
    #         -----------------
    #             -----------------------
    #                             ----------------  