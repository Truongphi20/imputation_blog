import numpy as np

class Sparse_PBWT:
    def __init__(self, HvarRef_bin, HvarRef_shape):
        self.HvarRef = self.read_binmatrix(HvarRef_bin, HvarRef_shape)

    def read_binmatrix(self, HvarRef_bin, HvarRef_shape):
        # Export HvarRef: (gdb) dump binary memory HvarRef.bin HvarRef.bytes (HvarRef.bytes + HvarRef.n_bytes)
        raw_bytes = np.fromfile(HvarRef_bin, dtype=np.uint8)
        bit_flat = np.unpackbits(raw_bytes)
        matrix = bit_flat[: HvarRef_shape[0] * HvarRef_shape[1]].reshape(HvarRef_shape)

        return matrix

    def update_full_pbwt_ay(self):
        # commands/glimpse2/GLIMPSE/split_reference/src/containers/ref_haplotype_set.cpp:105
        pass

if __name__ == "__main__":
    
    s_pbwt = Sparse_PBWT("./algorithms/HvarRef.bin", (57880, 6400))

    print(s_pbwt.HvarRef.shape)