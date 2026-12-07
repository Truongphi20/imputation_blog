#include <cstdio>
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <string>
#include <unistd.h>
#include <htslib/bgzf.h>
#include <htslib/synced_bcf_reader.h>
#include <htslib/tbx.h>

namespace fs = std::filesystem;

namespace {

// Writes VCF string text directly as a BGZF-compressed .vcf.gz file and builds a .tbi index
bool write_indexed_vcf_gz(const std::string& vcf_text, std::string& out_gz_path, std::string& out_tbi_path) {
    char tmpl[] = "/tmp/srs_toy_XXXXXX.vcf.gz";
    // ".vcf.gz" is 7 characters
    int fd = mkstemps(tmpl, 7);
    if (fd < 0) {
        std::perror("mkstemps failed");
        return false;
    }
    close(fd);

    out_gz_path = tmpl;
    out_tbi_path = out_gz_path + ".tbi";

    BGZF* fp = bgzf_open(out_gz_path.c_str(), "w");
    if (!fp) {
        std::cerr << "Failed to open BGZF file for writing: " << out_gz_path << "\n";
        return false;
    }

    ssize_t written = bgzf_write(fp, vcf_text.data(), vcf_text.size());
    if (bgzf_close(fp) < 0 || written < 0 || static_cast<size_t>(written) != vcf_text.size()) {
        std::cerr << "Failed to write BGZF content to: " << out_gz_path << "\n";
        return false;
    }

    // Build standard VCF tabix index (min_shift = 0 uses default bin layout)
    if (tbx_index_build(out_gz_path.c_str(), 0, &tbx_conf_vcf) != 0) {
        std::cerr << "Failed to build tabix index for: " << out_gz_path << "\n";
        return false;
    }

    return true;
}

void cleanup_files(const std::string& gz0, const std::string& tbi0,
                   const std::string& gz1, const std::string& tbi1) {
    std::error_code ec;
    fs::remove(gz0, ec);
    fs::remove(tbi0, ec);
    fs::remove(gz1, ec);
    fs::remove(tbi1, ec);
}

constexpr const char* kVcfHeader =
    "##fileformat=VCFv4.2\n"
    "##contig=<ID=chr1,length=10000>\n"
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n";

}  // namespace

int main() {
    // Reader 0 has variants at 100 and 500 (missing 200)
    std::string vcf0 = std::string(kVcfHeader) +
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\n"
        "chr1\t500\t.\tC\tT\t.\tPASS\t.\n";

    // Reader 1 has variants at 100, 200, and 500
    std::string vcf1 = std::string(kVcfHeader) +
        "chr1\t100\t.\tA\tG\t.\tPASS\t.\n"
        "chr1\t200\t.\tG\tA\t.\tPASS\t.\n"
        "chr1\t500\t.\tC\tT\t.\tPASS\t.\n";

    std::string gz0, tbi0, gz1, tbi1;
    if (!write_indexed_vcf_gz(vcf0, gz0, tbi0) || !write_indexed_vcf_gz(vcf1, gz1, tbi1)) {
        cleanup_files(gz0, tbi0, gz1, tbi1);
        return 1;
    }

    bcf_srs_t* sr = bcf_sr_init();
    if (!sr) {
        std::cerr << "Failed to allocate bcf_srs_t\n";
        cleanup_files(gz0, tbi0, gz1, tbi1);
        return 1;
    }

    // Required when synchronizing multiple readers
    sr->require_index = 1;

    if (!bcf_sr_add_reader(sr, gz0.c_str()) || !bcf_sr_add_reader(sr, gz1.c_str())) {
        std::cerr << "Failed to add one or both readers\n";
        bcf_sr_destroy(sr);
        cleanup_files(gz0, tbi0, gz1, tbi1);
        return 1;
    }

    int step = 0;
    while (bcf_sr_next_line(sr) > 0) {
        ++step;

        hts_pos_t sync_pos = -1;
        for (int i = 0; i < sr->nreaders; ++i) {
            if (bcf_sr_has_line(sr, i)) {
                sync_pos = bcf_sr_get_line(sr, i)->pos + 1;
                break;
            }
        }

        std::cout << "=== Step " << step << " (sync pos=" << sync_pos << ") ===\n";

        for (int i = 0; i < sr->nreaders; ++i) {
            int has_line = bcf_sr_has_line(sr, i);
            int reg_done = bcf_sr_region_done(sr, i);
            int nbuf = sr->readers[i].nbuffer;

            std::cout << "  Reader " << i
                      << ": has_line=" << has_line
                      << ", region_done=" << reg_done
                      << ", nbuffer=" << nbuf;

            if (has_line) {
                bcf1_t* rec = bcf_sr_get_line(sr, i);
                std::cout << ", active_pos=" << (rec->pos + 1);
            }
            std::cout << "\n";
        }
    }

    bcf_sr_destroy(sr);
    cleanup_files(gz0, tbi0, gz1, tbi1);
    return 0;
}