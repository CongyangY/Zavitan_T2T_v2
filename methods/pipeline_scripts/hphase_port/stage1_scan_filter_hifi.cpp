// Single-pass C++17 PacBio HiFi internal/terminal SMRTbell adapter & C2 primer scanner/filter.
// Matches HiFiAdapterFilt (pacbio_vectors_db) criteria:
//   - NGB00972.1 (45 bp blunt/overhang SMRTbell adapter, fwd + revcomp): match >= 44 bp at >= 97% id (<= 1 edit)
//   - NGB00973.1 (35 bp C2 primer, fwd + revcomp): match >= 34 bp at >= 97% id (<= 1 edit)
// Pigeonhole guarantee: any match of >=34 bp with <=1 edit contains at least one exact 16-mer seed.
#include <algorithm>
#include <array>
#include <cctype>
#include <cstdint>
#include <cstring>
#include <fstream>
#include <iostream>
#include <string>
#include <string_view>
#include <unordered_map>
#include <vector>

namespace {

using u64 = std::uint64_t;
constexpr int K = 16;
constexpr u64 KMASK = (1ULL << (2 * K)) - 1;

struct Target {
    std::string seq;
    int min_len;
    int max_edits;
};

struct SeedHit {
    int target_idx;
    int target_pos;
};

constexpr std::array<int, 256> make_codes() {
    std::array<int, 256> c{};
    for (auto& v : c) v = -1;
    c['A'] = 0; c['a'] = 0;
    c['C'] = 1; c['c'] = 1;
    c['G'] = 2; c['g'] = 2;
    c['T'] = 3; c['t'] = 3;
    return c;
}
constexpr auto CODES = make_codes();

// Check if pattern P[0..m) matches read S near `s_anchor` (aligned to P[p_anchor])
// with aligned span >= min_len and edit distance <= 1 (mismatch or 1-bp indel).
bool matches_within_one_edit(std::string_view S, std::string_view P, int s_anchor, int p_anchor, int min_len) {
    const int n = static_cast<int>(S.size());
    const int m = static_cast<int>(P.size());
    // Allow start offset shift of -1, 0, +1 due to at most 1 indel before anchor
    for (int shift = -1; shift <= 1; ++shift) {
        const int s0 = s_anchor - p_anchor + shift;
        // Try trimmed pattern intervals [p_lo, p_hi) of length >= min_len
        for (int p_lo = 0; p_lo <= m - min_len; ++p_lo) {
            for (int p_hi = m; p_hi - p_lo >= min_len; --p_hi) {
                const int sub_m = p_hi - p_lo;
                const int r0 = s0 + p_lo;
                if (r0 < 0) continue;
                // Case 1: 0 indels, <= 1 substitution over length sub_m
                if (r0 + sub_m <= n) {
                    int mism = 0;
                    for (int i = 0; i < sub_m && mism <= 1; ++i) {
                        mism += (std::toupper(static_cast<unsigned char>(S[r0 + i])) != P[p_lo + i]);
                    }
                    if (mism <= 1) return true;
                }
                // Case 2: 1 deletion in read (read span sub_m - 1, pattern span sub_m)
                if (sub_m - 1 >= min_len && r0 + sub_m - 1 <= n) {
                    int pref = 0;
                    while (pref < sub_m - 1 &&
                           std::toupper(static_cast<unsigned char>(S[r0 + pref])) == P[p_lo + pref]) {
                        ++pref;
                    }
                    int suff = 0;
                    while (suff < (sub_m - 1 - pref) &&
                           std::toupper(static_cast<unsigned char>(S[r0 + sub_m - 2 - suff])) == P[p_hi - 1 - suff]) {
                        ++suff;
                    }
                    if (pref + suff >= sub_m - 1) return true;
                }
                // Case 3: 1 insertion in read (read span sub_m + 1, pattern span sub_m)
                if (r0 + sub_m + 1 <= n) {
                    int pref = 0;
                    while (pref < sub_m &&
                           std::toupper(static_cast<unsigned char>(S[r0 + pref])) == P[p_lo + pref]) {
                        ++pref;
                    }
                    int suff = 0;
                    while (suff < (sub_m - pref) &&
                           std::toupper(static_cast<unsigned char>(S[r0 + sub_m - suff])) == P[p_hi - 1 - suff]) {
                        ++suff;
                    }
                    if (pref + suff >= sub_m) return true;
                }
            }
        }
    }
    return false;
}

}  // namespace

int main(int argc, char** argv) {
    bool scan_only = false;
    std::string blocklist_path;
    for (int i = 1; i < argc; ++i) {
        std::string arg = argv[i];
        if (arg == "--scan-only") {
            scan_only = true;
        } else if (arg == "--blocklist" && i + 1 < argc) {
            blocklist_path = argv[++i];
        } else {
            std::cerr << "Usage: stage1_scan_filter_hifi [--scan-only] --blocklist OUT.txt < in.fq [> clean.fq]\n";
            return 2;
        }
    }
    if (blocklist_path.empty()) {
        std::cerr << "Missing --blocklist OUT.txt\n";
        return 2;
    }

    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    const std::vector<Target> targets = {
        {"ATCTCTCTCTTTTCCTCCTCCTCCGTTGTTGTTGTTGAGAGAGAT", 44, 1},
        {"ATCTCTCTCAACAACAACAACGGAGGAGGAGGAAAAGAGAGAGAT", 44, 1},
        {"AAAAAAAAAAAAAAAAAATTAACGGAGGAGGAGGA", 34, 1},
        {"TCCTCCTCCTCCGTTAATTTTTTTTTTTTTTTTTT", 34, 1},
    };

    std::unordered_map<u64, std::vector<SeedHit>> index;
    for (int ti = 0; ti < static_cast<int>(targets.size()); ++ti) {
        const auto& s = targets[ti].seq;
        u64 w = 0;
        for (int i = 0; i < static_cast<int>(s.size()); ++i) {
            w = ((w << 2) | static_cast<u64>(CODES[static_cast<unsigned char>(s[i])])) & KMASK;
            if (i >= K - 1) {
                index[w].push_back({ti, i - (K - 1)});
            }
        }
    }

    std::ofstream block_out(blocklist_path);
    if (!block_out) {
        std::cerr << "Cannot open blocklist output: " << blocklist_path << '\n';
        return 1;
    }

    std::string header, sequence, separator, quality, id;
    std::uint64_t before = 0, removed = 0, retained_bp = 0;

    while (std::getline(std::cin, header)) {
        ++before;
        if (!std::getline(std::cin, sequence) || !std::getline(std::cin, separator) ||
            !std::getline(std::cin, quality)) {
            std::cerr << "Truncated FASTQ at record " << before << '\n';
            return 1;
        }
        if (!header.empty() && header.back() == '\r') header.pop_back();
        if (!sequence.empty() && sequence.back() == '\r') sequence.pop_back();
        if (!separator.empty() && separator.back() == '\r') separator.pop_back();
        if (!quality.empty() && quality.back() == '\r') quality.pop_back();

        if (header.empty() || header.front() != '@' || separator.empty() || separator.front() != '+' ||
            sequence.empty() || sequence.size() != quality.size()) {
            std::cerr << "Malformed four-line FASTQ at record " << before << '\n';
            return 1;
        }

        bool contaminated = false;
        u64 rolling = 0;
        int valid = 0;
        for (int i = 0; i < static_cast<int>(sequence.size()) && !contaminated; ++i) {
            const int c = CODES[static_cast<unsigned char>(sequence[i])];
            if (c < 0) {
                valid = 0;
                continue;
            }
            rolling = ((rolling << 2) | static_cast<u64>(c)) & KMASK;
            if (++valid >= K) {
                auto it = index.find(rolling);
                if (it != index.end()) {
                    const int s_pos = i - (K - 1);
                    for (const auto& hit : it->second) {
                        const auto& t = targets[hit.target_idx];
                        if (matches_within_one_edit(sequence, t.seq, s_pos, hit.target_pos, t.min_len)) {
                            contaminated = true;
                            break;
                        }
                    }
                }
            }
        }

        if (contaminated) {
            ++removed;
            const auto sep = header.find_first_of(" \t");
            id.assign(header, 1, (sep == std::string::npos ? header.size() : sep) - 1);
            block_out << id << '\n';
            continue;
        }

        retained_bp += sequence.size();
        if (!scan_only) {
            std::cout << header << '\n' << sequence << '\n' << separator << '\n' << quality << '\n';
        }
    }

    block_out.flush();
    if (!scan_only) std::cout.flush();
    if (std::cin.bad() || !block_out || (!scan_only && !std::cout) || before == 0) {
        std::cerr << "FASTQ stream failed or was empty\n";
        return 1;
    }
    std::cerr << before << '\t' << removed << '\t' << (before - removed) << '\t' << retained_bp << '\n';
    return 0;
}
