// Stream four-line PacBio FASTQ records, excluding exact read identifiers.
#include <cstdint>
#include <fstream>
#include <iostream>
#include <string>
#include <unordered_set>

int main(int argc, char** argv) {
    if (argc != 2) {
        std::cerr << "Usage: stage1_filter_hifi BLOCKLIST < input.fastq > clean.fastq\n";
        return 2;
    }
    std::ios::sync_with_stdio(false);
    std::cin.tie(nullptr);

    std::ifstream blocklist(argv[1]);
    if (!blocklist) {
        std::cerr << "Cannot open blocklist: " << argv[1] << '\n';
        return 1;
    }
    std::unordered_set<std::string> blocked;
    std::string id;
    while (blocklist >> id) blocked.insert(id);
    if (blocklist.bad()) {
        std::cerr << "Unreadable blocklist\n";
        return 1;
    }

    std::string header, sequence, separator, quality;
    std::uint64_t before = 0, removed = 0, retained_bp = 0;
    while (std::getline(std::cin, header)) {
        ++before;
        if (!std::getline(std::cin, sequence) || !std::getline(std::cin, separator) ||
            !std::getline(std::cin, quality) || header.empty() || header.front() != '@' ||
            separator.empty() || separator.front() != '+' || sequence.empty() || sequence.size() != quality.size()) {
            std::cerr << "Malformed four-line FASTQ at record " << before << '\n';
            return 1;
        }

        id.assign(header, 1, header.find_first_of(" \t\r") - 1);
        if (blocked.count(id)) {
            ++removed;
            continue;
        }
        retained_bp += sequence.size() - (sequence.back() == '\r');
        std::cout << header << '\n' << sequence << '\n' << separator << '\n' << quality << '\n';
    }
    std::cout.flush();
    if (std::cin.bad() || !std::cout || before == 0) {
        std::cerr << "FASTQ stream failed or was empty\n";
        return 1;
    }
    std::cerr << before << '\t' << removed << '\t' << before - removed << '\t' << retained_bp << '\n';
}
