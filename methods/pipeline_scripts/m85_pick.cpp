// Prefilter large original-coordinate PAFs. The orientation and query-order
// check in competitive_ont.py still sees every alignment containing an anchor.
#include <algorithm>
#include <charconv>
#include <fstream>
#include <iostream>
#include <map>
#include <string>
#include <string_view>
#include <vector>
using namespace std;

int main(int argc, char** argv) {
    if (argc != 2) return 2;
    ios::sync_with_stdio(false);
    cin.tie(nullptr);
    ifstream anchors(argv[1]);
    map<string, vector<int>, less<>> starts;
    string key, seq, strand;
    int lo, hi;
    while (anchors >> key) {
        for (int i = 0; i < 2; ++i) {
            if (!(anchors >> seq >> lo >> hi >> strand) || hi - lo != 2000) return 3;
            starts[seq].push_back(lo);
        }
    }
    if (!anchors.eof() || starts.empty()) return 3;
    for (auto& row : starts) sort(row.second.begin(), row.second.end());

    string line;
    while (getline(cin, line)) {
        string_view row(line), fields[9];
        for (auto& field : fields) {
            auto pos = row.find('\t');
            if (pos == row.npos) return 4;
            field = row.substr(0, pos);
            row.remove_prefix(pos + 1);
        }
        auto it = starts.find(fields[5]);
        if (it == starts.end()) continue;
        auto parse = [](string_view s, int& value) {
            auto end = s.data() + s.size();
            auto result = from_chars(s.data(), end, value);
            return result.ec == errc() && result.ptr == end;
        };
        if (!parse(fields[7], lo) || !parse(fields[8], hi)) return 4;
        const auto& v = it->second;
        auto p = lower_bound(v.begin(), v.end(), lo);
        if (p != v.end() && *p + 2000 <= hi) cout << line << '\n';
    }
    return !cin.eof() || !cout.good();
}
