#include "io/pace_io.h"

#include <cctype>
#include <algorithm>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

#include "io/newick.h"

namespace {

std::string trim(const std::string& s) {
    size_t a = 0;
    while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
    size_t b = s.size();
    while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
    return s.substr(a, b - a);
}

int max_leaf_label(const std::string& a, const std::string& b) {
    int best = 0;
    for (const std::string* text : {&a, &b}) {
        for (size_t i = 0; i < text->size();) {
            if (!std::isdigit(static_cast<unsigned char>((*text)[i]))) {
                ++i;
                continue;
            }
            int value = 0;
            while (i < text->size() &&
                   std::isdigit(static_cast<unsigned char>((*text)[i]))) {
                value = value * 10 + ((*text)[i] - '0');
                ++i;
            }
            best = std::max(best, value);
        }
    }
    return best;
}

}  // namespace

Instance read_instance(std::istream& in) {
    std::vector<std::string> lines;
    std::string line;
    while (std::getline(in, line)) {
        line = trim(line);
        if (line.empty()) continue;
        if (line.rfind("#s", 0) == 0) continue;
        lines.push_back(line);
    }
    if (lines.empty()) throw std::runtime_error("empty input");

    int n = 0;
    size_t start = 0;
    if (lines[0].rfind("#p", 0) == 0) {
        std::stringstream ss(lines[0]);
        std::string hash;
        int trees = 0;
        ss >> hash >> trees >> n;
        if (hash != "#p" || trees != 2 || n <= 0) {
            throw std::runtime_error("expected header: #p 2 n");
        }
        start = 1;
    }
    if (lines.size() < start + 2) throw std::runtime_error("expected two trees");

    if (n == 0) n = max_leaf_label(lines[start], lines[start + 1]);
    if (n <= 0) throw std::runtime_error("could not infer leaf count");

    Instance instance;
    instance.n = n;
    instance.t1 = parse_newick_tree_h45_order(lines[start], n);
    instance.t2 = parse_newick_tree_h45_order(lines[start + 1], n);
    return instance;
}
