// jsonmin.hpp
// Minimal reader for the flat integer arrays used by the witness and lift files, and a tiny writer.
// Only what this package needs: locate a key, then collect every integer literal up to the matching
// bracket, ignoring nesting. The shapes are known from the format, so a flat list is enough.
#pragma once

#include <cstdio>
#include <fstream>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace jm {

inline std::string slurp(const std::string& path) {
    std::ifstream f(path);
    if (!f) throw std::runtime_error("cannot open " + path);
    std::ostringstream o;
    o << f.rdbuf();
    return o.str();
}

inline std::vector<unsigned long long> get_uints(const std::string& s, const std::string& key) {
    std::string pat = "\"" + key + "\"";
    size_t p = s.find(pat);
    if (p == std::string::npos) throw std::runtime_error("key not found: " + key);
    p = s.find('[', p);
    if (p == std::string::npos) throw std::runtime_error("no array for key: " + key);
    int depth = 0;
    std::vector<unsigned long long> out;
    for (size_t i = p; i < s.size(); ++i) {
        char c = s[i];
        if (c == '[') ++depth;
        else if (c == ']') { if (--depth == 0) break; }
        else if (c >= '0' && c <= '9') {
            unsigned long long v = 0;
            size_t j = i;
            while (j < s.size() && s[j] >= '0' && s[j] <= '9') { v = v * 10ULL + static_cast<unsigned long long>(s[j] - '0'); ++j; }
            out.push_back(v);
            i = j - 1;
        }
    }
    return out;
}

inline std::vector<long long> get_ints(const std::string& s, const std::string& key) {
    std::string pat = "\"" + key + "\"";
    size_t p = s.find(pat);
    if (p == std::string::npos) throw std::runtime_error("key not found: " + key);
    p = s.find('[', p);
    if (p == std::string::npos) throw std::runtime_error("no array for key: " + key);
    int depth = 0;
    std::vector<long long> out;
    for (size_t i = p; i < s.size(); ++i) {
        char c = s[i];
        if (c == '[') ++depth;
        else if (c == ']') { if (--depth == 0) break; }
        else if ((c >= '0' && c <= '9') || (c == '-' && i + 1 < s.size() && s[i + 1] >= '0' && s[i + 1] <= '9')) {
            bool neg = (c == '-');
            size_t j2 = neg ? i + 1 : i;
            long long v = 0;
            while (j2 < s.size() && s[j2] >= '0' && s[j2] <= '9') { v = v * 10 + (s[j2] - '0'); ++j2; }
            out.push_back(neg ? -v : v);
            i = j2 - 1;
        }
    }
    return out;
}

inline long long get_int(const std::string& s, const std::string& key) {
    std::string pat = "\"" + key + "\"";
    size_t p = s.find(pat);
    if (p == std::string::npos) throw std::runtime_error("key not found: " + key);
    p = s.find(':', p);
    size_t i = p + 1;
    while (i < s.size() && (s[i] == ' ' || s[i] == '\n' || s[i] == '\t')) ++i;
    bool neg = false;
    if (s[i] == '-') { neg = true; ++i; }
    long long v = 0;
    while (i < s.size() && s[i] >= '0' && s[i] <= '9') { v = v * 10 + (s[i] - '0'); ++i; }
    return neg ? -v : v;
}

}   // namespace jm
