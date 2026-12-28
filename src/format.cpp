#include "format.hpp"
#include "solver.hpp"

#include <cstdint>
#include <cstring>
#include <iomanip>
#include <sstream>
#include <gmp.h>

static const char* SUB_DIGITS[10] = {
    "\xE2\x82\x80", "\xE2\x82\x81", "\xE2\x82\x82", "\xE2\x82\x83", "\xE2\x82\x84",
    "\xE2\x82\x85", "\xE2\x82\x86", "\xE2\x82\x87", "\xE2\x82\x88", "\xE2\x82\x89"
};

std::string to_string_bigint(const BigInt& n) {
    char* raw = mpz_get_str(nullptr, 10, n.z);
    std::string out(raw ? raw : "0");
    void (*free_fn)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &free_fn);
    if (raw && free_fn) free_fn(raw, std::strlen(raw) + 1);
    return out;
}

std::string format_cell(const std::string& s, bool& is_bin) {
    if (s.empty()) {
        is_bin = false;
        return "";
    }
    std::string slips;
    for (char c : s) {
        if (c != '0' && c != '1') slips.push_back(c);
    }
    if (!slips.empty()) {
        is_bin = false;
        return "(" + slips + ")";
    }
    is_bin = true;
    mpz_t val;
    mpz_init_set_ui(val, 0);
    for (char c : s) {
        mpz_mul_2exp(val, val, 1);
        if (c == '1') mpz_add_ui(val, val, 1);
    }
    char* raw = mpz_get_str(nullptr, 10, val);
    std::string d(raw ? raw : "0");
    void (*free_fn)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &free_fn);
    if (raw && free_fn) free_fn(raw, std::strlen(raw) + 1);
    mpz_clear(val);

    std::string out;
    int len = static_cast<int>(d.size());
    for (int i = 0; i < len; ++i) {
        if (i > 0 && (len - i) % 3 == 0) out.push_back(' ');
        out.push_back(d[i]);
    }
    return out;
}

std::string to_hybrid_gap(const std::string& s, size_t& vis_len) {
    std::string out;
    vis_len = 0;

    size_t i = 0;
    while (i < s.size() && s[i] != '1') ++i;
    if (i < s.size()) ++i; // advance past leading '1'

    while (i < s.size()) {
        size_t zeros = 0;
        while (i < s.size() && s[i] == '0') { ++zeros; ++i; }
        if (i < s.size() && s[i] == '1') {
            if (zeros < 10) {
                out.push_back(static_cast<char>('0' + zeros));
                ++vis_len;
            } else if (zeros < 36) {
                out.push_back(static_cast<char>('a' + (zeros - 10)));
                ++vis_len;
            } else if (zeros < 62) {
                out.push_back(static_cast<char>('A' + (zeros - 36)));
                ++vis_len;
            } else {
                std::string z = std::to_string(zeros);
                for (char d : z) { out += SUB_DIGITS[d - '0']; ++vis_len; }
            }
            ++i; // consume closing '1' of this gap
        }
    }
    return out;
}

std::string to_zero_run(const std::string& s, size_t& vis_len) {
    std::string out;
    vis_len = 0;
    size_t i = 0;
    while (i < s.size()) {
        if (s[i] != '0') {
            out.push_back(s[i++]);
            ++vis_len;
        } else {
            size_t zeros = 0;
            while (i < s.size() && s[i] == '0') { ++zeros; ++i; }
            if (zeros == 1) {
                out.push_back('0');
                ++vis_len;
            } else {
                std::string z = std::to_string(zeros);
                for (char d : z) { out += SUB_DIGITS[d - '0']; ++vis_len; }
            }
        }
    }
    return out;
}

std::string format_duration(double secs) {
    if (secs < 0.0) secs = 0.0;
    uint64_t total = static_cast<uint64_t>(secs);
    uint64_t d = total / 86400;
    total %= 86400;
    uint64_t h = total / 3600;
    total %= 3600;
    uint64_t m = total / 60;
    uint64_t s = total % 60;

    bool shown = false;
    std::ostringstream oss;

    auto push_unit = [&](uint64_t v, int width, char sep, bool has_sep, bool force_value) {
        std::string num;
        if (v == 0 && !shown && !force_value) {
            num.assign(width, ' ');
        } else {
            std::ostringstream n;
            n << std::setfill(shown ? '0' : ' ') << std::setw(width) << v;
            num = n.str();
            shown = true;
        }
        oss << num;
        if (has_sep) {
            oss << (shown ? sep : ' ');
        }
    };

    push_unit(d, 3, ' ', true,  false);
    push_unit(h, 2, ':', true,  false);
    push_unit(m, 2, ':', true,  false);
    push_unit(s, 2, ' ', false, true);

    return oss.str();
}
