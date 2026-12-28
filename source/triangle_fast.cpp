#include <iostream>
#include <iomanip>
#include <fstream>
#include <sstream>
#include <vector>
#include <string>
#include <map>
#include <cstdint>
#include <cstring>
#include <algorithm>
#include <chrono>
#include <filesystem>
#include <gmp.h>
#include <omp.h>

// Primes 7..199 for incremental modular rejection during recursion
static const uint64_t SMALL_P[] = {
    7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199
};
static const int N_SMALL_P = sizeof(SMALL_P) / sizeof(SMALL_P[0]);

struct BigInt {
    mpz_t z;
    BigInt() { mpz_init(z); }
    explicit BigInt(unsigned long v) { mpz_init_set_ui(z, v); }
    BigInt(const BigInt& o) { mpz_init_set(z, o.z); }
    BigInt& operator=(const BigInt& o) {
        if (this != &o) mpz_set(z, o.z);
        return *this;
    }
    BigInt(BigInt&& o) noexcept {
        mpz_init(z);
        mpz_swap(z, o.z);
    }
    BigInt& operator=(BigInt&& o) noexcept {
        if (this != &o) mpz_swap(z, o.z);
        return *this;
    }
    ~BigInt() { mpz_clear(z); }
};

struct Prefix {
    int rem_len;
    int rem_sum;
    BigInt val;
    uint64_t mods[N_SMALL_P];
};

struct CacheEntry {
    size_t cnt;
    std::string upper_mid;
    double secs;
};

std::string to_string_bigint(const BigInt& n) {
    char* raw = mpz_get_str(nullptr, 10, n.z);
    std::string out(raw ? raw : "0");
    void (*free_fn)(void*, size_t);
    mp_get_memory_functions(nullptr, nullptr, &free_fn);
    if (raw && free_fn) free_fn(raw, std::strlen(raw) + 1);
    return out;
}

// Formats either "(xy)" (is_bin = false) or space-separated decimal (is_bin = true)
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
    int len = (int)d.size();
    for (int i = 0; i < len; ++i) {
        if (i > 0 && (len - i) % 3 == 0) out.push_back(' ');
        out.push_back(d[i]);
    }
    return out;
}

std::string to_hybrid_gap(const std::string& s, size_t& vis_len) {
    static const char* SUB[10] = {
        "\xE2\x82\x80", "\xE2\x82\x81", "\xE2\x82\x82", "\xE2\x82\x83", "\xE2\x82\x84",
        "\xE2\x82\x85", "\xE2\x82\x86", "\xE2\x82\x87", "\xE2\x82\x88", "\xE2\x82\x89"
    };
    std::string out;
    vis_len = 0;

    size_t i = 0;
    // Advance past the leading '1' (for pure-binary strings, digits are strictly '0'/'1')
    while (i < s.size() && s[i] != '1') ++i;
    if (i < s.size()) ++i;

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
                for (char d : z) { out += SUB[d - '0']; ++vis_len; }
            }
            ++i; // consume the closing '1' of this gap
        }
    }
    return out;
}

std::string to_zero_run(const std::string& s, size_t& vis_len) {
    static const char* SUB[10] = {
        "\xE2\x82\x80", "\xE2\x82\x81", "\xE2\x82\x82", "\xE2\x82\x83", "\xE2\x82\x84",
        "\xE2\x82\x85", "\xE2\x82\x86", "\xE2\x82\x87", "\xE2\x82\x88", "\xE2\x82\x89"
    };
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
                for (char d : z) { out += SUB[d - '0']; ++vis_len; }
            }
        }
    }
    return out;
}

void build_prefixes(int rem_len, int rem_sum, const BigInt& current, const uint64_t mods[N_SMALL_P],
                    int split_depth, std::vector<Prefix>& out) {
    if (split_depth == 0 || rem_len <= 1) {
        Prefix p;
        p.rem_len = rem_len;
        p.rem_sum = rem_sum;
        p.val = current;
        for (int i = 0; i < N_SMALL_P; ++i) p.mods[i] = mods[i];
        out.push_back(std::move(p));
        return;
    }
    int start = (mpz_cmp_ui(current.z, 0) == 0) ? 1 : 0;
    int end = std::min(9, rem_sum - 1);
    uint64_t next_mods[N_SMALL_P];
    BigInt next_val;
    for (int d = start; d <= end; ++d) {
        for (int i = 0; i < N_SMALL_P; ++i) {
            next_mods[i] = (mods[i] * 10 + d) % SMALL_P[i];
        }
        mpz_mul_ui(next_val.z, current.z, 10);
        mpz_add_ui(next_val.z, next_val.z, (unsigned long)d);
        build_prefixes(rem_len - 1, rem_sum - d, next_val, next_mods, split_depth - 1, out);
    }
}

void dfs_collect(int rem_len, int rem_sum, const BigInt& current, const uint64_t mods[N_SMALL_P],
                 std::vector<BigInt>& out, BigInt& next_val) {
    if (rem_len == 1) {
        if (rem_sum == 1 || rem_sum == 3 || rem_sum == 7 || rem_sum == 9) {
            for (int i = 0; i < N_SMALL_P; ++i) {
                if ((mods[i] * 10 + rem_sum) % SMALL_P[i] == 0) return;
            }
            mpz_mul_ui(next_val.z, current.z, 10);
            mpz_add_ui(next_val.z, next_val.z, (unsigned long)rem_sum);
            if (mpz_probab_prime_p(next_val.z, 15) > 0) {
                out.push_back(next_val);
            }
        }
        return;
    }
    int start = (mpz_cmp_ui(current.z, 0) == 0) ? 1 : 0;
    int end = std::min(9, rem_sum - 1);
    uint64_t next_mods[N_SMALL_P];
    BigInt child_val;
    for (int d = start; d <= end; ++d) {
        for (int i = 0; i < N_SMALL_P; ++i) {
            next_mods[i] = (mods[i] * 10 + d) % SMALL_P[i];
        }
        mpz_mul_ui(child_val.z, current.z, 10);
        mpz_add_ui(child_val.z, child_val.z, (unsigned long)d);
        dfs_collect(rem_len - 1, rem_sum - d, child_val, next_mods, out, next_val);
    }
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

    push_unit(d, 3, ' ', true,  false); // "   " + " "  (or "  1 ")
    push_unit(h, 2, ':', true,  false); // "  "  + " "  (or " 2:")
    push_unit(m, 2, ':', true,  false); // "  "  + " "  (or "05:")
    push_unit(s, 2, ' ', false, true);  // " 5" when nothing before it, "05" after ':'

    return oss.str();
}

void write_log_row(std::ofstream& logf, int n, int s, size_t cnt, const std::string& str, double secs) {
    bool is_bin = false;
    std::string res = format_cell(str, is_bin);

    const size_t H_W = 12;
    size_t hlen = 0;
    std::string hrun = is_bin ? to_hybrid_gap(str, hlen) : "";
    std::string hpad = (hlen < H_W) ? std::string(H_W - hlen, ' ') : "";

    size_t zlen = 0;
    std::string zrun = to_zero_run(str, zlen);
    const size_t Z_W = 24; // comfortably fits 50-digit sparse strings
    std::string zpad = (zlen < Z_W) ? std::string(Z_W - zlen, ' ') : "";

    logf << std::right
         << std::setw(2)  << n << " | "
         << std::setw(2)  << s << " | "
         << std::setw(9)  << cnt << " | "
         << (is_bin ? std::right : std::left)
         << std::setw(21) << res << " | "
         << hpad << hrun << " | "
         << zpad << zrun << " | "
         << std::right
         << std::setw(50) << str << " | "
         << std::setw(12) << (secs < 1.0 ? " " : format_duration(secs)) << std::endl;
}

static void trim_to_last_newline(const std::filesystem::path& p) {
  if (!std::filesystem::exists(p)) return;
  std::fstream f(p, std::ios::in | std::ios::out | std::ios::binary);
  if (!f) return;

  f.seekg(0, std::ios::end);
  std::streamoff size = f.tellg();
  if (size <= 0) return;

  std::streamoff pos = size - 1;
  char ch = 0;
  while (pos >= 0) {
    f.seekg(pos);
    f.get(ch);
    if (ch == '\n') break;
    --pos;
  }

  if (pos < size - 1) {
    std::filesystem::resize_file(p, static_cast<std::uintmax_t>(pos + 1));
  }
}

std::map<std::pair<int,int>, CacheEntry> load_cache(const std::string& path) {
    std::map<std::pair<int,int>, CacheEntry> cache;
    std::ifstream in(path);
    int n, s;
    CacheEntry e;
    while (in >> n >> s >> e.cnt >> e.upper_mid >> e.secs) {
        cache[{n, s}] = e;
    }
    return cache;
}

void append_cache(std::ofstream& cache_out, int n, int s, const CacheEntry& e) {
    cache_out << n << '\t' << s << '\t' << e.cnt << '\t'
              << e.upper_mid << '\t' << std::fixed << std::setprecision(4) << e.secs << std::endl;
}

std::string solve_cell(int n, int s,
                       std::map<std::pair<int,int>, CacheEntry>& cache,
                       std::ofstream& cache_out,
                       std::ofstream& logf) {
    if (s == 1 || s == 6 || s == 9) return "";
    if (s == 3 && n > 1) return "";
    if (s == 2 && n > 3) return "";

    auto it = cache.find({n, s});
    if (it != cache.end()) {
        write_log_row(logf, n, s, it->second.cnt, it->second.upper_mid, it->second.secs);
        return it->second.upper_mid;
    }

    if (n == 1) {
        if (s == 3 || s == 5 || s == 7) {
            CacheEntry e{1, std::to_string(s), 0.0};
            cache[{n, s}] = e;
            append_cache(cache_out, n, s, e);
            write_log_row(logf, n, s, e.cnt, e.upper_mid, e.secs);
            return e.upper_mid;
        }
        return "";
    }

    auto t0 = std::chrono::steady_clock::now();
    uint64_t zero_mods[N_SMALL_P] = {0};
    std::vector<Prefix> prefixes;
    int split_depth = std::min(4, std::max(1, n - 2));
    BigInt zero(0);
    build_prefixes(n, s, zero, zero_mods, split_depth, prefixes);

    std::vector<std::vector<BigInt>> buckets(prefixes.size());

    #pragma omp parallel
    {
        BigInt scratch;
        #pragma omp for schedule(dynamic, 1)
        for (size_t i = 0; i < prefixes.size(); ++i) {
            dfs_collect(prefixes[i].rem_len, prefixes[i].rem_sum, prefixes[i].val,
                        prefixes[i].mods, buckets[i], scratch);
        }
    }

    size_t total = 0;
    for (const auto& b : buckets) total += b.size();
    if (total == 0) return "";

    size_t target = total / 2;
    BigInt upper_mid(0);
    for (const auto& b : buckets) {
        if (target < b.size()) {
            upper_mid = b[target];
            break;
        }
        target -= b.size();
    }

    auto t1 = std::chrono::steady_clock::now();
    double secs = std::chrono::duration<double>(t1 - t0).count();
    CacheEntry e{total, to_string_bigint(upper_mid), secs};
    cache[{n, s}] = e;
    append_cache(cache_out, n, s, e);
    write_log_row(logf, n, s, e.cnt, e.upper_mid, e.secs);
    return e.upper_mid;
}

int main() {
    std::filesystem::create_directories("cache");
    trim_to_last_newline("cache/cache.tsv");
    auto cache = load_cache("cache/cache.tsv");
    std::ofstream cache_out("cache/cache.tsv", std::ios::app);

    std::filesystem::create_directories("logs");
    std::ofstream logf("logs/crunch.log");
    std::ofstream resf_hybrid("logs/triangle_results.log");
    std::ofstream resf_compact("logs/triangle_results_compact.log");
    std::ofstream resf_dec("logs/triangle_results_decimal.log");
    
    // 1. Crunch log header
    logf << std::right
         << std::setw(2)  << "n" << " | "
         << std::setw(2)  << "s" << " | "
         << std::setw(9)  << "count" << " | "
         << std::left
         << std::setw(21) << "result" << " | "
         << std::right
         << std::setw(12) << "hybrid" << " | "
         << std::setw(24) << "compact" << " | "
         << std::setw(50) << "upper_mid" << " | "
         << std::setw(12) << "time" << std::endl;
    logf << std::string(2, '-')  << "-+-"
         << std::string(2, '-')  << "-+-"
         << std::string(9, '-')  << "-+-"
         << std::string(21, '-') << "-+-"
         << std::string(12, '-') << "-+-"
         << std::string(24, '-') << "-+-"
         << std::string(50, '-') << "-+-"
         << std::string(12, '-') << std::endl;

    // 2. Fixed-width triangle table header (active cols widened to 21)
    const int n_w = 2;
    const int col_w[10] = {3, 3, 3, 21, 21, 3, 21, 21, 3, 21};

    auto print_hybrid = [&](const std::string& line) {
        std::cout << line << std::endl;
        resf_hybrid << line << std::endl;
    };

    std::ostringstream hdr, sep;
    hdr << std::right << std::setw(n_w) << "n";
    sep << std::string(n_w, '-');
    for (int s = 1; s <= 10; ++s) {
        hdr << " | " << std::right << std::setw(col_w[s - 1]) << ("s=" + std::to_string(s));
        sep << "-+-" << std::string(col_w[s - 1], '-');
    }
    print_hybrid(hdr.str());
    print_hybrid(sep.str());
    resf_compact << hdr.str() << std::endl;
    resf_compact << sep.str() << std::endl;
    resf_dec << hdr.str() << std::endl;
    resf_dec << sep.str() << std::endl;

    // 3. Stream row by row until 5 pure-binary hits on s=10 (safety cap n<=50)
    const int TARGET_S10_BINARIES = 5;
    const int TARGET_N = 50;

    int s10_binaries = 0;

    for (int n = 1; n <= TARGET_N; ++n) {
        std::ostringstream row_hybrid, row_compact, row_dec;
        row_hybrid  << std::right << std::setw(n_w) << n;
        row_compact << std::right << std::setw(n_w) << n;
        row_dec     << std::right << std::setw(n_w) << n;

        for (int s = 1; s <= 10; ++s) {
            std::string str = solve_cell(n, s, cache, cache_out, logf);
            bool is_bin = false;
            std::string cell_dec = format_cell(str, is_bin);
            if (s == 10 && is_bin) ++s10_binaries;

            // Original decimal table -> triangle_results_decimal.log
            row_dec << " | " << (is_bin ? std::right : std::left)
                    << std::setw(col_w[s - 1]) << cell_dec;

            if (is_bin) {
                size_t w = static_cast<size_t>(col_w[s - 1]);

                // Compact zero-run table -> triangle_results_compact.log
                size_t zlen = 0;
                std::string zrun = to_zero_run(str, zlen);
                std::string zpad = (zlen < w) ? std::string(w - zlen, ' ') : "";
                row_compact << " | " << zpad << zrun;

                // Hybrid super-compact table -> console + triangle_results.log
                size_t hlen = 0;
                std::string hrun = to_hybrid_gap(str, hlen);
                std::string hpad = (hlen < w) ? std::string(w - hlen, ' ') : "";
                row_hybrid << " | " << hpad << hrun;
            } else {
                row_compact << " | " << std::left
                            << std::setw(col_w[s - 1]) << cell_dec;
                row_hybrid  << " | " << std::left
                            << std::setw(col_w[s - 1]) << cell_dec;
            }
        }
        print_hybrid(row_hybrid.str());
        resf_compact << row_compact.str() << std::endl;
        resf_dec << row_dec.str() << std::endl;

        if (s10_binaries >= TARGET_S10_BINARIES) {
            std::cout << "\nReached " << s10_binaries << " pure-binary hits for s=10 at n=" << n << "." << std::endl;
            break;
        }
    }

    return 0;
}
