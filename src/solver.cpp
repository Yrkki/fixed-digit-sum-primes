#include "solver.hpp"
#include "format.hpp"

#include <algorithm>
#include <chrono>
#include <omp.h>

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
        mpz_add_ui(next_val.z, next_val.z, static_cast<unsigned long>(d));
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
            mpz_add_ui(next_val.z, next_val.z, static_cast<unsigned long>(rem_sum));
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
        mpz_add_ui(child_val.z, child_val.z, static_cast<unsigned long>(d));
        dfs_collect(rem_len - 1, rem_sum - d, child_val, next_mods, out, next_val);
    }
}

std::string solve_cell(int n, int s,
                       const TargetShape& shape,
                       std::map<std::pair<int, int>, CacheEntry>& cache,
                       std::ofstream& cache_out,
                       std::ofstream& logf) {
    if (s == 1 || s == 6 || s == 9) return "";
    if (s > 3 && s % 3 == 0) return "";
    if (s == 3 && n > 1) return "";
    if (s == 2 && n > 3) return "";

    auto it = cache.find({n, s});
    if (it != cache.end()) {
        write_log_row(logf, n, s, it->second.cnt, it->second.upper_mid, it->second.secs, shape);
        return it->second.upper_mid;
    }

    if (n == 1) {
        if (s == 3 || s == 5 || s == 7) {
            CacheEntry e{1, std::to_string(s), 0.0};
            cache[{n, s}] = e;
            append_cache(cache_out, n, s, e);
            write_log_row(logf, n, s, e.cnt, e.upper_mid, e.secs, shape);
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
    write_log_row(logf, n, s, e.cnt, e.upper_mid, e.secs, shape);
    return e.upper_mid;
}
