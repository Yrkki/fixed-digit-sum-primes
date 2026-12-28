#pragma once

#include "config.hpp"
#include "storage.hpp"

#include <cstdint>
#include <fstream>
#include <map>
#include <string>
#include <utility>
#include <vector>
#include <gmp.h>

/**
 * @brief RAII wrapper around GMP's arbitrary-precision @c mpz_t integer.
 */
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

/**
 * @brief Work unit generated at a fixed prefix depth for OpenMP parallel DFS.
 */
struct Prefix {
    int rem_len;               ///< Remaining digits to place.
    int rem_sum;               ///< Remaining digit sum to allocate.
    BigInt val;                ///< Prefix integer value so far.
    uint64_t mods[N_SMALL_P];  ///< Prefix residues modulo SMALL_P[].
};

/**
 * @brief Recursively expands prefixes down to @p split_depth for parallel dispatch.
 *
 * @param rem_len     Remaining digits to place.
 * @param rem_sum     Remaining digit sum.
 * @param current     Current prefix value.
 * @param mods        Current residues modulo SMALL_P[].
 * @param split_depth Remaining recursion depth before emitting a Prefix work unit.
 * @param out         Vector receiving generated Prefix work units.
 */
void build_prefixes(int rem_len, int rem_sum, const BigInt& current, const uint64_t mods[N_SMALL_P],
                    int split_depth, std::vector<Prefix>& out);

/**
 * @brief Depth-first search collecting all probable primes matching a prefix subtree.
 *
 * Applies incremental modular rejection against SMALL_P[] before calling
 * @c mpz_probab_prime_p(..., 15) on each candidate ending in 1, 3, 7, or 9.
 *
 * @param rem_len  Remaining digits to place.
 * @param rem_sum  Remaining digit sum.
 * @param current  Current value.
 * @param mods     Current residues modulo SMALL_P[].
 * @param out      Bucket receiving discovered primes in lexicographical order.
 * @param next_val Reusable scratch BigInt to avoid repeated allocations.
 */
void dfs_collect(int rem_len, int rem_sum, const BigInt& current, const uint64_t mods[N_SMALL_P],
                 std::vector<BigInt>& out, BigInt& next_val);

/**
 * @brief Computes or retrieves from cache the upper-middle prime for cell (n, s).
 *
 * Logs every active cell to @p logf and appends newly computed entries to @p cache_out.
 *
 * @param n         Digit length (row).
 * @param s         Digit sum (column).
 * @param shape     Active run shape (used for dynamic crunch.log column widths).
 * @param cache     In-memory cache map.
 * @param cache_out Append stream to the shared cache TSV.
 * @param logf      Output stream for crunch.log.
 * @return Decimal string of the upper-middle prime, or empty string if the cell is inactive/empty.
 */
std::string solve_cell(int n, int s,
                       const TargetShape& shape,
                       std::map<std::pair<int, int>, CacheEntry>& cache,
                       std::ofstream& cache_out,
                       std::ofstream& logf);
