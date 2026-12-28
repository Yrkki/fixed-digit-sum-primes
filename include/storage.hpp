#pragma once

#include "config.hpp"

#include <cstddef>
#include <filesystem>
#include <fstream>
#include <map>
#include <string>
#include <utility>

/**
 * @brief Cached result for a single (n, s) cell in cache/cache.tsv.
 */
struct CacheEntry {
    size_t cnt;             ///< Total number of primes found for (n, s).
    std::string upper_mid;  ///< Decimal string of the upper-middle prime.
    double secs;            ///< Compute time in seconds.
};

/**
 * @brief Self-healing guard that truncates any incomplete trailing line lacking '\n'.
 *
 * Protects cache/cache.tsv from partial writes left behind after a container reset or SIGKILL.
 *
 * @param p Path to the file to inspect and trim if needed.
 */
void trim_to_last_newline(const std::filesystem::path& p);

/**
 * @brief Loads cached (n, s) entries from a TSV file into an in-memory map.
 *
 * @param path Path to the cache TSV file.
 * @return Map keyed by {n, s} containing loaded CacheEntry records.
 */
std::map<std::pair<int, int>, CacheEntry> load_cache(const std::string& path);

/**
 * @brief Appends a single computed cell record to the cache TSV stream.
 *
 * @param cache_out Open append stream to cache/cache.tsv.
 * @param n         Digit length.
 * @param s         Digit sum.
 * @param e         Computed CacheEntry to persist.
 */
void append_cache(std::ofstream& cache_out, int n, int s, const CacheEntry& e);

/**
 * @brief Writes the formatted header and separator lines to crunch.log.
 *
 * @param logf  Output stream for crunch.log.
 * @param shape Active target shape (drives dynamic column widths).
 */
void write_log_header(std::ofstream& logf, const TargetShape& shape);

/**
 * @brief Writes a single formatted row to crunch.log.
 *
 * @param logf  Output stream for crunch.log.
 * @param n     Digit length.
 * @param s     Digit sum.
 * @param cnt   Total prime count for (n, s).
 * @param str   Raw decimal string of the upper-middle prime.
 * @param secs  Compute duration in seconds.
 * @param shape Active target shape (drives dynamic column widths).
 */
void write_log_row(std::ofstream& logf, int n, int s, size_t cnt,
                   const std::string& str, double secs, const TargetShape& shape);
