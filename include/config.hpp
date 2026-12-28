#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <string>
#include <vector>

/**
 * @brief Defines the target shape of a fixed-digit-sum prime triangle run.
 *
 * Controls the maximum digit sum column, the maximum row length (digit count),
 * and the early-stopping threshold on pure-binary hits in the @c max_s column.
 */
struct TargetShape {
    int max_s;            ///< Maximum digit sum column (columns run 1..max_s).
    int max_n;            ///< Safety cap on digit length n (rows run 1..max_n).
    int target_binaries;  ///< Stop early once column max_s reaches this many pure-binary hits.
};

/**
 * @brief Active run configuration. Edit these three values and re-run to target a new shape.
 */
// inline constexpr TargetShape ACTIVE_SHAPE{10, 50, 5};
// inline constexpr TargetShape ACTIVE_SHAPE{4, 100, 100};
inline constexpr TargetShape ACTIVE_SHAPE{7, 100, 100};

/**
 * @brief Small odd primes 7..199 used for incremental modular rejection during DFS.
 */
inline constexpr uint64_t SMALL_P[] = {
    7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
    101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199
};

/**
 * @brief Number of primes in SMALL_P.
 */
inline constexpr int N_SMALL_P = static_cast<int>(sizeof(SMALL_P) / sizeof(SMALL_P[0]));

/**
 * @brief Returns the shape-tagged log directory path (e.g. "logs/s10_n50_b5").
 *
 * @param shape The target triangle shape.
 * @return Directory path where all logs for this shape are written.
 */
inline std::string get_log_dir(const TargetShape& shape) {
    return "logs/s" + std::to_string(shape.max_s) +
           "_n" + std::to_string(shape.max_n) +
           "_b" + std::to_string(shape.target_binaries);
}

/**
 * @brief Returns the shared cache file path used across all shapes.
 */
inline std::string get_cache_path() {
    return "cache/cache.tsv";
}

/**
 * @brief Returns the column width for the row-length index @c n.
 *
 * @param shape The target triangle shape.
 * @return Minimum width of 2, or the digit count of @c max_n.
 */
inline int get_n_col_width(const TargetShape& shape) {
    return std::max(2, static_cast<int>(std::to_string(shape.max_n).size()));
}

/**
 * @brief Returns the column width for the raw decimal @c upper_mid column in crunch.log.
 *
 * @param shape The target triangle shape.
 * @return Width matching @c max_n (minimum 9 to fit the "upper_mid" header).
 */
inline int get_upper_mid_width(const TargetShape& shape) {
    return std::max(9, shape.max_n);
}

/**
 * @brief Returns the column width for the space-separated decimal @c result column.
 *
 * Sized for the largest possible n-bit binary number interpreted in decimal,
 * including space thousands-separators.
 *
 * @param shape The target triangle shape.
 * @return Visual column width.
 */
inline int get_result_col_width(const TargetShape& shape) {
    int dec_digits = static_cast<int>(std::floor(shape.max_n * std::log10(2.0))) + 1;
    int with_spaces = dec_digits + (dec_digits - 1) / 3;
    return std::max(6, with_spaces);
}

/**
 * @brief Returns the column width for the hybrid base-62 gap notation column in crunch.log.
 *
 * @param shape The target triangle shape.
 * @return Visual column width (minimum 6 to fit the "hybrid" header).
 */
inline int get_hybrid_col_width(const TargetShape& shape) {
    return std::max(6, shape.max_s + 2);
}

/**
 * @brief Returns the column width for the compact zero-run notation column in crunch.log.
 *
 * @param shape The target triangle shape.
 * @return Visual column width (minimum 7 to fit the "compact" header).
 */
inline int get_compact_col_width(const TargetShape& shape) {
    return std::max(7, std::max(12, shape.max_n / 2));
}

/**
 * @brief Builds per-column widths for the triangle tables (columns s = 1..max_s).
 *
 * Dead/inactive columns (s=1, s=2, and multiples of 3) stay narrow (width 3);
 * active columns use @c get_result_col_width(shape).
 *
 * @param shape The target triangle shape.
 * @return Vector of length @c shape.max_s containing visual widths.
 */
inline std::vector<int> get_table_col_widths(const TargetShape& shape) {
    int active_w = get_result_col_width(shape);
    std::vector<int> widths(shape.max_s, active_w);
    for (int s = 1; s <= shape.max_s; ++s) {
        if (s == 1 || s == 2 || s % 3 == 0) {
            widths[s - 1] = std::max(3, static_cast<int>(("s=" + std::to_string(s)).size()));
        }
    }
    return widths;
}
