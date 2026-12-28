#pragma once

#include <cstddef>
#include <string>

struct BigInt;

/**
 * @brief Converts a BigInt (GMP mpz_t wrapper) to its base-10 decimal string.
 *
 * @param n The arbitrary-precision integer to convert.
 * @return Decimal string representation of @p n.
 */
std::string to_string_bigint(const BigInt& n);

/**
 * @brief Formats a prime string as either non-binary slip digits "(xy)" or
 *        a space-separated decimal interpretation of a pure-binary string.
 *
 * @param s      Decimal digit string of the prime.
 * @param is_bin Output flag set to @c true if @p s contains only '0' and '1'.
 * @return Formatted cell string.
 */
std::string format_cell(const std::string& s, bool& is_bin);

/**
 * @brief Encodes a pure-binary string using hybrid super-compact gap notation.
 *
 * Each gap of zeros between consecutive '1' digits is encoded as a single
 * base-62 character (0-9, a-z, A-Z) for gap lengths < 62, or as UTF-8 subscript
 * digits for gap lengths >= 62.
 *
 * @param s       Pure-binary digit string.
 * @param vis_len Output parameter receiving the visual character count (for padding).
 * @return UTF-8 encoded hybrid gap string.
 */
std::string to_hybrid_gap(const std::string& s, size_t& vis_len);

/**
 * @brief Encodes a digit string using compact zero-run subscript notation.
 *
 * Runs of 2 or more consecutive '0' digits are replaced by UTF-8 subscript counts;
 * lone '0' digits and all non-zero digits are kept literal.
 *
 * @param s       Decimal digit string of the prime.
 * @param vis_len Output parameter receiving the visual character count (for padding).
 * @return UTF-8 encoded compact zero-run string.
 */
std::string to_zero_run(const std::string& s, size_t& vis_len);

/**
 * @brief Formats a duration in seconds into a fixed-width human-readable string.
 *
 * Format: "DDD HH:MM:SS" with leading zero units omitted.
 *
 * @param secs Duration in seconds.
 * @return Fixed-width formatted duration string.
 */
std::string format_duration(double secs);
