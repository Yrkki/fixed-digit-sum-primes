/**
 * @file main.cpp
 * @brief Entry point for fixed-digit-sum prime triangle computation.
 *
 * Streams results for ACTIVE_SHAPE to stdout and to a dedicated shape-tagged
 * log directory (e.g. logs/s10_n50_b5/) while sharing cache/cache.tsv across runs.
 */

#include "config.hpp"
#include "format.hpp"
#include "solver.hpp"
#include "storage.hpp"

#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <sstream>
#include <string>
#include <vector>

/**
 * @brief Orchestrates cache loading, log initialization, and the row-by-row triangle sweep.
 *
 * @return 0 on clean completion.
 */
int main() {
    const TargetShape& shape = ACTIVE_SHAPE;
    const std::string cache_path = get_cache_path();
    const std::string log_dir = get_log_dir(shape);

    std::filesystem::create_directories("cache");
    trim_to_last_newline(cache_path);
    auto cache = load_cache(cache_path);
    std::ofstream cache_out(cache_path, std::ios::app);

    std::filesystem::create_directories(log_dir);
    std::ofstream logf(log_dir + "/crunch.log");
    std::ofstream resf_hybrid(log_dir + "/triangle_results.log");
    std::ofstream resf_compact(log_dir + "/triangle_results_compact.log");
    std::ofstream resf_dec(log_dir + "/triangle_results_decimal.log");

    // 1. Crunch log header
    write_log_header(logf, shape);

    // 2. Dynamic fixed-width triangle table headers
    const int n_w = get_n_col_width(shape);
    const std::vector<int> col_w = get_table_col_widths(shape);

    auto print_hybrid = [&](const std::string& line) {
        std::cout << line << std::endl;
        resf_hybrid << line << std::endl;
    };

    std::ostringstream hdr, sep;
    hdr << std::right << std::setw(n_w) << "n";
    sep << std::string(n_w, '-');
    for (int s = 1; s <= shape.max_s; ++s) {
        hdr << " | " << std::right << std::setw(col_w[s - 1]) << ("s=" + std::to_string(s));
        sep << "-+-" << std::string(col_w[s - 1], '-');
    }
    print_hybrid(hdr.str());
    print_hybrid(sep.str());
    resf_compact << hdr.str() << std::endl;
    resf_compact << sep.str() << std::endl;
    resf_dec << hdr.str() << std::endl;
    resf_dec << sep.str() << std::endl;

    // 3. Stream row by row until target_binaries hits on max_s (safety cap n <= max_n)
    int max_s_binaries = 0;

    for (int n = 1; n <= shape.max_n; ++n) {
        std::ostringstream row_hybrid, row_compact, row_dec;
        row_hybrid  << std::right << std::setw(n_w) << n;
        row_compact << std::right << std::setw(n_w) << n;
        row_dec     << std::right << std::setw(n_w) << n;

        for (int s = 1; s <= shape.max_s; ++s) {
            std::string str = solve_cell(n, s, shape, cache, cache_out, logf);
            bool is_bin = false;
            std::string cell_dec = format_cell(str, is_bin);
            if (s == shape.max_s && is_bin) ++max_s_binaries;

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

        if (max_s_binaries >= shape.target_binaries) {
            std::cout << "\nReached " << max_s_binaries
                      << " pure-binary hits for s=" << shape.max_s
                      << " at n=" << n << "." << std::endl;
            break;
        }
    }

    return 0;
}
