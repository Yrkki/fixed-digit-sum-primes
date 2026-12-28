#include "storage.hpp"
#include "format.hpp"

#include <cstdint>
#include <iomanip>

void trim_to_last_newline(const std::filesystem::path& p) {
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

std::map<std::pair<int, int>, CacheEntry> load_cache(const std::string& path) {
    std::map<std::pair<int, int>, CacheEntry> cache;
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

void write_log_header(std::ofstream& logf, const TargetShape& shape) {
    const int n_w = get_n_col_width(shape);
    const int s_w = std::max(2, static_cast<int>(std::to_string(shape.max_s).size()));
    const int res_w = get_result_col_width(shape);
    const int h_w = get_hybrid_col_width(shape);
    const int z_w = get_compact_col_width(shape);
    const int u_w = get_upper_mid_width(shape);

    logf << std::right
         << std::setw(n_w) << "n" << " | "
         << std::setw(s_w) << "s" << " | "
         << std::setw(9)   << "count" << " | "
         << std::left
         << std::setw(res_w) << "result" << " | "
         << std::right
         << std::setw(h_w) << "hybrid" << " | "
         << std::setw(z_w) << "compact" << " | "
         << std::setw(u_w) << "upper_mid" << " | "
         << std::setw(12)  << "time" << std::endl;

    logf << std::string(n_w, '-')   << "-+-"
         << std::string(s_w, '-')   << "-+-"
         << std::string(9, '-')     << "-+-"
         << std::string(res_w, '-') << "-+-"
         << std::string(h_w, '-')   << "-+-"
         << std::string(z_w, '-')   << "-+-"
         << std::string(u_w, '-')   << "-+-"
         << std::string(12, '-')    << std::endl;
}

void write_log_row(std::ofstream& logf, int n, int s, size_t cnt,
                   const std::string& str, double secs, const TargetShape& shape) {
    bool is_bin = false;
    std::string res = format_cell(str, is_bin);

    const int n_w = get_n_col_width(shape);
    const int s_w = std::max(2, static_cast<int>(std::to_string(shape.max_s).size()));
    const int res_w = get_result_col_width(shape);
    const size_t h_w = static_cast<size_t>(get_hybrid_col_width(shape));
    const size_t z_w = static_cast<size_t>(get_compact_col_width(shape));
    const int u_w = get_upper_mid_width(shape);

    size_t hlen = 0;
    std::string hrun = is_bin ? to_hybrid_gap(str, hlen) : "";
    std::string hpad = (hlen < h_w) ? std::string(h_w - hlen, ' ') : "";

    size_t zlen = 0;
    std::string zrun = to_zero_run(str, zlen);
    std::string zpad = (zlen < z_w) ? std::string(z_w - zlen, ' ') : "";

    logf << std::right
         << std::setw(n_w) << n << " | "
         << std::setw(s_w) << s << " | "
         << std::setw(9)   << cnt << " | "
         << (is_bin ? std::right : std::left)
         << std::setw(res_w) << res << " | "
         << hpad << hrun << " | "
         << zpad << zrun << " | "
         << std::right
         << std::setw(u_w) << str << " | "
         << std::setw(12)  << (secs < 1.0 ? " " : format_duration(secs)) << std::endl;
}
