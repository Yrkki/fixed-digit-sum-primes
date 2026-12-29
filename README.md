# Upper-Median Fixed-Digit-Sum Primes

C++ / OpenMP / GMP generator for **PRP-filtered** upper-median $n$-digit base-10 probable primes with fixed digit sums (e.g., $s = 1\dots 10$), with persistent TSV caching and formatted triangle/crunch logs.

> **Methodology & Primality Caveat (EDA / PRP-Filtered Benchmark):**
> This pipeline performs **probabilistic primality testing**, not unconditional deterministic primality proof (no ECPP / APR-CL certificates). Candidates are generated in base-10 with fixed digit sum $s$ and trailing digit $\in \{1, 3, 7, 9\}$, incrementally filtered against the small odd primes `7..199` (`SMALL_P`, 43 primes in `include/config.hpp`), and accepted via GMP's `mpz_probab_prime_p(next_val.z, 15) > 0` (**15-round Miller–Rabin**).
> - **False negatives:** None for true primes (aside from structural/pre-filter gates such as `s == 1`, `s == 6`, `s == 9`, `s > 3 && s % 3 == 0`, `s == 3 && n > 1`, `s == 2 && n > 3`).
> - **False positives:** Theoretically possible in principle (GMP return value `1` denotes a *probable* prime, `2` denotes definitely prime). Treat the output datasets (`s4_n100_b100`, `s7_n100_b100`, `s10_n50_b5`, and `cache/cache.tsv`) as an **EDA / PRP-filtered benchmark** rather than unconditionally proven OEIS-grade prime lists.
> - **Order statistic:** `upper_mid` is selected at index `total / 2` across the collected OpenMP prefix buckets in DFS generation order.

## Layout
- `include/config.hpp` — `ACTIVE_SHAPE` configuration, `SMALL_P` (`7..199`) table, and log/cache path helpers
- `include/solver.hpp`, `src/solver.cpp` — OpenMP prefix split (`build_prefixes`), incremental mod rejection, and `mpz_probab_prime_p(..., 15)` DFS collector (`dfs_collect`)
- `include/format.hpp`, `src/format.cpp` — table and log formatters (decimal, compact, hybrid)
- `include/storage.hpp`, `src/storage.cpp` — persistent TSV cache loader/appender
- `src/main.cpp` — entry point
- `build/` — compiled binaries (ignored)
- `cache/` — `cache.tsv` persistent cache (ignored)
- `logs/` — per-shape `crunch.log` and `triangle_results*.log` (ignored)

## Build & Run
```bash
mkdir -p build cache logs
g++ -O3 -march=native -fopenmp -std=c++17 -Iinclude src/*.cpp -lgmp -o build/triangle_fast
stdbuf -oL ./build/triangle_fast
