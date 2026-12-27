# Upper-Median Fixed-Digit-Sum Primes

C++ / OpenMP / GMP generator for upper-median $n$-digit primes with fixed digit sums ($s = 1\dots 10$), with persistent TSV caching and formatted triangle/crunch logs.

## Layout
- `source/triangle_fast.cpp` — OpenMP + GMP solver and log formatter
- `build/` — compiled binaries (ignored)
- `cache/` — `cache.tsv` persistent cache (ignored)
- `logs/` — `crunch.log` and `triangle_results.log` (ignored)

## Build & Run
```bash
mkdir -p build logs
g++ -O3 -march=native -fopenmp -std=c++17 source/triangle_fast.cpp -lgmp -o build/triangle_fast
stdbuf -oL ./build/triangle_fast
