# BETA timings: original 1.0.7 (py2.7, osx-64 under Rosetta) vs port (py3.12 arm64)

Interleaved back-to-back runs on the shared 6-core M-series Mac (other agents running). Wall = median; RSS = median peak (`/usr/bin/time -l`). plus: one run each (original ~45 min), new with `-t 2`.

| case | runs | original wall (s) | new wall (s) | speedup | original RSS (MB) | new RSS (MB) |
|---|---|---|---|---|---|---|
| smoke_minus | 3 | 31.7 | 2.63 | 12x | 60 | 77 |
| bench_minus | 3 | 49.7 | 2.47 | 20x | 65 | 83 |
| bench_gname2 | 3 | 32.9 | 2.43 | 14x | 113 | 103 |
| bench_large | 3 | 97.6 | 3.05 | 32x | 120 | 116 |
| smoke_basic | 3 | 64.9 | 3.35 | 19x | 113 | 112 |
| bench_basic | 3 | 87.6 | 3.37 | 26x | 113 | 110 |
| bench_plus | 1 | 2560.8 | 26.47 | 97x | 248 | 229 |
