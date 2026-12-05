# Recorded production resources

This selected summary covers the66 unique successful jobs used by the final packet comparison. Every native run retains exact commands, archived inputs, source/runtime attestation and resources. Other physical benchmarks, historical failures, interval calculations and review/reproduction work retain their separate logs.

| Group | Jobs | Sum per-job wall(s) | Sum child user CPU(s) | Largest child peak(KiB) |
|---|---:|---:|---:|---:|
| coupled_PDE | 24 | 126892.154 | 159128.482 | 1070144 |
| packet_FD | 42 | 12832.371 | 10783.199 | 2154528 |

Per-job wall times overlap; their sum is not elapsed project time. Per-child peaks are not a concurrent-memory sum. The actual cgroup limits are recorded in data/raw/p4/final_selected_resource_summary.json; the final two refined workers reserved6threads each and finished naturally. The earlier threading comparison demonstrated no speedup, and no acceleration claim is made.

The full clean replay separately records its versions, commands, durations and resources. No paid external compute, Phase5 or held-out nonlinear job is included.
