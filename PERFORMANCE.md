# Simulation performance

`node reproduce.mjs` and `node validate_trajectories.mjs` use up to 16 workers, capped by the CPUs available to Node. Set `ANYONZENO_WORKERS=1` for a serial run or set it to another positive integer to tune concurrency. In PowerShell:

```powershell
$env:ANYONZENO_WORKERS = '1'
node reproduce.mjs
node validate_trajectories.mjs
Remove-Item Env:ANYONZENO_WORKERS
```

Each trajectory still applies the original scattering and readout in sequence with the same seed. The conditional state is rescaled only as needed because its overall norm cancels in the drain probability. Workers smooth and center their local buffers in place and return only covariances, trace prefixes, or histogram counts. Filter and covariance loops share reads across four outputs while preserving each output's summation order.

The benchmarks used the default simulation sizes on Windows with Node.js 24.22.3 and an Intel Core Ultra 9 290HX Plus with 24 logical CPUs available. Timings are wall-clock seconds. The original implementation at commit `187c3ff` and each parallel configuration ran twice. The table shows medians, plus one optimized serial run.

| Implementation | Reproduce Figures 3–4 | Validate trajectories | Combined |
| --- | ---: | ---: | ---: |
| Original, serial | 33.88 | 65.87 | 99.76 |
| Optimized, serial | 21.64 | 36.76 | 58.40 |
| Optimized, 4 workers | 5.68 | 9.47 | 15.14 |
| Optimized, 8 workers | 2.85 | 6.37 | 9.22 |
| Optimized, 12 workers | 2.31 | 3.82 | 6.13 |
| Optimized, 14 workers | 2.52 | 4.06 | 6.58 |
| Optimized, 16 workers | 1.76 | 3.90 | 5.65 |
| Optimized, 18 workers | 2.66 | 4.21 | 6.87 |
| Optimized, 20 workers | 2.25 | 4.10 | 6.36 |
| Optimized, 24 workers | 1.88 | 4.01 | 5.88 |

Sixteen workers gave the lowest combined time in this sweep. At 24 workers, peak process memory rose from about 0.87 GiB to 0.99 GiB in trajectory validation. The worker limit is configurable because the plateau depends on CPU and memory.

All 16 CSV and JSON outputs from reproduction, trajectory validation, and author comparison matched the original run byte for byte. The direct Kraus check passed at all 562 points. `node --test trajectory.test.mjs` checks fixed-seed traces, in-place series processing, and agreement between serial and parallel runs.
