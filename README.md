# 2D PEPS Ising Scaffold & Simple Update (C++17 / Eigen)

[![C++](https://img.shields.io/badge/C%2B%2B-17-00599C?logo=cplusplus&logoColor=white)](https://isocpp.org/)
[![Eigen](https://img.shields.io/badge/Linear%20Algebra-Eigen%203.4-informational)](https://eigen.tuxfamily.org/)
[![Python](https://img.shields.io/badge/Plotting-Matplotlib%20%7C%20Pandas-3776AB?logo=python&logoColor=white)](https://matplotlib.org/)
[![License](https://img.shields.io/badge/Status-Research%20Prototype-2ea44f)](results/peps_2x2_scan.csv)

Experimental **2D Projected Entangled Pair States (PEPS)** simulator prototype in C++17 using header-only `Eigen`, featuring 5-indexed site tensors, bond environment weights ($\lambda$), a horizontal Simple Update step, and an exact $2\times 2$ invariant verifier.

## Key Results ($2\times 2$, 20 steps)

- **Norm & symmetry invariants:** `norm_sq = 1.0` and `<Z_0,0> = 2.78e-17` across `d_max` in `{1, 2, 4}` (consistent with the invariant checks and CSV output).
- **Bond-dimension truncation behavior:** `last_trunc_err` drops from `0.049979` at `d_max = 1` to `0.0` at `d_max = 2` and `d_max = 4`.
- **Fast smoke-test execution:** total runtime stays around `0.076–0.111 ms` per 20-step sweep in `g++ -O3` builds.

## Visual Diagnostics

| Truncation Error & Runtime vs `d_max` |
| :---: |
| ![PEPS Truncation Scan](results/peps_truncation_scan.png) |

## Architecture & Methods

- **5-Indexed Site Tensors (`include/peps.hpp`, `src/peps.cpp`):** Represents each lattice site with physical index $d=2$ and four virtual bond dimensions (`u`, `r`, `d`, `l`), paired with per-bond environment weights ($\lambda$).
- **Simple Update Step:** Forms the two-site bond-weighted tensor on horizontal bonds `(r, c) -- (r, c+1)` with a diagonal ZZ phase, computes thin SVD via `Eigen::JacobiSVD`, tracks relative truncation error, and normalizes updated bond weights.
- **Exact $2\times 2$ Invariant Verifier:** Contracts the small lattice directly to audit $\langle\psi\vert{}\psi\rangle$ and local expectation values $\langle Z_{r,c}\rangle$.
- **Benchmark & Plotting Pipeline (`src/main.cpp`, `scripts/plot_peps.py`):** Sweeps `d_max` in `{1, 2, 4}`, writes `results/peps_2x2_scan.csv`, and renders `results/peps_truncation_scan.png`.

## Repository Layout

```text
peps-ising-cpp/
├── include/
│   └── peps.hpp                      # SiteTensor, BondWeights & LatticePEPS API
├── src/
│   ├── main.cpp                      # 2x2 invariant checks & d_max scan CLI
│   └── peps.cpp                      # 5-index layout, Simple Update & verifier
├── scripts/
│   └── plot_peps.py                  # Truncation error & runtime plotting script
└── results/
    ├── peps_2x2_scan.csv             # Benchmark table across d_max values
    └── peps_truncation_scan.png      # 2-panel error & runtime figure
```

## Build & Reproduction

Place the header-only `Eigen/` directory under `third_party/Eigen/` (ignored by Git; verify `third_party/Eigen/Dense` exists).

```powershell
g++ -O3 -std=c++17 -Iinclude -Ithird_party src/main.cpp src/peps.cpp -o peps_sim.exe
if ($LASTEXITCODE -eq 0) { .\peps_sim.exe }
python scripts/plot_peps.py
```

## Scope & Limitations

- **Prototype update scope:** The current driver exercises horizontal bond updates on a $2\times 2$ lattice with fixed site bond dimensions rather than full vertical/horizontal alternating sweeps, dynamic bond expansion, or CTMRG environment contraction for $3\times 3+$ / infinite lattices.
- **Error metric:** Reported truncation errors measure singular-value discard norms on the active bond update and do not yet include full Trotterization error bounds or 2D ground-state energy benchmarks.
- **Single-thread CPU execution:** Benchmarks reflect unparallelized `g++ -O3` runs without OpenMP/SIMD tuning.
