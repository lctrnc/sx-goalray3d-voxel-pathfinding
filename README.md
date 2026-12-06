# SX-GoalRay3D: Sparse Lattice-Gated Ray-Jumping and ESDF Sphere-Tracing for Real-Time 3D Any-Angle Voxel Pathfinding (v1.0)

**Author:** Andrés Sebastián Pirolo (ORCID: [0009-0004-3899-1222](https://orcid.org/0009-0004-3899-1222))  
**Concept DOI:** [10.5281/zenodo.24546288](https://doi.org/10.5281/zenodo.24546288)  
**Date:** November 25, 2026  
**Manuscript License:** CC BY-NC-ND 4.0  
**Software License:** PolyForm Noncommercial License 1.0.0 (`LICENSE.txt`)

## Overview
This archive accompanies the preprint *SX-GoalRay3D: Sparse Lattice-Gated Ray-Jumping and ESDF Sphere-Tracing for Real-Time 3D Any-Angle Voxel Pathfinding*. It includes the compiled PDF, the standalone C++17 benchmark source, and the one-click Google Colab reproduction notebook so any reviewer can independently reproduce all five Moving AI Lab *Warframe* 3D voxel maps (`Simple`, `Complex`, `DB1`, `DA1`, `BC1`).

## Summary of Audited Results (Strictly Obstructed Queries, Amanatides–Woo 3D DDA)

| Warframe Map (Voxels) | Solved Obstr. | `A*-3D` (ms/q) | `Lazy Theta*-3D` (ms/q) | `SX-SphereTrace3D` (ms/q) | **`SX-GoalRay3D` (ms/q)** | Speedup vs. `Lazy Theta*` | Path Len vs. 26-dir |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| `Simple` (1.46M) | 60/60 | 1.57 | 0.19 | 0.08 (`clr 1.05`) | **0.07** | **2.68x** | 0.9416 (-5.8%) |
| `Complex` (7.77M) | 100/100 | 14.18 | 1.84 | 1.29 (`clr 1.06`) | **1.28** (`1.17` @ 2x2x2) | **1.43x** (`1.57x` @ 2x2x2) | 0.9457 (-5.4%) |
| `DB1` (49.3M) | 29/30 | 185.57 | 7.90 | 3.31 (`clr 1.10`) | **3.06** | **2.58x** | 0.9339 (-6.6%) |
| `DA1` (62.2M) | 24/25 | 943.85 | 8.23 | 0.68 (`clr 1.15`) | **0.68** | **12.14x** | 0.9265 (-7.4%) |
| `BC1` (67.1M) | 28/30 | 109.21 | 5.14 | 2.63 (`clr 1.10`) | **2.03** | **2.53x** | 0.9452 (-5.5%) |

## Package Contents
- `Pirolo2026_SX_GoalRay3D_v1.pdf`: Compiled Version 1.0 manuscript.
- `notebooks/SX_GoalRay3D_FinalPaper_Colab.ipynb`: Self-contained Google Colab notebook (auto-downloads official Moving AI Warframe 3D maps, compiles C++17, runs all 5 maps + lattice-gating ablation).
- `code/sx_goalray3d_final_paper.cpp`: Standalone ISO C++17 benchmark source (`g++ -O3 -std=c++17`).
- `results/warframe_5map_summary.csv`: Audited 5-map summary metrics.
- `README.md`, `LICENSE.txt` (PolyForm Noncommercial 1.0.0), and `DISCLAIMER.txt`.

## Quick Local Compilation
```bash
g++ -O3 -std=c++17 code/sx_goalray3d_final_paper.cpp -o sx_goalray3d
./sx_goalray3d Complex.3dmap Complex.3dmap.3dscen 100 1
```
