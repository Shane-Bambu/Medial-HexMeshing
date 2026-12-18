# Medial Hex-Meshing

English | [简体中文](./README_CN.md)

> **Official implementation** by the authors of the paper:
> **Medial hex-meshing: high-quality all-hexahedral mesh generation based on medial mesh**,
> *Engineering with Computers* (2024), Springer.
> [[Paper]](https://link.springer.com/article/10.1007/s00366-023-01925-5)

![pipeline](./figures/pipeline.png)

## Abstract

In this paper, based on the curve/surface-mixed medial axis representation, we propose a new high-quality all-hex mesh generation method. Given an input watertight model, we first compute the corresponding medial mesh via the medial axis transform simplification method. Then, we build the all-hexahedral layer on the surface skeleton of the medial mesh via cross-field-guided quad-meshing and extrusion, and construct the hex-mesh elements for the curve skeleton of the medial mesh via sweeping approach. Based on the topological and geometrical information of the medial mesh, the initial hexahedral mesh can be obtained. Furthermore, with the iterative volumetric subdivision fitting approach, the hexahedral mesh is fitted to the input model. Finally, padding refinement and mesh optimization method are used to improve the element quality. Compared with existing hexahedral mesh generation methods, our method can generate all-hex meshes with simpler singular structure, better element quality, and smaller element numbers.

## Overview

This repository provides a clean, standalone, open-source C++17 implementation of the medial hex-meshing pipeline built on top of [CinoLib](https://github.com/mlivesu/cinolib) (`cinolib::Hexmesh`, `cinolib::Quadmesh`, `cinolib::Trimesh`, `cinolib::Octree`, `cinolib::padding`, and Verdict quality metrics) and [Eigen3](https://eigen.tuxfamily.org/).

Given a simplified curve/surface-mixed medial mesh (`.ma`) and the target watertight triangular surface mesh (`.off`), the pipeline generates a high-quality all-hexahedral mesh (`.mesh`):

1. **Medial Mesh Parsing & Domain Decomposition** (`src/medial_mesh.*`, `src/domain_processor.*`): Loads `.ma` curve/surface medial skeletons and decomposes the surface skeleton into manifold patches.
2. **Surface-Skeleton Hex Layer Extrusion** (`src/face_skeleton_mesher.*`): Extrudes all-hexahedral layers along filtered normals using medial sphere radii interpolated via `cinolib::Octree` (supports both manifold and non-manifold medial surfaces, accepting external cross-field quad meshes or a built-in barycentric triangle-to-quad fallback).
3. **Branch Node Processing** (`src/branch_processor.*`): Handles curve-surface and curve-curve branching nodes with PCA + quaternion orientation optimization and adaptive sheet subdivision (`src/edge_subdivision.*`).
4. **Conforming Tessellation & Curve-Skeleton Sweeping** (`src/conforming_tessellation.*`): Solves the conforming edge-segment integer linear program (built-in solver or optional Gurobi) and sweeps hexahedral columns along curve skeletons using grafting-energy-guided face matching.
5. **Constrained Volume Iterative Fitting (CVIF)** (`src/volume_fitting_cvif.*`): Iteratively fits the initial all-hexahedral mesh to the input surface mesh via Catmull-Clark control-cage subdivision and interior Laplacian smoothing.
6. **Padding & Mesh Optimization** (`src/hex_mesh_optimizer.*`): Applies boundary padding (`cinolib::padding`), Laplacian smoothing, and local-global hexahedral regularization, then reports Scaled Jacobian quality and exports the final `.mesh`.

## Project Structure

- `src/medial_mesh.{h,cc}`: `.ma` medial mesh data structure, I/O, and radius queries.
- `src/domain_processor.{h,cc}`: Manifold check, surface-skeleton decomposition, and built-in barycentric quad conversion.
- `src/face_skeleton_mesher.{h,cc}`: Surface-skeleton normal filtering and hex-layer extrusion.
- `src/edge_subdivision.{h,cc}`: Hex sheet/edge-ring subdivision (`cinolib::Hexmesh`).
- `src/branch_processor.{h,cc}`: Branch node detection, ray casting, and branch hex placement.
- `src/conforming_tessellation.{h,cc}`: Conforming split ILP solver and curve-skeleton sweeping.
- `src/volume_fitting_cvif.{h,cc}`: Constrained Volume Iterative Fitting (CVIF).
- `src/hex_mesh_optimizer.{h,cc}`: Padding, smoothing, local-global regularization, and quality metrics.
- `src/main.cc`: End-to-end CLI executable.
- `data/`: Benchmark surface meshes (`.off`), medial meshes (`.ma`), and reference output hex meshes (`.mesh`).

## Input Formats

1. **Medial Mesh (`.ma`, required)**: First line `nv ne nf`, followed by `v x y z radius`, `e v0 v1`, and `f v0 v1 v2` (e.g., `data/cup.ma`).
2. **Target Surface Mesh (`.off`, optional for volume fitting)**: Watertight triangular surface mesh (e.g., `data/cup.off`).
3. **External Quad Meshes (`--quad-dir <dir>`, optional)**: Pre-generated `domain{i}_quad.off` files produced by a cross-field quad-mesher on each decomposed surface patch. If omitted, a built-in 1-to-3 barycentric triangle-to-quad split is used automatically.

## Build

### Dependencies
- CMake (>= 3.16) & C++17 compiler
- [CinoLib](https://github.com/mlivesu/cinolib) (automatically fetched by CMake `FetchContent`, or pass `-DCINOLIB_DIR=/path/to/cinolib` to reuse a local checkout)
- [Eigen3](https://eigen.tuxfamily.org/) (system Eigen3 or CinoLib's bundled Eigen)
- Optional: OpenMP (`-DENABLE_OPENMP=ON`), Gurobi (`-DUSE_GUROBI=ON`)

### Compile

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# Or reuse an existing local cinolib checkout:
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCINOLIB_DIR=/path/to/cinolib
cmake --build build -j
```

## Usage

```bash
# End-to-end pipeline on the cup benchmark (initial hex-mesh + CVIF fitting + padding)
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_out.mesh --fit-iters 15 --padding

# Initial all-hex mesh only (skip CVIF fitting)
./build/medial_hex_meshing data/cup.ma "" build/cup_init.mesh --skip-fitting

# With local-global regularization
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_reg.mesh --fit-iters 15 --reg-iters 3

# With externally generated cross-field quad meshes (domain0_quad.off, ...)
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_out.mesh --quad-dir /path/to/quad_domains
```

Run `./build/medial_hex_meshing --help` for all options.

## Erratum

1. In Fig. 14 of the published paper, the subfigures for *(a) Non-manifold medial mesh* and *(b) Manifold medial mesh* should be interchanged.

## License

This project is released under the **MIT License** — see [LICENSE](./LICENSE) for details.
It builds upon [CinoLib](https://github.com/mlivesu/cinolib) (MIT License) and [Eigen3](https://eigen.tuxfamily.org/) (MPL-2.0).

## Citation

If you find this work useful in your research, please cite:

```bibtex
@article{zhang2024medial,
  title={Medial hex-meshing: high-quality all-hexahedral mesh generation based on medial mesh},
  author={Zhang, Sheng and Xu, Gang and Wu, Haiyan and Gu, Renshu and Qi, Long and Pang, Yufei},
  journal={Engineering with Computers},
  pages={1--21},
  year={2024},
  publisher={Springer}
}
```
