# Medial Hex-Meshing

[English](./README.md) | 简体中文

> 本文作者提供的**官方实现**：
> **Medial hex-meshing: high-quality all-hexahedral mesh generation based on medial mesh**，
> *Engineering with Computers* (2024), Springer.
> [[论文链接]](https://link.springer.com/article/10.1007/s00366-023-01925-5)

![pipeline](./figures/pipeline.png)

## 论文摘要

基于曲线/曲面混合中轴表示，本文提出了一种全新的高质量全六面体网格生成方法。给定输入的水密三维模型，我们首先通过中轴变换简化方法计算对应的中轴网格。随后，在中轴网格的曲面骨架上结合交叉场引导的四边形网格化与挤出构建全六面体层，并通过扫掠方法为中轴网格的曲线骨架构造六面体网格单元。结合中轴网格的拓扑与几何信息，即可获得初始全六面体网格。进一步地，通过约束体迭代细分拟合（CVIF）方法将六面体网格贴合到输入模型表面。最后，采用边界 Padding 细化与网格优化方法提升单元质量。与现有六面体网格生成方法相比，本方法能够生成奇异结构更简单、单元质量更高、单元数量更少的全六面体网格。

## 项目简介

本仓库提供了一个轻量、独立、开源的 C++17 实现，基于 [CinoLib](https://github.com/mlivesu/cinolib)（`cinolib::Hexmesh`、`cinolib::Quadmesh`、`cinolib::Trimesh`、`cinolib::Octree`、`cinolib::padding` 及 Verdict 质量度量）和 [Eigen3](https://eigen.tuxfamily.org/) 构建。

给定简化后的曲线/曲面混合中轴网格（`.ma`）和目标水密三角表面网格（`.off`），完整流程可自动生成高质量全六面体网格（`.mesh`）：

1. **中轴网格解析与曲面域分解**（`src/medial_mesh.*`、`src/domain_processor.*`）：读取 `.ma` 曲线/曲面混合中轴，并将曲面骨架分解为若干一致定向的流形面片域。
2. **曲面骨架六面体层挤出**（`src/face_skeleton_mesher.*`）：对四边形化的中轴面片执行法向滤波平滑，通过 `cinolib::Octree` 插值中轴球半径并双向挤出六面体层（同时支持流形与非流形中轴；支持读入外部交叉场四边形网格，亦内置 1-to-3 重心三角转四边形默认方案）。
3. **分支节点处理**（`src/branch_processor.*`）：处理线-面分支与线-线分支节点，采用 PCA + 四元数朝向优化放置分支六面体，并支持自适应 Sheet 细分（`src/edge_subdivision.*`）。
4. **共形剖分与曲线骨架扫掠**（`src/conforming_tessellation.*`）：求解共形边段数整数线性规划（内置求解器，可选 Gurobi），并基于嫁接能量（Grafting Energy）沿曲线骨架扫掠生成连接六面体柱。
5. **约束体迭代细分拟合（CVIF）**（`src/volume_fitting_cvif.*`）：基于 Catmull-Clark 控制网格细分权值反传与内部拉普拉斯平滑，将初始六面体网格迭代拟合至目标输入表面。
6. **边界 Padding 与质量优化**（`src/hex_mesh_optimizer.*`）：执行边界 Padding（`cinolib::padding`）、分层拉普拉斯平滑及 Local-Global 六面体正则化，输出 Scaled Jacobian 质量统计并导出 `.mesh` 文件。

## 目录结构

- `src/medial_mesh.{h,cc}`：`.ma` 中轴网格数据结构、读写及半径查询。
- `src/domain_processor.{h,cc}`：流形检测、曲面骨架分解与内置重心三角形转四边形。
- `src/face_skeleton_mesher.{h,cc}`：曲面骨架法向滤波与六面体层挤出。
- `src/edge_subdivision.{h,cc}`：基于 `cinolib::Hexmesh` 的六面体 Sheet/边环细分。
- `src/branch_processor.{h,cc}`：分支节点识别、射线求交与分支六面体放置。
- `src/conforming_tessellation.{h,cc}`：共形剖分 ILP 求解与曲线骨架扫掠。
- `src/volume_fitting_cvif.{h,cc}`：约束体迭代细分拟合（CVIF）。
- `src/hex_mesh_optimizer.{h,cc}`：Padding、平滑、Local-Global 正则化及质量评估。
- `src/main.cc`：端到端命令行入口程序。
- `data/`：论文基准表面网格（`.off`）、中轴网格（`.ma`）及参考六面体输出（`.mesh`）。

## 输入格式

1. **中轴网格（`.ma`，必需）**：首行为 `顶点数 边数 面数`，随后每行依次为 `v x y z radius`（中轴球心与半径）、`e v0 v1`（骨架边）和 `f v0 v1 v2`（曲面骨架三角形），例如 `data/cup.ma`。
2. **目标表面网格（`.off`，体拟合阶段可选）**：水密三角形表面网格，例如 `data/cup.off`。
3. **外部四边形网格（`--quad-dir <dir>`，可选）**：由外部交叉场四边形化工具在各分解面片上生成的 `domain{i}_quad.off`。如未指定，程序将自动分解曲面骨架并采用内置 1-to-3 重心三角转四边形方案。

## 编译构建

### 依赖项
- CMake（>= 3.16）与 C++17 编译器
- [CinoLib](https://github.com/mlivesu/cinolib)（由 CMake `FetchContent` 自动拉取，也可通过 `-DCINOLIB_DIR=/path/to/cinolib` 复用本地仓库）
- [Eigen3](https://eigen.tuxfamily.org/)（系统 Eigen3 或 CinoLib 自带 Eigen）
- 可选依赖：OpenMP（`-DENABLE_OPENMP=ON`）、Gurobi（`-DUSE_GUROBI=ON`）

### 编译命令

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j

# 或复用本地已下载的 cinolib 目录：
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DCINOLIB_DIR=/path/to/cinolib
cmake --build build -j
```

## 运行示例

```bash
# 在 cup 模型上运行完整流程（初始六面体生成 + CVIF 体拟合 + Padding）
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_out.mesh --fit-iters 15 --padding

# 仅生成初始六面体网格（跳过 CVIF 体拟合）
./build/medial_hex_meshing data/cup.ma "" build/cup_init.mesh --skip-fitting

# 启用 Local-Global 正则化优化
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_reg.mesh --fit-iters 15 --reg-iters 3

# 使用外部生成的交叉场四边形网格（domain0_quad.off, ...）
./build/medial_hex_meshing data/cup.ma data/cup.off build/cup_out.mesh --quad-dir /path/to/quad_domains
```

运行 `./build/medial_hex_meshing --help` 可查看全部命令行选项。

## 论文勘误

1. 论文图 14（Fig. 14）中，*(a) Non-manifold medial mesh* 与 *(b) Manifold medial mesh* 两幅子图位置需互换。

## 开源协议

本项目基于 **MIT License** 开源，详见 [LICENSE](./LICENSE)。
项目依赖于 [CinoLib](https://github.com/mlivesu/cinolib)（MIT License）与 [Eigen3](https://eigen.tuxfamily.org/)（MPL-2.0）。

## 引用

如果本工作对你的研究有帮助，请引用以下论文：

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
