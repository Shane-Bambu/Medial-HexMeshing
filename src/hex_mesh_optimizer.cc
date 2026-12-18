#include "hex_mesh_optimizer.h"

#include <Eigen/Dense>
#include <Eigen/Sparse>
#include <Eigen/SparseCholesky>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <queue>
#include <unordered_map>
#include <vector>

#include <cinolib/padding.h>
#include <cinolib/quality_hex.h>

namespace medial_hex {

namespace {

// Ideal unit cube vertices matching CinoLib's REFERENCE_HEX_VERTS centered at
// origin.
const Eigen::Matrix<double, 3, 8>& IdealUnitHex() {
  static const Eigen::Matrix<double, 3, 8> kCube = []() {
    Eigen::Matrix<double, 3, 8> m;
    m << -0.5, 0.5, 0.5, -0.5, -0.5, 0.5, 0.5, -0.5, -0.5, -0.5, 0.5, 0.5, -0.5,
        -0.5, 0.5, 0.5, -0.5, -0.5, -0.5, -0.5, 0.5, 0.5, 0.5, 0.5;
    return m;
  }();
  return kCube;
}

}  // namespace

void HexMeshOptimizer::ApplyPadding(cinolib::Hexmesh<>& hex_mesh, bool inwards,
                                    int smooth_iters) {
  if (hex_mesh.num_polys() == 0) return;
  unsigned int before = hex_mesh.num_polys();
  cinolib::padding(hex_mesh, inwards);
  hex_mesh.poly_fix_orientation();
  if (smooth_iters > 0) {
    SmoothInteriorLaplacian(hex_mesh, smooth_iters);
  }
  hex_mesh.update_normals();
  std::cout << "[Padding] Polys: " << before << " -> " << hex_mesh.num_polys()
            << "\n";
}

void HexMeshOptimizer::SmoothInteriorLaplacian(cinolib::Hexmesh<>& hex_mesh,
                                               int iterations) {
  const unsigned int nv = hex_mesh.num_verts();
  if (nv == 0 || iterations <= 0) return;

  // Compute topological distance from the surface so interior vertices are
  // relaxed layer-by-layer from boundary inward.
  std::vector<int> level(nv, -1);
  std::queue<unsigned int> q;
  for (unsigned int vid = 0; vid < nv; ++vid) {
    if (hex_mesh.vert_is_on_srf(vid)) {
      level[vid] = 0;
      q.push(vid);
    }
  }
  int max_level = 0;
  while (!q.empty()) {
    unsigned int u = q.front();
    q.pop();
    for (unsigned int nb : hex_mesh.adj_v2v(u)) {
      if (level[nb] < 0) {
        level[nb] = level[u] + 1;
        max_level = std::max(max_level, level[nb]);
        q.push(nb);
      }
    }
  }
  if (max_level == 0) return;

  std::vector<std::vector<unsigned int>> layers(max_level + 1);
  for (unsigned int vid = 0; vid < nv; ++vid) {
    if (level[vid] > 0) layers[level[vid]].push_back(vid);
  }

  for (int it = 0; it < iterations; ++it) {
    for (int lv = 1; lv <= max_level; ++lv) {
      std::vector<cinolib::vec3d> new_pos(layers[lv].size());
      for (size_t i = 0; i < layers[lv].size(); ++i) {
        unsigned int vid = layers[lv][i];
        const auto& nbrs = hex_mesh.adj_v2v(vid);
        if (nbrs.empty()) {
          new_pos[i] = hex_mesh.vert(vid);
          continue;
        }
        cinolib::vec3d avg(0.0, 0.0, 0.0);
        for (unsigned int nb : nbrs) avg += hex_mesh.vert(nb);
        new_pos[i] = avg / static_cast<double>(nbrs.size());
      }
      for (size_t i = 0; i < layers[lv].size(); ++i) {
        hex_mesh.vert(layers[lv][i]) = new_pos[i];
      }
    }
  }
}

void HexMeshOptimizer::Regularize(cinolib::Hexmesh<>& hex_mesh,
                                  int iterations) {
  const unsigned int nv = hex_mesh.num_verts();
  const unsigned int np = hex_mesh.num_polys();
  if (nv == 0 || np == 0 || iterations <= 0) return;

  const auto& ideal = IdealUnitHex();
  constexpr double kBoundaryAnchorWeight = 10.0;

  // Store original boundary positions for fidelity anchoring.
  std::vector<Eigen::Vector3d> orig_pos(nv);
  std::vector<bool> is_srf(nv, false);
  for (unsigned int vid = 0; vid < nv; ++vid) {
    const auto& p = hex_mesh.vert(vid);
    orig_pos[vid] = Eigen::Vector3d(p.x(), p.y(), p.z());
    is_srf[vid] = hex_mesh.vert_is_on_srf(vid);
  }

  // Precompute static normal-equations matrix A^T A (topology is fixed).
  // For each hex element, every vertex pair (i, j) around its centroid
  // contributes to the centered stiffness matrix: (v_i - centroid) = R * s *
  // ideal_i. Equivalently, minimizing sum_e || (I - 1/8 * 11^T) V_e - T_e ||^2.
  std::vector<Eigen::Triplet<double>> triplets;
  triplets.reserve(np * 64 + nv);
  for (unsigned int pid = 0; pid < np; ++pid) {
    const auto& pv = hex_mesh.adj_p2v(pid);
    if (pv.size() != 8) continue;
    for (int i = 0; i < 8; ++i) {
      for (int j = 0; j < 8; ++j) {
        double w = (i == j) ? (1.0 - 1.0 / 8.0) : (-1.0 / 8.0);
        triplets.emplace_back(static_cast<int>(pv[i]), static_cast<int>(pv[j]),
                              w);
      }
    }
  }
  for (unsigned int vid = 0; vid < nv; ++vid) {
    double anchor = is_srf[vid] ? kBoundaryAnchorWeight : 1e-4;
    triplets.emplace_back(static_cast<int>(vid), static_cast<int>(vid), anchor);
  }

  Eigen::SparseMatrix<double> lhs(static_cast<int>(nv), static_cast<int>(nv));
  lhs.setFromTriplets(triplets.begin(), triplets.end());
  Eigen::SimplicialLDLT<Eigen::SparseMatrix<double>> solver;
  solver.compute(lhs);
  if (solver.info() != Eigen::Success) {
    std::cerr << "[Regularize] Eigen SimplicialLDLT factorization failed.\n";
    return;
  }

  for (int it = 0; it < iterations; ++it) {
    Eigen::MatrixXd rhs = Eigen::MatrixXd::Zero(static_cast<int>(nv), 3);

    // Local step: fit best rigid/similarity-scaled ideal cube to each hex cell.
    for (unsigned int pid = 0; pid < np; ++pid) {
      const auto& pv = hex_mesh.adj_p2v(pid);
      if (pv.size() != 8) continue;

      Eigen::Matrix<double, 3, 8> cur;
      Eigen::Vector3d centroid = Eigen::Vector3d::Zero();
      for (int i = 0; i < 8; ++i) {
        const auto& p = hex_mesh.vert(pv[i]);
        cur.col(i) = Eigen::Vector3d(p.x(), p.y(), p.z());
        centroid += cur.col(i);
      }
      centroid /= 8.0;
      cur.colwise() -= centroid;

      // SVD for optimal proper rotation R minimizing || cur - s * R * ideal ||.
      Eigen::Matrix3d cov = cur * ideal.transpose();
      Eigen::JacobiSVD<Eigen::Matrix3d> svd(
          cov, Eigen::ComputeFullU | Eigen::ComputeFullV);
      Eigen::Matrix3d r = svd.matrixU() * svd.matrixV().transpose();
      if (r.determinant() < 0.0) {
        Eigen::Matrix3d u = svd.matrixU();
        u.col(2) *= -1.0;
        r = u * svd.matrixV().transpose();
      }

      double ideal_norm2 = ideal.squaredNorm();
      double scale = std::max(1e-6, (r * ideal).cwiseProduct(cur).sum() /
                                        std::max(ideal_norm2, 1e-12));
      Eigen::Matrix<double, 3, 8> target = scale * (r * ideal);

      for (int i = 0; i < 8; ++i) {
        rhs.row(static_cast<int>(pv[i])) += target.col(i).transpose();
      }
    }

    // Boundary fidelity term.
    for (unsigned int vid = 0; vid < nv; ++vid) {
      double anchor = is_srf[vid] ? kBoundaryAnchorWeight : 1e-4;
      rhs.row(static_cast<int>(vid)) += anchor * orig_pos[vid].transpose();
    }

    // Global step: solve for x, y, z simultaneously.
    Eigen::MatrixXd sol = solver.solve(rhs);
    if (solver.info() != Eigen::Success) break;

    for (unsigned int vid = 0; vid < nv; ++vid) {
      hex_mesh.vert(vid) = cinolib::vec3d(sol(static_cast<int>(vid), 0),
                                          sol(static_cast<int>(vid), 1),
                                          sol(static_cast<int>(vid), 2));
    }
  }

  hex_mesh.update_normals();
}

HexQualityStats HexMeshOptimizer::ComputeQualityStats(
    const cinolib::Hexmesh<>& hex_mesh) {
  HexQualityStats stats;
  stats.num_verts = hex_mesh.num_verts();
  stats.num_edges = hex_mesh.num_edges();
  stats.num_faces = hex_mesh.num_faces();
  stats.num_polys = hex_mesh.num_polys();

  if (stats.num_polys == 0) return stats;

  double min_sj = std::numeric_limits<double>::max();
  double sum_sj = 0.0;
  for (unsigned int pid = 0; pid < stats.num_polys; ++pid) {
    const auto& pv = hex_mesh.adj_p2v(pid);
    if (pv.size() != 8) continue;
    double sj = cinolib::hex_scaled_jacobian(
        hex_mesh.vert(pv[0]), hex_mesh.vert(pv[1]), hex_mesh.vert(pv[2]),
        hex_mesh.vert(pv[3]), hex_mesh.vert(pv[4]), hex_mesh.vert(pv[5]),
        hex_mesh.vert(pv[6]), hex_mesh.vert(pv[7]));
    min_sj = std::min(min_sj, sj);
    sum_sj += sj;
    if (sj <= 0.0) ++stats.num_inverted;
  }
  stats.min_scaled_jacobian = min_sj;
  stats.avg_scaled_jacobian = sum_sj / static_cast<double>(stats.num_polys);

  for (unsigned int eid = 0; eid < stats.num_edges; ++eid) {
    if (hex_mesh.edge_is_singular(eid)) ++stats.num_singular_edges;
  }
  return stats;
}

void HexMeshOptimizer::PrintQualityStats(const cinolib::Hexmesh<>& hex_mesh,
                                         const std::string& label) {
  HexQualityStats s = ComputeQualityStats(hex_mesh);
  std::cout << "[" << label << "] V=" << s.num_verts << ", E=" << s.num_edges
            << ", F=" << s.num_faces << ", C=" << s.num_polys
            << " | SingularE=" << s.num_singular_edges
            << " | Scaled Jacobian: min=" << s.min_scaled_jacobian
            << ", avg=" << s.avg_scaled_jacobian
            << ", non-positive=" << s.num_inverted << "\n";
}

}  // namespace medial_hex
