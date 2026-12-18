#include "branch_processor.h"

#include <Eigen/Eigenvalues>
#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <unordered_set>

#include "edge_subdivision.h"

namespace medial_hex {

namespace {

constexpr double kPi = 3.14159265358979323846;

Eigen::Vector3d ToEigen(const cinolib::vec3d& v) {
  return Eigen::Vector3d(v.x(), v.y(), v.z());
}

cinolib::vec3d ToCino(const Eigen::Vector3d& v) {
  return cinolib::vec3d(v.x(), v.y(), v.z());
}

std::vector<Eigen::Vector3d> ComputePrincipalComponents(
    const std::vector<Eigen::Vector3d>& vectors) {
  if (vectors.empty()) {
    return {Eigen::Vector3d::UnitX(), Eigen::Vector3d::UnitY(),
            Eigen::Vector3d::UnitZ()};
  }
  Eigen::Matrix3d cov = Eigen::Matrix3d::Zero();
  for (const auto& v : vectors) {
    cov += v * v.transpose();
  }
  cov /= static_cast<double>(vectors.size());
  Eigen::SelfAdjointEigenSolver<Eigen::Matrix3d> solver(cov);
  Eigen::Matrix3d evecs = solver.eigenvectors();
  // Return eigenvectors ordered by descending eigenvalue.
  return {evecs.col(2).normalized(), evecs.col(1).normalized(),
          evecs.col(0).normalized()};
}

}  // namespace

bool BranchProcessor::IsSharpCurveCorner(const MedialMesh& medial_mesh,
                                         uint32_t vid) const {
  if (!medial_mesh.AdjVertToFaces(vid).empty()) return false;
  const auto& inc_edges = medial_mesh.AdjVertToEdges(vid);
  if (inc_edges.size() != 2) return false;

  uint32_t v0 = medial_mesh.OtherVertex(inc_edges[0], vid);
  uint32_t v1 = medial_mesh.OtherVertex(inc_edges[1], vid);
  cinolib::vec3d d0 = medial_mesh.Vertex(v0) - medial_mesh.Vertex(vid);
  cinolib::vec3d d1 = medial_mesh.Vertex(v1) - medial_mesh.Vertex(vid);
  if (d0.norm() < 1e-12 || d1.norm() < 1e-12) return false;
  d0.normalize();
  d1.normalize();
  // Angle smaller than ~150 degrees (cos > -0.866) treated as corner branch.
  return d0.dot(d1) > -0.866;
}

std::array<Eigen::Vector3d, 3> BranchProcessor::OptimizeBranchOrientation(
    const std::vector<Eigen::Vector3d>& outgoing_dirs) const {
  auto pca = ComputePrincipalComponents(outgoing_dirs);
  Eigen::Vector3d local_z = pca[0].normalized();
  Eigen::Vector3d local_x = pca[1].normalized();
  if (std::abs(local_z.dot(local_x)) > 0.99) {
    Eigen::Vector3d fallback = std::abs(local_z.x()) < 0.9
                                   ? Eigen::Vector3d::UnitX()
                                   : Eigen::Vector3d::UnitY();
    local_x = local_z.cross(fallback).normalized();
  } else {
    local_x = (local_x - local_z * local_z.dot(local_x)).normalized();
  }

  auto eval_cost = [&](const Eigen::Vector3d& z,
                       const Eigen::Vector3d& x) -> double {
    Eigen::Vector3d y = x.cross(z).normalized();
    double cost = 0.0;
    for (const auto& d : outgoing_dirs) {
      cost += std::abs(x.dot(d)) + std::abs(y.dot(d)) + std::abs(z.dot(d));
    }
    return cost;
  };

  double best_cost = std::numeric_limits<double>::max();
  Eigen::Vector3d best_x = local_x;
  Eigen::Vector3d best_z = local_z;

  const double one_deg = kPi / 180.0;
  for (int iter = 0; iter < 20; ++iter) {
    Eigen::AngleAxisd step_rot(one_deg, local_z);
    Eigen::Quaterniond q(step_rot);
    Eigen::Vector3d iter_best_x = local_x;
    double iter_min = eval_cost(local_z, local_x);

    Eigen::Vector3d cur_x = local_x;
    for (int angle = 1; angle < 90; ++angle) {
      cur_x = (q * cur_x).normalized();
      double c = eval_cost(local_z, cur_x);
      if (c < iter_min) {
        iter_min = c;
        iter_best_x = cur_x;
      }
    }

    local_x = iter_best_x.cross(local_z).normalized();
    local_z = iter_best_x;

    if (iter_min < best_cost) {
      best_cost = iter_min;
      best_x = local_x;
      best_z = local_z;
    }
  }

  Eigen::Vector3d best_y = best_z.cross(best_x).normalized();
  return {best_x.normalized(), best_y.normalized(), best_z.normalized()};
}

void BranchProcessor::PlaceBranchHex(
    const MedialMesh& medial_mesh, uint32_t vid,
    const std::vector<Eigen::Vector3d>& outgoing_dirs,
    cinolib::Hexmesh<>& hex_mesh) const {
  auto axes = OptimizeBranchOrientation(outgoing_dirs);
  const cinolib::vec3d center = medial_mesh.Vertex(vid);
  const double half_diag =
      medial_mesh.Radius(vid) * radius_scale_ / std::sqrt(2.0);

  // Reference cube corner signs matching CinoLib hex vertex ordering.
  static constexpr int kSigns[8][3] = {
      {-1, -1, -1}, {1, -1, -1}, {1, 1, -1}, {-1, 1, -1},
      {-1, -1, 1},  {1, -1, 1},  {1, 1, 1},  {-1, 1, 1},
  };

  std::vector<unsigned int> vids;
  vids.reserve(8);
  for (int i = 0; i < 8; ++i) {
    Eigen::Vector3d dir = (axes[0] * kSigns[i][0] + axes[1] * kSigns[i][1] +
                           axes[2] * kSigns[i][2])
                              .normalized();
    cinolib::vec3d p = center + ToCino(dir) * half_diag;
    vids.push_back(hex_mesh.vert_add(p));
  }
  hex_mesh.poly_add(vids);
}

std::unique_ptr<cinolib::Octree> BranchProcessor::BuildSurfaceOctree(
    const cinolib::Hexmesh<>& hex_mesh) const {
  auto octree = std::make_unique<cinolib::Octree>(8, 16);
  unsigned int count = 0;
  for (unsigned int fid = 0; fid < hex_mesh.num_faces(); ++fid) {
    if (!hex_mesh.face_is_on_srf(fid)) continue;
    const auto& fv = hex_mesh.adj_f2v(fid);
    if (fv.size() != 4) continue;
    octree->push_triangle(fid, hex_mesh.vert(fv[0]), hex_mesh.vert(fv[1]),
                          hex_mesh.vert(fv[2]));
    octree->push_triangle(fid, hex_mesh.vert(fv[0]), hex_mesh.vert(fv[2]),
                          hex_mesh.vert(fv[3]));
    ++count;
  }
  if (count > 0) octree->build();
  return octree;
}

void BranchProcessor::Process(const MedialMesh& medial_mesh,
                              cinolib::Hexmesh<>& hex_mesh,
                              bool split_multi_hit_faces) {
  int total_branches = 0;
  int pure_curve_branches = 0;
  std::vector<RayQuery> surface_branch_rays;

  // 1. Detect branch nodes and place oriented cubes at pure curve-curve
  // branches.
  for (uint32_t vid = 0; vid < medial_mesh.NumVertices(); ++vid) {
    const auto& inc_edges = medial_mesh.AdjVertToEdges(vid);
    const auto& inc_faces = medial_mesh.AdjVertToFaces(vid);

    std::vector<uint32_t> curve_edges;
    for (uint32_t eid : inc_edges) {
      if (medial_mesh.IsCurveEdge(eid)) curve_edges.push_back(eid);
    }
    if (curve_edges.empty()) continue;

    if (inc_faces.empty()) {
      // Pure curve vertex: branch if degree >= 3 or sharp corner.
      if (curve_edges.size() >= 3 || IsSharpCurveCorner(medial_mesh, vid)) {
        ++total_branches;
        ++pure_curve_branches;
        std::vector<Eigen::Vector3d> dirs;
        for (uint32_t eid : curve_edges) {
          uint32_t nb = medial_mesh.OtherVertex(eid, vid);
          Eigen::Vector3d d =
              ToEigen(medial_mesh.Vertex(nb) - medial_mesh.Vertex(vid));
          if (d.norm() > 1e-12) dirs.push_back(d.normalized());
        }
        PlaceBranchHex(medial_mesh, vid, dirs, hex_mesh);
      }
    } else {
      // Curve-surface branch node.
      ++total_branches;
      for (uint32_t eid : curve_edges) {
        uint32_t nb = medial_mesh.OtherVertex(eid, vid);
        cinolib::vec3d dir = medial_mesh.Vertex(nb) - medial_mesh.Vertex(vid);
        if (dir.norm() < 1e-12) continue;
        dir.normalize();
        surface_branch_rays.push_back({vid, eid, medial_mesh.Vertex(vid), dir});
      }
    }
  }

  if (pure_curve_branches > 0) {
    hex_mesh.poly_fix_orientation();
    hex_mesh.update_normals();
  }

  std::cout << "[BranchProcessor] Total branches: " << total_branches
            << ", pure curve branches: " << pure_curve_branches << "\n";

  // 2. Optionally split surface-skeleton hex faces hit by multiple rays.
  if (!split_multi_hit_faces || surface_branch_rays.empty() ||
      hex_mesh.num_polys() == 0) {
    return;
  }

  for (int iter = 0; iter < 8; ++iter) {
    auto octree = BuildSurfaceOctree(hex_mesh);
    std::unordered_map<unsigned int, std::vector<size_t>> face_hits;
    std::vector<cinolib::vec3d> hit_points(surface_branch_rays.size());

    for (size_t i = 0; i < surface_branch_rays.size(); ++i) {
      double min_t = 0.0;
      unsigned int fid = 0;
      if (octree->intersects_ray(surface_branch_rays[i].origin,
                                 surface_branch_rays[i].dir, min_t, fid)) {
        face_hits[fid].push_back(i);
        hit_points[i] =
            surface_branch_rays[i].origin + surface_branch_rays[i].dir * min_t;
      }
    }

    unsigned int split_eid = UINT32_MAX;
    for (const auto& kv : face_hits) {
      if (kv.second.size() < 2) continue;
      unsigned int fid = kv.first;
      // Choose the face edge most aligned with the separation vector between
      // the first two ray intersections.
      cinolib::vec3d sep = hit_points[kv.second[1]] - hit_points[kv.second[0]];
      if (sep.norm() > 1e-12) sep.normalize();
      double best_dot = -1.0;
      for (unsigned int eid : hex_mesh.adj_f2e(fid)) {
        cinolib::vec3d ed =
            hex_mesh.edge_vert(eid, 1) - hex_mesh.edge_vert(eid, 0);
        if (ed.norm() < 1e-12) continue;
        ed.normalize();
        double d = std::abs(ed.dot(sep));
        if (d > best_dot) {
          best_dot = d;
          split_eid = eid;
        }
      }
      if (split_eid != UINT32_MAX) break;
    }

    if (split_eid == UINT32_MAX) break;
    SubdivideEdgeSheet(hex_mesh, split_eid, 2);
  }
}

}  // namespace medial_hex
