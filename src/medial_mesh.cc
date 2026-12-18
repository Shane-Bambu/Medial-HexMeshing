#include "medial_mesh.h"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <sstream>

namespace medial_hex {

namespace {

cinolib::vec3d ComputeBarycentric(const cinolib::vec3d& p,
                                  const cinolib::vec3d& a,
                                  const cinolib::vec3d& b,
                                  const cinolib::vec3d& c) {
  cinolib::vec3d v0 = b - a;
  cinolib::vec3d v1 = c - a;
  cinolib::vec3d v2 = p - a;
  double d00 = v0.dot(v0);
  double d01 = v0.dot(v1);
  double d11 = v1.dot(v1);
  double d20 = v2.dot(v0);
  double d21 = v2.dot(v1);
  double denom = d00 * d11 - d01 * d01;
  if (std::abs(denom) < 1e-18) {
    return cinolib::vec3d(1.0 / 3.0, 1.0 / 3.0, 1.0 / 3.0);
  }
  double v = (d11 * d20 - d01 * d21) / denom;
  double w = (d00 * d21 - d01 * d20) / denom;
  double u = 1.0 - v - w;
  return cinolib::vec3d(u, v, w);
}

}  // namespace

uint64_t MedialMesh::PackEdgeKey(uint32_t v0, uint32_t v1) {
  if (v0 > v1) std::swap(v0, v1);
  return (static_cast<uint64_t>(v0) << 32) | static_cast<uint64_t>(v1);
}

uint32_t MedialMesh::AddOrFindEdge(uint32_t v0, uint32_t v1) {
  uint64_t key = PackEdgeKey(v0, v1);
  auto it = edge_lookup_.find(key);
  if (it != edge_lookup_.end()) return it->second;
  uint32_t eid = static_cast<uint32_t>(edges_.size());
  edges_.push_back({v0, v1});
  edge_lookup_[key] = eid;
  return eid;
}

bool MedialMesh::LoadMa(const std::string& filename) {
  std::ifstream in(filename);
  if (!in.is_open()) {
    std::cerr << "[MedialMesh] Failed to open file: " << filename << "\n";
    return false;
  }

  vertices_.clear();
  radii_.clear();
  edges_.clear();
  faces_.clear();
  edge_lookup_.clear();
  surface_octree_.reset();
  full_octree_.reset();

  std::string line;
  if (!std::getline(in, line)) return false;
  int nv = 0, ne = 0, nf = 0;
  {
    std::istringstream ss(line);
    ss >> nv >> ne >> nf;
  }
  vertices_.reserve(nv);
  radii_.reserve(nv);
  edges_.reserve(ne);
  faces_.reserve(nf);

  while (std::getline(in, line)) {
    if (line.empty()) continue;
    std::istringstream ss(line);
    char tag = 0;
    ss >> tag;
    if (tag == 'v') {
      double x = 0.0, y = 0.0, z = 0.0, r = 0.0;
      ss >> x >> y >> z >> r;
      vertices_.emplace_back(x, y, z);
      radii_.push_back(r);
    } else if (tag == 'e') {
      uint32_t v0 = 0, v1 = 0;
      ss >> v0 >> v1;
      if (v0 < vertices_.size() && v1 < vertices_.size() && v0 != v1) {
        AddOrFindEdge(v0, v1);
      }
    } else if (tag == 'f') {
      uint32_t v0 = 0, v1 = 0, v2 = 0;
      ss >> v0 >> v1 >> v2;
      if (v0 < vertices_.size() && v1 < vertices_.size() &&
          v2 < vertices_.size()) {
        faces_.push_back({v0, v1, v2});
        AddOrFindEdge(v0, v1);
        AddOrFindEdge(v1, v2);
        AddOrFindEdge(v2, v0);
      }
    }
  }

  BuildAdjacency();
  return !vertices_.empty();
}

bool MedialMesh::SaveMa(const std::string& filename) const {
  std::ofstream out(filename);
  if (!out.is_open()) return false;
  out << vertices_.size() << " " << edges_.size() << " " << faces_.size()
      << "\n";
  for (size_t i = 0; i < vertices_.size(); ++i) {
    out << "v " << vertices_[i].x() << " " << vertices_[i].y() << " "
        << vertices_[i].z() << " " << radii_[i] << "\n";
  }
  for (const auto& e : edges_) {
    out << "e " << e[0] << " " << e[1] << "\n";
  }
  for (const auto& f : faces_) {
    out << "f " << f[0] << " " << f[1] << " " << f[2] << "\n";
  }
  return true;
}

void MedialMesh::BuildAdjacency() {
  v2e_.assign(vertices_.size(), {});
  v2f_.assign(vertices_.size(), {});
  e2f_.assign(edges_.size(), {});
  f2e_.assign(faces_.size(), {});
  edge_lookup_.clear();

  for (uint32_t eid = 0; eid < edges_.size(); ++eid) {
    uint32_t v0 = edges_[eid][0];
    uint32_t v1 = edges_[eid][1];
    edge_lookup_[PackEdgeKey(v0, v1)] = eid;
    v2e_[v0].push_back(eid);
    v2e_[v1].push_back(eid);
  }
  for (uint32_t fid = 0; fid < faces_.size(); ++fid) {
    const auto& f = faces_[fid];
    v2f_[f[0]].push_back(fid);
    v2f_[f[1]].push_back(fid);
    v2f_[f[2]].push_back(fid);
    uint32_t e0 = FindEdge(f[0], f[1]);
    uint32_t e1 = FindEdge(f[1], f[2]);
    uint32_t e2 = FindEdge(f[2], f[0]);
    f2e_[fid] = {e0, e1, e2};
    e2f_[e0].push_back(fid);
    e2f_[e1].push_back(fid);
    e2f_[e2].push_back(fid);
  }
  surface_octree_.reset();
  full_octree_.reset();
}

uint32_t MedialMesh::FindEdge(uint32_t v0, uint32_t v1) const {
  auto it = edge_lookup_.find(PackEdgeKey(v0, v1));
  return it == edge_lookup_.end() ? kInvalidId : it->second;
}

uint32_t MedialMesh::OtherVertex(uint32_t eid, uint32_t vid) const {
  return edges_[eid][0] == vid ? edges_[eid][1] : edges_[eid][0];
}

bool MedialMesh::IsSurfaceManifold() const {
  for (uint32_t eid = 0; eid < edges_.size(); ++eid) {
    if (e2f_[eid].size() > 2) return false;
  }
  return true;
}

void MedialMesh::EnsureOctrees() const {
  if (!surface_octree_ && !faces_.empty()) {
    surface_octree_ = std::make_unique<cinolib::Octree>(8, 16);
    for (uint32_t fid = 0; fid < faces_.size(); ++fid) {
      const auto& f = faces_[fid];
      surface_octree_->push_triangle(fid, vertices_[f[0]], vertices_[f[1]],
                                     vertices_[f[2]]);
    }
    surface_octree_->build();
  }
  if (!full_octree_) {
    full_octree_ = std::make_unique<cinolib::Octree>(8, 16);
    full_item_face_id_.clear();
    full_item_edge_id_.clear();
    uint32_t item_id = 0;
    for (uint32_t fid = 0; fid < faces_.size(); ++fid) {
      const auto& f = faces_[fid];
      full_octree_->push_triangle(item_id++, vertices_[f[0]], vertices_[f[1]],
                                  vertices_[f[2]]);
      full_item_face_id_.push_back(fid);
      full_item_edge_id_.push_back(kInvalidId);
    }
    for (uint32_t eid = 0; eid < edges_.size(); ++eid) {
      if (!IsCurveEdge(eid)) continue;
      full_octree_->push_segment(item_id++, vertices_[edges_[eid][0]],
                                 vertices_[edges_[eid][1]]);
      full_item_face_id_.push_back(kInvalidId);
      full_item_edge_id_.push_back(eid);
    }
    if (item_id > 0) {
      full_octree_->build();
    }
  }
}

double MedialMesh::QueryRadius(const cinolib::vec3d& point) const {
  EnsureOctrees();
  if (!full_octree_ || full_item_face_id_.empty()) {
    // Fallback to nearest vertex
    double best_d2 = 1e30;
    double best_r = 0.0;
    for (size_t i = 0; i < vertices_.size(); ++i) {
      double d2 = (vertices_[i] - point).norm_sqrd();
      if (d2 < best_d2) {
        best_d2 = d2;
        best_r = radii_[i];
      }
    }
    return best_r;
  }

  unsigned int item_id = 0;
  cinolib::vec3d closest;
  double dist = 0.0;
  full_octree_->closest_point(point, item_id, closest, dist);

  uint32_t fid = full_item_face_id_[item_id];
  if (fid != kInvalidId) {
    const auto& f = faces_[fid];
    cinolib::vec3d bary = ComputeBarycentric(closest, vertices_[f[0]],
                                             vertices_[f[1]], vertices_[f[2]]);
    double w0 = std::clamp(bary[0], 0.0, 1.0);
    double w1 = std::clamp(bary[1], 0.0, 1.0);
    double w2 = std::clamp(bary[2], 0.0, 1.0);
    double sum = w0 + w1 + w2;
    if (sum > 1e-12) {
      return (w0 * radii_[f[0]] + w1 * radii_[f[1]] + w2 * radii_[f[2]]) / sum;
    }
    return (radii_[f[0]] + radii_[f[1]] + radii_[f[2]]) / 3.0;
  }

  uint32_t eid = full_item_edge_id_[item_id];
  uint32_t v0 = edges_[eid][0];
  uint32_t v1 = edges_[eid][1];
  double len = (vertices_[v1] - vertices_[v0]).norm();
  if (len < 1e-12) return 0.5 * (radii_[v0] + radii_[v1]);
  double t = std::clamp((closest - vertices_[v0]).norm() / len, 0.0, 1.0);
  return (1.0 - t) * radii_[v0] + t * radii_[v1];
}

cinolib::vec3d MedialMesh::ClosestPointOnSurface(
    const cinolib::vec3d& point) const {
  EnsureOctrees();
  if (!surface_octree_) return point;
  return surface_octree_->closest_point(point);
}

}  // namespace medial_hex
