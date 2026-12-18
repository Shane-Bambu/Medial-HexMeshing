#include "conforming_tessellation.h"

#ifdef USE_GUROBI
#include <gurobi_c++.h>
#endif

#include <algorithm>
#include <cmath>
#include <iostream>
#include <limits>
#include <queue>
#include <set>

#include <cinolib/quality_hex.h>

#include "edge_subdivision.h"

namespace medial_hex {

namespace {

// Returns the edge on quad face `fid` perpendicular to `eid` (sharing one
// vertex).
unsigned int FindPerpendicularFaceEdge(const cinolib::Hexmesh<>& hex_mesh,
                                       unsigned int fid, unsigned int eid) {
  unsigned int u0 = hex_mesh.edge_vert_id(eid, 0);
  unsigned int u1 = hex_mesh.edge_vert_id(eid, 1);
  for (unsigned int feid : hex_mesh.adj_f2e(fid)) {
    if (feid == eid) continue;
    unsigned int w0 = hex_mesh.edge_vert_id(feid, 0);
    unsigned int w1 = hex_mesh.edge_vert_id(feid, 1);
    if (w0 == u0 || w0 == u1 || w1 == u0 || w1 == u1) return feid;
  }
  return UINT32_MAX;
}

// Returns the unique opposite edge on quad face `fid` sharing no vertices with
// `eid`.
unsigned int FindOppositeFaceEdge(const cinolib::Hexmesh<>& hex_mesh,
                                  unsigned int fid, unsigned int eid) {
  unsigned int u0 = hex_mesh.edge_vert_id(eid, 0);
  unsigned int u1 = hex_mesh.edge_vert_id(eid, 1);
  for (unsigned int feid : hex_mesh.adj_f2e(fid)) {
    unsigned int w0 = hex_mesh.edge_vert_id(feid, 0);
    unsigned int w1 = hex_mesh.edge_vert_id(feid, 1);
    if (w0 != u0 && w0 != u1 && w1 != u0 && w1 != u1) return feid;
  }
  return UINT32_MAX;
}

// Re-locates the boundary quad face of `hex_mesh` closest to `ray` after any
// topological subdivision.
unsigned int LocateHitFace(const cinolib::Octree& octree,
                           const cinolib::vec3d& origin,
                           const cinolib::vec3d& dir,
                           cinolib::vec3d* hit_point) {
  std::set<std::pair<double, unsigned int>> hits;
  if (!octree.intersects_ray(origin, dir, hits) || hits.empty()) {
    return UINT32_MAX;
  }
  for (const auto& h : hits) {
    if (h.first > 1e-9) {
      if (hit_point) *hit_point = origin + dir * h.first;
      return h.second;
    }
  }
  if (hit_point) *hit_point = origin + dir * hits.begin()->first;
  return hits.begin()->second;
}

}  // namespace

bool ConformingTessellation::IsSharpCurveCorner(const MedialMesh& medial_mesh,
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
  return d0.dot(d1) > -0.866;
}

std::unique_ptr<cinolib::Octree> ConformingTessellation::BuildSurfaceOctree(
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

void ConformingTessellation::CollectChainsAndRays(
    const MedialMesh& medial_mesh, const cinolib::Hexmesh<>& hex_mesh,
    std::vector<RayHit>& rays, std::vector<CurveChain>& b2b_chains,
    std::vector<CurveChain>& b2e_chains,
    std::unordered_map<uint64_t, int>& ve_to_ray) const {
  std::unordered_set<uint32_t> branch_nodes;
  std::unordered_set<uint32_t> joint_nodes;
  std::unordered_set<uint32_t> end_nodes;

  for (uint32_t vid = 0; vid < medial_mesh.NumVertices(); ++vid) {
    std::vector<uint32_t> curve_edges;
    for (uint32_t eid : medial_mesh.AdjVertToEdges(vid)) {
      if (medial_mesh.IsCurveEdge(eid)) curve_edges.push_back(eid);
    }
    if (curve_edges.empty()) continue;

    if (!medial_mesh.AdjVertToFaces(vid).empty()) {
      branch_nodes.insert(vid);
    } else if (curve_edges.size() == 1) {
      end_nodes.insert(vid);
    } else if (curve_edges.size() >= 3 ||
               IsSharpCurveCorner(medial_mesh, vid)) {
      branch_nodes.insert(vid);
    } else {
      joint_nodes.insert(vid);
    }
  }

  auto octree = BuildSurfaceOctree(hex_mesh);

  // Cast rays for every outgoing curve edge at every branch node.
  for (uint32_t bvid : branch_nodes) {
    for (uint32_t eid : medial_mesh.AdjVertToEdges(bvid)) {
      if (!medial_mesh.IsCurveEdge(eid)) continue;
      uint32_t nb = medial_mesh.OtherVertex(eid, bvid);
      cinolib::vec3d dir = medial_mesh.Vertex(nb) - medial_mesh.Vertex(bvid);
      if (dir.norm() < 1e-12) continue;
      dir.normalize();

      RayHit hit;
      hit.medial_vid = bvid;
      hit.medial_eid = eid;
      hit.origin = medial_mesh.Vertex(bvid);
      hit.dir = dir;
      hit.hit_fid = LocateHitFace(*octree, hit.origin, hit.dir, &hit.hit_point);
      hit.valid = (hit.hit_fid != UINT32_MAX);

      int rid = static_cast<int>(rays.size());
      ve_to_ray[PackVeKey(bvid, eid)] = rid;
      rays.push_back(hit);
    }
  }

  // Trace all curve chains starting from branch nodes.
  std::unordered_set<uint32_t> visited_curve_edges;
  for (uint32_t bvid : branch_nodes) {
    for (uint32_t start_eid : medial_mesh.AdjVertToEdges(bvid)) {
      if (!medial_mesh.IsCurveEdge(start_eid)) continue;
      if (visited_curve_edges.count(start_eid)) continue;

      CurveChain chain;
      chain.beg_vid = bvid;
      chain.beg_eid = start_eid;
      chain.vertices.push_back(bvid);

      uint32_t cur_eid = start_eid;
      uint32_t cur_vid = medial_mesh.OtherVertex(cur_eid, bvid);
      visited_curve_edges.insert(cur_eid);
      chain.vertices.push_back(cur_vid);

      while (joint_nodes.count(cur_vid)) {
        uint32_t next_eid = MedialMesh::kInvalidId;
        for (uint32_t cand : medial_mesh.AdjVertToEdges(cur_vid)) {
          if (cand != cur_eid && medial_mesh.IsCurveEdge(cand)) {
            next_eid = cand;
            break;
          }
        }
        if (next_eid == MedialMesh::kInvalidId) break;
        visited_curve_edges.insert(next_eid);
        cur_eid = next_eid;
        cur_vid = medial_mesh.OtherVertex(cur_eid, cur_vid);
        chain.vertices.push_back(cur_vid);
      }

      chain.end_vid = cur_vid;
      chain.end_eid = cur_eid;
      if (branch_nodes.count(cur_vid)) {
        b2b_chains.push_back(std::move(chain));
      } else {
        b2e_chains.push_back(std::move(chain));
      }
    }
  }

  std::cout << "[ConformingTessellation] Branches=" << branch_nodes.size()
            << ", ends=" << end_nodes.size()
            << ", b2b chains=" << b2b_chains.size()
            << ", b2e chains=" << b2e_chains.size() << "\n";
}

void ConformingTessellation::SolveConformingSegments(
    const cinolib::Hexmesh<>& hex_mesh, const std::vector<RayHit>& rays,
    const std::vector<CurveChain>& b2b_chains,
    const std::unordered_map<uint64_t, int>& ve_to_ray,
    std::unordered_map<unsigned int, int>& edge_segments,
    std::vector<RayConstraint>& ray_constraints) const {
  // Group rays by hit face and create two perpendicular edge constraints per
  // ray.
  std::unordered_map<unsigned int, std::vector<int>> face_to_rays;
  for (int rid = 0; rid < static_cast<int>(rays.size()); ++rid) {
    if (rays[rid].valid) {
      face_to_rays[rays[rid].hit_fid].push_back(rid);
    }
  }

  std::unordered_map<unsigned int, std::pair<unsigned int, unsigned int>>
      face_edges;
  std::unordered_map<unsigned int, std::vector<std::vector<int>>> edge_to_rcids;
  std::unordered_map<unsigned int, std::unordered_set<unsigned int>> equal_ehs;

  // Map each (ray_id, axis 0/1) -> rcid.
  std::unordered_map<int, std::array<int, 2>> ray_to_rcids;

  for (const auto& kv : face_to_rays) {
    unsigned int fid = kv.first;
    const auto& f_ehs = hex_mesh.adj_f2e(fid);
    if (f_ehs.size() != 4) continue;
    unsigned int e0 = f_ehs[0];
    unsigned int e1 = FindPerpendicularFaceEdge(hex_mesh, fid, e0);
    if (e1 == UINT32_MAX) continue;
    face_edges[fid] = {e0, e1};

    // Determine minimum segment counts if multiple rays share a single face.
    int n_rays = static_cast<int>(kv.second.size());
    std::vector<int> rcs_e0, rcs_e1;
    for (int rid : kv.second) {
      int rc0 = static_cast<int>(ray_constraints.size());
      ray_constraints.push_back({rid, fid, e0, 1});
      int rc1 = static_cast<int>(ray_constraints.size());
      ray_constraints.push_back({rid, fid, e1, 1});
      ray_to_rcids[rid] = {rc0, rc1};
      rcs_e0.push_back(rc0);
      rcs_e1.push_back(rc1);
    }
    edge_segments[e0] = std::max(edge_segments[e0], n_rays);
    edge_segments[e1] = std::max(edge_segments[e1], 1);
    edge_to_rcids[e0].push_back(rcs_e0);
    // On the orthogonal direction, each ray individually equals the edge count.
    for (int rc1 : rcs_e1) {
      edge_to_rcids[e1].push_back({rc1});
    }

    // Collect full sheet equality constraints for e0 and e1.
    for (unsigned int seed_e : {e0, e1}) {
      auto sheet = CollectEdgeSheet(hex_mesh, seed_e);
      for (unsigned int se : sheet) {
        if (!edge_segments.count(se)) edge_segments[se] = 1;
        if (se != seed_e) {
          equal_ehs[seed_e].insert(se);
          equal_ehs[se].insert(seed_e);
        }
      }
    }
  }

  int sz_ehs = static_cast<int>(edge_segments.size());
  int sz_rcs = static_cast<int>(ray_constraints.size());
  if (sz_ehs == 0) return;

  std::vector<int> equal_rcs(sz_rcs);
  for (int i = 0; i < sz_rcs; ++i) equal_rcs[i] = i;

  // Enforce equal cross-section dimensions at both ends of each b2b chain.
  for (const auto& chain : b2b_chains) {
    auto it_beg = ve_to_ray.find(PackVeKey(chain.beg_vid, chain.beg_eid));
    auto it_end = ve_to_ray.find(PackVeKey(chain.end_vid, chain.end_eid));
    if (it_beg == ve_to_ray.end() || it_end == ve_to_ray.end()) continue;
    int r0 = it_beg->second;
    int r1 = it_end->second;
    if (!ray_to_rcids.count(r0) || !ray_to_rcids.count(r1)) continue;
    equal_rcs[ray_to_rcids[r1][0]] = ray_to_rcids[r0][0];
    equal_rcs[ray_to_rcids[r1][1]] = ray_to_rcids[r0][1];
  }

  std::unordered_map<unsigned int, int> eh_to_vid;
  int vid_counter = 0;
  for (const auto& kv : edge_segments) {
    eh_to_vid[kv.first] = vid_counter++;
  }

#ifdef USE_GUROBI
  try {
    GRBEnv env(true);
    env.set(GRB_IntParam_OutputFlag, 0);
    env.set(GRB_DoubleParam_TimeLimit, 300.0);
    env.start();
    GRBModel model(env);

    std::vector<GRBVar> x_vars(sz_ehs);
    for (const auto& kv : edge_segments) {
      int id = eh_to_vid[kv.first];
      x_vars[id] = model.addVar(std::max(1, kv.second), 9999, 1.0, GRB_INTEGER);
    }
    std::vector<GRBVar> y_vars(sz_rcs);
    for (int i = 0; i < sz_rcs; ++i) {
      y_vars[i] = model.addVar(1, 9999, 0.0, GRB_INTEGER);
    }
    model.set(GRB_IntAttr_ModelSense, GRB_MINIMIZE);

    for (const auto& kv : equal_ehs) {
      int v1 = eh_to_vid[kv.first];
      for (unsigned int e2 : kv.second) {
        model.addConstr(x_vars[v1] == x_vars[eh_to_vid[e2]]);
      }
    }
    for (int i = 0; i < sz_rcs; ++i) {
      if (equal_rcs[i] != i) {
        model.addConstr(y_vars[i] == y_vars[equal_rcs[i]]);
      }
    }
    for (const auto& kv : edge_to_rcids) {
      int ve = eh_to_vid[kv.first];
      for (const auto& group : kv.second) {
        GRBLinExpr sum = 0;
        for (int rc : group) sum += y_vars[rc];
        model.addConstr(x_vars[ve] == sum);
      }
    }
    model.optimize();
    for (auto& kv : edge_segments) {
      kv.second =
          std::max(1, static_cast<int>(std::lround(
                          x_vars[eh_to_vid[kv.first]].get(GRB_DoubleAttr_X))));
    }
    for (int i = 0; i < sz_rcs; ++i) {
      ray_constraints[i].segment_count = std::max(
          1, static_cast<int>(std::lround(y_vars[i].get(GRB_DoubleAttr_X))));
    }
  } catch (...) {
    std::cerr << "[ConformingTessellation] Gurobi failed; keeping defaults.\n";
  }
#else
  std::vector<int> x(sz_ehs, 1);
  std::vector<int> y(sz_rcs, 1);
  for (const auto& kv : edge_segments) {
    x[eh_to_vid[kv.first]] = std::max(1, kv.second);
  }
  for (int iter = 0; iter < 500; ++iter) {
    bool changed = false;
    for (const auto& kv : equal_ehs) {
      int v1 = eh_to_vid[kv.first];
      for (unsigned int e2 : kv.second) {
        int v2 = eh_to_vid[e2];
        int m = std::max(x[v1], x[v2]);
        if (x[v1] != m) {
          x[v1] = m;
          changed = true;
        }
        if (x[v2] != m) {
          x[v2] = m;
          changed = true;
        }
      }
    }
    for (int i = 0; i < sz_rcs; ++i) {
      int j = equal_rcs[i];
      if (j != i) {
        int m = std::max(y[i], y[j]);
        if (y[i] != m) {
          y[i] = m;
          changed = true;
        }
        if (y[j] != m) {
          y[j] = m;
          changed = true;
        }
      }
    }
    for (const auto& kv : edge_to_rcids) {
      int ve = eh_to_vid[kv.first];
      for (const auto& group : kv.second) {
        int sum = 0;
        for (int rc : group) sum += y[rc];
        if (x[ve] < sum) {
          x[ve] = sum;
          changed = true;
        } else if (x[ve] > sum && !group.empty()) {
          y[group.front()] += (x[ve] - sum);
          changed = true;
        }
      }
    }
    if (!changed) break;
  }

  int total_segments = 0;
  for (auto& kv : edge_segments) {
    kv.second = x[eh_to_vid[kv.first]];
    total_segments += kv.second;
  }
  for (int i = 0; i < sz_rcs; ++i) {
    ray_constraints[i].segment_count = y[i];
  }
  std::cout << "[ConformingTessellation] Solved conforming split (total edge "
               "segments = "
            << total_segments << ")\n";
#endif
}

std::vector<unsigned int> ConformingTessellation::FindBestGraftingHex(
    const cinolib::Hexmesh<>& hex_mesh,
    const std::vector<unsigned int>& src_verts,
    const std::vector<unsigned int>& dst_verts, double* out_energy) const {
  double best_energy = std::numeric_limits<double>::max();
  std::vector<unsigned int> best_hex = {
      src_verts[0], src_verts[1], src_verts[2], src_verts[3],
      dst_verts[0], dst_verts[1], dst_verts[2], dst_verts[3]};

  for (int flip = 0; flip < 2; ++flip) {
    std::vector<unsigned int> d = dst_verts;
    if (flip == 1) std::reverse(d.begin(), d.end());

    for (int shift = 0; shift < 4; ++shift) {
      std::vector<unsigned int> cand = {src_verts[0],       src_verts[1],
                                        src_verts[2],       src_verts[3],
                                        d[shift % 4],       d[(shift + 1) % 4],
                                        d[(shift + 2) % 4], d[(shift + 3) % 4]};

      cinolib::vec3d p[8];
      for (int i = 0; i < 8; ++i) p[i] = hex_mesh.vert(cand[i]);

      double sj = cinolib::hex_scaled_jacobian(p[0], p[1], p[2], p[3], p[4],
                                               p[5], p[6], p[7]);
      // Also test reversed top/bottom orientation in case face winding points
      // inward.
      double sj_rev = cinolib::hex_scaled_jacobian(p[4], p[5], p[6], p[7], p[0],
                                                   p[1], p[2], p[3]);
      if (sj_rev > sj) {
        sj = sj_rev;
        std::swap_ranges(cand.begin(), cand.begin() + 4, cand.begin() + 4);
      }

      // Twist/edge-length penalty + Scaled Jacobian reward.
      double edge_len_sum = 0.0;
      for (int i = 0; i < 4; ++i) {
        edge_len_sum +=
            (hex_mesh.vert(cand[i + 4]) - hex_mesh.vert(cand[i])).norm();
      }
      double energy = (sj > 0.0 ? (1.0 - sj) * 10.0 : 100.0 - sj * 10.0) +
                      edge_len_sum * 0.01;
      if (energy < best_energy) {
        best_energy = energy;
        best_hex = std::move(cand);
      }
    }
  }

  if (out_energy) *out_energy = best_energy;
  return best_hex;
}

void ConformingTessellation::SweepBranchToEnd(
    const MedialMesh& medial_mesh, const CurveChain& chain,
    unsigned int start_fid, cinolib::Hexmesh<>& hex_mesh) const {
  if (start_fid >= hex_mesh.num_faces() ||
      !hex_mesh.face_is_on_srf(start_fid) || chain.vertices.size() < 2) {
    return;
  }

  std::vector<unsigned int> cur_quad = hex_mesh.adj_f2v(start_fid);
  if (cur_quad.size() != 4) return;

  for (size_t i = 1; i < chain.vertices.size(); ++i) {
    uint32_t prev_vid = chain.vertices[i - 1];
    uint32_t cur_vid = chain.vertices[i];
    const cinolib::vec3d& p_prev = medial_mesh.Vertex(prev_vid);
    const cinolib::vec3d& p_cur = medial_mesh.Vertex(cur_vid);

    cinolib::vec3d dir = p_cur - p_prev;
    if (dir.norm() < 1e-12) continue;
    dir.normalize();

    cinolib::vec3d plane_n = dir;
    if (i + 1 < chain.vertices.size()) {
      cinolib::vec3d dir2 = medial_mesh.Vertex(chain.vertices[i + 1]) - p_cur;
      if (dir2.norm() > 1e-12) {
        dir2.normalize();
        if (dir.dot(dir2) < 0.0) dir2 = -dir2;
        cinolib::vec3d avg = dir + dir2;
        if (avg.norm() > 1e-12) {
          avg.normalize();
          plane_n = avg;
        }
      }
    }

    double denom = plane_n.dot(dir);
    if (std::abs(denom) < 1e-8) denom = (denom >= 0.0 ? 1e-8 : -1e-8);

    std::vector<cinolib::vec3d> next_pts(4);
    double r_max = 0.0;
    for (int k = 0; k < 4; ++k) {
      const cinolib::vec3d& q = hex_mesh.vert(cur_quad[k]);
      double t = plane_n.dot(p_cur - q) / denom;
      next_pts[k] = q + dir * t;
      r_max = std::max(r_max, (next_pts[k] - p_cur).norm());
    }

    double target_r = medial_mesh.Radius(cur_vid) * radius_scale_;
    std::vector<unsigned int> next_quad(4);
    for (int k = 0; k < 4; ++k) {
      cinolib::vec3d offset = next_pts[k] - p_cur;
      if (r_max > 1e-12) {
        offset *= (target_r / r_max);
      }
      next_quad[k] = hex_mesh.vert_add(p_cur + offset);
    }

    auto hex_verts =
        FindBestGraftingHex(hex_mesh, cur_quad, next_quad, nullptr);
    hex_mesh.poly_add(hex_verts);
    cur_quad = std::move(next_quad);
  }
}

void ConformingTessellation::SweepBranchToBranch(
    const MedialMesh& medial_mesh, const CurveChain& chain,
    unsigned int src_fid, unsigned int dst_fid,
    cinolib::Hexmesh<>& hex_mesh) const {
  if (src_fid >= hex_mesh.num_faces() || dst_fid >= hex_mesh.num_faces() ||
      src_fid == dst_fid || !hex_mesh.face_is_on_srf(src_fid) ||
      !hex_mesh.face_is_on_srf(dst_fid) || chain.vertices.size() < 2) {
    return;
  }

  std::vector<unsigned int> cur_quad = hex_mesh.adj_f2v(src_fid);
  std::vector<unsigned int> dst_quad = hex_mesh.adj_f2v(dst_fid);
  if (cur_quad.size() != 4 || dst_quad.size() != 4) return;

  // Sweep intermediate cross-sections along interior curve vertices.
  for (size_t i = 1; i + 1 < chain.vertices.size(); ++i) {
    uint32_t prev_vid = chain.vertices[i - 1];
    uint32_t cur_vid = chain.vertices[i];
    uint32_t next_vid = chain.vertices[i + 1];

    const cinolib::vec3d& p_prev = medial_mesh.Vertex(prev_vid);
    const cinolib::vec3d& p_cur = medial_mesh.Vertex(cur_vid);
    const cinolib::vec3d& p_next = medial_mesh.Vertex(next_vid);

    cinolib::vec3d dir = p_cur - p_prev;
    if (dir.norm() < 1e-12) continue;
    dir.normalize();

    cinolib::vec3d dir2 = p_next - p_cur;
    cinolib::vec3d plane_n = dir;
    if (dir2.norm() > 1e-12) {
      dir2.normalize();
      if (dir.dot(dir2) < 0.0) dir2 = -dir2;
      cinolib::vec3d avg = dir + dir2;
      if (avg.norm() > 1e-12) {
        avg.normalize();
        plane_n = avg;
      }
    }

    double denom = plane_n.dot(dir);
    if (std::abs(denom) < 1e-8) denom = (denom >= 0.0 ? 1e-8 : -1e-8);

    std::vector<cinolib::vec3d> next_pts(4);
    double r_max = 0.0;
    for (int k = 0; k < 4; ++k) {
      const cinolib::vec3d& q = hex_mesh.vert(cur_quad[k]);
      double t = plane_n.dot(p_cur - q) / denom;
      next_pts[k] = q + dir * t;
      r_max = std::max(r_max, (next_pts[k] - p_cur).norm());
    }

    double target_r = medial_mesh.Radius(cur_vid) * radius_scale_;
    std::vector<unsigned int> next_quad(4);
    for (int k = 0; k < 4; ++k) {
      cinolib::vec3d offset = next_pts[k] - p_cur;
      if (r_max > 1e-12) {
        offset *= (target_r / r_max);
      }
      next_quad[k] = hex_mesh.vert_add(p_cur + offset);
    }

    auto hex_verts =
        FindBestGraftingHex(hex_mesh, cur_quad, next_quad, nullptr);
    hex_mesh.poly_add(hex_verts);
    cur_quad = std::move(next_quad);
  }

  // Graft final swept quad face onto the target branch face.
  double grafting_energy = 0.0;
  auto final_hex =
      FindBestGraftingHex(hex_mesh, cur_quad, dst_quad, &grafting_energy);
  std::unordered_set<unsigned int> uniq(final_hex.begin(), final_hex.end());
  if (uniq.size() == 8) {
    hex_mesh.poly_add(final_hex);
    std::cout << "[ConformingTessellation] Grafted b2b chain (energy = "
              << grafting_energy << ")\n";
  }
}

void ConformingTessellation::Execute(const MedialMesh& medial_mesh,
                                     cinolib::Hexmesh<>& hex_mesh) {
  if (hex_mesh.num_polys() == 0) return;

  std::vector<RayHit> rays;
  std::vector<CurveChain> b2b_chains;
  std::vector<CurveChain> b2e_chains;
  std::unordered_map<uint64_t, int> ve_to_ray;

  CollectChainsAndRays(medial_mesh, hex_mesh, rays, b2b_chains, b2e_chains,
                       ve_to_ray);
  if (b2b_chains.empty() && b2e_chains.empty()) return;

  // 1. Solve conforming edge-segment counts.
  std::unordered_map<unsigned int, int> edge_segments;
  std::vector<RayConstraint> ray_constraints;
  SolveConformingSegments(hex_mesh, rays, b2b_chains, ve_to_ray, edge_segments,
                          ray_constraints);

  // 2. Apply sheet subdivisions for any sheet requiring > 1 segments.
  std::unordered_set<unsigned int> subdivided_edges;
  // Store edge endpoints by coordinate pairs because SubdivideEdgeSheet
  // rebuilds edge IDs.
  struct SplitJob {
    cinolib::vec3d p0;
    cinolib::vec3d p1;
    int segments;
  };
  std::vector<SplitJob> jobs;
  for (const auto& kv : edge_segments) {
    if (kv.second <= 1 || subdivided_edges.count(kv.first)) continue;
    auto sheet = CollectEdgeSheet(hex_mesh, kv.first);
    for (unsigned int se : sheet) subdivided_edges.insert(se);
    jobs.push_back({hex_mesh.edge_vert(kv.first, 0),
                    hex_mesh.edge_vert(kv.first, 1), kv.second});
  }
  for (const auto& job : jobs) {
    // Re-locate the edge in the updated mesh by matching endpoints.
    unsigned int target_eid = UINT32_MAX;
    for (unsigned int eid = 0; eid < hex_mesh.num_edges(); ++eid) {
      const auto& a = hex_mesh.edge_vert(eid, 0);
      const auto& b = hex_mesh.edge_vert(eid, 1);
      if (((a - job.p0).norm() < 1e-7 && (b - job.p1).norm() < 1e-7) ||
          ((a - job.p1).norm() < 1e-7 && (b - job.p0).norm() < 1e-7)) {
        target_eid = eid;
        break;
      }
    }
    if (target_eid != UINT32_MAX) {
      SubdivideEdgeSheet(hex_mesh, target_eid, job.segments);
    }
  }

  // 3. Re-cast rays on the conformed hex-mesh so every chain has exact face
  // IDs.
  auto octree = BuildSurfaceOctree(hex_mesh);
  for (auto& r : rays) {
    r.hit_fid = LocateHitFace(*octree, r.origin, r.dir, &r.hit_point);
    r.valid = (r.hit_fid != UINT32_MAX);
  }

  // 4. Sweep all branch-to-end and branch-to-branch chains.
  for (const auto& chain : b2e_chains) {
    auto it = ve_to_ray.find(PackVeKey(chain.beg_vid, chain.beg_eid));
    if (it == ve_to_ray.end() || !rays[it->second].valid) continue;
    SweepBranchToEnd(medial_mesh, chain, rays[it->second].hit_fid, hex_mesh);
  }

  for (const auto& chain : b2b_chains) {
    auto it_beg = ve_to_ray.find(PackVeKey(chain.beg_vid, chain.beg_eid));
    auto it_end = ve_to_ray.find(PackVeKey(chain.end_vid, chain.end_eid));
    if (it_beg == ve_to_ray.end() || it_end == ve_to_ray.end()) continue;
    if (!rays[it_beg->second].valid || !rays[it_end->second].valid) continue;
    SweepBranchToBranch(medial_mesh, chain, rays[it_beg->second].hit_fid,
                        rays[it_end->second].hit_fid, hex_mesh);
  }

  hex_mesh.poly_fix_orientation();
  hex_mesh.update_normals();
}

}  // namespace medial_hex
