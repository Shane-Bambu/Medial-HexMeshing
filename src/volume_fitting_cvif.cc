#include "volume_fitting_cvif.h"

#include <omp.h>

#include <cmath>
#include <iostream>
#include <unordered_set>

#include <cinolib/octree.h>

#include "hex_mesh_optimizer.h"

namespace medial_hex {

VolumeFittingCvif::SubdivisionResult
VolumeFittingCvif::SubdivideCatmullClarkWithWeights(
    const cinolib::Quadmesh<>& control_mesh, int iterations) const {
  SubdivisionResult res;
  res.quad_mesh = control_mesh;
  res.weights.resize(control_mesh.num_verts());
  for (unsigned int vid = 0; vid < control_mesh.num_verts(); ++vid) {
    res.weights[vid][vid] = 1.0;
  }

  for (int it = 0; it < iterations; ++it) {
    const cinolib::Quadmesh<>& cur = res.quad_mesh;
    const auto& cur_w = res.weights;
    const unsigned int nv = cur.num_verts();
    const unsigned int ne = cur.num_edges();
    const unsigned int nf = cur.num_polys();

    std::vector<cinolib::vec3d> next_verts;
    next_verts.reserve(nv + ne + nf);
    std::vector<std::unordered_map<unsigned int, double>> next_w(nv + ne + nf);

    auto add_weighted = [](std::unordered_map<unsigned int, double>& dst,
                           const std::unordered_map<unsigned int, double>& src,
                           double scale) {
      for (const auto& kv : src) dst[kv.first] += kv.second * scale;
    };

    // 1. Face points: indices [nv, nv + nf).
    std::vector<cinolib::vec3d> face_pts(nf, cinolib::vec3d(0.0, 0.0, 0.0));
    for (unsigned int pid = 0; pid < nf; ++pid) {
      const auto& pverts = cur.adj_p2v(pid);
      double inv_k = 1.0 / static_cast<double>(pverts.size());
      for (unsigned int v : pverts) {
        face_pts[pid] += cur.vert(v) * inv_k;
        add_weighted(next_w[nv + pid], cur_w[v], inv_k);
      }
    }

    // 2. Edge points: indices [nv + nf, nv + nf + ne).
    std::vector<cinolib::vec3d> edge_pts(ne, cinolib::vec3d(0.0, 0.0, 0.0));
    for (unsigned int eid = 0; eid < ne; ++eid) {
      unsigned int v0 = cur.edge_vert_id(eid, 0);
      unsigned int v1 = cur.edge_vert_id(eid, 1);
      const auto& inc_f = cur.adj_e2p(eid);
      if (inc_f.size() == 2) {
        edge_pts[eid] = 0.25 * (cur.vert(v0) + cur.vert(v1) +
                                face_pts[inc_f[0]] + face_pts[inc_f[1]]);
        add_weighted(next_w[nv + nf + eid], cur_w[v0], 0.25);
        add_weighted(next_w[nv + nf + eid], cur_w[v1], 0.25);
        add_weighted(next_w[nv + nf + eid], next_w[nv + inc_f[0]], 0.25);
        add_weighted(next_w[nv + nf + eid], next_w[nv + inc_f[1]], 0.25);
      } else {
        edge_pts[eid] = 0.5 * (cur.vert(v0) + cur.vert(v1));
        add_weighted(next_w[nv + nf + eid], cur_w[v0], 0.5);
        add_weighted(next_w[nv + nf + eid], cur_w[v1], 0.5);
      }
    }

    // 3. Updated vertex points: indices [0, nv).
    std::vector<cinolib::vec3d> updated_v(nv, cinolib::vec3d(0.0, 0.0, 0.0));
    for (unsigned int vid = 0; vid < nv; ++vid) {
      const auto& inc_f = cur.adj_v2p(vid);
      const auto& inc_e = cur.adj_v2e(vid);
      if (cur.vert_is_boundary(vid) || inc_f.empty() || inc_e.empty()) {
        updated_v[vid] = cur.vert(vid);
        next_w[vid] = cur_w[vid];
        continue;
      }
      double n = static_cast<double>(inc_f.size());
      // Standard Catmull-Clark rule: (F + 2R + (n-3)V) / n
      // where F = avg face points, R = avg edge midpoints.
      double w_self = (n - 3.0) / n;
      double w_f = 1.0 / (n * n);
      double w_r = 2.0 / (n * n);

      updated_v[vid] = cur.vert(vid) * w_self;
      add_weighted(next_w[vid], cur_w[vid], w_self);

      for (unsigned int pid : inc_f) {
        updated_v[vid] += face_pts[pid] * w_f;
        add_weighted(next_w[vid], next_w[nv + pid], w_f);
      }
      for (unsigned int eid : inc_e) {
        unsigned int v0 = cur.edge_vert_id(eid, 0);
        unsigned int v1 = cur.edge_vert_id(eid, 1);
        cinolib::vec3d mid = 0.5 * (cur.vert(v0) + cur.vert(v1));
        updated_v[vid] += mid * w_r;
        add_weighted(next_w[vid], cur_w[v0], 0.5 * w_r);
        add_weighted(next_w[vid], cur_w[v1], 0.5 * w_r);
      }
    }

    next_verts.insert(next_verts.end(), updated_v.begin(), updated_v.end());
    next_verts.insert(next_verts.end(), face_pts.begin(), face_pts.end());
    next_verts.insert(next_verts.end(), edge_pts.begin(), edge_pts.end());

    std::vector<std::vector<unsigned int>> next_quads;
    next_quads.reserve(nf * 4);
    for (unsigned int pid = 0; pid < nf; ++pid) {
      const auto& qv = cur.adj_p2v(pid);
      if (qv.size() != 4) continue;
      unsigned int f_pt = nv + pid;
      unsigned int e_pts[4];
      for (int k = 0; k < 4; ++k) {
        int eid = cur.edge_id(qv[k], qv[(k + 1) % 4]);
        e_pts[k] = nv + nf + static_cast<unsigned int>(eid);
      }
      for (int k = 0; k < 4; ++k) {
        next_quads.push_back({qv[k], e_pts[k], f_pt, e_pts[(k + 3) % 4]});
      }
    }

    res.quad_mesh = cinolib::Quadmesh<>(next_verts, next_quads);
    res.weights = std::move(next_w);
  }

  return res;
}

void VolumeFittingCvif::UpdateSubdivisionPositions(
    const cinolib::Quadmesh<>& control_mesh,
    const std::vector<std::unordered_map<unsigned int, double>>& weights,
    cinolib::Quadmesh<>& subdiv_mesh) const {
  const unsigned int nv = subdiv_mesh.num_verts();
#pragma omp parallel for schedule(static)
  for (int vid = 0; vid < static_cast<int>(nv); ++vid) {
    cinolib::vec3d pos(0.0, 0.0, 0.0);
    for (const auto& kv : weights[vid]) {
      pos += control_mesh.vert(kv.first) * kv.second;
    }
    subdiv_mesh.vert(static_cast<unsigned int>(vid)) = pos;
  }
}

void VolumeFittingCvif::Fit(cinolib::Hexmesh<>& hex_mesh,
                            const cinolib::Trimesh<>& ref_surface,
                            int subdivision_times, int max_iterations) const {
  if (hex_mesh.num_polys() == 0 || ref_surface.num_polys() == 0) return;

  // 1. Extract outer boundary quad mesh of hex_mesh as control cage.
  std::vector<cinolib::vec3d> ctrl_verts;
  std::vector<std::vector<unsigned int>> ctrl_quads;
  std::unordered_map<unsigned int, unsigned int> hex_to_ctrl;
  std::vector<unsigned int> ctrl_to_hex;

  for (unsigned int fid = 0; fid < hex_mesh.num_faces(); ++fid) {
    if (!hex_mesh.face_is_on_srf(fid)) continue;
    const auto& fverts = hex_mesh.adj_f2v(fid);
    if (fverts.size() != 4) continue;
    std::vector<unsigned int> q(4);
    for (int k = 0; k < 4; ++k) {
      auto it = hex_to_ctrl.find(fverts[k]);
      if (it == hex_to_ctrl.end()) {
        unsigned int cv = static_cast<unsigned int>(ctrl_verts.size());
        hex_to_ctrl[fverts[k]] = cv;
        ctrl_to_hex.push_back(fverts[k]);
        ctrl_verts.push_back(hex_mesh.vert(fverts[k]));
        q[k] = cv;
      } else {
        q[k] = it->second;
      }
    }
    ctrl_quads.push_back(std::move(q));
  }

  cinolib::Quadmesh<> control_mesh(ctrl_verts, ctrl_quads);
  auto subdiv =
      SubdivideCatmullClarkWithWeights(control_mesh, subdivision_times);

  // Sample centroids on the reference surface mesh.
  std::vector<cinolib::vec3d> ref_samples;
  ref_samples.reserve(ref_surface.num_polys());
  for (unsigned int pid = 0; pid < ref_surface.num_polys(); ++pid) {
    ref_samples.push_back(ref_surface.poly_centroid(pid));
  }

  double bbox_diag = ref_surface.bbox().diag();
  if (bbox_diag < 1e-12) bbox_diag = 1.0;

  double prev_rms = -1.0;
  for (int iter = 0; iter < max_iterations; ++iter) {
    // Build octree on current subdivision surface.
    cinolib::Octree sub_octree(8, 16);
    for (unsigned int pid = 0; pid < subdiv.quad_mesh.num_polys(); ++pid) {
      const auto& qv = subdiv.quad_mesh.adj_p2v(pid);
      if (qv.size() != 4) continue;
      sub_octree.push_triangle(pid, subdiv.quad_mesh.vert(qv[0]),
                               subdiv.quad_mesh.vert(qv[1]),
                               subdiv.quad_mesh.vert(qv[2]));
      sub_octree.push_triangle(pid, subdiv.quad_mesh.vert(qv[0]),
                               subdiv.quad_mesh.vert(qv[2]),
                               subdiv.quad_mesh.vert(qv[3]));
    }
    sub_octree.build();

    const size_t n_samples = ref_samples.size();
    std::vector<unsigned int> nearest_sub_v(n_samples, 0);
    std::vector<cinolib::vec3d> deltas(n_samples);
    double sum_sq_err = 0.0;

#pragma omp parallel for reduction(+ : sum_sq_err) schedule(static)
    for (int i = 0; i < static_cast<int>(n_samples); ++i) {
      unsigned int pid = 0;
      cinolib::vec3d closest;
      double dist = 0.0;
      sub_octree.closest_point(ref_samples[i], pid, closest, dist);
      deltas[i] = ref_samples[i] - closest;
      sum_sq_err += dist * dist;

      // Attribute sample displacement to the closest vertex of quad `pid`.
      const auto& qv = subdiv.quad_mesh.adj_p2v(pid);
      unsigned int best_v = qv[0];
      double best_d2 = (subdiv.quad_mesh.vert(qv[0]) - closest).norm_sqrd();
      for (size_t k = 1; k < qv.size(); ++k) {
        double d2 = (subdiv.quad_mesh.vert(qv[k]) - closest).norm_sqrd();
        if (d2 < best_d2) {
          best_d2 = d2;
          best_v = qv[k];
        }
      }
      nearest_sub_v[i] = best_v;
    }

    double rms =
        std::sqrt(sum_sq_err / static_cast<double>(n_samples)) / bbox_diag;

    // Accumulate weighted control-cage displacements.
    const unsigned int n_ctrl = control_mesh.num_verts();
    std::vector<cinolib::vec3d> disp_num(n_ctrl, cinolib::vec3d(0.0, 0.0, 0.0));
    std::vector<double> disp_den(n_ctrl, 0.0);

    for (size_t i = 0; i < n_samples; ++i) {
      unsigned int sub_v = nearest_sub_v[i];
      for (const auto& kv : subdiv.weights[sub_v]) {
        disp_num[kv.first] += deltas[i] * kv.second;
        disp_den[kv.first] += kv.second;
      }
    }

    // Move control vertices (damped step for stability).
    constexpr double kStep = 0.8;
    for (unsigned int cv = 0; cv < n_ctrl; ++cv) {
      if (disp_den[cv] > 1e-12) {
        control_mesh.vert(cv) += (disp_num[cv] / disp_den[cv]) * kStep;
      }
      hex_mesh.vert(ctrl_to_hex[cv]) = control_mesh.vert(cv);
    }

    // Smooth interior vertices of hex_mesh and sync subdivision mesh.
    HexMeshOptimizer::SmoothInteriorLaplacian(hex_mesh, 2);
    UpdateSubdivisionPositions(control_mesh, subdiv.weights, subdiv.quad_mesh);

    if (prev_rms > 0.0) {
      double rel_diff = std::abs(prev_rms - rms) / std::max(prev_rms, 1e-12);
      std::cout << "[CVIF] Iter " << iter << ": RMS=" << rms
                << ", rel_diff=" << rel_diff << "\n";
      if (rel_diff < convergence_eps_) break;
    } else {
      std::cout << "[CVIF] Iter " << iter << ": RMS=" << rms << "\n";
    }
    prev_rms = rms;
  }

  hex_mesh.update_normals();
}

}  // namespace medial_hex
