#include "domain_processor.h"

#include <algorithm>
#include <cstdint>
#include <iostream>
#include <queue>
#include <unordered_map>
#include <unordered_set>

namespace medial_hex {

std::vector<cinolib::Trimesh<>> DomainProcessor::DecomposeSurfaceDomains(
    const MedialMesh& medial_mesh) const {
  std::vector<cinolib::Trimesh<>> domains;
  std::unordered_set<uint32_t> visited_faces;

  for (uint32_t start_fid = 0; start_fid < medial_mesh.NumFaces();
       ++start_fid) {
    if (visited_faces.count(start_fid)) continue;

    // 1. Flood-fill manifold connected component (stop across non-manifold
    // edges).
    std::unordered_set<uint32_t> component;
    std::queue<uint32_t> q;
    q.push(start_fid);
    component.insert(start_fid);
    while (!q.empty()) {
      uint32_t fid = q.front();
      q.pop();
      for (uint32_t eid : medial_mesh.AdjFaceToEdges(fid)) {
        const auto& inc_faces = medial_mesh.AdjEdgeToFaces(eid);
        if (inc_faces.size() > 2) continue;  // Non-manifold seam
        for (uint32_t nf : inc_faces) {
          if (!component.count(nf)) {
            component.insert(nf);
            q.push(nf);
          }
        }
      }
    }

    // 2. Build consistently-oriented triangle mesh for this component.
    std::vector<cinolib::vec3d> verts;
    std::vector<std::vector<unsigned int>> tris;
    std::unordered_map<uint32_t, unsigned int> global_to_local;
    std::unordered_map<unsigned int, std::unordered_set<unsigned int>>
        directed_edges;

    auto get_local_vid = [&](uint32_t gvid) -> unsigned int {
      auto it = global_to_local.find(gvid);
      if (it != global_to_local.end()) return it->second;
      unsigned int lvid = static_cast<unsigned int>(verts.size());
      verts.push_back(medial_mesh.Vertex(gvid));
      global_to_local[gvid] = lvid;
      return lvid;
    };

    std::unordered_set<uint32_t> added;
    std::queue<uint32_t> bfs;
    uint32_t seed = *component.begin();
    bfs.push(seed);
    added.insert(seed);

    while (!bfs.empty()) {
      uint32_t fid = bfs.front();
      bfs.pop();
      const auto& f = medial_mesh.Face(fid);
      std::vector<unsigned int> tri = {get_local_vid(f[0]), get_local_vid(f[1]),
                                       get_local_vid(f[2])};

      // Flip orientation if any directed half-edge already exists.
      bool conflict = false;
      for (int i = 0; i < 3; ++i) {
        unsigned int u = tri[i];
        unsigned int v = tri[(i + 1) % 3];
        if (directed_edges[u].count(v)) {
          conflict = true;
          break;
        }
      }
      if (conflict) {
        std::reverse(tri.begin(), tri.end());
      }
      for (int i = 0; i < 3; ++i) {
        directed_edges[tri[i]].insert(tri[(i + 1) % 3]);
      }
      tris.push_back(std::move(tri));

      for (uint32_t eid : medial_mesh.AdjFaceToEdges(fid)) {
        const auto& inc_faces = medial_mesh.AdjEdgeToFaces(eid);
        if (inc_faces.size() > 2) continue;
        for (uint32_t nf : inc_faces) {
          if (component.count(nf) && !added.count(nf)) {
            added.insert(nf);
            bfs.push(nf);
          }
        }
      }
    }

    visited_faces.insert(component.begin(), component.end());
    domains.emplace_back(verts, tris);
  }

  std::sort(domains.begin(), domains.end(),
            [](const cinolib::Trimesh<>& a, const cinolib::Trimesh<>& b) {
              return a.num_verts() > b.num_verts();
            });
  return domains;
}

cinolib::Quadmesh<> DomainProcessor::ConvertTrianglesToQuadsBarycentric(
    const cinolib::Trimesh<>& tri_mesh) const {
  std::vector<cinolib::vec3d> verts;
  verts.reserve(tri_mesh.num_verts() + tri_mesh.num_edges() +
                tri_mesh.num_polys());

  for (unsigned int vid = 0; vid < tri_mesh.num_verts(); ++vid) {
    verts.push_back(tri_mesh.vert(vid));
  }

  unsigned int edge_offset = tri_mesh.num_verts();
  for (unsigned int eid = 0; eid < tri_mesh.num_edges(); ++eid) {
    verts.push_back(tri_mesh.edge_sample_at(eid, 0.5));
  }

  std::vector<std::vector<unsigned int>> quads;
  quads.reserve(tri_mesh.num_polys() * 3);

  for (unsigned int pid = 0; pid < tri_mesh.num_polys(); ++pid) {
    unsigned int v0 = tri_mesh.poly_vert_id(pid, 0);
    unsigned int v1 = tri_mesh.poly_vert_id(pid, 1);
    unsigned int v2 = tri_mesh.poly_vert_id(pid, 2);

    unsigned int vc = static_cast<unsigned int>(verts.size());
    verts.push_back(tri_mesh.poly_centroid(pid));

    unsigned int m01 =
        edge_offset + static_cast<unsigned int>(tri_mesh.edge_id(v0, v1));
    unsigned int m12 =
        edge_offset + static_cast<unsigned int>(tri_mesh.edge_id(v1, v2));
    unsigned int m20 =
        edge_offset + static_cast<unsigned int>(tri_mesh.edge_id(v2, v0));

    quads.push_back({v0, m01, vc, m20});
    quads.push_back({v1, m12, vc, m01});
    quads.push_back({v2, m20, vc, m12});
  }

  return cinolib::Quadmesh<>(verts, quads);
}

}  // namespace medial_hex
