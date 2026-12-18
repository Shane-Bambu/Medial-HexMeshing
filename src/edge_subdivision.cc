#include "edge_subdivision.h"

#include <queue>
#include <unordered_map>
#include <unordered_set>
#include <utility>

namespace medial_hex {

namespace {

bool CollectDirectedEdgeSheet(
    const cinolib::Hexmesh<>& hex_mesh, unsigned int seed_eid,
    std::unordered_map<unsigned int, unsigned int>& left_to_right,
    std::unordered_set<unsigned int>& sheet_edges,
    std::unordered_set<unsigned int>& sheet_verts) {
  if (seed_eid >= hex_mesh.num_edges()) return false;

  std::unordered_set<unsigned int> visited_faces;
  std::queue<unsigned int> q;

  unsigned int v_left = hex_mesh.edge_vert_id(seed_eid, 0);
  unsigned int v_right = hex_mesh.edge_vert_id(seed_eid, 1);
  left_to_right[v_left] = v_right;
  sheet_edges.insert(seed_eid);
  sheet_verts.insert(v_left);
  sheet_verts.insert(v_right);
  q.push(seed_eid);

  while (!q.empty()) {
    unsigned int cur_eid = q.front();
    q.pop();
    unsigned int u0 = hex_mesh.edge_vert_id(cur_eid, 0);
    unsigned int u1 = hex_mesh.edge_vert_id(cur_eid, 1);

    for (unsigned int fid : hex_mesh.adj_e2f(cur_eid)) {
      if (visited_faces.count(fid)) continue;
      visited_faces.insert(fid);

      for (unsigned int feid : hex_mesh.adj_f2e(fid)) {
        if (sheet_edges.count(feid)) continue;
        unsigned int w0 = hex_mesh.edge_vert_id(feid, 0);
        unsigned int w1 = hex_mesh.edge_vert_id(feid, 1);
        // Opposite edge on the quad face shares no vertex with cur_eid.
        if (w0 == u0 || w0 == u1 || w1 == u0 || w1 == u1) continue;

        // Orient w0 -> w1 so w0 is adjacent on this face to the "left" side.
        bool w0_on_left = false;
        for (unsigned int nb : hex_mesh.face_v2v(fid, w0)) {
          if (left_to_right.count(nb)) {
            w0_on_left = true;
            break;
          }
        }
        if (!w0_on_left) std::swap(w0, w1);

        left_to_right[w0] = w1;
        sheet_edges.insert(feid);
        sheet_verts.insert(w0);
        sheet_verts.insert(w1);
        q.push(feid);
      }
    }
  }
  return !left_to_right.empty();
}

}  // namespace

std::vector<unsigned int> CollectEdgeSheet(const cinolib::Hexmesh<>& hex_mesh,
                                           unsigned int seed_eid) {
  std::unordered_map<unsigned int, unsigned int> left_to_right;
  std::unordered_set<unsigned int> sheet_edges;
  std::unordered_set<unsigned int> sheet_verts;
  CollectDirectedEdgeSheet(hex_mesh, seed_eid, left_to_right, sheet_edges,
                           sheet_verts);
  return std::vector<unsigned int>(sheet_edges.begin(), sheet_edges.end());
}

void SubdivideEdgeSheet(cinolib::Hexmesh<>& hex_mesh, unsigned int seed_eid,
                        int num_segments) {
  if (num_segments <= 1 || seed_eid >= hex_mesh.num_edges()) return;

  std::unordered_map<unsigned int, unsigned int> left_to_right;
  std::unordered_set<unsigned int> sheet_edges;
  std::unordered_set<unsigned int> sheet_verts;
  if (!CollectDirectedEdgeSheet(hex_mesh, seed_eid, left_to_right, sheet_edges,
                                sheet_verts)) {
    return;
  }

  std::vector<cinolib::vec3d> new_verts;
  new_verts.reserve(hex_mesh.num_verts() +
                    left_to_right.size() * (num_segments - 1));
  for (unsigned int vid = 0; vid < hex_mesh.num_verts(); ++vid) {
    new_verts.push_back(hex_mesh.vert(vid));
  }

  std::unordered_map<unsigned int, std::vector<unsigned int>> split_chain;
  for (const auto& kv : left_to_right) {
    unsigned int v_left = kv.first;
    unsigned int v_right = kv.second;
    const cinolib::vec3d& p_left = hex_mesh.vert(v_left);
    const cinolib::vec3d& p_right = hex_mesh.vert(v_right);
    std::vector<unsigned int> chain;
    chain.reserve(num_segments + 1);
    chain.push_back(v_left);
    for (int s = 1; s < num_segments; ++s) {
      double t = static_cast<double>(s) / static_cast<double>(num_segments);
      unsigned int mid_vid = static_cast<unsigned int>(new_verts.size());
      new_verts.push_back(p_left * (1.0 - t) + p_right * t);
      chain.push_back(mid_vid);
    }
    chain.push_back(v_right);
    split_chain[v_left] = std::move(chain);
  }

  std::vector<std::vector<unsigned int>> new_polys;
  new_polys.reserve(hex_mesh.num_polys() * 2);

  for (unsigned int pid = 0; pid < hex_mesh.num_polys(); ++pid) {
    const auto& pverts = hex_mesh.adj_p2v(pid);
    bool involved = true;
    for (unsigned int vid : pverts) {
      if (!sheet_verts.count(vid)) {
        involved = false;
        break;
      }
    }
    if (!involved) {
      new_polys.push_back(pverts);
      continue;
    }

    // Locate the unique face of this hex whose 4 vertices all lie on the "left"
    // side of the directed sheet.
    bool split_done = false;
    for (unsigned int fid : hex_mesh.adj_p2f(pid)) {
      const auto& fverts = hex_mesh.adj_f2v(fid);
      if (fverts.size() != 4) continue;
      bool all_left = true;
      for (unsigned int fv : fverts) {
        if (!left_to_right.count(fv)) {
          all_left = false;
          break;
        }
      }
      if (!all_left) continue;

      const auto& c0 = split_chain[fverts[0]];
      const auto& c1 = split_chain[fverts[1]];
      const auto& c2 = split_chain[fverts[2]];
      const auto& c3 = split_chain[fverts[3]];
      for (int s = 0; s < num_segments; ++s) {
        new_polys.push_back({c0[s], c1[s], c2[s], c3[s], c0[s + 1], c1[s + 1],
                             c2[s + 1], c3[s + 1]});
      }
      split_done = true;
      break;
    }
    if (!split_done) {
      new_polys.push_back(pverts);
    }
  }

  hex_mesh = cinolib::Hexmesh<>(new_verts, new_polys);
  hex_mesh.poly_fix_orientation();
  hex_mesh.update_normals();
}

}  // namespace medial_hex
