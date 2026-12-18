#include "face_skeleton_mesher.h"

#include <omp.h>

#include <cmath>
#include <vector>

namespace medial_hex {

void FaceSkeletonMesher::GenerateFromFiles(
    const MedialMesh& medial_mesh,
    const std::vector<std::string>& quad_mesh_files,
    cinolib::Hexmesh<>& hex_mesh) const {
  std::vector<cinolib::Quadmesh<>> quad_domains;
  quad_domains.reserve(quad_mesh_files.size());
  for (const auto& file : quad_mesh_files) {
    quad_domains.emplace_back(file.c_str());
  }
  Generate(medial_mesh, quad_domains, hex_mesh);
}

void FaceSkeletonMesher::Generate(
    const MedialMesh& medial_mesh,
    const std::vector<cinolib::Quadmesh<>>& quad_domains,
    cinolib::Hexmesh<>& hex_mesh) const {
  if (quad_domains.empty()) return;

  std::vector<cinolib::vec3d> hex_verts;
  std::vector<std::vector<unsigned int>> hex_polys;

  for (unsigned int vid = 0; vid < hex_mesh.num_verts(); ++vid) {
    hex_verts.push_back(hex_mesh.vert(vid));
  }
  for (unsigned int pid = 0; pid < hex_mesh.num_polys(); ++pid) {
    hex_polys.push_back(hex_mesh.adj_p2v(pid));
  }

  for (const auto& input_quad : quad_domains) {
    cinolib::Quadmesh<> quad_mesh = input_quad;
    if (quad_mesh.num_verts() == 0 || quad_mesh.num_polys() == 0) continue;

    std::vector<cinolib::vec3d> quad_normals;
    FilterNormals(medial_mesh, quad_mesh, quad_normals);

    const unsigned int nv = quad_mesh.num_verts();
    std::vector<double> quad_radii(nv, 0.0);
    for (unsigned int vid = 0; vid < nv; ++vid) {
      quad_radii[vid] =
          medial_mesh.QueryRadius(quad_mesh.vert(vid)) * radius_scale_;
    }

    std::vector<unsigned int> down_vids(nv);
    std::vector<unsigned int> up_vids(nv);
    for (unsigned int vid = 0; vid < nv; ++vid) {
      const cinolib::vec3d& p = quad_mesh.vert(vid);
      const cinolib::vec3d& n = quad_normals[vid];
      double half_r = 0.5 * quad_radii[vid];
      down_vids[vid] = static_cast<unsigned int>(hex_verts.size());
      hex_verts.push_back(p - n * half_r);
      up_vids[vid] = static_cast<unsigned int>(hex_verts.size());
      hex_verts.push_back(p + n * half_r);
    }

    // CinoLib reference hex ordering:
    // bottom quad (v0, v1, v2, v3) CCW from +n, top quad (v4, v5, v6, v7)
    // directly above v0..v3.
    for (unsigned int pid = 0; pid < quad_mesh.num_polys(); ++pid) {
      if (quad_mesh.verts_per_poly(pid) != 4) continue;
      unsigned int q0 = quad_mesh.poly_vert_id(pid, 0);
      unsigned int q1 = quad_mesh.poly_vert_id(pid, 1);
      unsigned int q2 = quad_mesh.poly_vert_id(pid, 2);
      unsigned int q3 = quad_mesh.poly_vert_id(pid, 3);
      hex_polys.push_back({down_vids[q0], down_vids[q1], down_vids[q2],
                           down_vids[q3], up_vids[q0], up_vids[q1], up_vids[q2],
                           up_vids[q3]});
    }
  }

  hex_mesh = cinolib::Hexmesh<>(hex_verts, hex_polys);
  hex_mesh.poly_fix_orientation();
  hex_mesh.update_normals();
}

void FaceSkeletonMesher::FilterNormals(
    const MedialMesh& medial_mesh, cinolib::Quadmesh<>& quad_mesh,
    std::vector<cinolib::vec3d>& vertex_normals) const {
  const unsigned int nv = quad_mesh.num_verts();
  std::vector<cinolib::vec3d> positions(nv);
  for (unsigned int vid = 0; vid < nv; ++vid) {
    positions[vid] = quad_mesh.vert(vid);
  }

  if (medial_mesh.NumFaces() > 0) {
    // Warm up the octree before entering parallel smoothing.
    (void)medial_mesh.ClosestPointOnSurface(positions[0]);

    for (int it = 0; it < smooth_iterations_; ++it) {
      std::vector<cinolib::vec3d> prev = positions;
#pragma omp parallel for schedule(static)
      for (int vid = 0; vid < static_cast<int>(nv); ++vid) {
        unsigned int u = static_cast<unsigned int>(vid);
        if (quad_mesh.vert_is_boundary(u)) continue;
        const auto& nbrs = quad_mesh.adj_v2v(u);
        if (nbrs.empty()) continue;
        cinolib::vec3d avg(0.0, 0.0, 0.0);
        for (unsigned int nb : nbrs) avg += prev[nb];
        avg /= static_cast<double>(nbrs.size());
        positions[u] = medial_mesh.ClosestPointOnSurface(avg);
      }
    }
  }

  for (unsigned int vid = 0; vid < nv; ++vid) {
    quad_mesh.vert(vid) = positions[vid];
  }
  quad_mesh.update_normals();

  vertex_normals.resize(nv);
  for (unsigned int vid = 0; vid < nv; ++vid) {
    cinolib::vec3d n = quad_mesh.vert_data(vid).normal;
    if (n.norm() > 1e-12) n.normalize();
    vertex_normals[vid] = n;
  }
}

}  // namespace medial_hex
