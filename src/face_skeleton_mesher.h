#ifndef MEDIAL_HEX_MESHING_FACE_SKELETON_MESHER_H_
#define MEDIAL_HEX_MESHING_FACE_SKELETON_MESHER_H_

#include <string>
#include <vector>

#include <cinolib/meshes/hexmesh.h>
#include <cinolib/meshes/quadmesh.h>

#include "medial_mesh.h"

namespace medial_hex {

// Extrudes all-hexahedral layers along filtered surface normals of the
// quad-meshed medial surface skeleton (supports both manifold and non-manifold
// medial surfaces).
class FaceSkeletonMesher {
 public:
  explicit FaceSkeletonMesher(double radius_scale = 0.85,
                              int smooth_iterations = 15)
      : radius_scale_(radius_scale), smooth_iterations_(smooth_iterations) {}

  void Generate(const MedialMesh& medial_mesh,
                const std::vector<cinolib::Quadmesh<>>& quad_domains,
                cinolib::Hexmesh<>& hex_mesh) const;

  void GenerateFromFiles(const MedialMesh& medial_mesh,
                         const std::vector<std::string>& quad_mesh_files,
                         cinolib::Hexmesh<>& hex_mesh) const;

 private:
  void FilterNormals(const MedialMesh& medial_mesh,
                     cinolib::Quadmesh<>& quad_mesh,
                     std::vector<cinolib::vec3d>& vertex_normals) const;

  double radius_scale_;
  int smooth_iterations_;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_FACE_SKELETON_MESHER_H_
