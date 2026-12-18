#ifndef MEDIAL_HEX_MESHING_BRANCH_PROCESSOR_H_
#define MEDIAL_HEX_MESHING_BRANCH_PROCESSOR_H_

#include <Eigen/Core>
#include <Eigen/Geometry>
#include <array>
#include <cstdint>
#include <memory>
#include <unordered_map>
#include <vector>

#include <cinolib/meshes/hexmesh.h>
#include <cinolib/octree.h>

#include "medial_mesh.h"

namespace medial_hex {

// Processes curve-curve and curve-surface branch nodes of a medial mesh:
//   1) Places orientation-optimized hexahedral blocks at pure curve-curve
//      branch nodes (and sharp curve corners).
//   2) Optionally subdivides surface-skeleton hex faces intersected by multiple
//      outgoing curve rays so each curve branch maps to a dedicated quad face.
class BranchProcessor {
 public:
  explicit BranchProcessor(double radius_scale = 0.75)
      : radius_scale_(radius_scale) {}

  void Process(const MedialMesh& medial_mesh, cinolib::Hexmesh<>& hex_mesh,
               bool split_multi_hit_faces = false);

 private:
  struct RayQuery {
    uint32_t medial_vid = 0;
    uint32_t medial_eid = 0;
    cinolib::vec3d origin;
    cinolib::vec3d dir;
  };

  bool IsSharpCurveCorner(const MedialMesh& medial_mesh, uint32_t vid) const;

  std::array<Eigen::Vector3d, 3> OptimizeBranchOrientation(
      const std::vector<Eigen::Vector3d>& outgoing_dirs) const;

  void PlaceBranchHex(const MedialMesh& medial_mesh, uint32_t vid,
                      const std::vector<Eigen::Vector3d>& outgoing_dirs,
                      cinolib::Hexmesh<>& hex_mesh) const;

  std::unique_ptr<cinolib::Octree> BuildSurfaceOctree(
      const cinolib::Hexmesh<>& hex_mesh) const;

  double radius_scale_;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_BRANCH_PROCESSOR_H_
