#ifndef MEDIAL_HEX_MESHING_CONFORMING_TESSELLATION_H_
#define MEDIAL_HEX_MESHING_CONFORMING_TESSELLATION_H_

#include <cstdint>
#include <memory>
#include <unordered_map>
#include <unordered_set>
#include <utility>
#include <vector>

#include <cinolib/meshes/hexmesh.h>
#include <cinolib/octree.h>

#include "medial_mesh.h"

namespace medial_hex {

// Performs conforming hex-sheet tessellation via integer linear programming
// (built-in solver or optional Gurobi) and sweeps hexahedral columns along all
// curve-skeleton chains (both branch-to-branch and branch-to-end).
class ConformingTessellation {
 public:
  explicit ConformingTessellation(double radius_scale = 0.85)
      : radius_scale_(radius_scale) {}

  void Execute(const MedialMesh& medial_mesh, cinolib::Hexmesh<>& hex_mesh);

 private:
  struct CurveChain {
    uint32_t beg_vid = 0;
    uint32_t end_vid = 0;
    uint32_t beg_eid = 0;
    uint32_t end_eid = 0;
    std::vector<uint32_t> vertices;
  };

  struct RayHit {
    uint32_t medial_vid = 0;
    uint32_t medial_eid = 0;
    cinolib::vec3d origin;
    cinolib::vec3d dir;
    unsigned int hit_fid = UINT32_MAX;
    cinolib::vec3d hit_point;
    bool valid = false;
  };

  struct RayConstraint {
    int ray_id = 0;
    unsigned int face_id = UINT32_MAX;
    unsigned int edge_id = UINT32_MAX;
    int segment_count = 1;
  };

  bool IsSharpCurveCorner(const MedialMesh& medial_mesh, uint32_t vid) const;

  std::unique_ptr<cinolib::Octree> BuildSurfaceOctree(
      const cinolib::Hexmesh<>& hex_mesh) const;

  void CollectChainsAndRays(const MedialMesh& medial_mesh,
                            const cinolib::Hexmesh<>& hex_mesh,
                            std::vector<RayHit>& rays,
                            std::vector<CurveChain>& b2b_chains,
                            std::vector<CurveChain>& b2e_chains,
                            std::unordered_map<uint64_t, int>& ve_to_ray) const;

  void SolveConformingSegments(
      const cinolib::Hexmesh<>& hex_mesh, const std::vector<RayHit>& rays,
      const std::vector<CurveChain>& b2b_chains,
      const std::unordered_map<uint64_t, int>& ve_to_ray,
      std::unordered_map<unsigned int, int>& edge_segments,
      std::vector<RayConstraint>& ray_constraints) const;

  // Evaluates grafting energy for connecting quad face `src_verts` to
  // `dst_verts` with optimal cyclic/reflection alignment, and returns the
  // aligned 8-vertex hex ordering.
  std::vector<unsigned int> FindBestGraftingHex(
      const cinolib::Hexmesh<>& hex_mesh,
      const std::vector<unsigned int>& src_verts,
      const std::vector<unsigned int>& dst_verts, double* out_energy) const;

  void SweepBranchToEnd(const MedialMesh& medial_mesh, const CurveChain& chain,
                        unsigned int start_fid,
                        cinolib::Hexmesh<>& hex_mesh) const;

  void SweepBranchToBranch(const MedialMesh& medial_mesh,
                           const CurveChain& chain, unsigned int src_fid,
                           unsigned int dst_fid,
                           cinolib::Hexmesh<>& hex_mesh) const;

  static uint64_t PackVeKey(uint32_t vid, uint32_t eid) {
    return (static_cast<uint64_t>(vid) << 32) | static_cast<uint64_t>(eid);
  }

  double radius_scale_;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_CONFORMING_TESSELLATION_H_
