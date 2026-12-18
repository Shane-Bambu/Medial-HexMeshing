#ifndef MEDIAL_HEX_MESHING_MEDIAL_MESH_H_
#define MEDIAL_HEX_MESHING_MEDIAL_MESH_H_

#include <array>
#include <cstdint>
#include <memory>
#include <string>
#include <unordered_map>
#include <vector>

#include <cinolib/geometry/vec_mat.h>
#include <cinolib/octree.h>

namespace medial_hex {

// Curve/surface-mixed medial axis mesh loaded from .ma files.
// Each vertex stores a 3D center and medial sphere radius; edges with zero
// incident faces form the curve skeleton, and triangles form the surface
// skeleton (which may contain non-manifold edges).
class MedialMesh {
 public:
  MedialMesh() = default;

  bool LoadMa(const std::string& filename);
  bool SaveMa(const std::string& filename) const;

  void BuildAdjacency();

  size_t NumVertices() const { return vertices_.size(); }
  size_t NumEdges() const { return edges_.size(); }
  size_t NumFaces() const { return faces_.size(); }

  const cinolib::vec3d& Vertex(uint32_t vid) const { return vertices_[vid]; }
  cinolib::vec3d& Vertex(uint32_t vid) { return vertices_[vid]; }
  double Radius(uint32_t vid) const { return radii_[vid]; }
  double& Radius(uint32_t vid) { return radii_[vid]; }

  const std::array<uint32_t, 2>& Edge(uint32_t eid) const {
    return edges_[eid];
  }
  const std::array<uint32_t, 3>& Face(uint32_t fid) const {
    return faces_[fid];
  }

  const std::vector<uint32_t>& AdjVertToEdges(uint32_t vid) const {
    return v2e_[vid];
  }
  const std::vector<uint32_t>& AdjVertToFaces(uint32_t vid) const {
    return v2f_[vid];
  }
  const std::vector<uint32_t>& AdjEdgeToFaces(uint32_t eid) const {
    return e2f_[eid];
  }
  const std::vector<uint32_t>& AdjFaceToEdges(uint32_t fid) const {
    return f2e_[fid];
  }

  // Returns the edge id connecting v0 and v1, or kInvalidId if absent.
  uint32_t FindEdge(uint32_t v0, uint32_t v1) const;
  uint32_t OtherVertex(uint32_t eid, uint32_t vid) const;

  bool IsCurveEdge(uint32_t eid) const { return e2f_[eid].empty(); }
  bool IsSurfaceManifold() const;

  // Queries the interpolated medial radius at any 3D point using an octree
  // over all surface triangles and curve segments.
  double QueryRadius(const cinolib::vec3d& point) const;

  // Projects a 3D point onto the closest point on the medial surface skeleton.
  cinolib::vec3d ClosestPointOnSurface(const cinolib::vec3d& point) const;

  static constexpr uint32_t kInvalidId = UINT32_MAX;

 private:
  static uint64_t PackEdgeKey(uint32_t v0, uint32_t v1);
  uint32_t AddOrFindEdge(uint32_t v0, uint32_t v1);
  void EnsureOctrees() const;

  std::vector<cinolib::vec3d> vertices_;
  std::vector<double> radii_;
  std::vector<std::array<uint32_t, 2>> edges_;
  std::vector<std::array<uint32_t, 3>> faces_;

  std::unordered_map<uint64_t, uint32_t> edge_lookup_;
  std::vector<std::vector<uint32_t>> v2e_;
  std::vector<std::vector<uint32_t>> v2f_;
  std::vector<std::vector<uint32_t>> e2f_;
  std::vector<std::vector<uint32_t>> f2e_;

  mutable std::unique_ptr<cinolib::Octree> surface_octree_;
  mutable std::unique_ptr<cinolib::Octree> full_octree_;
  mutable std::vector<uint32_t> full_item_face_id_;
  mutable std::vector<uint32_t> full_item_edge_id_;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_MEDIAL_MESH_H_
