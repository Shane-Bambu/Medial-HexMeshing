#ifndef MEDIAL_HEX_MESHING_HEX_MESH_OPTIMIZER_H_
#define MEDIAL_HEX_MESHING_HEX_MESH_OPTIMIZER_H_

#include <string>

#include <cinolib/meshes/hexmesh.h>

namespace medial_hex {

struct HexQualityStats {
  unsigned int num_verts = 0;
  unsigned int num_edges = 0;
  unsigned int num_faces = 0;
  unsigned int num_polys = 0;
  unsigned int num_inverted = 0;
  unsigned int num_singular_edges = 0;
  double min_scaled_jacobian = 0.0;
  double avg_scaled_jacobian = 0.0;
};

// Post-processing utilities on cinolib::Hexmesh: boundary padding, layered
// Laplacian interior smoothing, local-global regularization, and Verdict
// Scaled Jacobian quality reporting.
class HexMeshOptimizer {
 public:
  // Global boundary padding via cinolib::padding followed by interior
  // smoothing.
  static void ApplyPadding(cinolib::Hexmesh<>& hex_mesh, bool inwards = true,
                           int smooth_iters = 5);

  // Layered Laplacian smoothing of interior vertices (keeps surface vertices
  // fixed).
  static void SmoothInteriorLaplacian(cinolib::Hexmesh<>& hex_mesh,
                                      int iterations = 5);

  // Local-global hexahedral shape regularization (SVD cube fitting + global
  // Eigen sparse least-squares solve).
  static void Regularize(cinolib::Hexmesh<>& hex_mesh, int iterations = 3);

  static HexQualityStats ComputeQualityStats(
      const cinolib::Hexmesh<>& hex_mesh);

  static void PrintQualityStats(const cinolib::Hexmesh<>& hex_mesh,
                                const std::string& label);
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_HEX_MESH_OPTIMIZER_H_
