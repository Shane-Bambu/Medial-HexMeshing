#ifndef MEDIAL_HEX_MESHING_VOLUME_FITTING_CVIF_H_
#define MEDIAL_HEX_MESHING_VOLUME_FITTING_CVIF_H_

#include <unordered_map>
#include <vector>

#include <cinolib/meshes/hexmesh.h>
#include <cinolib/meshes/quadmesh.h>
#include <cinolib/meshes/trimesh.h>

namespace medial_hex {

// Constrained Volume Iterative Fitting (CVIF): iteratively deforms the
// boundary control cage of a hexahedral mesh using Catmull-Clark subdivision
// surface fitting against a target triangular surface mesh, while smoothly
// updating interior vertices.
class VolumeFittingCvif {
 public:
  explicit VolumeFittingCvif(double convergence_eps = 1e-3)
      : convergence_eps_(convergence_eps) {}

  void Fit(cinolib::Hexmesh<>& hex_mesh, const cinolib::Trimesh<>& ref_surface,
           int subdivision_times = 1, int max_iterations = 30) const;

 private:
  struct SubdivisionResult {
    cinolib::Quadmesh<> quad_mesh;
    // weights[sub_vid] maps original control_vid -> weight.
    std::vector<std::unordered_map<unsigned int, double>> weights;
  };

  // Performs `iterations` steps of Catmull-Clark quad subdivision while
  // propagating linear combination weights back to the initial control cage.
  SubdivisionResult SubdivideCatmullClarkWithWeights(
      const cinolib::Quadmesh<>& control_mesh, int iterations) const;

  void UpdateSubdivisionPositions(
      const cinolib::Quadmesh<>& control_mesh,
      const std::vector<std::unordered_map<unsigned int, double>>& weights,
      cinolib::Quadmesh<>& subdiv_mesh) const;

  double convergence_eps_;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_VOLUME_FITTING_CVIF_H_
