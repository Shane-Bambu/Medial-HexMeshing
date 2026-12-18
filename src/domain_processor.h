#ifndef MEDIAL_HEX_MESHING_DOMAIN_PROCESSOR_H_
#define MEDIAL_HEX_MESHING_DOMAIN_PROCESSOR_H_

#include <vector>

#include <cinolib/meshes/quadmesh.h>
#include <cinolib/meshes/trimesh.h>

#include "medial_mesh.h"

namespace medial_hex {

// Decomposes the medial surface skeleton into consistently-oriented manifold
// triangular domains and provides a built-in barycentric triangle-to-quad
// fallback converter.
class DomainProcessor {
 public:
  DomainProcessor() = default;

  std::vector<cinolib::Trimesh<>> DecomposeSurfaceDomains(
      const MedialMesh& medial_mesh) const;

  cinolib::Quadmesh<> ConvertTrianglesToQuadsBarycentric(
      const cinolib::Trimesh<>& tri_mesh) const;
};

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_DOMAIN_PROCESSOR_H_
