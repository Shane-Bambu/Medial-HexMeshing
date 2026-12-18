#ifndef MEDIAL_HEX_MESHING_EDGE_SUBDIVISION_H_
#define MEDIAL_HEX_MESHING_EDGE_SUBDIVISION_H_

#include <vector>

#include <cinolib/meshes/hexmesh.h>

namespace medial_hex {

// Collects all edges forming the topological hex-sheet parallel to `seed_eid`.
std::vector<unsigned int> CollectEdgeSheet(const cinolib::Hexmesh<>& hex_mesh,
                                           unsigned int seed_eid);

// Uniformly subdivides the hex sheet containing `seed_eid` into `num_segments`
// layers along the sheet direction.
void SubdivideEdgeSheet(cinolib::Hexmesh<>& hex_mesh, unsigned int seed_eid,
                        int num_segments);

}  // namespace medial_hex

#endif  // MEDIAL_HEX_MESHING_EDGE_SUBDIVISION_H_
