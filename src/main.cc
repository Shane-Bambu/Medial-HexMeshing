#include <chrono>
#include <filesystem>
#include <iostream>
#include <string>
#include <vector>

#include <cinolib/meshes/hexmesh.h>
#include <cinolib/meshes/quadmesh.h>
#include <cinolib/meshes/trimesh.h>

#include "branch_processor.h"
#include "conforming_tessellation.h"
#include "domain_processor.h"
#include "face_skeleton_mesher.h"
#include "hex_mesh_optimizer.h"
#include "medial_mesh.h"
#include "volume_fitting_cvif.h"

namespace fs = std::filesystem;

namespace {

void PrintUsage(const char* prog) {
  std::cout
      << "Usage: " << prog
      << " <medial_mesh.ma> [surface_mesh.off] [output_hex.mesh] [options]\n\n"
      << "Official CinoLib-based implementation of:\n"
      << "  \"Medial hex-meshing: high-quality all-hexahedral mesh generation\n"
      << "   based on medial mesh\" (Engineering with Computers, 2024)\n\n"
      << "Options:\n"
      << "  --quad-dir <dir>    Read pre-generated domain{i}_quad.off files\n"
      << "                      (default: built-in barycentric tri-to-quad)\n"
      << "  --skip-fitting      Stop after initial hex-mesh generation\n"
      << "  --subdiv <N>        CVIF Catmull-Clark subdivisions (default: 1)\n"
      << "  --fit-iters <N>     CVIF fitting iterations (default: 30)\n"
      << "  --padding           Apply boundary padding after fitting\n"
      << "  --reg-iters <N>     Hex regularization iterations (default: 0)\n"
      << "  -h, --help          Show this help message\n";
}

}  // namespace

int main(int argc, char** argv) {
  if (argc < 2) {
    PrintUsage(argv[0]);
    return 1;
  }

  std::string ma_file;
  std::string off_file;
  std::string out_file = "output_hex.mesh";
  std::string quad_dir;
  bool skip_fitting = false;
  bool do_padding = false;
  int subdiv_times = 1;
  int fit_iters = 30;
  int reg_iters = 0;

  std::vector<std::string> positional;
  for (int i = 1; i < argc; ++i) {
    std::string arg = argv[i];
    if (arg == "-h" || arg == "--help") {
      PrintUsage(argv[0]);
      return 0;
    } else if (arg == "--quad-dir" && i + 1 < argc) {
      quad_dir = argv[++i];
    } else if (arg == "--skip-fitting") {
      skip_fitting = true;
    } else if (arg == "--padding") {
      do_padding = true;
    } else if (arg == "--subdiv" && i + 1 < argc) {
      subdiv_times = std::stoi(argv[++i]);
    } else if (arg == "--fit-iters" && i + 1 < argc) {
      fit_iters = std::stoi(argv[++i]);
    } else if (arg == "--reg-iters" && i + 1 < argc) {
      reg_iters = std::stoi(argv[++i]);
    } else {
      positional.push_back(arg);
    }
  }

  if (positional.empty()) {
    PrintUsage(argv[0]);
    return 1;
  }
  ma_file = positional[0];
  if (positional.size() >= 2) off_file = positional[1];
  if (positional.size() >= 3) out_file = positional[2];

  auto t_start = std::chrono::high_resolution_clock::now();

  // 0. Load medial mesh (.ma).
  medial_hex::MedialMesh medial_mesh;
  if (!medial_mesh.LoadMa(ma_file)) {
    std::cerr << "[Error] Failed to load medial mesh: " << ma_file << "\n";
    return 1;
  }
  std::cout << "[Input] Loaded medial mesh: " << ma_file
            << " (V=" << medial_mesh.NumVertices()
            << ", E=" << medial_mesh.NumEdges()
            << ", F=" << medial_mesh.NumFaces() << ", "
            << (medial_mesh.IsSurfaceManifold() ? "manifold" : "non-manifold")
            << ")\n";

  // 1. Prepare surface-skeleton quad domains and extrude hex layer.
  medial_hex::DomainProcessor domain_proc;
  std::vector<cinolib::Quadmesh<>> quad_domains;
  if (!quad_dir.empty()) {
    for (int i = 0;; ++i) {
      fs::path p =
          fs::path(quad_dir) / ("domain" + std::to_string(i) + "_quad.off");
      if (!fs::exists(p)) break;
      quad_domains.emplace_back(p.string().c_str());
      std::cout << "[Quad] Loaded " << p.string() << "\n";
    }
  } else if (medial_mesh.NumFaces() > 0) {
    auto tri_domains = domain_proc.DecomposeSurfaceDomains(medial_mesh);
    quad_domains.reserve(tri_domains.size());
    for (size_t i = 0; i < tri_domains.size(); ++i) {
      quad_domains.push_back(
          domain_proc.ConvertTrianglesToQuadsBarycentric(tri_domains[i]));
      std::cout << "[Quad] Domain " << i << " converted to quad mesh (V="
                << quad_domains.back().num_verts()
                << ", F=" << quad_domains.back().num_polys() << ")\n";
    }
  }

  cinolib::Hexmesh<> hex_mesh;
  if (!quad_domains.empty()) {
    medial_hex::FaceSkeletonMesher face_mesher;
    face_mesher.Generate(medial_mesh, quad_domains, hex_mesh);
    medial_hex::HexMeshOptimizer::PrintQualityStats(hex_mesh,
                                                    "Step 1: Face Skeleton");
  }

  // 2. Process branch nodes.
  {
    medial_hex::BranchProcessor branch_proc;
    branch_proc.Process(medial_mesh, hex_mesh, false);
    medial_hex::HexMeshOptimizer::PrintQualityStats(hex_mesh,
                                                    "Step 2: Branch Processor");
  }

  // 3. Conforming tessellation & curve-skeleton sweeping.
  {
    medial_hex::ConformingTessellation conforming;
    conforming.Execute(medial_mesh, hex_mesh);
    medial_hex::HexMeshOptimizer::PrintQualityStats(hex_mesh,
                                                    "Step 3: Initial Hex-Mesh");
  }

  // 4. Constrained Volume Iterative Fitting (CVIF) + post-processing.
  if (!skip_fitting && !off_file.empty()) {
    cinolib::Trimesh<> ref_surface(off_file.c_str());
    std::cout << "[Fitting] Loaded reference surface: " << off_file
              << " (V=" << ref_surface.num_verts()
              << ", F=" << ref_surface.num_polys() << ")\n";

    medial_hex::VolumeFittingCvif cvif;
    cvif.Fit(hex_mesh, ref_surface, subdiv_times, fit_iters);
    medial_hex::HexMeshOptimizer::PrintQualityStats(
        hex_mesh, "Step 4: CVIF Volume Fitting");

    if (do_padding) {
      medial_hex::HexMeshOptimizer::ApplyPadding(hex_mesh, true, 5);
      medial_hex::HexMeshOptimizer::PrintQualityStats(hex_mesh,
                                                      "Step 5a: Padding");
    }
    if (reg_iters > 0) {
      medial_hex::HexMeshOptimizer::Regularize(hex_mesh, reg_iters);
      medial_hex::HexMeshOptimizer::PrintQualityStats(
          hex_mesh, "Step 5b: Regularization");
    }
  }

  // 5. Export final hex-mesh (.mesh).
  hex_mesh.save(out_file.c_str());
  std::cout << "[Output] Saved hex-mesh to: " << out_file << "\n";

  auto t_end = std::chrono::high_resolution_clock::now();
  std::chrono::duration<double> elapsed = t_end - t_start;
  std::cout << "[Done] Total time: " << elapsed.count() << " s\n";
  return 0;
}
