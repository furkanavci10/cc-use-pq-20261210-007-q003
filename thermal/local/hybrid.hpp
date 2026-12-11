#pragma once
#include "model/config.hpp"
#include "thermal/operator.hpp"
#include <array>
#include <cstddef>
#include <vector>

namespace thermal {
// A rectangular patch of the coarse Cartesian section that is subdivided by
// `factor` in both directions. Coordinates are half-open coarse cell indices.
struct RefineRegion {
    std::size_t x0 = 0, x1 = 0, y0 = 0, y1 = 0;
    std::size_t factor = 2;

    static RefineRegion from_config(const Config& config);
    void validate(const Config& config) const;
    bool contains_coarse(std::size_t x, std::size_t y) const {
        return x >= x0 && x < x1 && y >= y0 && y < y1;
    }
};

RefineRegion region_from_spec(const RefineSpec& spec);

// Conservative cell-centred finite-volume operator on a 1:r local refinement
// mesh. Coarse cells outside the patch keep their original size; every coarse
// patch cell is replaced by factor*factor fine cells. Coarse-fine faces are
// split into r sub-faces with the two half resistances taken at the actual
// centre-to-interface distances, so flux is continuous and every link is
// stored once.
class HybridOperator {
public:
    HybridOperator(const Config& config, const RefineRegion& region);

    std::size_t size() const { return capacity_.size(); }
    const RefineRegion& region() const { return region_; }
    std::size_t coarse_cell_count() const { return config_.nx * config_.ny; }
    std::size_t interface_link_count() const { return interface_links_; }
    std::size_t fine_cell_count() const { return fine_id_.size(); }

    // Piecewise-constant conservative remap of a coarse field: a coarse patch
    // value is copied to all of its fine sub-cells; coarse cells outside the
    // patch are copied unchanged. Fine capacities partition the parent
    // capacity exactly, so the handoff keeps the heat inventory.
    Field remap(const Field& coarse) const;
    double remap_energy(const Field& coarse) const;

    BoundaryOperator prepare(const Stage& stage) const;
    HeatRates evaluate(const BoundaryOperator& boundary, const Field& values, Field& slope) const;
    double energy(const Field& values) const;

    // Temperature at the same physical point as a coarse probe cell centre,
    // sampled on the hybrid mesh (bilinear over the r*r fine centres inside
    // the probed parent; exact coarse value when the probe is outside patch).
    double sample_probe(const Field& values, const Probe& probe) const;

    // Hybrid cell id of a kept coarse cell (invalid if inside the patch).
    std::size_t coarse_id(std::size_t x, std::size_t y) const;
    // Hybrid cell id of a fine cell given patch-local fine indices.
    std::size_t fine_id(std::size_t fx, std::size_t fy) const;

private:
    const Config& config_;
    RefineRegion region_;
    double dx_ = 0, dy_ = 0, hx_ = 0, hy_ = 0;
    std::vector<std::size_t> coarse_material_;
    std::vector<std::size_t> coarse_id_;   // nx*ny, npos for patch cells
    std::vector<std::size_t> fine_id_;     // FX*FY
    Field capacity_;
    Field area_;
    Field internal_degree_;
    std::vector<FaceConnection> links_;
    std::array<std::vector<OuterConnection>, 4> exterior_;
    std::size_t interface_links_ = 0;
};
}
