#include "thermal/local/hybrid.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {
constexpr std::size_t npos = static_cast<std::size_t>(-1);

double link_conductance(double area, double center_distance_a, double k_a,
    double center_distance_b, double k_b) {
    const double resistance = center_distance_a / k_a + center_distance_b / k_b;
    if (!(resistance > 0) || !std::isfinite(resistance)) {
        throw std::runtime_error("invalid coarse-fine interface resistance");
    }
    return area / resistance;
}
double same_size_conductance(double k1, double k2, double distance, double area) {
    return area / (0.5 * distance / k1 + 0.5 * distance / k2);
}
}

RefineRegion region_from_spec(const RefineSpec& spec) {
    RefineRegion region;
    region.x0 = spec.x0;
    region.x1 = spec.x1;
    region.y0 = spec.y0;
    region.y1 = spec.y1;
    region.factor = spec.factor;
    return region;
}

RefineRegion RefineRegion::from_config(const Config& config) {
    if (!config.has_refine) throw std::runtime_error("scenario declares no refine region");
    return region_from_spec(config.refine);
}

void RefineRegion::validate(const Config& config) const {
    if (x0 >= x1 || y0 >= y1 || x1 > config.nx || y1 > config.ny) {
        throw std::runtime_error("invalid refine rectangle");
    }
    if (factor < 2 || factor > max_refine_factor) {
        throw std::runtime_error("invalid refine factor");
    }
    const std::size_t patch = (x1 - x0) * (y1 - y0);
    const std::size_t cells = config.nx * config.ny - patch + patch * factor * factor;
    if (cells > max_cells * 2) throw std::runtime_error("refined mesh exceeds model limits");
}

HybridOperator::HybridOperator(const Config& config, const RefineRegion& region)
    : config_(config), region_(region), dx_(config.dx()), dy_(config.dy()),
      hx_(dx_ / static_cast<double>(region.factor)),
      hy_(dy_ / static_cast<double>(region.factor)),
      coarse_material_(config.nx * config.ny, 0),
      coarse_id_(config.nx * config.ny, npos),
      fine_id_(static_cast<std::size_t>((region.x1 - region.x0) * region.factor) *
          static_cast<std::size_t>((region.y1 - region.y0) * region.factor), npos) {
    region_.validate(config_);
    validate(config_);
    for (const auto& block : config_.blocks) {
        for (std::size_t y = block.y0; y < block.y1; ++y) {
            for (std::size_t x = block.x0; x < block.x1; ++x) {
                coarse_material_[config_.cell(x, y)] = block.material;
            }
        }
    }
    const std::size_t r = region_.factor;
    const std::size_t fx_count = (region_.x1 - region_.x0) * r;
    const std::size_t fy_count = (region_.y1 - region_.y0) * r;

    // Assign ids and capacities: kept coarse cells first, then fine cells.
    for (std::size_t y = 0; y < config_.ny; ++y) {
        for (std::size_t x = 0; x < config_.nx; ++x) {
            const auto coarse = config_.cell(x, y);
            if (region_.contains_coarse(x, y)) continue;
            const auto& material = config_.materials[coarse_material_[coarse]];
            const auto id = capacity_.size();
            coarse_id_[coarse] = id;
            capacity_.push_back(dx_ * dy_ * material.capacity);
            area_.push_back(dx_ * dy_);
            internal_degree_.push_back(0.0);
        }
    }
    for (std::size_t fy = 0; fy < fy_count; ++fy) {
        const std::size_t cy = region_.y0 + fy / r;
        for (std::size_t fx = 0; fx < fx_count; ++fx) {
            const std::size_t cx = region_.x0 + fx / r;
            const auto& material = config_.materials[coarse_material_[config_.cell(cx, cy)]];
            const auto id = capacity_.size();
            fine_id_[fy * fx_count + fx] = id;
            capacity_.push_back(hx_ * hy_ * material.capacity);
            area_.push_back(hx_ * hy_);
            internal_degree_.push_back(0.0);
        }
    }

    const auto add_link = [&](std::size_t a, std::size_t b, double g) {
        if (a >= size() || b >= size() || a == b || !(g > 0) || !std::isfinite(g)) {
            throw std::runtime_error("invalid hybrid face connection");
        }
        links_.push_back({a, b, g});
        internal_degree_[a] += g;
        internal_degree_[b] += g;
    };
    const auto add_side = [&](Face side, std::size_t cell, double area, double resistance) {
        exterior_[static_cast<std::size_t>(side)].push_back({cell, area, resistance});
    };

    links_.reserve(2 * size());

    // 1) Coarse-coarse links between kept coarse cells (never across the patch).
    for (std::size_t y = 0; y < config_.ny; ++y) {
        for (std::size_t x = 0; x < config_.nx; ++x) {
            const auto here = coarse_id_[config_.cell(x, y)];
            if (here == npos) continue;
            const auto& m = config_.materials[coarse_material_[config_.cell(x, y)]];
            if (x + 1 < config_.nx) {
                const auto right = coarse_id_[config_.cell(x + 1, y)];
                if (right != npos) {
                    const auto& mr = config_.materials[coarse_material_[config_.cell(x + 1, y)]];
                    add_link(here, right, same_size_conductance(m.kx, mr.kx, dx_, dy_));
                }
            } else {
                add_side(Face::east, here, dy_, 0.5 * dx_ / m.kx);
            }
            if (y + 1 < config_.ny) {
                const auto above = coarse_id_[config_.cell(x, y + 1)];
                if (above != npos) {
                    const auto& ma = config_.materials[coarse_material_[config_.cell(x, y + 1)]];
                    add_link(here, above, same_size_conductance(m.ky, ma.ky, dy_, dx_));
                }
            } else {
                add_side(Face::north, here, dx_, 0.5 * dy_ / m.ky);
            }
            if (x == 0) add_side(Face::west, here, dy_, 0.5 * dx_ / m.kx);
            if (y == 0) add_side(Face::south, here, dx_, 0.5 * dy_ / m.ky);
        }
    }

    // 2) Fine-fine links inside the patch.
    for (std::size_t fy = 0; fy < fy_count; ++fy) {
        for (std::size_t fx = 0; fx < fx_count; ++fx) {
            const auto here = fine_id_[fy * fx_count + fx];
            const std::size_t cx = region_.x0 + fx / r;
            const std::size_t cy = region_.y0 + fy / r;
            const auto& m = config_.materials[coarse_material_[config_.cell(cx, cy)]];
            if (fx + 1 < fx_count) {
                const auto right = fine_id_[fy * fx_count + fx + 1];
                const std::size_t cxr = region_.x0 + (fx + 1) / r;
                const auto& mr = config_.materials[coarse_material_[config_.cell(cxr, cy)]];
                add_link(here, right, same_size_conductance(m.kx, mr.kx, hx_, hy_));
            }
            if (fy + 1 < fy_count) {
                const auto above = fine_id_[(fy + 1) * fx_count + fx];
                const std::size_t cya = region_.y0 + (fy + 1) / r;
                const auto& ma = config_.materials[coarse_material_[config_.cell(cx, cya)]];
                add_link(here, above, same_size_conductance(m.ky, ma.ky, hy_, hx_));
            }
            // Exterior faces of fine cells lying on the domain boundary.
            if (region_.x0 == 0 && fx == 0) {
                add_side(Face::west, here, hy_, 0.5 * hx_ / m.kx);
            }
            if (region_.x1 == config_.nx && fx + 1 == fx_count) {
                add_side(Face::east, here, hy_, 0.5 * hx_ / m.kx);
            }
            if (region_.y0 == 0 && fy == 0) {
                add_side(Face::south, here, hx_, 0.5 * hy_ / m.ky);
            }
            if (region_.y1 == config_.ny && fy + 1 == fy_count) {
                add_side(Face::north, here, hx_, 0.5 * hy_ / m.ky);
            }
        }
    }

    // 3) Coarse-fine interface links, emitted exactly once per sub-face.
    auto add_vertical_interface = [&](bool west_side) {
        for (std::size_t cy = region_.y0; cy < region_.y1; ++cy) {
            const std::size_t coarse_x = west_side ? region_.x0 - 1 : region_.x1;
            const auto coarse = coarse_id_[config_.cell(coarse_x, cy)];
            const auto& mc = config_.materials[coarse_material_[config_.cell(coarse_x, cy)]];
            const std::size_t parent_x = west_side ? region_.x0 : region_.x1 - 1;
            const auto& mf = config_.materials[coarse_material_[config_.cell(parent_x, cy)]];
            for (std::size_t sy = 0; sy < r; ++sy) {
                const std::size_t fy = (cy - region_.y0) * r + sy;
                const std::size_t fx = west_side ? 0 : fx_count - 1;
                const auto fine = fine_id_[fy * fx_count + fx];
                const double g = link_conductance(dy_ / static_cast<double>(r),
                    0.5 * dx_, mc.kx, 0.5 * hx_, mf.kx);
                add_link(coarse, fine, g);
                ++interface_links_;
            }
        }
    };
    auto add_horizontal_interface = [&](bool south_side) {
        for (std::size_t cx = region_.x0; cx < region_.x1; ++cx) {
            const std::size_t coarse_y = south_side ? region_.y0 - 1 : region_.y1;
            const auto coarse = coarse_id_[config_.cell(cx, coarse_y)];
            const auto& mc = config_.materials[coarse_material_[config_.cell(cx, coarse_y)]];
            const std::size_t parent_y = south_side ? region_.y0 : region_.y1 - 1;
            const auto& mf = config_.materials[coarse_material_[config_.cell(cx, parent_y)]];
            for (std::size_t sx = 0; sx < r; ++sx) {
                const std::size_t fx = (cx - region_.x0) * r + sx;
                const std::size_t fy = south_side ? 0 : fy_count - 1;
                const auto fine = fine_id_[fy * fx_count + fx];
                const double g = link_conductance(dx_ / static_cast<double>(r),
                    0.5 * dy_, mc.ky, 0.5 * hy_, mf.ky);
                add_link(coarse, fine, g);
                ++interface_links_;
            }
        }
    };
    if (region_.x0 > 0) add_vertical_interface(true);
    if (region_.x1 < config_.nx) add_vertical_interface(false);
    if (region_.y0 > 0) add_horizontal_interface(true);
    if (region_.y1 < config_.ny) add_horizontal_interface(false);
}

std::size_t HybridOperator::coarse_id(std::size_t x, std::size_t y) const {
    return coarse_id_[config_.cell(x, y)];
}
std::size_t HybridOperator::fine_id(std::size_t fx, std::size_t fy) const {
    const std::size_t fx_count = (region_.x1 - region_.x0) * region_.factor;
    return fine_id_[fy * fx_count + fx];
}

Field HybridOperator::remap(const Field& coarse) const {
    if (coarse.size() != config_.nx * config_.ny) {
        throw std::runtime_error("coarse field has wrong size for refinement remap");
    }
    Field result(size(), 0.0);
    for (std::size_t y = 0; y < config_.ny; ++y) {
        for (std::size_t x = 0; x < config_.nx; ++x) {
            const auto index = config_.cell(x, y);
            const auto id = coarse_id_[index];
            if (id != npos) result[id] = coarse[index];
        }
    }
    const std::size_t r = region_.factor;
    const std::size_t fx_count = (region_.x1 - region_.x0) * r;
    const std::size_t fy_count = (region_.y1 - region_.y0) * r;
    for (std::size_t fy = 0; fy < fy_count; ++fy) {
        const std::size_t cy = region_.y0 + fy / r;
        for (std::size_t fx = 0; fx < fx_count; ++fx) {
            const std::size_t cx = region_.x0 + fx / r;
            result[fine_id_[fy * fx_count + fx]] = coarse[config_.cell(cx, cy)];
        }
    }
    return result;
}

double HybridOperator::remap_energy(const Field& coarse) const {
    long double total = 0;
    for (std::size_t y = 0; y < config_.ny; ++y) {
        for (std::size_t x = 0; x < config_.nx; ++x) {
            const auto index = config_.cell(x, y);
            const auto id = coarse_id_[index];
            if (id != npos) total += static_cast<long double>(capacity_[id]) * coarse[index];
        }
    }
    const std::size_t r = region_.factor;
    const std::size_t fx_count = (region_.x1 - region_.x0) * r;
    const std::size_t fy_count = (region_.y1 - region_.y0) * r;
    for (std::size_t fy = 0; fy < fy_count; ++fy) {
        const std::size_t cy = region_.y0 + fy / r;
        for (std::size_t fx = 0; fx < fx_count; ++fx) {
            const std::size_t cx = region_.x0 + fx / r;
            const auto id = fine_id_[fy * fx_count + fx];
            total += static_cast<long double>(capacity_[id]) * coarse[config_.cell(cx, cy)];
        }
    }
    return static_cast<double>(total);
}

BoundaryOperator HybridOperator::prepare(const Stage& stage) const {
    BoundaryOperator result;
    result.diagonal = internal_degree_;
    result.forcing.resize(size());
    for (std::size_t i = 0; i < size(); ++i) {
        result.forcing[i] = stage.generation * area_[i];
    }
    result.source = stage.generation * config_.width * config_.height;
    for (std::size_t side = 0; side < exterior_.size(); ++side) {
        const auto& boundary = stage.sides[side];
        const auto& faces = exterior_[side];
        result.reservoir[side] = boundary.ambient;
        result.entering[side].reserve(faces.size());
        for (const auto& face : faces) {
            const double outside = boundary.kind == BoundaryKind::film ? 1.0 / boundary.transfer : 0.0;
            const double g = boundary.kind == BoundaryKind::insulated ? 0.0
                : face.area / (face.half_resistance + outside);
            result.entering[side].push_back(g);
            result.diagonal[face.cell] += g;
        }
    }
    double worst = 0;
    for (std::size_t cell = 0; cell < size(); ++cell) {
        worst = std::max(worst, result.diagonal[cell] / capacity_[cell]);
    }
    if (!std::isfinite(worst) || worst <= 0) throw std::runtime_error("invalid hybrid operator rate");
    result.stable_step = 0.9 / worst;
    return result;
}

HeatRates HybridOperator::evaluate(const BoundaryOperator& boundary, const Field& values,
    Field& slope) const {
    if (values.size() != size() || slope.size() != size() || &values == &slope) {
        throw std::runtime_error("incompatible hybrid temperature field");
    }
    slope = boundary.forcing;
    for (const auto& link : links_) {
        const double transfer = link.conductance * (values[link.to] - values[link.from]);
        slope[link.from] += transfer;
        slope[link.to] -= transfer;
    }
    HeatRates rate;
    rate.source = boundary.source;
    for (std::size_t side = 0; side < exterior_.size(); ++side) {
        double combined = 0;
        const auto& faces = exterior_[side];
        for (std::size_t i = 0; i < faces.size(); ++i) {
            const auto cell = faces[i].cell;
            const double heat = boundary.entering[side][i] *
                (boundary.reservoir[side] - values[cell]);
            slope[cell] += heat;
            combined += heat;
        }
        rate.boundary[side] = combined;
    }
    for (std::size_t i = 0; i < size(); ++i) slope[i] /= capacity_[i];
    return rate;
}

double HybridOperator::energy(const Field& values) const {
    if (values.size() != size()) throw std::runtime_error("hybrid energy field has wrong size");
    long double total = 0;
    for (std::size_t i = 0; i < values.size(); ++i) {
        total += static_cast<long double>(capacity_[i]) * values[i];
    }
    return static_cast<double>(total);
}

double HybridOperator::sample_probe(const Field& values, const Probe& probe) const {
    if (values.size() != size()) throw std::runtime_error("hybrid probe field has wrong size");
    const auto index = config_.cell(probe.x, probe.y);
    if (!region_.contains_coarse(probe.x, probe.y)) {
        const auto id = coarse_id_[index];
        if (id == npos) throw std::runtime_error("probe maps to missing hybrid cell");
        return values[id];
    }
    const std::size_t r = region_.factor;
    const std::size_t fx0 = (probe.x - region_.x0) * r;
    const std::size_t fy0 = (probe.y - region_.y0) * r;
    // The probe point is the parent coarse cell centre, fraction 1/2 in each
    // parent direction; locate it on the fine cell-centre lattice.
    double qx = 0.5 * static_cast<double>(r) - 0.5;
    double qy = 0.5 * static_cast<double>(r) - 0.5;
    std::size_t ix = static_cast<std::size_t>(std::floor(qx));
    std::size_t iy = static_cast<std::size_t>(std::floor(qy));
    double ax = qx - static_cast<double>(ix);
    double ay = qy - static_cast<double>(iy);
    ix = std::min(ix, r - 2);
    iy = std::min(iy, r - 2);
    const auto at = [&](std::size_t sx, std::size_t sy) {
        return values[fine_id_[ (fy0 + sy) * ((region_.x1 - region_.x0) * r) + (fx0 + sx) ]];
    };
    const double v00 = at(ix, iy);
    const double v10 = at(ix + 1, iy);
    const double v01 = at(ix, iy + 1);
    const double v11 = at(ix + 1, iy + 1);
    return v00 * (1.0 - ax) * (1.0 - ay) + v10 * ax * (1.0 - ay) +
        v01 * (1.0 - ax) * ay + v11 * ax * ay;
}
}
