#include "thermal/local/continue.hpp"
#include <algorithm>
#include <cmath>
#include <limits>
#include <stdexcept>

namespace thermal {
namespace {
class HybridStepper {
public:
    HybridStepper(const HybridOperator& op, const BoundaryOperator& rhs, std::size_t count)
        : op_(op), rhs_(rhs), u1_(count), u2_(count), slope_(count), next_(count) {}

    void step(Field& field, double dt, HeatRates& integrated) {
        const auto a = op_.evaluate(rhs_, field, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u1_[i] = field[i] + dt * slope_[i];
        }
        const auto b = op_.evaluate(rhs_, u1_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            u2_[i] = 0.75 * field[i] + 0.25 * (u1_[i] + dt * slope_[i]);
        }
        const auto c = op_.evaluate(rhs_, u2_, slope_);
        for (std::size_t i = 0; i < field.size(); ++i) {
            next_[i] = field[i] + (2.0 / 3.0) * (u2_[i] + dt * slope_[i] - field[i]);
            if (!std::isfinite(next_[i]) || std::abs(next_[i]) > 1e16) {
                throw std::runtime_error("refined advance left the model bounds");
            }
        }
        integrate_heat(integrated, a, b, c, dt);
        field.swap(next_);
    }
private:
    const HybridOperator& op_;
    const BoundaryOperator& rhs_;
    Field u1_, u2_, slope_, next_;
};

std::size_t count_hybrid_steps(const Config& config, std::size_t ordinal,
    const BoundaryOperator& rhs, std::size_t remaining) {
    const double duration = config.stages[ordinal].end - config.start(ordinal);
    const double bound = std::min(config.max_step, rhs.stable_step);
    const double needed = std::ceil(duration / bound);
    if (!std::isfinite(needed) || needed < 1 || needed > static_cast<double>(remaining)) {
        throw std::runtime_error("step budget would be exceeded in refined stage: " +
            config.stages[ordinal].name);
    }
    return static_cast<std::size_t>(needed);
}

StageEvidence run_hybrid_stage(const Config& config, const HybridOperator& op,
    Field& field, std::size_t ordinal, const BoundaryOperator& boundary,
    std::size_t count, const std::vector<double>& seed_samples) {
    StageEvidence ledger;
    ledger.ordinal = ordinal;
    ledger.steps = count;
    ledger.from = config.start(ordinal);
    ledger.to = config.stages[ordinal].end;
    ledger.energy_start = op.energy(field);
    ledger.smallest_step = std::numeric_limits<double>::infinity();
    std::vector<double> previous(config.probes.size());
    for (std::size_t j = 0; j < config.probes.size(); ++j) {
        previous[j] = seed_samples[j];
        ledger.probes.push_back(
            initial_exposure(previous[j], config.probes[j].threshold, ledger.from));
    }
    HybridStepper method(op, boundary, field.size());
    double time = ledger.from;
    const double nominal = (ledger.to - ledger.from) / static_cast<double>(count);
    for (std::size_t i = 1; i <= count; ++i) {
        const double next_time = i == count ? ledger.to : ledger.from + nominal * static_cast<double>(i);
        const double dt = next_time - time;
        if (dt <= 0 || dt > boundary.stable_step * (1 + 1e-9)) {
            throw std::runtime_error("refined time step cannot be represented safely");
        }
        ledger.smallest_step = std::min(ledger.smallest_step, dt);
        ledger.largest_step = std::max(ledger.largest_step, dt);
        method.step(field, dt, ledger.integrated);
        for (std::size_t j = 0; j < config.probes.size(); ++j) {
            const double next_sample = op.sample_probe(field, config.probes[j]);
            observe(ledger.probes[j], previous[j], next_sample,
                config.probes[j].threshold, time, next_time);
            previous[j] = next_sample;
        }
        time = next_time;
    }
    ledger.probe_final = previous;
    ledger.energy_end = op.energy(field);
    validate_stage_evidence(config, ledger, ordinal);
    const double scale = std::max({1.0, std::abs(ledger.energy_start), std::abs(ledger.energy_end),
        std::abs(ledger.integrated.total())});
    if (std::abs(balance_residual(ledger)) > 1e-8 * scale) {
        throw std::runtime_error("refined discrete energy balance outside tolerance");
    }
    return ledger;
}
}

LocalResult continue_refined(const Config& config, const RefineRegion& region,
    const Run& checkpoint) {
    Integrator(config).validate_run(checkpoint);
    region.validate(config);
    if (checkpoint.completed == 0) {
        throw std::runtime_error("refinement continuation needs a handoff checkpoint with a completed stage");
    }
    if (checkpoint.completed >= config.stages.size()) {
        throw std::runtime_error("checkpoint already covers every stage");
    }
    HybridOperator op(config, region);
    LocalResult result;
    result.region = region;
    result.handoff = checkpoint.completed;
    result.completed = checkpoint.completed;
    result.steps = checkpoint.steps;
    result.history = checkpoint.history;
    result.coarse_energy_handoff = checkpoint.history.back().energy_end;
    Field field = op.remap(checkpoint.field);
    result.remap_energy_start = op.remap_energy(checkpoint.field);
    result.handoff_sample.reserve(config.probes.size());
    for (const auto& probe : config.probes) {
        result.handoff_sample.push_back(op.sample_probe(field, probe));
    }
    result.fine_cells = op.fine_cell_count();
    result.interface_links = op.interface_link_count();
    if (std::abs(result.remap_energy_start - result.coarse_energy_handoff) >
        1e-9 * std::max(1.0, std::abs(result.coarse_energy_handoff))) {
        throw std::runtime_error("coarse-to-refined remap lost heat inventory");
    }
    for (std::size_t ordinal = checkpoint.completed; ordinal < config.stages.size(); ++ordinal) {
        auto boundary = op.prepare(config.stages[ordinal]);
        const auto count = count_hybrid_steps(config, ordinal, boundary,
            config.step_budget - result.steps);
        std::vector<double> seeds(config.probes.size());
        if (ordinal == checkpoint.completed) {
            // The handoff probe observation is the authoritative coarse ledger
            // endpoint at the same physical point.
            seeds = checkpoint.history.back().probe_final;
        } else {
            for (std::size_t j = 0; j < config.probes.size(); ++j) {
                seeds[j] = op.sample_probe(field, config.probes[j]);
            }
        }
        Field candidate = field;
        auto evidence = run_hybrid_stage(config, op, candidate, ordinal, boundary, count, seeds);
        result.history.push_back(std::move(evidence));
        field.swap(candidate);  // commit the advanced field; candidate keeps the old state
        ++result.completed;
        result.steps += count;
    }
    if (result.completed != config.stages.size()) throw std::runtime_error("refined continuation incomplete");
    result.field = std::move(field);
    return result;
}

LocalResult replay_refined(const Config& config, const RefineRegion& region, const Run& checkpoint) {
    return continue_refined(config, region, checkpoint);
}
}
