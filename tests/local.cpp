#include "tests/check.hpp"
#include "continuity/checkpoint.hpp"
#include "continuity/files.hpp"
#include "continuity/report.hpp"
#include "thermal/integrate.hpp"
#include "thermal/local/continue.hpp"
#include "thermal/local/hybrid.hpp"
#include "thermal/local/local-report.hpp"
#include <algorithm>
#include <array>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <sstream>
#include <unistd.h>

using namespace thermal;
namespace {

struct ScratchDir {
    std::filesystem::path path;
    ScratchDir() {
        auto pattern = (std::filesystem::temp_directory_path() / "thermal-local-XXXXXX").string();
        const char* created = mkdtemp(pattern.data());
        if (!created) throw std::runtime_error("cannot create private local test scratch");
        path = created;
    }
    ~ScratchDir() {
        std::error_code error;
        std::filesystem::remove_all(path, error);
    }
};

Config handoff_config() {
    Config c;
    c.nx = 24;
    c.ny = 16;
    c.width = 0.24;
    c.height = 0.16;
    c.max_step = 0.01;
    c.step_budget = 10000;
    c.materials = {{"wall", 0.3, 0.25, 20000.0}, {"core", 0.8, 0.6, 40000.0}};
    c.blocks = {
        {0, 6, 0, 16, 0, 5.0},
        {6, 24, 0, 4, 1, 5.0},
        {6, 24, 12, 16, 1, 5.0},
        {6, 10, 4, 12, 1, 5.0},
        {10, 14, 4, 12, 1, 18.0},
        {14, 24, 4, 12, 1, 5.0},
    };
    c.stages = {
        {"warm", 0.5, {{{BoundaryKind::film, 12.0, 20.0}, {}, {}, {}}}, 0.0},
        {"cool", 1.2, {{{BoundaryKind::film, 4.0, 30.0}, {}, {BoundaryKind::fixed, 8.0, 0.0}, {}}}, 0.0},
    };
    c.probes = {{"hot", 10, 8, 10.0, 0.01}, {"wall", 2, 8, 8.0, 0.01}};
    c.has_refine = true;
    c.refine = {6, 14, 4, 12, 2};
    return c;
}

void topology_and_corners() {
    const auto c = handoff_config();
    const RefineRegion region = region_from_spec(c.refine);
    HybridOperator op(c, region);
    // 64 coarse patch cells -> 256 fine; hybrid total 384 - 64 + 256 = 576.
    check(op.size() == 576, "hybrid cell count");
    check(op.fine_cell_count() == 256, "fine cell count");
    // Four interface sides: two vertical with 8*2 sub-links each, two
    // horizontal with 8*2 each -> 64 coarse-fine links.
    check(op.interface_link_count() == 64, "corner-aware interface link count");
    // Every id table entry is populated and the probe mapping resolves.
    const Field coarse = HeatOperator(c).initial();
    const Field mapped = op.remap(coarse);
    check(mapped.size() == op.size(), "remap size");
    const double coarse_energy = HeatOperator(c).energy(coarse);
    const double mapped_energy = op.energy(mapped);
    near(mapped_energy, coarse_energy, 1e-9 * std::max(1.0, std::abs(coarse_energy)),
        "conservative coarse-to-fine remap");
    // Probe inside the patch samples a finite value; the outside wall probe
    // maps to its kept coarse cell exactly.
    const double hot_sample = op.sample_probe(mapped, c.probes[0]);
    check(std::isfinite(hot_sample), "finite patch probe sample");
    near(op.sample_probe(mapped, c.probes[1]), coarse[c.cell(2, 8)], 0.0,
        "outside-patch probe keeps coarse value");
    // The hot parent initial is 18 and all its fine copies are 18, so the
    // centre-point bilinear sample is exactly the parent temperature.
    near(hot_sample, 18.0, 1e-12, "same-point probe inherits parent initial");
    // A stage prepare/evaluate pair is finite and conserves the ledger identity.
    auto boundary = op.prepare(c.stages[1]);
    Field slope(op.size());
    const auto rates = op.evaluate(boundary, mapped, slope);
    for (std::size_t i = 0; i < op.size(); ++i) {
        check(std::isfinite(slope[i]), "finite hybrid slope");
    }
    check(std::isfinite(rates.total()), "finite hybrid rates");
    check(boundary.stable_step > 0 && boundary.stable_step <= c.max_step * 100, "hybrid stable step");
    std::cout << "local_topology cells=" << op.size() << " interfaces=" << op.interface_link_count() << '\n';
}

// Run the hybrid operator with the same SSPRK3 recipe as the production stepper.
Field direct_hybrid_run(const Config& c, const RefineRegion& region, std::size_t steps) {
    HybridOperator op(c, region);
    auto boundary = op.prepare(c.stages[0]);
    Field field = op.remap(HeatOperator(c).initial());
    Field u1(op.size()), u2(op.size()), slope(op.size()), next(op.size());
    const double duration = c.stages[0].end - c.start(0);
    const double dt = duration / static_cast<double>(steps);
    HeatRates integrated;
    for (std::size_t k = 0; k < steps; ++k) {
        const auto a = op.evaluate(boundary, field, slope);
        for (std::size_t i = 0; i < field.size(); ++i) u1[i] = field[i] + dt * slope[i];
        const auto b = op.evaluate(boundary, u1, slope);
        for (std::size_t i = 0; i < field.size(); ++i)
            u2[i] = 0.75 * field[i] + 0.25 * (u1[i] + dt * slope[i]);
        const auto cc = op.evaluate(boundary, u2, slope);
        for (std::size_t i = 0; i < field.size(); ++i)
            next[i] = field[i] + (2.0 / 3.0) * (u2[i] + dt * slope[i] - field[i]);
        integrate_heat(integrated, a, b, cc, dt);
        field.swap(next);
    }
    return field;
}

Config uniformly_subdivided(const Config& coarse, std::size_t m) {
    Config fine = coarse;
    fine.nx = coarse.nx * m;
    fine.ny = coarse.ny * m;
    fine.has_refine = false;
    fine.refine = RefineSpec{};
    fine.blocks.clear();
    for (const auto& b : coarse.blocks) {
        fine.blocks.push_back({b.x0 * m, b.x1 * m, b.y0 * m, b.y1 * m, b.material, b.initial});
    }
    // Probe coordinates stay valid indices into the enlarged grid; callers that
    // sample a physical point do their own mapping.
    return fine;
}

void equivalent_to_uniform_fine() {
    Config c;
    c.nx = 8;
    c.ny = 6;
    c.width = 0.8;
    c.height = 0.6;  // square coarse cells 0.1 m
    c.max_step = 0.02;
    c.step_budget = 10000;
    c.materials = {{"m", 0.6, 0.4, 30000.0}};
    c.blocks = {{0, 8, 0, 6, 0, 10.0}};
    c.stages = {{"s", 0.2,
        {{{BoundaryKind::film, 25.0, 50.0}, {BoundaryKind::fixed, 5.0, 0.0},
          {BoundaryKind::insulated, 0.0, 0.0}, {BoundaryKind::film, 12.0, 20.0}}},
        0.0}};
    c.probes = {{"p", 3, 3, 5.0, 1.0}};
    RefineRegion whole{0, 8, 0, 6, 2};
    // The uniform fine reference uses the proven plain Integrator on a 2x mesh.
    Config fine = uniformly_subdivided(c, 2);
    Integrator fine_solver(fine);
    auto run = fine_solver.begin();
    fine_solver.advance(run, 1);
    const std::size_t steps = run.history[0].steps;
    const Field hybrid = direct_hybrid_run(c, whole, steps);
    check(hybrid.size() == run.field.size(), "all-fine hybrid matches uniform mesh size");
    double worst = 0;
    for (std::size_t i = 0; i < hybrid.size(); ++i) {
        worst = std::max(worst, std::abs(hybrid[i] - run.field[i]));
    }
    check(worst < 1e-9, "all-patch hybrid operator equals uniform fine solver");
    std::cout << "local_equivalence worst_diff=" << worst << " steps=" << steps << '\n';
}

void handoff_continuation_and_report() {
    ScratchDir scratch;
    const auto c = handoff_config();
    Integrator coarse_solver(c);
    auto stopped = coarse_solver.begin();
    coarse_solver.advance(stopped, 1);
    check(stopped.completed == 1 && stopped.history.size() == 1, "coarse handoff after stage 1");
    const auto cp_path = scratch.path / "handoff.checkpoint";
    save_checkpoint(cp_path, c, stopped);
    const auto restored = load_checkpoint(cp_path, c);

    const RefineRegion region = region_from_spec(c.refine);
    LocalResult local = continue_refined(c, region, restored);
    check(local.completed == 2 && local.history.size() == 2, "refined continuation finishes all stages");
    check(local.steps == restored.steps + local.history[1].steps, "step ledger stitches");
    check(local.history[0].probes[0].maximum == stopped.history[0].probes[0].maximum,
        "pre-handoff probe evidence retained verbatim");
    check(local.history[0].probe_final[0] == stopped.history[0].probe_final[0],
        "pre-handoff probe final retained");
    const auto combined = combined_exposure(c, local.history, 0);
    check(combined.above > 0 && combined.excess > 0 && std::isfinite(combined.maximum),
        "stitched probe exposure is nontrivial");
    // The hot probe starts above threshold and stays hot through the case; the
    // handoff must merge the two stage episodes into one continuing excursion.
    check(combined.episodes == 1, "cross-handoff episode merged");
    const auto report = make_local_report(c, restored, local);
    check(report.find("grid hybrid") != std::string::npos, "report declares hybrid grid");
    check(report.find("handoff-probe hot") != std::string::npos, "report explains handoff probe");
    check(report.find("exposure-split hot") != std::string::npos, "report splits pre/post exposure");
    check(report.find("reading hot warm") != std::string::npos &&
        report.find("reading hot cool") != std::string::npos, "both sides of handoff read");
    check(report.find("outcome review") != std::string::npos, "hot case calls for review");
    const auto again = make_local_report(c, restored, continue_refined(c, region, restored));
    check(report == again, "local report deterministic");
    const auto report_path = scratch.path / "local.report";
    save_local_report(report_path, c, restored, local);
    verify_local_report(report_path, c, cp_path);
    const auto inspected = inspect_report(read_file(report_path, 8 << 20), "hot");
    check(inspected.find("exposure-split hot") != std::string::npos, "inspect shows split evidence");
    check(inspected.find("handoff-probe hot") != std::string::npos, "inspect shows handoff mapping");
    rejects([&] { verify_local_report(report_path, c, scratch.path / "missing.cp"); },
        "ordinary evidence");
    std::cout << "local_handoff episodes=" << combined.episodes << " excess=" << combined.excess
        << " peak=" << combined.maximum << " rss-ish report_bytes=" << report.size() << '\n';
}

double bilinear_sample(const Field& f, std::size_t nx, std::size_t ny, double px, double py) {
    // px,py are physical coordinates in metres; grid spans [0,width] etc. The
    // caller passes spacing implicitly via indices; here use cell-index coords.
    double fi = px - 0.5, fj = py - 0.5;
    std::size_t i0 = static_cast<std::size_t>(std::floor(fi));
    std::size_t j0 = static_cast<std::size_t>(std::floor(fj));
    double ax = fi - static_cast<double>(i0), ay = fj - static_cast<double>(j0);
    i0 = std::min(i0, nx - 2);
    j0 = std::min(j0, ny - 2);
    auto at = [&](std::size_t x, std::size_t y) { return f[y * nx + x]; };
    return at(i0, j0) * (1 - ax) * (1 - ay) + at(i0 + 1, j0) * ax * (1 - ay) +
        at(i0, j0 + 1) * (1 - ax) * ay + at(i0 + 1, j0 + 1) * ax * ay;
}

void convergence_trend() {
    // Compact analogue of the 448x352 acceptance study: a sharp wall-side hot
    // event after a coarse handoff; r=4 local refinement must beat r=2 against
    // an independent uniform 4x reference at the same physical probe point.
    Config c;
    c.nx = 32;
    c.ny = 24;
    c.width = 0.32;
    c.height = 0.24;  // h = 0.01 m square
    c.max_step = 0.02;
    c.step_budget = 100000;
    c.materials = {{"shell", 0.2, 0.16, 50000.0}, {"body", 1.1, 0.85, 64000.0}};
    c.blocks = {
        {0, 4, 0, 9, 0, 4.0},
        {0, 3, 9, 15, 0, 9.0},  // small warm pocket at the west wall
        {3, 4, 9, 15, 0, 4.0},
        {0, 4, 15, 24, 0, 4.0},
        {4, 32, 0, 24, 1, 4.0},
    };
    c.stages = {
        {"prewarm", 12.0, {{{BoundaryKind::film, 12.0, 15.0}, {}, {}, {}}}, 0.0},
        {"event", 26.0, {{{BoundaryKind::fixed, 55.0, 0.0},
            {BoundaryKind::fixed, 8.0, 0.0}, {BoundaryKind::film, 10.0, 12.0}, {}}}, 0.0},
    };
    c.probes = {{"wall-hot", 1, 12, 12.0, 1.0}};
    c.has_refine = true;
    c.refine = {0, 4, 6, 18, 2};
    Integrator coarse(c);
    auto cp = coarse.begin();
    coarse.advance(cp, 1);

    const double probe_px = static_cast<double>(c.probes[0].x) + 0.5;
    const double probe_py = static_cast<double>(c.probes[0].y) + 0.5;
    std::vector<double> errors;
    std::vector<double> peaks;
    for (std::size_t factor : {2U, 4U}) {
        RefineRegion region{0, 4, 6, 18, factor};
        LocalResult local = continue_refined(c, region, cp);
        HybridOperator op(c, region);
        const double t_r = op.sample_probe(local.field, c.probes[0]);
        // Peak of the post-handoff event stage at the same physical point.
        const double post_peak = local.history[1].probes[0].maximum;
        peaks.push_back(post_peak);
        (void)t_r;
        // Independent uniform 4x reference run end state + event peak.
        Config ref = uniformly_subdivided(c, 4);
        ref.probes = c.probes;  // coordinate semantics differ; sample manually
        Integrator ref_solver(ref);
        auto rr = ref_solver.begin();
        ref_solver.advance(rr, 2);
        const double ref_final = bilinear_sample(rr.field, ref.nx, ref.ny,
            probe_px * 4.0, probe_py * 4.0);
        const double got_final = op.sample_probe(local.field, c.probes[0]);
        errors.push_back(std::abs(got_final - ref_final));
        std::cout << "local_convergence r=" << factor << " final=" << got_final
            << " ref4=" << ref_final << " err=" << errors.back()
            << " post_peak=" << post_peak << '\n';
    }
    check(errors[1] < errors[0], "higher effective resolution reduces probe error");
    check(errors[1] < 0.5, "fine local refinement agrees with uniform reference");
    check(peaks[0] > 0 && peaks[1] > 0, "post-handoff hotspot peak observed");
}

void refine_record_contract() {
    const std::string text =
        "THERMAL 1\n"
        "grid 16 12 0.8 0.6\n"
        "clock 0.05 1000\n"
        "material m 1 1 10\n"
        "block 0 16 0 12 m 4\n"
        "refine 2 10 3 9 3\n"
        "stage a 1 0 insulated insulated insulated insulated\n"
        "probe p 4 4 5 1\n";
    std::istringstream input(text);
    const Config c = parse_config(input);
    check(c.has_refine && c.refine.factor == 3 && c.refine.x0 == 2 && c.refine.y1 == 9,
        "refine record parsed");
    const auto canonical = canonical_config(c);
    check(canonical.find("refine 2 10 3 9 3") != std::string::npos, "refine in identity");
    Config reparsed;
    {
        std::istringstream in(canonical);
        reparsed = parse_config(in);
    }
    check(canonical_config(reparsed) == canonical, "refine canonical round trip");
    rejects([&] {
        auto bad = c;
        bad.refine = {0, 16, 0, 12, 9};
        validate(bad);
    }, "invalid refine factor");
    rejects([&] {
        auto bad = c;
        bad.refine = {10, 20, 0, 12, 2};
        validate(bad);
    }, "invalid refine rectangle");
}

void source_fixture_end_to_end() {
    const std::filesystem::path fixture =
        std::filesystem::path(THERMAL_SOURCE_DIR) / "fixtures" / "local-handoff.therm";
    if (!std::filesystem::exists(fixture)) return;  // only when built with the define
    const Config c = load_config(fixture);
    check(c.has_refine, "shipped local fixture declares refinement");
    ScratchDir scratch;
    const auto cp = scratch.path / "f.cp";
    Integrator solver(c);
    auto run = solver.begin();
    solver.advance(run, 1);
    save_checkpoint(cp, c, run);
    const auto restored = load_checkpoint(cp, c);
    const auto local = continue_refined(c, region_from_spec(c.refine), restored);
    check(local.completed == c.stages.size(), "shipped fixture full continuation");
    const auto report = make_local_report(c, restored, local);
    check(report.find("reading hot cool") != std::string::npos, "shipped fixture report complete");
    const auto rp = scratch.path / "f.report";
    save_local_report(rp, c, restored, local);
    verify_local_report(rp, c, cp);
    std::cout << "local_fixture_ok cells=" << local.field.size() << '\n';
}

}  // namespace

void local() {
    refine_record_contract();
    topology_and_corners();
    equivalent_to_uniform_fine();
    handoff_continuation_and_report();
    convergence_trend();
    source_fixture_end_to_end();
}
