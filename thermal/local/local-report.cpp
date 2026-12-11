#include "thermal/local/local-report.hpp"
#include "continuity/files.hpp"
#include <algorithm>
#include <iomanip>
#include <limits>
#include <locale>
#include <sstream>
#include <stdexcept>

namespace thermal {
namespace {
constexpr std::size_t local_report_limit = 8 * 1024 * 1024;

void require_parse(bool ok, const char* message) {
    if (!ok) throw std::runtime_error(message);
}

RefineRegion parse_grid_line(const std::string& line) {
    std::istringstream row(line);
    row.imbue(std::locale::classic());
    std::string tag, hybrid, region_word, factor_word;
    RefineRegion region;
    std::size_t nx = 0, ny = 0;
    double width = 0, height = 0;
    require_parse(static_cast<bool>(row >> tag >> hybrid >> nx >> ny >> width >> height >> region_word
        >> region.x0 >> region.x1 >> region.y0 >> region.y1 >> factor_word >> region.factor),
        "malformed hybrid grid declaration");
    if (tag != "grid" || hybrid != "hybrid" || region_word != "region" || factor_word != "factor") {
        throw std::runtime_error("malformed hybrid grid declaration");
    }
    return region;
}

void write_observation(std::ostream& out, const Exposure& p, double temperature) {
    out << temperature << ' ' << p.minimum << ' ' << p.maximum << ' ' << p.above << ' ' << p.excess
        << ' ' << p.first_onset << ' ' << p.last_above_end << ' ' << p.episodes;
}
void write_heat(std::ostream& out, const HeatRates& heat) {
    out << heat.source;
    for (double side : heat.boundary) out << ' ' << side;
}
Exposure slice_combined(const Config& config, const std::vector<StageEvidence>& all,
    std::size_t begin, std::size_t end, std::size_t probe) {
    if (begin >= end || end > all.size()) throw std::runtime_error("invalid exposure slice");
    std::vector<StageEvidence> part(all.begin() + static_cast<std::ptrdiff_t>(begin),
        all.begin() + static_cast<std::ptrdiff_t>(end));
    return combined_exposure(config, part, probe);
}
}

std::string make_local_report(const Config& config, const Run& checkpoint,
    const LocalResult& result) {
    Integrator(config).validate_run(checkpoint);
    if (result.history.empty() || result.history.size() != config.stages.size()) {
        throw std::runtime_error("local report needs one ledger per stage");
    }
    if (result.handoff == 0 || result.handoff >= config.stages.size()) {
        throw std::runtime_error("local report needs a genuine handoff prefix");
    }
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    const auto [lo, hi] = std::minmax_element(result.field.begin(), result.field.end());
    out << "scenario " << hex_fingerprint(fingerprint(canonical_config(config))) << '\n';
    const auto& r = result.region;
    out << "grid hybrid " << config.nx << ' ' << config.ny << ' ' << config.width << ' ' << config.height
        << " region " << r.x0 << ' ' << r.x1 << ' ' << r.y0 << ' ' << r.y1
        << " factor " << r.factor << " coarse_cells " << config.nx * config.ny
        << " hybrid_cells " << result.field.size() << " fine_cells " << result.fine_cells
        << " interface_links " << result.interface_links << '\n';
    out << "progress " << result.completed << ' ' << config.stages.size() << ' ' << result.steps
        << " handoff " << result.handoff << '\n';
    out << "range " << *lo << ' ' << *hi << " kelvin-offset\n";
    out << "remap-energy " << result.coarse_energy_handoff << ' ' << result.remap_energy_start << ' '
        << std::abs(result.remap_energy_start - result.coarse_energy_handoff) << '\n';
    double total_residual = 0;
    HeatRates total_heat;
    for (const auto& stage : result.history) {
        out << "stage " << config.stages[stage.ordinal].name << ' ' << stage.from << ' ' << stage.to
            << ' ' << stage.steps << ' ' << stage.energy_start << ' ' << stage.energy_end << ' ';
        write_heat(out, stage.integrated);
        out << ' ' << balance_residual(stage) << ' ' << stage.smallest_step << ' ' << stage.largest_step << '\n';
        total_residual += balance_residual(stage);
        total_heat.source += stage.integrated.source;
        for (std::size_t i = 0; i < 4; ++i) total_heat.boundary[i] += stage.integrated.boundary[i];
        for (std::size_t i = 0; i < config.probes.size(); ++i) {
            out << "reading " << config.probes[i].name << ' '
                << config.stages[stage.ordinal].name << ' ';
            write_observation(out, stage.probes[i], stage.probe_final[i]);
            out << '\n';
        }
    }
    out << "energy ";
    write_heat(out, total_heat);
    out << ' ' << total_residual << '\n';
    bool attention = false;
    const double handoff_time = config.stages[result.handoff - 1].end;
    for (std::size_t i = 0; i < config.probes.size(); ++i) {
        const auto& probe = config.probes[i];
        const auto exposure = combined_exposure(config, result.history, i);
        const auto prefix = slice_combined(config, result.history, 0, result.handoff, i);
        const auto post = slice_combined(config, result.history, result.handoff, result.history.size(), i);
        const bool above = exceeds(exposure, probe);
        attention = attention || above;
        out << "exposure-split " << probe.name
            << " prefix " << prefix.above << ' ' << prefix.excess << ' ' << prefix.maximum << ' '
            << prefix.episodes
            << " post " << post.above << ' ' << post.excess << ' ' << post.maximum << ' ' << post.episodes
            << " merged " << exposure.episodes << '\n';
        out << "handoff-probe " << probe.name << ' ' << handoff_time
            << " coarse " << checkpoint.history.back().probe_final[i]
            << " mapped " << result.handoff_sample[i]
            << " diff " << std::abs(result.handoff_sample[i] - checkpoint.history.back().probe_final[i]) << '\n';
        out << "probe " << probe.name << ' ' << probe.threshold << ' ' << probe.limit << ' ';
        write_observation(out, exposure, result.history.back().probe_final[i]);
        out << ' ' << (above ? "exceeded" : "within") << '\n';
    }
    out << "outcome " << (attention ? "review"
        : (result.completed < config.stages.size() ? "partial" : "within")) << '\n';
    return envelope("REPORT", out.str());
}

void save_local_report(const std::filesystem::path& path, const Config& config,
    const Run& checkpoint, const LocalResult& result) {
    auto rendered = make_local_report(config, checkpoint, result);
    if (rendered.size() > local_report_limit) throw std::runtime_error("local report exceeds maximum size");
    write_once(path, rendered);
}

void verify_local_report(const std::filesystem::path& report_path, const Config& config,
    const std::filesystem::path& checkpoint_path) {
    const auto saved = read_file(report_path, local_report_limit);
    std::istringstream body(open_envelope(saved, "REPORT"));
    std::string tag, expected;
    if (!(body >> tag >> expected) || tag != "scenario" ||
        expected != hex_fingerprint(fingerprint(canonical_config(config)))) {
        throw std::runtime_error("local report belongs to a different scenario");
    }
    std::string remainder;
    std::getline(body, remainder);  // finish the scenario line
    std::string grid_line;
    if (!std::getline(body, grid_line)) throw std::runtime_error("local report missing grid line");
    const RefineRegion region = parse_grid_line(grid_line);
    const auto checkpoint = load_checkpoint(checkpoint_path, config);
    const auto replay = continue_refined(config, region, checkpoint);
    if (saved != make_local_report(config, checkpoint, replay)) {
        throw std::runtime_error("local report differs from deterministic refined replay");
    }
}
}
