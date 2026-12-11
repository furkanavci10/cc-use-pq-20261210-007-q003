// Independent uniform-grid finite-volume reference for the local-refinement
// handoff verification. This program deliberately does not link the thermal
// library: it parses the scenario itself and integrates the same two-dimensional
// heterogeneous conduction problem on a globally refined Cartesian grid with
// the same SSPRK3 observation conventions. Its role is the fine-grid truth used
// by tools/compare_local.py.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>

namespace refref {
struct Material { std::string name; double kx, ky, cap; };
struct Block { std::size_t x0, x1, y0, y1, material; double initial; };
struct Boundary { int kind = 0; double ambient = 0; double transfer = 0; }; // 0 insulated,1 fixed,2 film
struct Stage { std::string name; double end, generation; std::array<Boundary,4> sides; };
struct Probe { std::string name; std::size_t x, y; double threshold, limit; };
struct Scenario {
    std::size_t nx=0, ny=0; double width=0, height=0, max_step=0; std::size_t budget=0;
    std::vector<Material> materials;
    std::vector<Block> blocks;
    std::vector<Stage> stages;
    std::vector<Probe> probes;
};

struct Exposure {
    double minimum, maximum, above=0, excess=0, first_onset=-1, last_above_end=-1;
    std::uint64_t episodes=0; bool active=false;
};

void require(bool ok, const std::string& msg) { if (!ok) throw std::runtime_error(msg); }
void require(const std::istream& stream, const std::string& msg) {
    if (!stream) throw std::runtime_error(msg);
}

Boundary parse_boundary(std::istringstream& row) {
    std::string key;
    require(static_cast<bool>(row >> key), "missing boundary kind");
    Boundary b;
    if (key == "insulated") return b;
    if (key == "fixed") { b.kind = 1; require(static_cast<bool>(row >> b.ambient), "missing fixed T"); return b; }
    if (key == "film") {
        b.kind = 2;
        require(static_cast<bool>(row >> b.ambient >> b.transfer), "missing film data");
        return b;
    }
    throw std::runtime_error("unknown boundary: " + key);
}

Scenario parse_scenario(const std::string& path) {
    std::ifstream in(path);
    require(in.is_open(), "cannot open reference scenario: " + path);
    Scenario s;
    std::string line;
    std::size_t line_no = 0;
    bool header = false, grid = false, clock = false;
    while (std::getline(in, line)) {
        ++line_no;
        if (const auto pos = line.find('#'); pos != std::string::npos) line.resize(pos);
        std::istringstream row(line);
        row.imbue(std::locale::classic());
        std::string tag;
        if (!(row >> tag)) continue;
        try {
            if (!header) {
                int version = 0;
                require(row >> version, "bad header");
                require(tag == "THERMAL" && version == 1, "expected THERMAL 1");
                header = true;
            } else if (tag == "grid") {
                require(row >> s.nx >> s.ny >> s.width >> s.height, "bad grid");
                grid = true;
            } else if (tag == "clock") {
                require(row >> s.max_step >> s.budget, "bad clock");
                clock = true;
            } else if (tag == "material") {
                Material m;
                require(row >> m.name >> m.kx >> m.ky >> m.cap, "bad material");
                s.materials.push_back(m);
            } else if (tag == "block") {
                Block b{};
                std::string material;
                require(row >> b.x0 >> b.x1 >> b.y0 >> b.y1 >> material >> b.initial, "bad block");
                auto it = std::find_if(s.materials.begin(), s.materials.end(),
                    [&](const Material& m) { return m.name == material; });
                require(it != s.materials.end(), "undeclared material");
                b.material = static_cast<std::size_t>(it - s.materials.begin());
                s.blocks.push_back(b);
            } else if (tag == "stage") {
                Stage st;
                require(row >> st.name >> st.end >> st.generation, "bad stage");
                for (auto& side : st.sides) side = parse_boundary(row);
                s.stages.push_back(std::move(st));
            } else if (tag == "probe") {
                Probe p;
                require(row >> p.name >> p.x >> p.y >> p.threshold >> p.limit, "bad probe");
                s.probes.push_back(p);
            } else if (tag == "refine") {
                // The reference always builds a globally uniform fine grid.
                std::size_t x0,x1,y0,y1,f;
                require(row >> x0 >> x1 >> y0 >> y1 >> f, "bad refine");
            } else {
                throw std::runtime_error("unknown record: " + tag);
            }
        } catch (const std::exception& e) {
            throw std::runtime_error("line " + std::to_string(line_no) + ": " + e.what());
        }
        std::string extra;
        require(!(row >> extra), "unexpected trailing field");
    }
    require(header && grid && clock && !s.stages.empty() && !s.probes.empty(), "incomplete scenario");
    require(s.nx >= 2 && s.ny >= 2 && s.width > 0 && s.height > 0, "bad grid geometry");
    return s;
}

Exposure initial_exposure(double t, double threshold, double at) {
    Exposure e;
    e.minimum = e.maximum = t;
    e.active = t > threshold;
    if (e.active) { e.first_onset = e.last_above_end = at; e.episodes = 1; }
    return e;
}

void observe(Exposure& e, double prev, double next, double threshold, double from, double to) {
    e.minimum = std::min(e.minimum, next);
    e.maximum = std::max(e.maximum, next);
    const double a = prev - threshold, b = next - threshold;
    if (a <= 0 && b <= 0) { e.active = false; return; }
    double begin = from, end = to;
    if (a <= 0) begin += (to - from) * (-a) / (b - a);
    if (b <= 0) end = from + (to - from) * a / (a - b);
    if (!e.active) {
        ++e.episodes;
        if (e.first_onset < 0) e.first_onset = begin;
    }
    e.active = b > 0;
    e.last_above_end = end;
    e.above += end - begin;
    e.excess += 0.5 * (std::max(a, 0.0) + std::max(b, 0.0)) * (end - begin);
}

struct Link { std::size_t from, to; double g; };
struct Outer { std::size_t cell; double area, half_res; };

double sample_point(const std::vector<double>& t, std::size_t nx, std::size_t ny,
    double fx_coord, double fy_coord) {
    double fi = fx_coord - 0.5, fj = fy_coord - 0.5;
    std::size_t i0 = static_cast<std::size_t>(std::floor(fi));
    std::size_t j0 = static_cast<std::size_t>(std::floor(fj));
    double ax = fi - static_cast<double>(i0), ay = fj - static_cast<double>(j0);
    i0 = std::min(i0, nx - 2);
    j0 = std::min(j0, ny - 2);
    auto at = [&](std::size_t x, std::size_t y) { return t[y * nx + x]; };
    return at(i0, j0) * (1 - ax) * (1 - ay) + at(i0 + 1, j0) * ax * (1 - ay) +
        at(i0, j0 + 1) * (1 - ax) * ay + at(i0 + 1, j0 + 1) * ax * ay;
}

int run(const std::string& scenario_path, std::size_t multiplier, const std::string& output_path) {
    const Scenario s = parse_scenario(scenario_path);
    const std::size_t nx = s.nx * multiplier, ny = s.ny * multiplier;
    const double dx = s.width / static_cast<double>(nx);
    const double dy = s.height / static_cast<double>(ny);
    const std::size_t n = nx * ny;
    std::vector<double> temp(n), capacity(n), kx(n), ky(n);
    std::vector<std::size_t> material(n, 0);
    for (const auto& b : s.blocks) {
        const auto& m = s.materials[b.material];
        for (std::size_t y = b.y0 * multiplier; y < b.y1 * multiplier; ++y) {
            for (std::size_t x = b.x0 * multiplier; x < b.x1 * multiplier; ++x) {
                const auto id = y * nx + x;
                material[id] = b.material;
                capacity[id] = dx * dy * m.cap;
                kx[id] = m.kx; ky[id] = m.ky;
                temp[id] = b.initial;
            }
        }
    }
    std::vector<Link> links;
    links.reserve(2 * n);
    std::vector<double> degree(n, 0.0);
    auto add_link = [&](std::size_t a, std::size_t b, double g) {
        links.push_back({a, b, g});
        degree[a] += g; degree[b] += g;
    };
    std::array<std::vector<Outer>, 4> outer;
    for (std::size_t y = 0; y < ny; ++y) {
        for (std::size_t x = 0; x < nx; ++x) {
            const auto id = y * nx + x;
            const auto& m = s.materials[material[id]];
            if (x + 1 < nx) {
                const auto r = id + 1;
                const auto& mr = s.materials[material[r]];
                const double g = dy / (0.5 * dx / m.kx + 0.5 * dx / mr.kx);
                add_link(id, r, g);
            } else {
                outer[1].push_back({id, dy, 0.5 * dx / m.kx});  // east
            }
            if (y + 1 < ny) {
                const auto u = id + nx;
                const auto& mu = s.materials[material[u]];
                const double g = dx / (0.5 * dy / m.ky + 0.5 * dy / mu.ky);
                add_link(id, u, g);
            } else {
                outer[3].push_back({id, dx, 0.5 * dy / m.ky});  // north
            }
            if (x == 0) outer[0].push_back({id, dy, 0.5 * dx / m.kx});  // west
            if (y == 0) outer[2].push_back({id, dx, 0.5 * dy / m.ky});  // south
        }
    }

    std::vector<Exposure> global(s.probes.size());
    for (std::size_t i = 0; i < s.probes.size(); ++i) {
        const auto& p = s.probes[i];
        const double fx = static_cast<double>(p.x + 0.5) * static_cast<double>(multiplier);
        const double fy = static_cast<double>(p.y + 0.5) * static_cast<double>(multiplier);
        global[i] = initial_exposure(sample_point(temp, nx, ny, fx, fy), p.threshold, 0.0);
    }

    std::ofstream out(output_path);
    require(out.is_open(), "cannot open reference output: " + output_path);
    out.imbue(std::locale::classic());
    out << std::setprecision(std::numeric_limits<double>::max_digits10);
    out << "REFREF 1\n";
    std::size_t total_steps = 0;
    double time = 0.0;
    for (std::size_t si = 0; si < s.stages.size(); ++si) {
        const Stage& st = s.stages[si];
        const double from = time;
        const double duration = st.end - from;
        std::vector<double> diag = degree;
        std::array<std::vector<double>, 4> entering;
        std::array<double, 4> reservoir{};
        for (std::size_t side = 0; side < 4; ++side) {
            const Boundary& b = st.sides[side];
            reservoir[side] = b.ambient;
            entering[side].reserve(outer[side].size());
            for (const auto& f : outer[side]) {
                double g = 0;
                if (b.kind != 0) {
                    const double outside = b.kind == 2 ? 1.0 / b.transfer : 0.0;
                    g = f.area / (f.half_res + outside);
                }
                entering[side].push_back(g);
                diag[f.cell] += g;
            }
        }
        double worst = 0;
        for (std::size_t i = 0; i < n; ++i) worst = std::max(worst, diag[i] / capacity[i]);
        const double stable = 0.9 / worst;
        const double bound = std::min(s.max_step, stable);
        const std::size_t count = static_cast<std::size_t>(std::ceil(duration / bound - 1e-12));
        const double dt = duration / static_cast<double>(count);
        total_steps += count;

        std::vector<Exposure> stage_exp(s.probes.size());
        std::vector<double> prev_sample(s.probes.size());
        for (std::size_t i = 0; i < s.probes.size(); ++i) {
            const auto& p = s.probes[i];
            const double fx = static_cast<double>(p.x + 0.5) * multiplier;
            const double fy = static_cast<double>(p.y + 0.5) * multiplier;
            prev_sample[i] = sample_point(temp, nx, ny, fx, fy);
            stage_exp[i] = initial_exposure(prev_sample[i], p.threshold, from);
        }

        std::vector<double> u1(n), u2(n), slope(n), next(n);
        auto rhs = [&](const std::vector<double>& t, std::vector<double>& sl) {
            // Energy-rate balance per cell (W per unit thickness): uniform cell
            // area dx*dy; links and boundaries cancel globally.
            const double source_rate = st.generation * dx * dy;
            for (std::size_t i = 0; i < n; ++i) sl[i] = source_rate;
            for (const auto& l : links) {
                const double q = l.g * (t[l.to] - t[l.from]);
                sl[l.from] += q;
                sl[l.to] -= q;
            }
            for (std::size_t side = 0; side < 4; ++side) {
                for (std::size_t i = 0; i < outer[side].size(); ++i) {
                    const auto cell = outer[side][i].cell;
                    sl[cell] += entering[side][i] * (reservoir[side] - t[cell]);
                }
            }
            for (std::size_t i = 0; i < n; ++i) sl[i] /= capacity[i];
        };
        for (std::size_t k = 1; k <= count; ++k) {
            rhs(temp, slope);
            for (std::size_t i = 0; i < n; ++i) u1[i] = temp[i] + dt * slope[i];
            rhs(u1, slope);
            for (std::size_t i = 0; i < n; ++i) u2[i] = 0.75 * temp[i] + 0.25 * (u1[i] + dt * slope[i]);
            rhs(u2, slope);
            for (std::size_t i = 0; i < n; ++i)
                next[i] = temp[i] + (2.0 / 3.0) * (u2[i] + dt * slope[i] - temp[i]);
            temp.swap(next);
            const double now = from + dt * static_cast<double>(k);
            for (std::size_t i = 0; i < s.probes.size(); ++i) {
                const auto& p = s.probes[i];
                const double fx = static_cast<double>(p.x + 0.5) * multiplier;
                const double fy = static_cast<double>(p.y + 0.5) * multiplier;
                const double cur = sample_point(temp, nx, ny, fx, fy);
                observe(stage_exp[i], prev_sample[i], cur, p.threshold, now - dt, now);
                observe(global[i], prev_sample[i], cur, p.threshold, now - dt, now);
                prev_sample[i] = cur;
            }
            time = now;
        }
        out << "stage " << si << ' ' << st.name << ' ' << count << ' ' << from << ' ' << st.end;
        for (std::size_t i = 0; i < s.probes.size(); ++i) {
            out << ' ' << stage_exp[i].maximum << ' ' << prev_sample[i] << ' '
                << stage_exp[i].above << ' ' << stage_exp[i].excess;
        }
        out << '\n';
    }
    out << "grid " << nx << ' ' << ny << ' ' << dx << ' ' << dy << ' ' << total_steps << '\n';
    for (std::size_t i = 0; i < s.probes.size(); ++i) {
        const auto& p = s.probes[i];
        const double fx = static_cast<double>(p.x + 0.5) * multiplier;
        const double fy = static_cast<double>(p.y + 0.5) * multiplier;
        const double final_t = sample_point(temp, nx, ny, fx, fy);
        out << "probe " << p.name << ' ' << p.x << ' ' << p.y << ' '
            << global[i].maximum << ' ' << final_t << ' ' << global[i].above << ' '
            << global[i].excess << ' ' << global[i].first_onset << ' ' << global[i].last_above_end
            << ' ' << global[i].episodes << ' ' << (global[i].active ? 1 : 0) << '\n';
    }
    out.close();
    std::cout << "refref multiplier=" << multiplier << " grid=" << nx << 'x' << ny
        << " steps=" << total_steps << " output=" << output_path << '\n';
    return 0;
}
}  // namespace refref

int main(int argc, char** argv) {
    try {
        if (argc != 4) {
            std::cerr << "thermal-refref <scenario> <uniform-multiplier> <output>\n";
            return 2;
        }
        const std::size_t multiplier = static_cast<std::size_t>(std::stoul(argv[2]));
        if (multiplier < 1 || multiplier > 8) throw std::runtime_error("multiplier out of range");
        return refref::run(argv[1], multiplier, argv[3]);
    } catch (const std::exception& e) {
        std::cerr << "thermal-refref: " << e.what() << '\n';
        return 1;
    }
}
