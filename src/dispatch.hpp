// Operational evaluation engine: replay the 435 s intervention, enumerate the
// gate candidates, and summarise road status and reservoir deficits for each.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <string>
#include <utility>
#include <vector>

#include "case.hpp"
#include "io.hpp"
#include "model.hpp"

namespace ridge {

// A gate candidate exactly as listed under after_435_gate_candidates.
struct GateCandidate {
    std::string id;
    double issue_s = 435.0;
    double effective_start_s = 435.0;
    double end_s = 600.0;
    double opening = 0.0;
    double ramp_s = 15.0;
};

struct ReservoirStart {
    double n_m3 = 742.65051431849;
    double s_m3 = 849.29692903036;
};

// A run configuration: grid resolution, forcing variants and gate choice.
struct RunSpec {
    int cells_per_channel = 192;        // screening mesh; 1024 for the fine check
    double end_s = 1200.0;
    double start_s = 435.0;
    bool use_second_tailwater = true;   // the 421 s revision
    bool use_gap_candidate = false;
    std::vector<std::pair<double, double>> gap_points;  // used when set
    double rain_multiplier_SJ = 1.0;
    double manning_S = 0.027;
    double manning_O = 0.027;
    GateProfile north;
    GateProfile south;
    ReservoirStart pools;
};

// Road and deadline summary for one simulated combination.
struct ComboResult {
    std::string north_id;
    std::string south_id;
    double road_peak_stage = -std::numeric_limits<double>::infinity();
    double road_peak_time = 0.0;
    std::vector<std::pair<double, double>> over_limit;   // intervals above 2.21 m
    double road_stage_at_520 = 0.0;
    double road_stage_538 = 0.0;
    double booking_max_stage = -std::numeric_limits<double>::infinity();
    bool booking_clear = true;       // whole [520, 538) below the limit
    bool evidence_missing = false;   // undetermined intervals inside the booking
    double s_volume_555 = 0.0;
    double s_volume_585 = 0.0;
    double n_volume_600 = 0.0;
    double s_deficit_555 = 0.0;
    double n_deficit_600 = 0.0;
    double s_deficit_585 = 0.0;
    double volume_error = 0.0;
    bool hydraulically_possible = true;
    std::string note;
};

inline constexpr double kRoadLimit = 2.21;
inline constexpr double kShiftStartN = 910.0;
inline constexpr double kShiftStartS = 960.0;

// Linear sample of a 192-cell (or any uniform) profile at absolute x.
inline double sample_checkpoint(const std::vector<double>& f, double x, double length) {
    if (f.empty()) return 0.0;
    const int n = static_cast<int>(f.size());
    const double dx = length / n;
    const double s = x / dx - 0.5;
    if (s <= 0.0) return f.front();
    if (s >= n - 1.0) return f.back();
    const int i = static_cast<int>(std::floor(s));
    const double w = s - i;
    return f[i] * (1.0 - w) + f[i + 1] * w;
}

// Build a network on the requested grid, interpolating the 192-cell checkpoint
// state onto it when needed.
inline Network build_network(const RunSpec& spec,
                              const std::vector<std::vector<double>>& checkpoint_h,
                              const std::vector<std::vector<double>>& checkpoint_q) {
    Network net;
    for (const auto& sc : station_channels()) {
        Channel c;
        c.id = sc.id;
        c.length = sc.length;
        c.width = sc.width;
        c.bed_start = sc.bed_start;
        c.bed_end = sc.bed_end;
        c.manning = (sc.id == "S") ? spec.manning_S : (sc.id == "O") ? spec.manning_O : sc.manning;
        c.cells = spec.cells_per_channel;
        net.channels.push_back(c);
    }
    net.prepare();
    build_junctions(net);
    build_reservoirs(net, spec.pools.n_m3, spec.pools.s_m3);
    net.gate_opening.resize(2);
    net.gate_opening[0] = [g = spec.north](double t) { return g.at(t); };
    net.gate_opening[1] = [g = spec.south](double t) { return g.at(t); };
    net.right[net.index("O")].kind = BoundaryKind::stage;

    // Rain: station profile, with the regional multiplier on S and J.
    std::vector<std::pair<double, double>> rain = {
        {0.0, 0.0}, {110.0, 0.0004}, {350.0, 0.0011}, {690.0, 0.00017}, {960.0, 0.0}};
    set_rain(net, rain);

    // Tailwater: original, with the 421 revision blending in after 421.
    std::vector<std::pair<double, double>> tw;
    if (spec.use_second_tailwater) {
        tw = {{0.0, 1.55}, {130.0, 1.62}, {180.0, 1.86}, {421.0, 2.12},
              {468.0, 2.28}, {560.0, 1.85}, {1200.0, 1.62}};
    } else {
        tw = {{0.0, 1.55}, {130.0, 1.62}, {180.0, 1.86}, {245.0, 2.16},
              {490.0, 2.15}, {720.0, 1.57}, {1200.0, 1.57}};
    }
    if (spec.use_gap_candidate && !spec.gap_points.empty()) {
        for (const auto& p : spec.gap_points) tw.push_back(p);
    }
    set_tailwater(net, tw);

    net.rain_multiplier_SJ = spec.rain_multiplier_SJ;

    // Interpolate the checkpoint onto the working grid.
    for (std::size_t c = 0; c < net.channels.size(); ++c) {
        const std::string id = net.channels[c].id;
        const int dst = net.channels[c].cells;
        for (int i = 0; i < dst; ++i) {
            const double xc = (i + 0.5) * net.channels[c].dx;
            net.channels[c].h[i] = sample_checkpoint(checkpoint_h[c], xc, net.channels[c].length);
            net.channels[c].q[i] = sample_checkpoint(checkpoint_q[c], xc, net.channels[c].length);
        }
        (void)id;
    }
    net.time = spec.start_s;
    net.mark_initial();
    return net;
}

// Gate schedule for a candidate: the accepted schedule until the candidate's
// effective start, then a ramp to the requested opening, then (at end_s) a
// 15 s ramp back to closed with the gate held shut.
inline GateProfile candidate_north(const GateCandidate& c) {
    GateProfile g = accepted_north();
    g.segments.push_back({c.effective_start_s, c.ramp_s, c.opening});
    g.segments.push_back({c.end_s, 15.0, 0.0});
    return g;
}
inline GateProfile candidate_south(const GateCandidate& c) {
    GateProfile g = accepted_south();
    g.segments.push_back({c.effective_start_s, c.ramp_s, c.opening});
    g.segments.push_back({c.end_s, 15.0, 0.0});
    return g;
}



// ---- checkpoint loading ----
struct Checkpoint {
    std::vector<std::vector<double>> h;  // per channel, ordered as station_channels()
    std::vector<std::vector<double>> q;
    double time_s = 435.0;
    double n_pool_m3 = 736.15276819337;
    double s_pool_m3 = 841.14641798173;
};

inline Checkpoint load_checkpoint(const std::string& path, double time_s) {
    CsvTable t = read_csv(path);
    const int ci = t.column("channel");
    const int ii = t.column("cell_index");
    const int hi = t.column("depth_m");
    const int qi = t.column("flow_m3_s");
    if (ci < 0 || ii < 0 || hi < 0 || qi < 0) throw std::runtime_error("checkpoint columns missing");
    Checkpoint cp;
    cp.time_s = time_s;
    cp.h.resize(6);
    cp.q.resize(6);
    std::vector<int> seen(6, 0);
    for (const auto& row : t.rows) {
        const std::string id = row[ci];
        int ch = -1;
        for (std::size_t k = 0; k < station_channels().size(); ++k)
            if (station_channels()[k].id == id) ch = static_cast<int>(k);
        if (ch < 0) continue;
        const int idx = std::stoi(row[ii]);
        if (static_cast<int>(cp.h[ch].size()) <= idx) {
            cp.h[ch].resize(idx + 1, 0.0);
            cp.q[ch].resize(idx + 1, 0.0);
        }
        cp.h[ch][idx] = std::stod(row[hi]);
        cp.q[ch][idx] = std::stod(row[qi]);
        ++seen[ch];
    }
    return cp;
}

// One evaluated combination: run from the checkpoint to the horizon and record
// the road stage series and the pool volumes at the deadline times.
struct RoadSample {
    double t = 0.0;
    double stage = 0.0;
};

inline ComboResult evaluate(const RunSpec& spec, const Checkpoint& cp,
                            const GateCandidate& north, const GateCandidate& south) {
    ComboResult result;
    result.north_id = north.id;
    result.south_id = south.id;
    RunSpec run = spec;
    run.north = candidate_north(north);
    run.south = candidate_south(south);
    run.pools.n_m3 = cp.n_pool_m3;
    run.pools.s_m3 = cp.s_pool_m3;

    Network net = build_network(run, cp.h, cp.q);
    const int road_channel = net.index("O");
    const double road_station = 36.0;
    double s555 = -1.0, s585 = -1.0, n600 = -1.0;
    double s520 = -1.0, s538 = -1.0;
    bool above520 = false;
    double over_start = -1.0;

    while (net.time < run.end_s - 1e-9) {
        const double dt = std::min(net.stable_dt(), run.end_s - net.time);
        net.advance(dt);
        const double t = net.time;
        const double stage = net.channels[road_channel].stage_at(road_station);
        if (stage > result.road_peak_stage) {
            result.road_peak_stage = stage;
            result.road_peak_time = t;
        }
        if (stage > kRoadLimit) {
            if (over_start < 0.0) over_start = t;
        } else if (over_start >= 0.0) {
            result.over_limit.emplace_back(over_start, t);
            over_start = -1.0;
        }
        if (t >= 520.0 && s520 < 0.0) s520 = stage;
        if (t >= 538.0 && s538 < 0.0) s538 = stage;
        if (t >= 520.0 && t < 538.0) {
            result.booking_max_stage = std::max(result.booking_max_stage, stage);
            if (stage > kRoadLimit) above520 = true;
        }
        if (t >= 555.0 && s555 < 0.0) s555 = net.reservoirs[1].volume;
        if (t >= 585.0 && s585 < 0.0) s585 = net.reservoirs[1].volume;
        if (t >= 600.0 && n600 < 0.0) n600 = net.reservoirs[0].volume;
    }
    if (over_start >= 0.0) result.over_limit.emplace_back(over_start, net.time);
    if (s520 < 0.0) s520 = net.channels[road_channel].stage_at(road_station);
    if (s538 < 0.0) s538 = net.channels[road_channel].stage_at(road_station);
    if (s555 < 0.0) s555 = net.reservoirs[1].volume;
    if (s585 < 0.0) s585 = net.reservoirs[1].volume;
    if (n600 < 0.0) n600 = net.reservoirs[0].volume;

    result.road_stage_at_520 = s520;
    result.road_stage_538 = s538;
    result.s_volume_555 = s555;
    result.s_volume_585 = s585;
    result.n_volume_600 = n600;
    // Drawdown is measured against the shift-start inventory (910 N, 960 S),
    // not against the 435 s continuation checkpoint.
    result.s_deficit_555 = std::max(0.0, 180.0 - (kShiftStartS - s555));
    result.s_deficit_585 = std::max(0.0, 150.0 - (kShiftStartS - s585));
    result.n_deficit_600 = std::max(0.0, 115.0 - (kShiftStartN - n600));
    result.booking_clear = !above520;
    result.volume_error = net.budget_residual();
    return result;
}

}  // namespace ridge
