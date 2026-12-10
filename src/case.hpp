// Case construction for the ridge drawdown fixture: station layout, junctions,
// reservoirs, forcing and the applied gate schedules.
#pragma once

#include <cmath>
#include <map>
#include <string>
#include <utility>
#include <vector>

#include "model.hpp"

namespace ridge {

// Gate opening as a function of event time, built from the shift's accepted
// schedule plus an optional override that starts changing the opening at a
// given second and reaches a target in a ramp.
struct GateProfile {
    struct Segment {
        double start = 0.0;
        double ramp = 0.0;
        double opening = 0.0;
    };
    std::vector<Segment> segments;

    double at(double t) const {
        double value = 0.0;
        for (const auto& s : segments) {
            if (t < s.start) continue;
            if (s.ramp <= 0.0) {
                value = s.opening;
            } else if (t < s.start + s.ramp) {
                value = s.opening * (t - s.start) / s.ramp;
            } else {
                value = s.opening;
            }
        }
        return std::max(0.0, value);
    }
};

struct StationChannel {
    std::string id;
    double length = 0.0;
    double width = 0.0;
    double bed_start = 0.0;
    double bed_end = 0.0;
    double manning = 0.027;
    int units = 192;
};

// Physical layout of data/station.json, used by every case.
inline std::vector<StationChannel> station_channels() {
    return {
        {"N", 80.0, 2.4, 1.80, 1.75, 0.027, 192},
        {"S", 85.0, 2.4, 1.74, 1.69, 0.027, 192},
        {"R", 90.0, 3.2, 1.68, 1.63, 0.027, 192},
        {"E", 95.0, 3.2, 1.62, 1.57, 0.027, 192},
        {"J", 100.0, 3.2, 1.56, 1.51, 0.027, 192},
        {"O", 105.0, 3.2, 1.50, 1.45, 0.027, 192},
    };
}

// Shared-level junctions: E (R end, E start), J (N end, S end, J start),
// O (J end, E end, O start).
inline void build_junctions(Network& net) {
    net.junctions.push_back({"E", {{net.index("R"), true}, {net.index("E"), false}}, 0.0});
    net.junctions.push_back({"J", {{net.index("N"), true}, {net.index("S"), true}, {net.index("J"), false}}, 0.0});
    net.junctions.push_back({"O", {{net.index("J"), true}, {net.index("E"), true}, {net.index("O"), false}}, 0.0});
}

inline void build_reservoirs(Network& net, double n_start, double s_start) {
    net.reservoirs.push_back({"N", net.index("N"), n_start, 510.0, 1.80});
    net.reservoirs.push_back({"S", net.index("S"), s_start, 480.0, 1.74});
}

// Initial depths from data/station.json including the two dry patches.
inline void set_station_initial_depths(Network& net) {
    for (const auto& sc : station_channels()) {
        Channel& c = net.channels[net.index(sc.id)];
        const double base = (sc.id == "J") ? 0.008 : 0.05;
        for (int i = 0; i < c.cells; ++i) c.h[i] = base;
    }
    auto dry = [&](const std::string& id, double from, double to) {
        Channel& c = net.channels[net.index(id)];
        for (int i = 0; i < c.cells; ++i) {
            const double xc = (i + 0.5) * c.dx;
            if (xc >= from && xc <= to) c.h[i] = 0.0;
        }
    };
    dry("J", 40.0, 54.0);
    dry("O", 32.0, 44.0);
}

// Rain lateral inflow, m^3/s per metre along each channel.
inline void set_rain(Network& net, const std::vector<std::pair<double, double>>& points) {
    net.rain.t.clear();
    net.rain.v.clear();
    for (const auto& p : points) net.rain.add(p.first, p.second);
}

inline void set_tailwater(Network& net, const std::vector<std::pair<double, double>>& points) {
    Boundary& b = net.right[net.index("O")];
    b.kind = BoundaryKind::stage;
    b.stage.t.clear();
    b.stage.v.clear();
    for (const auto& p : points) b.stage.add(p.first, p.second);
}

// Accepted schedule from shift.json: N holds 0 until 90 s, then 0.18, ramps to
// 0.20 over 275..291, and S ramps to 0.22 over 240..253.
inline GateProfile accepted_north(double cut_at = -1.0) {
    GateProfile g;
    g.segments.push_back({0.0, 0.0, 0.0});
    g.segments.push_back({90.0, 0.0, 0.18});
    g.segments.push_back({275.0, 16.0, 0.20});
    if (cut_at >= 0.0) {
        g.segments.push_back({cut_at, 15.0, 0.0});
    }
    return g;
}
inline GateProfile accepted_south(double cut_at = -1.0) {
    GateProfile g;
    g.segments.push_back({240.0, 13.0, 0.22});
    if (cut_at >= 0.0) {
        g.segments.push_back({cut_at, 15.0, 0.0});
    }
    return g;
}

}  // namespace ridge
