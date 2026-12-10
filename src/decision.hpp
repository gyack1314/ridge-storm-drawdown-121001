// Decision layer: turn the 64 simulated combinations into an operational
// recommendation.  The rules follow the shift brief:
//   * an existing access booking is protected first and must not be closed
//     without the road authority's explicit revision;
//   * among the combinations that keep the booking, deficits are compared by
//     the smaller priority number, with equal priorities sharing weight.
#pragma once

#include <algorithm>
#include <cmath>
#include <limits>
#include <string>
#include <vector>

#include "dispatch.hpp"

namespace ridge {

struct Target {
    std::string reservoir;   // "N" or "S"
    double required_m3 = 0.0;
    double by_s = 0.0;
    int priority = 1;
    double deficit = 0.0;
};

struct Decision {
    std::string north_id;
    std::string south_id;
    bool keeps_booking = false;
    bool compliant = false;       // booking kept and every target met
    double booking_max_stage = 0.0;
    std::vector<Target> targets;
    std::vector<double> priority_deficit;  // indexed by priority (1..)
    double weighted_deficit = 0.0;
    std::string reason;
};

// Candidate ordering key.  An existing access booking is protected first, so a
// combination that keeps it always ranks ahead.  Within a group the per-
// priority deficits are compared in increasing priority number; equal
// priorities share weight.  Only the first differing priority level decides.
inline bool better(const Decision& a, const Decision& b) {
    if (a.keeps_booking != b.keeps_booking) return a.keeps_booking;
    const std::size_t levels = std::max(a.priority_deficit.size(), b.priority_deficit.size());
    for (std::size_t p = 0; p < levels; ++p) {
        const double da = p < a.priority_deficit.size() ? a.priority_deficit[p] : 0.0;
        const double db = p < b.priority_deficit.size() ? b.priority_deficit[p] : 0.0;
        if (std::abs(da - db) > 1e-6) return da < db;
    }
    return a.weighted_deficit < b.weighted_deficit - 1e-9;
}

inline std::vector<Decision> rank(const std::vector<ComboResult>& results) {
    std::vector<Decision> out;
    out.reserve(results.size());
    for (const auto& r : results) {
        Decision d;
        d.north_id = r.north_id;
        d.south_id = r.south_id;
        d.keeps_booking = r.booking_clear;
        d.booking_max_stage = r.booking_max_stage;
        Target s1{"S", 180.0, 555.0, 1, r.s_deficit_555};
        Target n1{"N", 115.0, 600.0, 2, r.n_deficit_600};
        Target s2{"S", 150.0, 585.0, 2, r.s_deficit_585};
        d.targets = {s1, n1, s2};
        // Weighted deficit: perfect compliance means every target is met.
        d.compliant = s1.deficit < 1e-6 && n1.deficit < 1e-6 && s2.deficit < 1e-6;
        // Sum the deficits of each priority level; equal priorities share the
        // same weight.
        d.priority_deficit.assign(3, 0.0);
        for (const auto& t : d.targets)
            d.priority_deficit[t.priority] += t.deficit;
        d.weighted_deficit = d.priority_deficit[1] * 2.0 + d.priority_deficit[2];
        if (!d.keeps_booking)
            d.reason = "路口在预约窗口超出限高，需道路负责人调整预约";
        else if (!d.compliant)
            d.reason = "预约已保护，但库容目标仍有欠量";
        else
            d.reason = "预约与库容目标均可兑现";
        out.push_back(d);
    }
    std::stable_sort(out.begin(), out.end(), better);
    return out;
}

}  // namespace ridge
