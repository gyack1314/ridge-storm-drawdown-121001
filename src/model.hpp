// Channel-network model for the ridge drawdown case.
//
// Six channels meet at three shared-level junctions (no node storage).  The
// two upstream reservoirs feed channels N and S through submerged rectangular
// orifices; rain enters uniformly along each channel; the downstream end of O
// is a prescribed tailwater stage.  Time integration is SSP-RK2 with a CFL
// time step and an explicit stage solve for every junction.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <functional>
#include <limits>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

#include "shallow.hpp"

namespace ridge {

struct JunctionMember {
    int channel = 0;
    bool at_end = true;
};

struct Junction {
    std::string id;
    std::vector<JunctionMember> members;
    double stage = 0.0;
};

struct Reservoir {
    std::string id;
    int channel = 0;
    double volume = 0.0;
    double area = 0.0;
    double bed = 0.0;
    double gate_width = 0.9;
    double coefficient = 0.62;
    double stage() const { return bed + volume / area; }
};

enum class BoundaryKind { wall, stage, discharge };

struct Boundary {
    BoundaryKind kind = BoundaryKind::wall;
    Series stage;
    Series flow;
};

struct Network {
    std::vector<Channel> channels;
    std::vector<Junction> junctions;
    std::vector<Reservoir> reservoirs;
    std::vector<Boundary> left;   // size channels()
    std::vector<Boundary> right;  // size channels()
    std::vector<std::function<double(double)>> gate_opening;  // per reservoir
    Series rain;  // m^3/s per metre per channel
    double rain_multiplier_SJ = 1.0;  // regional multiplier on channels S and J

    double time = 0.0;
    double cfl = 0.6;
    double max_dt = 0.2;

    // Book-keeping of the cumulative budget.
    double rain_in = 0.0;       // m^3 added by rain
    double gate_out = 0.0;      // m^3 released from pools through gates
    double tail_out = 0.0;      // m^3 leaving at a stage boundary
    double initial_volume = 0.0;

    void prepare() {
        for (auto& c : channels) c.build();
        left.resize(channels.size());
        right.resize(channels.size());
    }
    int index(const std::string& id) const {
        for (std::size_t i = 0; i < channels.size(); ++i)
            if (channels[i].id == id) return static_cast<int>(i);
        throw std::runtime_error("unknown channel " + id);
    }
    double channel_volume() const {
        double v = 0.0;
        for (const auto& c : channels) v += c.stored_volume();
        return v;
    }
    double pool_volume() const {
        double v = 0.0;
        for (const auto& r : reservoirs) v += r.volume;
        return v;
    }
    double stored() const { return channel_volume() + pool_volume(); }
    void mark_initial() { initial_volume = stored(); }
    // Stored(t) - Stored(0) = rain in - tail out.  Water released through a
    // gate is an internal transfer between a pool and its channel, so gate_out
    // must NOT appear in the balance (the pool is already part of stored()).
    double budget_residual() const {
        return stored() - initial_volume - rain_in + tail_out;
    }

    const Junction* junction_at(int channel, bool at_end) const {
        for (const auto& j : junctions)
            for (const auto& m : j.members)
                if (m.channel == channel && m.at_end == at_end) return &j;
        return nullptr;
    }

    // Free-surface level that makes the node's net inflow vanish.  The node is
    // small compared with the channel cells, so a warm start from the previous
    // solve plus a few secant steps converges quickly; the bracket guarantees
    // termination even when the warm start is poor.
    double solve_junction(Junction& j) {
        auto inflow = [&](double z) {
            double sum = 0.0;
            for (const auto& m : j.members) {
                const Channel& c = channels[m.channel];
                const int i = m.at_end ? c.cells - 1 : 0;
                const double zb = m.at_end ? c.bed_end : c.bed_start;
                const double hg = std::max(0.0, z - zb);
                const Face f = m.at_end
                    ? interface_flux(c.h[i], c.q[i], c.bed[i], hg, c.q[i], zb, c.width)
                    : interface_flux(hg, c.q[i], zb, c.h[i], c.q[i], c.bed[i], c.width);
                sum += m.at_end ? f.mass : -f.mass;
            }
            return sum;
        };
        double lo = std::numeric_limits<double>::infinity();
        double hi = -std::numeric_limits<double>::infinity();
        for (const auto& m : j.members) {
            const Channel& c = channels[m.channel];
            const int i = m.at_end ? c.cells - 1 : 0;
            const double eta = c.bed[i] + c.h[i];
            lo = std::min(lo, eta);
            hi = std::max(hi, eta);
        }
        const double span = std::max(1.0, hi - lo + 1.0);
        lo -= span;
        hi += span;
        double z = j.stage;
        if (!(z > lo && z < hi)) z = 0.5 * (lo + hi);
        double fz = inflow(z);
        double prev_z = z;
        double prev_f = fz;
        for (int it = 0; it < 30; ++it) {
            if (fz > 0.0) lo = z; else hi = z;
            if (std::abs(fz) < 1e-12) break;
            double next;
            if (it > 0 && std::abs(fz - prev_f) > 1e-15) {
                next = z - fz * (z - prev_z) / (fz - prev_f);
            } else {
                next = 0.5 * (lo + hi);
            }
            if (!(next > lo && next < hi)) next = 0.5 * (lo + hi);
            if (std::abs(next - z) < 1e-12) { z = next; break; }
            prev_z = z;
            prev_f = fz;
            z = next;
            fz = inflow(z);
        }
        j.stage = z;
        return z;
    }

    struct Rates {
        std::vector<std::vector<double>> dh, dq;
        std::vector<double> dV;
        std::vector<double> node_stage;
        std::vector<double> gate_flow;
        double rain_rate = 0.0;
        double gate_total = 0.0;
        double tail_total = 0.0;
    };

    Rates rates(double t) {
        Rates r;
        const std::size_t nc = channels.size();
        r.dh.resize(nc);
        r.dq.resize(nc);
        r.node_stage.resize(junctions.size());
        r.gate_flow.assign(reservoirs.size(), 0.0);
        r.dV.assign(reservoirs.size(), 0.0);
        if (left.size() < nc) left.resize(nc);
        if (right.size() < nc) right.resize(nc);
        if (gate_opening.size() < reservoirs.size()) gate_opening.resize(reservoirs.size());

        for (std::size_t k = 0; k < junctions.size(); ++k) {
            r.node_stage[k] = solve_junction(junctions[k]);
            junctions[k].stage = r.node_stage[k];
        }

        const double rain_rate = rain.at(t);
        // Rain is specified per metre of channel length; the added volume rate
        // is rain_rate * length (the width cancels against the depth rate).
        double rain_volume_rate = 0.0;
        for (std::size_t c = 0; c < nc; ++c) {
            const double eff = (channels[c].id == "S" || channels[c].id == "J")
                                   ? rain_multiplier_SJ
                                   : 1.0;
            rain_volume_rate += rain_rate * eff * channels[c].length;
        }
        r.rain_rate = rain_volume_rate;

        for (std::size_t c = 0; c < nc; ++c) {
            Channel& ch = channels[c];
            const int n = ch.cells;
            double channel_rain = rain_rate;
            if (ch.id == "S" || ch.id == "J") channel_rain *= rain_multiplier_SJ;
            r.dh[c].assign(n, 0.0);
            r.dq[c].assign(n, 0.0);
            std::vector<Face> faces(static_cast<std::size_t>(n) + 1);

            // MUSCL slopes on eta and q.
            std::vector<double> se(n, 0.0), sq(n, 0.0);
            for (int i = 1; i + 1 < n; ++i) {
                const double e0 = ch.bed[i - 1] + ch.h[i - 1];
                const double e1 = ch.bed[i] + ch.h[i];
                const double e2 = ch.bed[i + 1] + ch.h[i + 1];
                se[i] = minmod(e1 - e0, e2 - e1);
                sq[i] = minmod(ch.q[i] - ch.q[i - 1], ch.q[i + 1] - ch.q[i]);
            }
            for (int i = 0; i + 1 < n; ++i) {
                const double etaL = ch.bed[i] + ch.h[i];
                const double etaR = ch.bed[i + 1] + ch.h[i + 1];
                const double hL = std::max(0.0, etaL + 0.5 * se[i] - ch.bed[i]);
                const double hR = std::max(0.0, etaR - 0.5 * se[i + 1] - ch.bed[i + 1]);
                const double qL = ch.q[i] + 0.5 * sq[i];
                const double qR = ch.q[i + 1] - 0.5 * sq[i + 1];
                faces[i + 1] = interface_flux(hL, qL, ch.bed[i], hR, qR, ch.bed[i + 1], ch.width);
            }

            // Boundaries (junctions take priority).
            auto set_side = [&](bool at_end, Face& out) {
                const Boundary& bc = at_end ? right[c] : left[c];
                const int i = at_end ? n - 1 : 0;
                const double zb = at_end ? ch.bed_end : ch.bed_start;
                if (const Junction* jn = junction_at(static_cast<int>(c), at_end)) {
                    const std::size_t k = static_cast<std::size_t>(jn - junctions.data());
                    const double hg = std::max(0.0, r.node_stage[k] - zb);
                    out = at_end
                        ? interface_flux(ch.h[i], ch.q[i], ch.bed[i], hg, ch.q[i], zb, ch.width)
                        : interface_flux(hg, ch.q[i], zb, ch.h[i], ch.q[i], ch.bed[i], ch.width);
                } else if (bc.kind == BoundaryKind::wall) {
                    out = Face{};
                    out.mom = 0.5 * kGravity * ch.width * ch.h[i] * ch.h[i];
                } else if (bc.kind == BoundaryKind::stage) {
                    const double hg = std::max(0.0, bc.stage.at(t) - zb);
                    out = at_end
                        ? interface_flux(ch.h[i], ch.q[i], ch.bed[i], hg, ch.q[i], zb, ch.width)
                        : interface_flux(hg, ch.q[i], zb, ch.h[i], ch.q[i], ch.bed[i], ch.width);
                } else {
                    const double hg = std::max(0.0, bc.stage.at(t) - zb);
                    const double qb = bc.flow.at(t);
                    out = at_end
                        ? interface_flux(ch.h[i], ch.q[i], ch.bed[i], hg, qb, zb, ch.width)
                        : interface_flux(hg, qb, zb, ch.h[i], ch.q[i], ch.bed[i], ch.width);
                }
            };
            set_side(false, faces[0]);
            set_side(true, faces[static_cast<std::size_t>(n)]);

            for (int i = 0; i < n; ++i) {
                const double d = ch.dx;
                const double area = ch.width * d;
                // Face fluxes are volumetric (m^3/s); dividing by the cell plan
                // area converts them to a depth rate.
                r.dh[c][i] = -(faces[i + 1].mass - faces[i].mass) / area;
                r.dq[c][i] = -(faces[i + 1].mom - faces[i].mom) / d;
                r.dq[c][i] += faces[i].corr_right / d;
                r.dq[c][i] -= faces[i + 1].corr_left / d;
                r.dh[c][i] += channel_rain / ch.width;
            }

            const Junction* jn_end = junction_at(static_cast<int>(c), true);
            const Junction* jn_start = junction_at(static_cast<int>(c), false);
            if (!jn_end && right[c].kind != BoundaryKind::wall) r.tail_total += faces[n].mass;
            if (!jn_start && left[c].kind != BoundaryKind::wall) r.tail_total -= faces[0].mass;
        }

        for (std::size_t k = 0; k < reservoirs.size(); ++k) {
            Reservoir& res = reservoirs[k];
            Channel& ch = channels[res.channel];
            const double opening = gate_opening[k] ? gate_opening[k](t) : 0.0;
            double q = 0.0;
            if (opening > 0.0 && ch.h[0] > kDry) {
                const double head = res.stage() - (ch.bed[0] + ch.h[0]);
                q = res.coefficient * res.gate_width * opening *
                    std::sqrt(2.0 * kGravity * std::abs(head));
                if (head < 0.0) q = -q;
            }
            r.gate_flow[k] = q;
            r.dV[k] = -q;
            r.gate_total += q;
            r.dh[res.channel][0] += q / (ch.width * ch.dx);
        }
        return r;
    }

    void apply_friction(double dt) {
        for (auto& c : channels)
            for (int i = 0; i < c.cells; ++i)
                c.q[i] = friction_step(c.h[i], c.q[i], c.width, c.manning, dt);
    }
    void clip_state() {
        for (auto& c : channels)
            for (int i = 0; i < c.cells; ++i) {
                if (!std::isfinite(c.h[i]) || !std::isfinite(c.q[i]))
                    throw std::runtime_error("non-finite state in " + c.id);
                if (c.h[i] <= kDry) { c.h[i] = 0.0; c.q[i] = 0.0; }
            }
    }

    void advance(double dt) {
        const std::size_t nc = channels.size();
        std::vector<std::vector<double>> h0(nc), q0(nc);
        for (std::size_t c = 0; c < nc; ++c) { h0[c] = channels[c].h; q0[c] = channels[c].q; }
        std::vector<double> V0(reservoirs.size());
        for (std::size_t k = 0; k < reservoirs.size(); ++k) V0[k] = reservoirs[k].volume;

        // SSP-RK2 (Heun).  The volume budget is accumulated from the same
        // stage fluxes that update the state, so it closes exactly.
        const Rates k1 = rates(time);
        for (std::size_t c = 0; c < nc; ++c)
            for (int i = 0; i < channels[c].cells; ++i) {
                channels[c].h[i] = std::max(0.0, h0[c][i] + dt * k1.dh[c][i]);
                channels[c].q[i] = q0[c][i] + dt * k1.dq[c][i];
            }
        for (std::size_t k = 0; k < reservoirs.size(); ++k)
            reservoirs[k].volume = std::max(0.0, V0[k] + dt * k1.dV[k]);
        apply_friction(dt);
        clip_state();

        const Rates k2 = rates(time + dt);
        for (std::size_t c = 0; c < nc; ++c)
            for (int i = 0; i < channels[c].cells; ++i) {
                channels[c].h[i] = std::max(0.0, h0[c][i] + 0.5 * dt * (k1.dh[c][i] + k2.dh[c][i]));
                channels[c].q[i] = q0[c][i] + 0.5 * dt * (k1.dq[c][i] + k2.dq[c][i]);
            }
        for (std::size_t k = 0; k < reservoirs.size(); ++k)
            reservoirs[k].volume = std::max(0.0, V0[k] + 0.5 * dt * (k1.dV[k] + k2.dV[k]));
        apply_friction(dt);
        clip_state();

        rain_in += 0.5 * dt * (k1.rain_rate + k2.rain_rate);
        gate_out += 0.5 * dt * (k1.gate_total + k2.gate_total);
        tail_out += 0.5 * dt * (k1.tail_total + k2.tail_total);
        time += dt;
    }

    double stable_dt() const {
        double dmin = std::numeric_limits<double>::infinity();
        for (const auto& c : channels)
            for (int i = 0; i < c.cells; ++i) {
                const double cs = std::sqrt(kGravity * c.h[i]);
                const double u = (c.h[i] > kDry) ? std::abs(c.q[i]) / (c.width * c.h[i]) : 0.0;
                dmin = std::min(dmin, c.dx / std::max(u + cs, 0.05));
            }
        return std::min(max_dt, cfl * dmin);
    }

    void run_until(double t_end) {
        while (time < t_end - 1e-12) {
            double dt = stable_dt();
            if (time + dt > t_end) dt = t_end - time;
            advance(dt);
        }
    }
};

}  // namespace ridge
