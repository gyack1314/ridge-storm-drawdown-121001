// One-dimensional shallow-water solver for the ridge-storm drawdown case.
//
// Conservative variables are A = b*h and Q = q (the total discharge).  The
// flux is evaluated with HLL and the bed is handled by hydrostatic
// reconstruction, so a lake at rest over an uneven bed remains exactly at
// rest.  Second order is obtained by MUSCL reconstruction of the free surface
// eta = z + h and of the discharge with a min-mod limiter, advanced with
// SSP-RK2.  Wet/dry fronts are handled by clipping reconstructed depths at the
// higher of the two face beds.
#pragma once

#include <algorithm>
#include <cmath>
#include <cstddef>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace ridge {

constexpr double kGravity = 9.81;
constexpr double kDry = 1e-8;  // depth below which a cell carries no momentum

inline double minmod(double a, double b) {
    if (a * b <= 0.0) return 0.0;
    return (std::abs(a) < std::abs(b)) ? a : b;
}

struct Face {
    double mass = 0.0;  // m^3/s
    double mom = 0.0;   // m^3/s^2
    double corr_left = 0.0;
    double corr_right = 0.0;
};

// HLL flux for states given as depths and total discharges.
inline void hll_flux(double hL, double qL, double hR, double qR, double b, double& mass, double& mom) {
    mass = 0.0;
    mom = 0.0;
    if (hL <= kDry && hR <= kDry) return;
    const bool dl = hL > kDry;
    const bool dr = hR > kDry;
    const double AL = b * hL;
    const double AR = b * hR;
    const double uL = dl ? qL / AL : 0.0;
    const double uR = dr ? qR / AR : 0.0;
    const double cL = dl ? std::sqrt(kGravity * hL) : 0.0;
    const double cR = dr ? std::sqrt(kGravity * hR) : 0.0;
    const double sL = std::min(uL - cL, uR - cR);
    const double sR = std::max(uL + cL, uR + cR);
    const double fLm = dl ? qL : 0.0;
    const double fRm = dr ? qR : 0.0;
    const double fLq = dl ? qL * uL + 0.5 * kGravity * b * hL * hL : 0.0;
    const double fRq = dr ? qR * uR + 0.5 * kGravity * b * hR * hR : 0.0;
    if (sL >= 0.0) {
        mass = fLm;
        mom = fLq;
        return;
    }
    if (sR <= 0.0) {
        mass = fRm;
        mom = fRq;
        return;
    }
    const double inv = 1.0 / (sR - sL);
    mass = (sR * fLm - sL * fRm + sL * sR * (AR - AL)) * inv;
    mom = (sR * fLq - sL * fRq + sL * sR * (qR - qL)) * inv;
}

// Interface between two reconstructed states (h*, q) sitting on beds zL, zR.
inline Face interface_flux(double hL, double qL, double zL,
                           double hR, double qR, double zR, double b) {
    Face f;
    const double zf = std::max(zL, zR);
    const double hLs = std::max(0.0, zL + hL - zf);
    const double hRs = std::max(0.0, zR + hR - zf);
    const double qLs = (hL > kDry) ? qL : 0.0;
    const double qRs = (hR > kDry) ? qR : 0.0;
    hll_flux(hLs, qLs, hRs, qRs, b, f.mass, f.mom);
    f.corr_left = 0.5 * kGravity * b * (hL * hL - hLs * hLs);
    f.corr_right = 0.5 * kGravity * b * (hR * hR - hRs * hRs);
    return f;
}

// Semi-implicit Manning friction on a cell's total discharge.
inline double friction_step(double h, double q, double b, double n, double dt) {
    if (h <= kDry || q == 0.0) return 0.0;
    const double A = b * h;
    const double P = b + 2.0 * h;
    const double r = A / P;
    const double denom = 1.0 + dt * kGravity * n * n * std::abs(q) / (A * std::pow(r, 4.0 / 3.0));
    return q / denom;
}

// Piecewise-linear time series, left-continuous at the first knot.
struct Series {
    std::vector<double> t;
    std::vector<double> v;
    double at(double time) const {
        if (t.empty()) return 0.0;
        if (time <= t.front()) return v.front();
        for (std::size_t i = 0; i + 1 < t.size(); ++i) {
            if (time <= t[i + 1]) {
                const double f = (time - t[i]) / (t[i + 1] - t[i]);
                return v[i] + f * (v[i + 1] - v[i]);
            }
        }
        return v.back();
    }
    void add(double time, double value) {
        t.push_back(time);
        v.push_back(value);
    }
    void sort() {
        std::vector<std::size_t> idx(t.size());
        for (std::size_t i = 0; i < idx.size(); ++i) idx[i] = i;
        std::sort(idx.begin(), idx.end(), [&](std::size_t a, std::size_t b) { return t[a] < t[b]; });
        std::vector<double> nt, nv;
        for (auto i : idx) { nt.push_back(t[i]); nv.push_back(v[i]); }
        t.swap(nt); v.swap(nv);
        // drop duplicate knots, keeping the last
        std::vector<double> ut, uv;
        for (std::size_t i = 0; i < t.size(); ++i) {
            if (!ut.empty() && t[i] == ut.back()) { uv.back() = v[i]; continue; }
            ut.push_back(t[i]); uv.push_back(v[i]);
        }
        t.swap(ut); v.swap(uv);
    }
};

struct Channel {
    std::string id;
    double length = 0.0;
    double width = 0.0;
    double bed_start = 0.0;
    double bed_end = 0.0;
    double manning = 0.027;
    int cells = 0;
    double dx = 0.0;

    std::vector<double> bed;
    std::vector<double> h;
    std::vector<double> q;

    void build() {
        if (cells <= 0) throw std::runtime_error("channel " + id + " has no cells");
        dx = length / cells;
        bed.resize(cells);
        h.assign(cells, 0.0);
        q.assign(cells, 0.0);
        for (int i = 0; i < cells; ++i)
            bed[i] = bed_start + (bed_end - bed_start) * ((i + 0.5) * dx) / length;
    }
    double stored_volume() const {
        double v = 0.0;
        for (int i = 0; i < cells; ++i) v += width * h[i] * dx;
        return v;
    }
    // Cell-centre interpolation.  Outside the first/last cell the nearest
    // cell value is held, which is what a point gauge would record.
    double sample(const std::vector<double>& f, double x) const {
        if (cells == 0) return 0.0;
        const double s = x / dx - 0.5;
        if (s <= 0.0) return f.front();
        if (s >= cells - 1.0) return f.back();
        const int i = static_cast<int>(std::floor(s));
        const double w = s - i;
        return f[i] + w * (f[i + 1] - f[i]);
    }
    double stage_at(double x) const {
        if (cells == 0) return 0.0;
        const double s = x / dx - 0.5;
        if (s <= 0.0) return bed.front() + h.front();
        if (s >= cells - 1.0) return bed.back() + h.back();
        const int i = static_cast<int>(std::floor(s));
        const double w = s - i;
        const double a = bed[i] + h[i];
        const double b = bed[i + 1] + h[i + 1];
        return a + w * (b - a);
    }
    double depth_at(double x) const { return sample(h, x); }
    double discharge_at(double x) const { return sample(q, x); }
};

}  // namespace ridge
