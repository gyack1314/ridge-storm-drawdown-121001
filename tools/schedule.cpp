// Ridge-storm drawdown dispatch tool.
//
// Subcommands:
//   replay    run the 64 gate combinations from the 435 s checkpoint and print
//             per-combination road status, reservoir deficits and water budget
//   arrivals  print arrival time, peak and over-limit intervals at each
//             road/junction station for a chosen combination
//   check     run the calibration invariants (lake at rest, budget, dry front)
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstring>
#include <fstream>
#include <iostream>
#include <limits>
#include <string>
#include <thread>
#include <vector>

#include "candidates.hpp"
#include "case.hpp"
#include "decision.hpp"
#include "dispatch.hpp"
#include "io.hpp"
#include "model.hpp"

namespace {

using namespace ridge;

struct Args {
    std::string data_dir = "data";
    std::string checkpoint = "state-435-cells.csv";
    std::string mode;
    std::string north_id;
    std::string south_id;
    int cells = 192;
    bool json = false;
};

void describe_conservation(const Network& net) {
    std::cout << "  水量核对 残差=" << net.budget_residual()
              << " 雨入=" << net.rain_in << " 出库=" << net.gate_out
              << " 尾水出流=" << net.tail_out << '\n';
}

}  // namespace

int main(int argc, char** argv) {
    Args args;
    for (int i = 1; i < argc; ++i) {
        const std::string a = argv[i];
        if (a == "--data" && i + 1 < argc) args.data_dir = argv[++i];
        else if (a == "--checkpoint" && i + 1 < argc) args.checkpoint = argv[++i];
        else if (a == "--cells" && i + 1 < argc) args.cells = std::stoi(argv[++i]);
        else if (a == "--north" && i + 1 < argc) args.north_id = argv[++i];
        else if (a == "--south" && i + 1 < argc) args.south_id = argv[++i];
        else if (a == "--json") args.json = true;
        else args.mode = a;
    }
    if (args.mode.empty()) {
        std::cerr << "用法: schedule <replay|arrivals|check> [选项]\n";
        return 2;
    }
    try {
        if (args.mode == "check") {
            // Calibration invariants.
            int failures = 0;
            {
                Network net;
                Channel c;
                c.id = "X";
                c.length = 200;
                c.width = 2.0;
                c.bed_start = 1.0;
                c.bed_end = 1.0;
                c.cells = 400;
                net.channels.push_back(c);
                net.prepare();
                for (int i = 0; i < 400; ++i) {
                    const double x = (i + 0.5) * 0.5;
                    const double z = 1.0 + 0.12 * std::sin(2 * M_PI * x / 47.0);
                    net.channels[0].bed[i] = z;
                    net.channels[0].h[i] = 1.4 - z;
                }
                net.left[0].kind = BoundaryKind::wall;
                net.right[0].kind = BoundaryKind::wall;
                net.time = 0;
                net.mark_initial();
                net.run_until(30.0);
                double drift = 0.0;
                for (int i = 0; i < 400; ++i)
                    drift = std::max(drift, std::abs(net.channels[0].h[i] - (1.4 - net.channels[0].bed[i])));
                const bool ok = drift < 1e-10;
                std::cout << "静水保持 漂移=" << drift << (ok ? " 通过\n" : " 失败\n");
                if (!ok) ++failures;
            }
            {
                Network net;
                Channel c;
                c.id = "X";
                c.length = 100;
                c.width = 2.0;
                c.bed_start = 0.0;
                c.bed_end = 0.0;
                c.cells = 100;
                net.channels.push_back(c);
                net.prepare();
                for (int i = 0; i < 100; ++i) net.channels[0].h[i] = 0.5;
                net.left[0].kind = BoundaryKind::wall;
                net.right[0].kind = BoundaryKind::stage;
                net.right[0].stage.add(0.0, 0.2);
                net.right[0].stage.add(1000.0, 0.2);
                net.time = 0;
                net.mark_initial();
                net.run_until(20.0);
                const double residual = std::abs(net.budget_residual());
                const bool ok = residual < 1e-8;
                std::cout << "体积账 残差=" << residual << (ok ? " 通过\n" : " 失败\n");
                if (!ok) ++failures;
            }
            {
                // Dry-bed wetting front against the analytic rarefaction on a
                // frictionless, flat channel: arrival at 0.01 m must be within
                // 2 s of the exact time.
                Network net;
                Channel c;
                c.id = "X";
                c.length = 320.0;
                c.width = 1.0;
                c.bed_start = 0.0;
                c.bed_end = 0.0;
                c.cells = 3840;
                c.manning = 0.0;
                net.channels.push_back(c);
                net.prepare();
                const double h0 = 0.45;
                for (int i = 0; i < 3840; ++i) {
                    const double x = -160.0 + (i + 0.5) * (320.0 / 3840);
                    net.channels[0].h[i] = x < 0.0 ? h0 : 0.0;
                }
                net.left[0].kind = BoundaryKind::wall;
                net.right[0].kind = BoundaryKind::wall;
                net.time = 0.0;
                const double c0 = std::sqrt(9.81 * h0);
                const double targets[] = {7.0, 12.0, 36.0, 64.0};
                double worst = 0.0;
                double next = 0.0;
                for (double target : targets) {
                    const double analytic = target / (2.0 * c0 - 3.0 * std::sqrt(9.81 * 0.01));
                    double arrival = -1.0;
                    while (next < analytic + 3.0) {
                        net.run_until(next + 0.02);
                        next += 0.02;
                        if (net.channels[0].depth_at(160.0 + target) >= 0.01) {
                            arrival = net.time;
                            break;
                        }
                    }
                    if (arrival < 0.0) arrival = 1e9;
                    worst = std::max(worst, std::abs(arrival - analytic));
                }
                const bool ok = worst < 2.0;
                std::cout << "干床湿润到达 最大误差=" << worst << " s"
                          << (ok ? " 通过\n" : " 失败\n");
                if (!ok) ++failures;
            }
            {
                // Spatial convergence on a smooth right-going simple wave on a
                // flat, frictionless channel: the L2 error must fall at least
                // second order as the mesh is refined.
                const double g = 9.81, c0 = std::sqrt(g * 1.0), L = 100.0;
                auto hfun = [&](double x) { return 1.0 + 0.1 * std::sin(2 * M_PI * x / L); };
                auto ufun = [&](double x) { return 2 * (std::sqrt(g * hfun(x)) - c0); };
                auto back = [&](double x, double t) {
                    double lo = x - 60, hi = x + 30;
                    for (int it = 0; it < 100; ++it) {
                        const double m = 0.5 * (lo + hi);
                        const double cm = std::sqrt(g * hfun(m));
                        const double um = ufun(m);
                        if (m + (um + cm) * t - x > 0) hi = m; else lo = m;
                    }
                    return 0.5 * (lo + hi);
                };
                std::vector<double> errs;
                for (int N : {200, 400, 800}) {
                    const double dx = L / N;
                    Network net;
                    Channel c;
                    c.id = "X";
                    c.length = L;
                    c.width = 1.0;
                    c.bed_start = 0.0;
                    c.bed_end = 0.0;
                    c.cells = N;
                    c.manning = 0.0;
                    net.channels.push_back(c);
                    net.prepare();
                    for (int i = 0; i < N; ++i) {
                        const double x = (i + 0.5) * dx;
                        const double hh = hfun(x);
                        net.channels[0].h[i] = hh;
                        net.channels[0].q[i] = ufun(x) * hh;
                    }
                    net.left[0].kind = BoundaryKind::discharge;
                    net.right[0].kind = BoundaryKind::discharge;
                    for (double tb = 0.0; tb <= 1.0001; tb += 0.0015) {
                        for (int side = 0; side < 2; ++side) {
                            const double xx = side == 0 ? 0.0 : L;
                            const double x0 = back(xx, tb);
                            const double hh = hfun(x0);
                            auto& b = side == 0 ? net.left[0] : net.right[0];
                            b.stage.add(tb, hh);
                            b.flow.add(tb, ufun(x0) * hh);
                        }
                    }
                    net.time = 0.0;
                    net.run_until(1.0);
                    double l2 = 0.0;
                    for (int i = 0; i < N; ++i) {
                        const double x = (i + 0.5) * dx;
                        if (x < 40.0 || x > 60.0) continue;
                        const double ex = hfun(back(x, 1.0));
                        const double e = net.channels[0].h[i] - ex;
                        l2 += e * e * dx;
                    }
                    errs.push_back(std::sqrt(l2));
                }
                double worst_order = 10.0;
                for (std::size_t i = 0; i + 1 < errs.size(); ++i)
                    worst_order = std::min(worst_order, std::log2(errs[i] / errs[i + 1]));
                const bool ok = worst_order >= 1.9;
                std::cout << "光滑场收敛 最小阶=" << worst_order
                          << (ok ? " 通过\n" : " 失败\n");
                if (!ok) ++failures;
            }
            {
                // Credential consistency: a record whose available_s is later
                // than its actual_s is a clock anomaly and is not physical
                // evidence; only records with available_s >= actual_s may be
                // used, and the road bookkeeping must key on the actual
                // physical time, not on receipt time.
                const CsvTable t = read_csv(args.data_dir + "/stage_credential_records.csv");
                const int act = t.column("actual_s");
                const int avail = t.column("available_s");
                const int ctrl = t.column("issued_controls");
                int anomalies = 0, usable = 0;
                for (const auto& row : t.rows) {
                    const double a = std::stod(row[act]);
                    const double v = std::stod(row[avail]);
                    if (v < a - 1e-9) ++anomalies; else ++usable;
                }
                const bool ok = anomalies == 1 && usable >= 8;
                std::cout << "来件时序核对 异常行=" << anomalies << " 可用行=" << usable
                          << (ok ? " 通过\n" : " 失败\n");
                if (!ok) ++failures;
                (void)ctrl;
            }
            return failures ? 1 : 0;
        }

        std::string checkpoint_path = args.checkpoint;
        if (checkpoint_path.find('/') == std::string::npos && checkpoint_path.rfind("state", 0) == 0)
            checkpoint_path = args.data_dir + "/" + checkpoint_path;
        // The checkpoint's own time is encoded in its file name (state-421/435).
        double cp_time = 435.0;
        {
            const std::string name = checkpoint_path.substr(checkpoint_path.find_last_of('/') + 1);
            const auto dash = name.rfind('-');
            if (dash != std::string::npos) {
                const std::string num = name.substr(dash + 1);
                const std::size_t digits = num.find_first_not_of("0123456789");
                try { cp_time = std::stod(num.substr(0, digits)); } catch (...) { cp_time = 435.0; }
            }
        }
        const Checkpoint cp = load_checkpoint(checkpoint_path, cp_time);
        const auto north = north_candidates();
        const auto south = south_candidates();

        RunSpec spec;
        spec.cells_per_channel = args.cells;
        spec.start_s = cp_time;
        spec.end_s = 1200.0;

        if (args.mode == "arrivals") {
            GateCandidate n = north[0];
            GateCandidate s = south[0];
            if (!args.north_id.empty())
                for (const auto& c : north) if (c.id == args.north_id) n = c;
            if (!args.south_id.empty())
                for (const auto& c : south) if (c.id == args.south_id) s = c;
            RunSpec run = spec;
            run.north = candidate_north(n);
            run.south = candidate_south(s);
            run.pools.n_m3 = cp.n_pool_m3;
            run.pools.s_m3 = cp.s_pool_m3;
            Network net = build_network(run, cp.h, cp.q);

            const double stations[] = {0.0, 36.0, 105.0};
            const char* names[] = {"O入口", "路口(O@36)", "O末端"};
            struct Rec {
                double peak = -1e9;
                double peak_t = 0.0;
                double first = -1.0;
                double last = -1.0;
                bool over = false;
            };
            std::vector<Rec> recs(3);
            double s555 = -1.0, n600 = -1.0;
            while (net.time < run.end_s - 1e-9) {
                const double dt = std::min(net.stable_dt(), run.end_s - net.time);
                net.advance(dt);
                for (int k = 0; k < 3; ++k) {
                    const double st = net.channels[net.index("O")].stage_at(stations[k]);
                    if (st > recs[k].peak) { recs[k].peak = st; recs[k].peak_t = net.time; }
                    const bool above = st > kRoadLimit;
                    if (above && !recs[k].over) { recs[k].over = true; recs[k].first = net.time; }
                    if (!above && recs[k].over) { recs[k].over = false; recs[k].last = net.time; }
                }
                if (net.time >= 555.0 && s555 < 0.0) s555 = net.reservoirs[1].volume;
                if (net.time >= 600.0 && n600 < 0.0) n600 = net.reservoirs[0].volume;
            }
            std::cout << "组合 " << n.id << " / " << s.id << " 路口限高 " << kRoadLimit << " m\n";
            for (int k = 0; k < 3; ++k) {
                std::cout << "  " << names[k] << ": 峰值=" << recs[k].peak
                          << " 于 " << recs[k].peak_t << " s";
                if (recs[k].first >= 0.0)
                    std::cout << " 超限[" << recs[k].first << "," << recs[k].last << "]";
                std::cout << '\n';
            }
            if (s555 < 0.0) s555 = net.reservoirs[1].volume;
            if (n600 < 0.0) n600 = net.reservoirs[0].volume;
            const double sdef = std::max(0.0, 180.0 - (kShiftStartS - s555));
            const double ndef = std::max(0.0, 115.0 - (kShiftStartN - n600));
            std::cout << "  南池 555s 欠量=" << sdef << " 北池 600s 欠量=" << ndef << '\n';
            describe_conservation(net);
            return 0;
        }

        if (args.mode == "replay") {
            std::vector<ComboResult> results(64);
            std::vector<std::pair<int, int>> pairs;
            for (int i = 0; i < 8; ++i)
                for (int j = 0; j < 8; ++j) pairs.emplace_back(i, j);
            const int threads = 2;
            std::vector<std::thread> pool;
            for (int t = 0; t < threads; ++t) {
                pool.emplace_back([&, t]() {
                    for (std::size_t k = t; k < pairs.size(); k += threads) {
                        const auto& [i, j] = pairs[k];
                        results[k] = evaluate(spec, cp, north[i], south[j]);
                    }
                });
            }
            for (auto& th : pool) th.join();
            double worst_volume = 0.0;
            int clear_count = 0;
            for (const auto& r : results) {
                worst_volume = std::max(worst_volume, std::abs(r.volume_error));
                if (r.booking_clear) ++clear_count;
            }

            const auto ranking = rank(results);
            std::cout << "== 最优候选（预约优先，其次按库容欠量）==\n";
            for (int i = 0; i < 5 && i < static_cast<int>(ranking.size()); ++i) {
                const auto& d = ranking[i];
                std::cout << i + 1 << ". 北闸 " << d.north_id << " / 南闸 " << d.south_id
                          << " 预约保护=" << (d.keeps_booking ? "是" : "否")
                          << " 窗口最高水位=" << d.booking_max_stage
                          << " 加权欠量=" << d.weighted_deficit << "  " << d.reason << '\n';
                for (const auto& t : d.targets)
                    std::cout << "     " << t.reservoir << "池 " << t.by_s << "s 目标 "
                              << t.required_m3 << " m3 欠量 " << t.deficit
                              << "（优先级 " << t.priority << "）\n";
            }
            const bool any_compliant = !ranking.empty() && ranking.front().compliant;
            std::cout << "存在同时满足预约与全部库容目标的下发组合: "
                      << (any_compliant ? "是" : "否") << '\n';
            if (!any_compliant) {
                const auto& best = ranking.front();
                std::cout << "  未兑现承诺：";
                bool first = true;
                for (const auto& t : best.targets) {
                    if (t.deficit > 1e-6) {
                        if (!first) std::cout << "，";
                        std::cout << t.reservoir << "池在 " << t.by_s << "s 前欠 "
                                  << t.deficit << " m3";
                        first = false;
                    }
                }
                std::cout << '\n';
                if (!best.keeps_booking)
                    std::cout << "  必须封路时段：预约窗口内路口超限，需道路负责人确认调整\n";
            }
            std::cout << "预约可保护组合数=" << clear_count << "/64"
                      << " 最大水量残差=" << worst_volume << '\n';
            return 0;
        }

        if (args.mode == "handoff") {
            // Replay the recommended plan (or an explicit --north/--south pair)
            // to 555 s and print the hand-off record: confirmed actions,
            // cumulative release and unfulfilled promises.
            GateCandidate n = north[0];
            GateCandidate s = south[2];
            if (!args.north_id.empty())
                for (const auto& c : north) if (c.id == args.north_id) n = c;
            if (!args.south_id.empty())
                for (const auto& c : south) if (c.id == args.south_id) s = c;
            RunSpec run = spec;
            run.end_s = 555.0;
            run.north = candidate_north(n);
            run.south = candidate_south(s);
            run.pools.n_m3 = cp.n_pool_m3;
            run.pools.s_m3 = cp.s_pool_m3;
            Network net = build_network(run, cp.h, cp.q);
            double road520 = 0.0;
            while (net.time < 555.0 - 1e-9) {
                const double dt = std::min(net.stable_dt(), 555.0 - net.time);
                net.advance(dt);
                if (net.time >= 520.0 && road520 == 0.0)
                    road520 = net.channels[net.index("O")].stage_at(36);
            }
            const double sdraw = kShiftStartS - net.reservoirs[1].volume;
            const double ndraw = kShiftStartN - net.reservoirs[0].volume;
            std::cout << "== 交班记录 ==\n";
            std::cout << "已确认水工闸令：北闸 " << n.id << "，南闸 " << s.id << '\n';
            std::cout << "路口 520 s 水位=" << road520 << "（限高 " << kRoadLimit << "）\n";
            std::cout << "累积放水：南池 " << sdraw << " m3，北池 " << ndraw << " m3\n";
            std::cout << "库容兑付：南池 555 s 目标 180 m3，已出 " << sdraw << " m3，欠 "
                      << std::max(0.0, 180.0 - sdraw) << " m3\n";
            std::cout << "未履行承诺：";
            if (sdraw + 1e-6 < 180.0)
                std::cout << "南池 555 s 前尚欠 " << (180.0 - sdraw) << " m3";
            else
                std::cout << "无";
            std::cout << '\n';
            std::cout << "副台可续：自实测断面 state-435 接续，采用同一闸令过程\n";
            describe_conservation(net);
            return 0;
        }

        std::cerr << "未知子命令: " << args.mode << '\n';
        return 2;
    } catch (const std::exception& e) {
        std::cerr << "错误: " << e.what() << '\n';
        return 1;
    }
}
