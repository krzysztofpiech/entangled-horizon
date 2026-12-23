// Empirical Compute-Time Evaluation of Search/Split Heuristics (ZERO Change to Math or Acceptance!)
// Compares 4 purely heuristic variants on 3 representative hard sub-domains:
//   Domain A: root=1946, path=112, depth=6 (exact box that overflowed in R2!)
//   Domain B: dyadic core of root=1942 directly enclosing the Q_h global minimum (p*, theta*)
//   Domain C: active high-p sub-box of root=1948 (Stage-2 grinding valley flank in 1939..2047!)
//
// Variants (ALL share 100% identical R2.1 mathematical formulas, outward arithmetic, FP guards,
//           pre-overflow guards, and acceptance threshold 0x1.ccf6be37de93bp-3):
//   H0_Minimal_R2.1 : R2.1 baseline (s3_margin=0.002, wid_p<=0.004,  wid_th<=0.08,  s2_ratio=15, s3_ratio=20)
//   H1_SplitRatio   : Pure split-ratio tweak only (s2_ratio=25, s3_ratio=25; identical gates to H0)
//   H2_TightS3Gate  : Tighter S3 width gate only (wid_p<=0.0005, wid_th<=0.01; avoids wasted Jet2 calls)
//   H3_Combined     : Earlier S3 + tight width + curvature split (s3_margin=0.006, wid_p<=0.0005, wid_th<=0.015, s2_ratio=25)

#define main r2_1_orig_main
#include "../certify_qh_slab_r2_1.cpp"
#undef main

#ifdef _OPENMP
#include <omp.h>
#endif

struct HeuristicCfg {
    const char* name;
    double s3_margin_gate;
    double s3_max_wp;
    double s3_max_wt;
    double s2_ratio;
    double s3_ratio;
};

struct RunStats {
    long long n1 = 0, n2 = 0, n3 = 0, s2_ev = 0, s3_ev = 0, unres = 0, nf = 0;
    double min_lb = 1.0, wall_sec = 0.0, cpu_sec = 0.0;
};

static void run_subtree(
    const SectorBlocks& blk, const Box& seed, const HeuristicCfg& cfg,
    int max_expand_depth, std::vector<Box>* frontier_out, RunStats& rs)
{
    constexpr double target = 0x1.ccf6be37de93bp-3;
    std::vector<Box> st{seed};
    while (!st.empty()) {
        Box b = st.back(); st.pop_back();
        if (frontier_out && b.depth >= max_expand_depth) {
            frontier_out->push_back(b);
            continue;
        }
        try {
            double lb1 = screen_fvdg(blk, b.P, b.Th);
            if (std::isfinite(lb1) && lb1 > target) {
                ++rs.n1; rs.min_lb = std::min(rs.min_lb, lb1); continue;
            }
            if (point_fvdg_heuristic(blk, b.P.mid(), b.Th.mid()) > target + 0.002 && b.depth < 20) {
                if (b.P.wid() * 12.0 >= b.Th.wid()) {
                    double m = b.P.mid();
                    st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path * 2});
                    st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path * 2 + 1});
                } else {
                    double m = b.Th.mid();
                    st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path * 2});
                    st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path * 2 + 1});
                }
                continue;
            }
            ++rs.s2_ev;
            double lb2 = 0.0, cph2 = 0.0; int N2 = 0;
            bool ok2 = certify_fock_order0(blk, b.P, b.Th, target, lb2, cph2, N2);
            if (ok2 && std::isfinite(lb2) && lb2 > target) {
                ++rs.n2; rs.min_lb = std::min(rs.min_lb, lb2); continue;
            }
            bool try_ord2 = (ok2 && (cph2 - target < cfg.s3_margin_gate) &&
                             b.P.wid() <= cfg.s3_max_wp && b.Th.wid() <= cfg.s3_max_wt);
            if (try_ord2) {
                ++rs.s3_ev;
                FockResult r3 = certify_fock_order2(blk, b.P, b.Th);
                if (r3.ok && std::isfinite(r3.ph_lb) && r3.ph_lb > target) {
                    ++rs.n3; rs.min_lb = std::min(rs.min_lb, r3.ph_lb); continue;
                }
                if (b.depth >= 26 || (b.P.wid() < 1e-8 && b.Th.wid() < 1e-7)) { ++rs.unres; continue; }
                bool split_p = (r3.ok && (r3.rem_p_contrib > 0.0 || r3.rem_t_contrib > 0.0))
                               ? (r3.rem_p_contrib >= r3.rem_t_contrib)
                               : (b.P.wid() * cfg.s3_ratio >= b.Th.wid());
                if (split_p) {
                    double m = b.P.mid();
                    st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path * 2});
                    st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path * 2 + 1});
                } else {
                    double m = b.Th.mid();
                    st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path * 2});
                    st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path * 2 + 1});
                }
                continue;
            }
            if (b.depth >= 26) { ++rs.unres; continue; }
            if (b.P.wid() * cfg.s2_ratio >= b.Th.wid()) {
                double m = b.P.mid();
                st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path * 2});
                st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path * 2 + 1});
            } else {
                double m = b.Th.mid();
                st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path * 2});
                st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path * 2 + 1});
            }
        } catch (const NumericFailure&) { ++rs.nf; ++rs.unres; }
    }
}

static RunStats run_domain(const SectorBlocks& blk, const Box& root_box, const HeuristicCfg& cfg) {
    RunStats total;
    auto t0 = std::chrono::steady_clock::now();
    std::vector<Box> frontier;
    run_subtree(blk, root_box, cfg, root_box.depth + 4, &frontier, total);
    double seq_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    total.cpu_sec = seq_sec;

    long long n1 = total.n1, n2 = total.n2, n3 = total.n3, s2 = total.s2_ev, s3 = total.s3_ev, un = total.unres, nf = total.nf;
    double min_lb = total.min_lb, cpu_sum = total.cpu_sec;

    #pragma omp parallel for schedule(dynamic, 1) reduction(+:n1,n2,n3,s2,s3,un,nf,cpu_sum) reduction(min:min_lb)
    for (size_t i = 0; i < frontier.size(); ++i) {
        check_fp_environment();
        auto ts = std::chrono::steady_clock::now();
        RunStats loc;
        run_subtree(blk, frontier[i], cfg, 999, nullptr, loc);
        double dt = std::chrono::duration<double>(std::chrono::steady_clock::now() - ts).count();
        n1 += loc.n1; n2 += loc.n2; n3 += loc.n3;
        s2 += loc.s2_ev; s3 += loc.s3_ev;
        un += loc.unres; nf += loc.nf;
        min_lb = std::min(min_lb, loc.min_lb);
        cpu_sum += dt;
    }
    total.n1 = n1; total.n2 = n2; total.n3 = n3;
    total.s2_ev = s2; total.s3_ev = s3;
    total.unres = un; total.nf = nf;
    total.min_lb = min_lb;
    total.cpu_sec = cpu_sum;
    total.wall_sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
    return total;
}

int main(int argc, char** argv) {
    check_fp_environment();
    SectorBlocks blk;
    assert(argc >= 2 && load_sector_blocks(argv[1], blk));
    const double TWO_PI_UB = up(2.0 * PI_HI);

    HeuristicCfg cfgs[] = {
        {"H0_Minimal_R2.1", 0.002, 0.004,  0.08,  15.0, 20.0},
        {"H1_SplitRatio",   0.002, 0.004,  0.08,  25.0, 25.0},
        {"H2_TightS3Gate",  0.002, 0.0005, 0.01,  15.0, 20.0},
        {"H3_Combined",     0.006, 0.0005, 0.015, 25.0, 20.0},
    };

    // Domain A: exact failing box root=1946 path=112 depth=6
    Box domA{Iv(0x1.ecp-1, 0x1.edp-1), Iv(0x1.46b9c347764a5p+1, 0x1.49de02b1fedp+1), 6, 112};
    // Domain B: dyadic sub-box inside root=1942 covering global minimum (p*, theta*)
    Box domB{Iv(983.0 / 1024.0, 984.0 / 1024.0), Iv(TWO_PI_UB * 181.0 / 512.0, TWO_PI_UB * 182.0 / 512.0), 10, 1};
    // Domain C: active Stage-2 grinding flank sub-box inside root=1948 (i=30, j=28, p in [0.953125,0.96875], theta lower half)
    Box domC{Iv(61.0 / 64.0, 62.0 / 64.0), Iv(TWO_PI_UB * 56.0 / 128.0, TWO_PI_UB * 57.0 / 128.0), 2, 1};

    struct Dom { const char* name; Box b; };
    Dom doms[] = {
        {"DomA_root1946_path112", domA},
        {"DomB_root1942_minCore", domB},
        {"DomC_root1948_flank",   domC},
    };

    int nthreads = 1;
#ifdef _OPENMP
    nthreads = omp_get_max_threads();
#endif
    std::cout << "=== EMPIRICAL HEURISTIC BENCHMARK (OpenMP threads=" << nthreads
              << ", identical R2.1 math & target) ===" << std::endl;
    for (const auto& d : doms) {
        std::cout << "\nDomain: " << d.name << std::endl;
        double cpu_h0 = 0.0;
        for (const auto& c : cfgs) {
            RunStats r = run_domain(blk, d.b, c);
            if (cpu_h0 == 0.0) cpu_h0 = r.cpu_sec;
            std::cout << "  " << std::left << std::setw(16) << c.name
                      << " wall=" << std::fixed << std::setprecision(2) << std::setw(6) << r.wall_sec << "s"
                      << " cpu=" << std::setw(6) << r.cpu_sec << "s"
                      << " (cpu_speedup=" << std::setprecision(2) << (cpu_h0 / std::max(r.cpu_sec, 1e-6)) << "x)"
                      << " leaves=(" << r.n1 << "," << r.n2 << "," << r.n3 << ")"
                      << " evals=(S2:" << r.s2_ev << ",S3:" << r.s3_ev << ")"
                      << " unres=" << r.unres << " nf=" << r.nf
                      << " min_lb=" << std::setprecision(12) << r.min_lb << std::endl;
            assert(r.unres == 0 && r.nf == 0 && r.min_lb > 0x1.ccf6be37de93bp-3);
        }
    }
    return 0;
}
