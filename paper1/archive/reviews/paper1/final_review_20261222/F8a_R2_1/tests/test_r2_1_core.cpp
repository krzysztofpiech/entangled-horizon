// Bounded verification suite for F8a R2.1:
//   1. Failing cell root=1946 path=112 depth=6, its 4 children, and full subtree certification.
//   2. Preservation of NumericFailure / MXCSR / FP guards (no blanket catch!).
//   3. Exact bit-identical parity with frozen R2 on all 75 near-threshold stress.tsv cases.
//   4. Exact bit-identical parity with frozen R2 on all 21 real paths.tsv leaves (Stages 1/2/3).

#define main r2_1_orig_main
#include "../certify_qh_slab_r2_1.cpp"
#undef main

#include <sstream>
#include <atomic>
#ifdef _OPENMP
#include <omp.h>
#endif

static void certify_box_r2_1(
    const SectorBlocks& blk, const Box& seed, double target, int max_expand_depth,
    std::vector<Box>* frontier_out,
    long long& n1, long long& n2, long long& n3, long long& unres, long long& nf,
    double& min_lb, double& area_cov)
{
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
                ++n1; min_lb = std::min(min_lb, lb1);
                area_cov += (b.P.h - b.P.l) * (b.Th.h - b.Th.l);
                continue;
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
            double lb2 = 0.0, cph2 = 0.0; int N2 = 0;
            bool ok2 = certify_fock_order0(blk, b.P, b.Th, target, lb2, cph2, N2);
            if (ok2 && std::isfinite(lb2) && lb2 > target) {
                ++n2; min_lb = std::min(min_lb, lb2);
                area_cov += (b.P.h - b.P.l) * (b.Th.h - b.Th.l);
                continue;
            }
            bool try_ord2 = (ok2 && (cph2 - target < 0.002) && b.P.wid() <= 0.004 && b.Th.wid() <= 0.08);
            if (try_ord2) {
                FockResult r3 = certify_fock_order2(blk, b.P, b.Th);
                if (r3.ok && std::isfinite(r3.ph_lb) && r3.ph_lb > target) {
                    ++n3; min_lb = std::min(min_lb, r3.ph_lb);
                    area_cov += (b.P.h - b.P.l) * (b.Th.h - b.Th.l);
                    continue;
                }
                if (b.depth >= 26 || (b.P.wid() < 1e-8 && b.Th.wid() < 1e-7)) { ++unres; continue; }
                bool split_p = (r3.ok && (r3.rem_p_contrib > 0.0 || r3.rem_t_contrib > 0.0))
                               ? (r3.rem_p_contrib >= r3.rem_t_contrib)
                               : (b.P.wid() * 20.0 >= b.Th.wid());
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
            if (b.depth >= 26) { ++unres; continue; }
            if (b.P.wid() * 15.0 >= b.Th.wid()) {
                double m = b.P.mid();
                st.push_back(Box{Iv(b.P.l, m), b.Th, b.depth + 1, b.path * 2});
                st.push_back(Box{Iv(m, b.P.h), b.Th, b.depth + 1, b.path * 2 + 1});
            } else {
                double m = b.Th.mid();
                st.push_back(Box{b.P, Iv(b.Th.l, m), b.depth + 1, b.path * 2});
                st.push_back(Box{b.P, Iv(m, b.Th.h), b.depth + 1, b.path * 2 + 1});
            }
        } catch (const NumericFailure& e) {
            ++nf; ++unres;
            #pragma omp critical
            std::cerr << "  UNEXPECTED NumericFailure in subtree: " << e.what() << "\n";
        }
    }
}

int main(int argc, char** argv) {
    check_fp_environment();
    if (argc < 4) {
        std::cerr << "Usage: " << argv[0] << " <qh_slab_inputs_r2.bits> <r2_stress.tsv> <r2_paths.tsv>\n";
        return 2;
    }
    SectorBlocks blk;
    if (!load_sector_blocks(argv[1], blk)) {
        std::cerr << "Failed to load bits\n";
        return 2;
    }
    constexpr double target = 0x1.ccf6be37de93bp-3;
    std::cout << std::setprecision(17);

    // =========================================================================
    // TEST 1: Failing cell root=1946, path=112, depth=6 + children + FULL subtree!
    // =========================================================================
    std::cout << "=== TEST 1: Failing cell root=1946 path=112 depth=6 ===" << std::endl;
    Box b112{Iv(0x1.ecp-1, 0x1.edp-1), Iv(0x1.46b9c347764a5p+1, 0x1.49de02b1fedp+1), 6, 112};
    {
        FockResult r = certify_fock_order2(blk, b112.P, b112.Th);
        std::cout << "  path=112 Stage3: ok=" << r.ok << " (expected 0, NO throw!) N=" << r.N_used << std::endl;
        assert(!r.ok);

        double mp = b112.P.mid(), mt = b112.Th.mid();
        Box kids[4] = {
            {Iv(b112.P.l, mp), b112.Th, 7, 224}, {Iv(mp, b112.P.h), b112.Th, 7, 225},
            {b112.P, Iv(b112.Th.l, mt), 7, 224}, {b112.P, Iv(mt, b112.Th.h), 7, 225}
        };
        for (int k = 0; k < 4; ++k) {
            FockResult rk = certify_fock_order2(blk, kids[k].P, kids[k].Th);
            std::cout << "  child[" << k << "] Stage3: ok=" << rk.ok << " (expected 0, pre-overflow guard)" << std::endl;
            assert(!rk.ok);
        }

        // Exact R2.1 certification of the entire path=112 subtree (expand frontier to depth=10, then OpenMP)
        auto t0 = std::chrono::steady_clock::now();
        long long n1 = 0, n2 = 0, n3 = 0, unres = 0, nf = 0;
        double min_lb = 1.0, area_cov = 0.0;
        std::vector<Box> frontier;
        certify_box_r2_1(blk, b112, target, 10, &frontier, n1, n2, n3, unres, nf, min_lb, area_cov);
        #pragma omp parallel for schedule(dynamic, 1) reduction(+:n1,n2,n3,unres,nf,area_cov) reduction(min:min_lb)
        for (size_t idx = 0; idx < frontier.size(); ++idx) {
            check_fp_environment();
            long long ln1 = 0, ln2 = 0, ln3 = 0, lun = 0, lnf = 0;
            double lmin = 1.0, larea = 0.0;
            certify_box_r2_1(blk, frontier[idx], target, 999, nullptr, ln1, ln2, ln3, lun, lnf, lmin, larea);
            n1 += ln1; n2 += ln2; n3 += ln3; unres += lun; nf += lnf;
            min_lb = std::min(min_lb, lmin);
            area_cov += larea;
        }
        double sec = std::chrono::duration<double>(std::chrono::steady_clock::now() - t0).count();
        double area_exp = (b112.P.h - b112.P.l) * (b112.Th.h - b112.Th.l);
        std::cout << "  Subtree path=112 certified (frontier=" << frontier.size() << "):"
                  << " leaves=(" << n1 << "," << n2 << "," << n3 << ")"
                  << " unres=" << unres << " nf=" << nf << " min_lb=" << min_lb
                  << " area_rel_err=" << std::scientific << std::setprecision(3) << std::abs(area_cov - area_exp) / area_exp
                  << " wall=" << std::fixed << std::setprecision(2) << sec << "s"
                  << std::setprecision(17) << std::endl;
        assert(unres == 0 && nf == 0 && min_lb > target);
        assert(std::abs(area_cov - area_exp) / area_exp < 1e-13);
    }

    // =========================================================================
    // TEST 2: NumericFailure & MXCSR / FP Guards Preserved (NO blanket suppression!)
    // =========================================================================
    std::cout << "\n=== TEST 2: NumericFailure & MXCSR Guard Preservation ===" << std::endl;
    int rejected = 0;
    auto expect_nf = [&](auto fn, const char* name) {
        try { fn(); std::cerr << "  FAIL: did not throw on " << name << std::endl; std::exit(1); }
        catch (const NumericFailure&) { ++rejected; }
    };
    expect_nf([] { (void)Iv(std::numeric_limits<double>::quiet_NaN(), 1.0); }, "NaN interval");
    expect_nf([] { (void)Iv(0.0, std::numeric_limits<double>::infinity()); }, "Inf interval");
    expect_nf([] { (void)Iv(1.0, -1.0); }, "unordered interval");
    expect_nf([] { (void)(Iv(1.0) / Iv(-1.0, 1.0)); }, "div through zero");
    expect_nf([] { (void)iv_sqrt(Iv(-1e-12, 1.0)); }, "negative sqrt");
    expect_nf([] { (void)certify_real_sym_trace_norm_ub(2, {1e155, 0.0, 0.0, -1e155}); }, "trace overflow");
    expect_nf([] { (void)certify_hermitian_trace_norm_ub(1, {{1.0, 0.1}}); }, "non-Hermitian");
#if defined(__x86_64__) || defined(__i386__)
    {
        unsigned saved = _mm_getcsr();
        for (unsigned bits : {0x2000u, 0x4000u, 0x6000u, 0x8000u, 0x0040u}) {
            _mm_setcsr((saved & ~0xe040u) | bits);
            expect_nf([] { check_fp_environment(); }, "bad MXCSR");
            _mm_setcsr(saved);
        }
        check_fp_environment();
    }
#endif
    std::cout << "  NumericFailure + MXCSR guards rejected: " << rejected << "/12 PASS" << std::endl;
    assert(rejected == 12);

    // =========================================================================
    // TEST 3: Bit-Identical Parity with Frozen R2 on All 75 stress.tsv Threshold Cases!
    // =========================================================================
    std::cout << "\n=== TEST 3: Exact Bit-Identical Parity on 75 Frozen R2 stress.tsv Cases ===" << std::endl;
    {
        std::ifstream sf(argv[2]);
        assert(bool(sf));
        std::string line;
        int n_stress = 0, n_diff = 0;
        double min_abs_margin = 1.0;
        while (std::getline(sf, line)) {
            if (line.empty() || line[0] == '#' || line.rfind("tag ", 0) == 0) continue;
            std::istringstream iss(line);
            std::string tag, scale_s, pl_s, ph_s, tl_s, th_s, lb_s, marg_s, cc_s, rem_s, tail_s;
            int method = 0, trial = 0, r2_N = 0, r2_pass = 0;
            if (!(iss >> tag >> method >> trial >> scale_s >> pl_s >> ph_s >> tl_s >> th_s
                      >> r2_N >> lb_s >> marg_s >> r2_pass >> cc_s >> rem_s >> tail_s)) continue;
            double pl = std::strtod(pl_s.c_str(), nullptr);
            double ph = std::strtod(ph_s.c_str(), nullptr);
            double tl = std::strtod(tl_s.c_str(), nullptr);
            double th = std::strtod(th_s.c_str(), nullptr);
            double r2_lb = std::strtod(lb_s.c_str(), nullptr);
            double r2_rem = std::strtod(rem_s.c_str(), nullptr);
            double r2_tail = std::strtod(tail_s.c_str(), nullptr);
            Iv P(pl, ph), Th(tl, th);
            double lb = 0.0, rem = 0.0, tail = 0.0; int ok = 0, N = 0;
            if (method == 1) {
                lb = screen_fvdg(blk, P, Th);
                ok = std::isfinite(lb) ? 1 : 0;
            } else if (method == 2) {
                double cph = 0.0;
                ok = certify_fock_order0(blk, P, Th, target, lb, cph, N) ? 1 : 0;
            } else if (method == 3) {
                FockResult r3 = certify_fock_order2(blk, P, Th);
                ok = r3.ok ? 1 : 0;
                lb = r3.ph_lb; N = r3.N_used; rem = r3.rem_total; tail = r3.tail_err;
            }
            int pass = (ok && std::isfinite(lb) && lb > target) ? 1 : 0;
            min_abs_margin = std::min(min_abs_margin, std::abs(lb - target));
            bool diff = (pass != r2_pass || N != r2_N || lb != r2_lb);
            if (method == 3 && (rem != r2_rem || tail != r2_tail)) diff = true;
            if (diff) {
                ++n_diff;
                std::cerr << "  DIFF stress " << tag << " m=" << method << " t=" << trial
                          << ": R2=(pass=" << r2_pass << ",N=" << r2_N << ",lb=" << r2_lb
                          << ") vs R2.1=(pass=" << pass << ",N=" << N << ",lb=" << lb << ")" << std::endl;
            }
            ++n_stress;
        }
        std::cout << "  Frozen R2 stress.tsv parity: checked=" << n_stress << " diffs=" << n_diff
                  << " min_|margin|=" << std::scientific << std::setprecision(3) << min_abs_margin
                  << std::setprecision(17) << " PASS" << std::endl;
        assert(n_stress == 75 && n_diff == 0);
    }

    // =========================================================================
    // TEST 4: Bit-Identical Parity with Frozen R2 on All 21 real paths.tsv Leaves!
    // =========================================================================
    std::cout << "\n=== TEST 4: Exact Bit-Identical Parity on 21 Frozen R2 paths.tsv Leaves ===" << std::endl;
    {
        std::ifstream pf(argv[3]);
        assert(bool(pf));
        std::string line;
        int n_paths = 0, n_diff = 0;
        while (std::getline(pf, line)) {
            if (line.empty() || line[0] == '#' || line.rfind("tag ", 0) == 0) continue;
            std::istringstream iss(line);
            std::string tag, lb_s, marg_s, pl_s, ph_s, tl_s, th_s;
            int root = 0, depth = 0, method = 0, r2_N = 0;
            unsigned long long path_id = 0;
            if (!(iss >> tag >> root >> path_id >> depth >> method >> r2_N >> lb_s >> marg_s
                      >> pl_s >> ph_s >> tl_s >> th_s)) continue;
            double pl = std::strtod(pl_s.c_str(), nullptr);
            double ph = std::strtod(ph_s.c_str(), nullptr);
            double tl = std::strtod(tl_s.c_str(), nullptr);
            double th = std::strtod(th_s.c_str(), nullptr);
            double r2_lb = std::strtod(lb_s.c_str(), nullptr);
            Iv P(pl, ph), Th(tl, th);
            double lb = 0.0; int ok = 0, N = 0;
            if (method == 1) {
                lb = screen_fvdg(blk, P, Th); ok = std::isfinite(lb) ? 1 : 0;
            } else if (method == 2) {
                double cph = 0.0; ok = certify_fock_order0(blk, P, Th, target, lb, cph, N) ? 1 : 0;
            } else if (method == 3) {
                FockResult r3 = certify_fock_order2(blk, P, Th);
                ok = r3.ok ? 1 : 0; lb = r3.ph_lb; N = r3.N_used;
            }
            int pass = (ok && std::isfinite(lb) && lb > target) ? 1 : 0;
            if (pass != 1 || N != r2_N || lb != r2_lb) {
                ++n_diff;
                std::cerr << "  DIFF path " << tag << " root=" << root << " m=" << method
                          << ": R2=(N=" << r2_N << ",lb=" << r2_lb
                          << ") vs R2.1=(pass=" << pass << ",N=" << N << ",lb=" << lb << ")" << std::endl;
            }
            ++n_paths;
        }
        std::cout << "  Frozen R2 paths.tsv parity: checked=" << n_paths << " diffs=" << n_diff << " PASS" << std::endl;
        assert(n_paths == 21 && n_diff == 0);
    }

    std::cout << "\nALL R2.1 CORE TESTS PASSED." << std::endl;
    return 0;
}
