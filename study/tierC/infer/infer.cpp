// infer — Tier C Stage A inference demonstration (brief §10, Session C3). Experimenter code (study/tierC;
// links MAGRATHEA and GSL, never part of a snapshot). Uses grad/tierC_grad.cpp verbatim for the solve
// (solve_extracted), the objective (loglik) and log_likelihood_gradient; run from the MAGRATHEA root.
//
//   infer mcmc <variant> <seed> <steps> <out.tsv>   one Metropolis–Hastings chain (below)
//   infer serve                                     line protocol for the optimiser and the grid:
//        "g M fc" -> "ok L gM gfc finite rounds wall"   (log_likelihood_gradient, dual3)
//        "f M fc" -> "ok L R rounds wall"               (loglik only)
//   infer check <M> <fc>                            tierC_grad check at an arbitrary θ, h-sweep 1e-2 … 1e-10
//   infer time <M> <fc> <runs> <warmups>            whole-gradient timing (study/bench protocol: medians)
//
// The chain is a comparison copy of MAGRATHEA's Mode 8 sampler, metropolis_hastings() in src/compfind.cpp
// (commit 4c560f36, lines 379-490), for L = 2 (core/mantle). Same as Mode 8:
//   - proposal: M' = max(0.01, N(M_obs, σ_M)) drawn independently of the current state (compfind.cpp:420),
//     fc' = fc + N(0, 0.1) (:423); M and fc are accepted or rejected together;
//   - initial state (M_obs, U(0, 1)) (:400-402); one record per step, rejected steps repeat the state (:488);
//   - the log-likelihood −½[((M−M_obs)/σ_M)² + ((R−R_obs)/σ_R)²] (:513-515), −1e9 when the solve fails (:507);
//   - std::default_random_engine and the same distributions, drawn in the same order.
// Different from Mode 8 in both variants:
//   - seed: default_random_engine(seed) instead of random_device (:389), so chains are reproducible;
//   - the likelihood is tierC_grad's loglik(): MAGRATHEA's Rloop then hybrids on the extracted shot_residual
//     at the tightened tolerances (fit 1e-9, ODE 1e-12), not fitting_method at run/mode8.cfg's (1e-4, 1e-10);
//     the extracted solve equals MAGRATHEA's to ≤ 1.1e-13 in R (spec D3);
//   - observations in double (Mode 8 parses them into float, main.cpp:223-226).
// Variant "mode8" keeps Mode 8's acceptance rule and bounds:
//   - log α = log L(θ') − log L(θ) (:477), no Hastings term for the independence proposal of M, so the chain's
//     target is L(θ)·N(M; M_obs, σ_M)·U(fc): the mass constraint counts twice;
//   - fc' clamped to [0, 1] (:424-425), which puts proposal mass at exactly 0 and 1.
// Variant "corrected" samples the stated posterior p(θ|D) ∝ L(θ)·U(fc on (0, 1)) (flat in M on M > 0.01):
//   (i)  log α = log L(θ') − log L(θ) + log q(M) − log q(M'), q = N(M_obs, σ_M) (the Hastings ratio of the
//        independence proposal; the fc random walk is symmetric);
//   (ii) fc' ∉ (0, 1) is rejected (prior density zero) instead of clamped; no solve is run for it.
// Both variants draw M', then fc', then the uniform, every step, so equal seeds give equal proposal streams.
#define TIERC_GRAD_NO_MAIN
#include "../grad/tierC_grad.cpp"

#include <fstream>
#include <iostream>
#include <sstream>

namespace {
[[maybe_unused]] const auto tierC_grad_subcommands = std::make_pair(&check, &timing);   // tierC_grad's own main is compiled out

struct ChainState {
    double M, fc, L, R;
    bool ok;
    int rounds;
};

ChainState evaluate(double M, double fc) {
    Solve s;
    const double L = loglik({M, fc}, &s);
    if (!s.ok || !std::isfinite(L)) return {M, fc, -1e9, 0.0, false, s.rounds};   // Mode 8's failed-solve value
    return {M, fc, L, s.R, true, s.rounds};
}

int mcmc(const std::string& variant, unsigned seed, int steps, const std::string& out) {
    const bool corrected = variant == "corrected";
    if (!corrected && variant != "mode8") {
        std::fprintf(stderr, "variant must be corrected or mode8\n");
        return 1;
    }
    tight();
    std::default_random_engine gen(seed);
    std::normal_distribution<double> prop_Mass(Mobs, sM);
    std::normal_distribution<double> prop_dist(0.0, 0.1);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    auto logq = [](double M) { return -0.5 * ((M - Mobs) / sM) * ((M - Mobs) / sM); };

    std::ofstream f(out);
    f << "# infer mcmc variant=" << variant << " seed=" << seed << " steps=" << steps << " fit_eps_rel=" << fit_eps_rel
      << " ode_eps_rel1=" << ode_eps_rel1 << "\n";
    f << "step\tMass\tfCore\tlog_likelihood\tRPlanet\taccepted\tprop_M\tprop_fc\tprop_logL\tprop_ok\tprop_rounds\tout_of_bounds\tclamped\twall_s\n";
    f.precision(17);

    const double t_start = now();
    ChainState cur = evaluate(Mobs, uniform(gen));
    f << 0 << '\t' << cur.M << '\t' << cur.fc << '\t' << cur.L << '\t' << cur.R << "\t1\t" << cur.M << '\t' << cur.fc << '\t' << cur.L << '\t'
      << cur.ok << '\t' << cur.rounds << "\t0\t0\t" << now() - t_start << "\n" << std::flush;
    for (int s = 1; s <= steps; s++) {
        const double Mp = std::max(0.01, prop_Mass(gen));
        double fcp = cur.fc + prop_dist(gen);
        const double u = uniform(gen);
        bool oob = false, clamped = false;
        if (fcp < 0.0 || fcp > 1.0) {
            if (corrected) oob = true;
            else {
                fcp = fcp < 0.0 ? 0.0 : 1.0;
                clamped = true;
            }
        }
        ChainState prop{Mp, fcp, -INFINITY, 0.0, false, 0};
        bool acc = false;
        if (!oob) {
            prop = evaluate(Mp, fcp);
            double log_alpha = prop.L - cur.L;
            if (corrected) log_alpha += logq(cur.M) - logq(Mp);
            acc = std::log(u) < log_alpha;
        }
        if (acc) cur = prop;
        f << s << '\t' << cur.M << '\t' << cur.fc << '\t' << cur.L << '\t' << cur.R << '\t' << acc << '\t' << Mp << '\t' << fcp << '\t' << prop.L
          << '\t' << prop.ok << '\t' << prop.rounds << '\t' << oob << '\t' << clamped << '\t' << now() - t_start << "\n" << std::flush;
    }
    return 0;
}

int serve() {
    tight();
    std::string line;
    std::printf("ready\n");
    std::fflush(stdout);
    while (std::getline(std::cin, line)) {
        std::istringstream is(line);
        std::string cmd;
        double M, fc;
        if (!(is >> cmd)) continue;
        if (cmd == "q") break;
        if (!(is >> M >> fc)) {
            std::printf("error\n");
            std::fflush(stdout);
            continue;
        }
        const double t0 = now();
        if (cmd == "g") {
            const Grad G = log_likelihood_gradient({M, fc}, 1);
            std::printf("%d %.17g %.17g %.17g %d %d %.4f\n", G.ok, G.L, G.g[0], G.g[1], G.finite, G.s.rounds, now() - t0);
        } else {
            Solve s;
            const double L = loglik({M, fc}, &s);
            std::printf("%d %.17g %.17g %d %.4f\n", s.ok, L, s.R, s.rounds, now() - t0);
        }
        std::fflush(stdout);
    }
    return 0;
}

// tierC_grad's check at an arbitrary θ, with the h-sweep extended to 1e-10
int check_at(Theta t) {
    tight();
    counts_reset();
    const Grad G = log_likelihood_gradient(t, 0, true);
    counts_add();
    const Grad Gd = log_likelihood_gradient(t, 1);
    double gi[2];
    implicit_dual(G.s, t, gi);
    const double n = nrm(G.g);
    std::printf("theta M %.10g fc %.10g: ok %d rounds %d ode_tol %.3g R %.15g logL %.15g\n", t.M, t.fc, G.ok, G.s.rounds, G.s.ode_tol, G.s.R, G.L);
    std::printf("  grad adj3      %.12e %.12e (finite %d)\n", G.g[0], G.g[1], G.finite);
    std::printf("  grad adj(-lam) %.12e %.12e  rel %.3g\n", G.g_check[0], G.g_check[1], std::hypot(G.g_check[0] - G.g[0], G.g_check[1] - G.g[1]) / n);
    std::printf("  grad dual3     %.12e %.12e (finite %d)  rel %.3g\n", Gd.g[0], Gd.g[1], Gd.finite, std::hypot(Gd.g[0] - G.g[0], Gd.g[1] - G.g[1]) / n);
    std::printf("  grad implicit  %.12e %.12e  rel %.3g\n", gi[0], gi[1], std::hypot(gi[0] - G.g[0], gi[1] - G.g[1]) / n);
    for (double h : {1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10}) {
        double fd[2];
        for (int c = 0; c < 2; c++) {
            Theta tp = t, tm = t;
            const double d = h * (c == 0 ? t.M : t.fc);
            if (c == 0) { tp.M += d; tm.M -= d; } else { tp.fc += d; tm.fc -= d; }
            counts_reset();
            const double Lp = loglik(tp);
            counts_add();
            counts_reset();
            const double Lm = loglik(tm);
            counts_add();
            fd[c] = (Lp - Lm) / (c == 0 ? tp.M - tm.M : tp.fc - tm.fc);
        }
        std::printf("  fd h=%.0e     %.12e %.12e  rel %.3g  (per comp %.3g %.3g)\n", h, fd[0], fd[1], std::hypot(fd[0] - G.g[0], fd[1] - G.g[1]) / n,
                    std::fabs(fd[0] - G.g[0]) / n, std::fabs(fd[1] - G.g[1]) / n);
    }
    std::mt19937_64 rng(2000);
    std::normal_distribution<double> nd;
    for (int r = 0; r < 5; r++) {
        double u[2] = {nd(rng), nd(rng)};
        const double un = std::hypot(u[0], u[1]);
        u[0] /= un;
        u[1] /= un;
        const double s[2] = {t.M, t.fc}, h = 1e-4;
        Theta tp{t.M + h * s[0] * u[0], t.fc + h * s[1] * u[1]}, tm{t.M - h * s[0] * u[0], t.fc - h * s[1] * u[1]};
        counts_reset();
        const double Lp = loglik(tp);
        counts_add();
        counts_reset();
        const double Lm = loglik(tm);
        counts_add();
        const double dfd = (Lp - Lm) / (2 * h), dad = G.g[0] * s[0] * u[0] + G.g[1] * s[1] * u[1];
        const double scale = n * std::hypot(s[0] * u[0], s[1] * u[1]);
        std::printf("  dir %d u=(%.3f, %.3f): fd %.10e ad %.10e rel %.3g (vs |grad|·|du| %.3g)\n", r, u[0], u[1], dfd, dad, std::fabs(dfd - dad) / std::fabs(dad),
                    std::fabs(dfd - dad) / scale);
    }
#ifdef TIERC_GRAD_COUNTS
    std::printf("  counts (all solves of this point): evolve badfunc %ld, layer non-finite retry %ld, fixed-step badfunc %ld, stage density non-finite %ld, extrap inside-out %ld, extrap outside-in %ld\n",
                counts_total[0], counts_total[1], counts_total[2], counts_total[3], counts_total[4], counts_total[5]);
#endif
    return 0;
}

// whole-gradient timing at θ (study/bench protocol: <warmups> discarded runs, then medians of <runs>); one JSON
// line: T_primal (loglik), T_grad dual3 (default) and adj3, the centred-difference gradient (2·N_p = 4 solves,
// h = 1e-4 relative), and the parts at x*: one shot<double>, one shot<dual>, one shot_residual_adj
int time_at(Theta t, int runs, int warmups) {
    tight();
    std::vector<double> tp, tg1, tg0, tfd, ts, tsd, tsa;
    volatile double sink = 0;
    for (int r = 0; r < warmups + runs; r++) {
        const bool keep = r >= warmups;
        double t0 = now();
        Solve s;
        sink = sink + loglik(t, &s);
        const double a = now() - t0;
        t0 = now();
        const Grad G1 = log_likelihood_gradient(t, 1);
        sink = sink + G1.g[0];
        const double b = now() - t0;
        t0 = now();
        const Grad G0 = log_likelihood_gradient(t, 0);
        sink = sink + G0.g[0];
        const double c = now() - t0;
        t0 = now();
        for (int cpt = 0; cpt < 2; cpt++) {
            Theta p = t, m = t;
            const double d = 1e-4 * (cpt == 0 ? t.M : t.fc);
            if (cpt == 0) { p.M += d; m.M -= d; } else { p.fc += d; m.fc -= d; }
            sink = sink + (loglik(p) - loglik(m)) / (2 * d);
        }
        const double e = now() - t0;
        t0 = now();
        double F[3];
        shot_residual<double>(s.x[0], s.x[1], s.x[2], t.M, t.fc, Tsurf, P_surface, ode_eps_rel1, F);
        const double f1 = now() - t0;
        t0 = now();
        double dF[3];
        Fdual(s.x, t, 0, dF);
        const double f2 = now() - t0;
        t0 = now();
        const double w[3] = {1, 0, 0};
        double gx[3], gth[2];
        bool fn = true;
        shot_adj(s, t, w, gx, gth, fn);
        const double f3 = now() - t0;
        if (keep) {
            tp.push_back(a); tg1.push_back(b); tg0.push_back(c); tfd.push_back(e);
            ts.push_back(f1); tsd.push_back(f2); tsa.push_back(f3);
        }
    }
    auto arr = [](const std::vector<double>& v) {
        std::string o = "[";
        for (size_t i = 0; i < v.size(); i++) o += (i ? ", " : "") + std::to_string(v[i]);
        return o + "]";
    };
    const double P = median(tp);
    std::printf("{\"M\": %.10g, \"fc\": %.10g, \"runs\": %d, \"warmups\": %d, \"T_primal_s\": %.6f, \"T_grad_dual3_s\": %.6f, \"T_grad_adj3_s\": %.6f, "
                "\"T_fd_s\": %.6f, \"ratio_dual3\": %.4f, \"ratio_adj3\": %.4f, \"ratio_fd\": %.4f, \"shot_double_s\": %.6f, \"shot_dual_s\": %.6f, "
                "\"shot_adj_s\": %.6f, \"shot_adj_over_shot\": %.3f, \"shot_dual_over_shot\": %.3f, \"samples\": {\"primal\": %s, \"grad_dual3\": %s, "
                "\"grad_adj3\": %s, \"fd\": %s, \"shot_double\": %s, \"shot_dual\": %s, \"shot_adj\": %s}}\n",
                t.M, t.fc, runs, warmups, P, median(tg1), median(tg0), median(tfd), median(tg1) / P, median(tg0) / P, median(tfd) / P, median(ts), median(tsd),
                median(tsa), median(tsa) / median(ts), median(tsd) / median(ts), arr(tp).c_str(), arr(tg1).c_str(), arr(tg0).c_str(), arr(tfd).c_str(),
                arr(ts).c_str(), arr(tsd).c_str(), arr(tsa).c_str());
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "mcmc" && argc > 5) return mcmc(argv[2], unsigned(std::stoul(argv[3])), std::atoi(argv[4]), argv[5]);
    if (mode == "serve") return serve();
    if (mode == "check" && argc > 3) return check_at({std::atof(argv[2]), std::atof(argv[3])});
    if (mode == "time" && argc > 5) return time_at({std::atof(argv[2]), std::atof(argv[3])}, std::atoi(argv[4]), std::atoi(argv[5]));
    std::fprintf(stderr, "usage: %s mcmc <corrected|mode8> <seed> <steps> <out.tsv> | serve | check <M> <fc> | time <M> <fc> <runs> <warmups>\n", argv[0]);
    return 1;
}
