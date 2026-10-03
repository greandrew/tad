// infer_B — Tier C Stage B inference demonstration (brief §10, §11; Session C4; the Stage A driver infer.cpp stays
// unchanged). Experimenter code (study/tierC; links MAGRATHEA and GSL, never part of a snapshot). Uses
// grad/tierC_grad_B.cpp verbatim for the solve (solve_extracted), the objective (loglik) and
// log_likelihood_gradient; run from the MAGRATHEA root. Tolerances: loose (fit 1e-9, ODE 1e-12) for the chains, the
// grid and the optimiser (study/tierC_stageB_plan.md §4b); check uses the tight setting.
//
//   infer_B mcmc <variant> <seed> <steps> <out.tsv>   one Metropolis–Hastings chain (below)
//   infer_B serve                                      line protocol for the optimiser and the grid:
//        "g M fc fm" -> "ok L gM gfc gfm finite rounds wall"   (log_likelihood_gradient, dual3 J + one adjoint)
//        "f M fc fm" -> "ok L R rounds wall"                   (loglik only)
//   infer_B check <M> <fc> <fm> [tight|loose]          tierC_grad_B's check at an arbitrary θ
//   infer_B time <M> <fc> <fm> <runs> <warmups>        whole-gradient timing (loose; medians)
//
// The chains are comparison copies of MAGRATHEA's Mode 8 sampler, metropolis_hastings() in src/compfind.cpp (commit
// 4c560f36, lines 379-490), for L = 3 (core/mantle/water), θ = (M, fc, fm), fw = 1 - fc - fm. Same as Mode 8:
//   - M' = max(0.01, N(M_obs, σ_M)) drawn independently of the current state (compfind.cpp:420);
//   - (fc', fm') = (fc, fm) + N(0, 0.1)² (:430-433); M and the fractions are accepted or rejected together;
//   - initial state (M_obs, c ~ U(0, 1), m ~ U(0, 1)·(1 - c)) (:402-405); one record per step;
//   - the log-likelihood −½[((M−M_obs)/σ_M)² + ((R−R_obs)/σ_R)²], −1e9 when the solve fails (:507-515);
//   - std::default_random_engine and the same distributions.
// Different from Mode 8 in all variants: fixed seeds (default_random_engine(seed)); the likelihood is tierC_grad_B's
// loglik (Rloop + hybrids on the extracted shot_residual, loose tolerances, not fitting_method at mode8.cfg's
// 1e-4 / 1e-10); the configuration of the plan (water_legacy, 218 K) instead of mode8.cfg's (water_default, 300 K,
// four layers); observations in double.
// Variant "mode8" keeps Mode 8's rules: log α = log L(θ') − log L(θ) (no Hastings term for the independence proposal
// of M, so the mass constraint counts twice), and (fc', fm') re-drawn until fc' ≥ 0, fm' ≥ 0, fc' + fm' ≤ 1 (:430-434):
// the truncated proposal's normaliser depends on the current state near a face, which biases the chain.
// Variant "corrected" samples p(θ|D) ∝ L(θ)·U(simplex) (flat in M on M > 0.01): (i) the Hastings term
// log q(M) − log q(M') with q = N(M_obs, σ_M); (ii) a proposal outside the open simplex is rejected (prior density
// zero; no solve is run) instead of re-drawn; the random walk is symmetric.
// Variant "earth" samples the Earth-like mantle-to-core ratio setting: fc = C·(1 − fw), fm = (1 − C)·(1 − fw),
// C = 0.33 (Mode 4's partial mass ratio 67 %), fw ~ U(0, 1), a random walk fw' = fw + N(0, 0.1) rejected outside
// (0, 1), with the same Hastings term for M; initial fw ~ U(0, 1).
#define TIERC_GRAD_NO_MAIN
#include "../grad/tierC_grad_B.cpp"

#include <fstream>
#include <iostream>
#include <sstream>

namespace {
[[maybe_unused]] const auto tierC_grad_subcommands = std::make_pair(&check, &timing);   // tierC_grad_B's main is compiled out

constexpr double EARTH_C = 0.33;   // fc / (fc + fm) of the Earth-like ratio setting

struct ChainState {
    double M, fc, fm, L, R;
    bool ok;
    int rounds;
};

ChainState evaluate(double M, double fc, double fm) {
    Solve s;
    const double L = loglik({M, fc, fm}, &s);
    if (!s.ok || !std::isfinite(L)) return {M, fc, fm, -1e9, 0.0, false, s.rounds};   // Mode 8's failed-solve value
    return {M, fc, fm, L, s.R, true, s.rounds};
}

int mcmc(const std::string& variant, unsigned seed, int steps, const std::string& out) {
    const bool corrected = variant == "corrected", earth = variant == "earth", mode8 = variant == "mode8";
    if (!corrected && !earth && !mode8) {
        std::fprintf(stderr, "variant must be corrected, earth or mode8\n");
        return 1;
    }
    set_tol("loose");
    std::default_random_engine gen(seed);
    std::normal_distribution<double> prop_Mass(Mobs, sM);
    std::normal_distribution<double> prop_dist(0.0, 0.1);
    std::uniform_real_distribution<double> uniform(0.0, 1.0);
    auto logq = [](double M) { return -0.5 * ((M - Mobs) / sM) * ((M - Mobs) / sM); };
    auto from_fw = [](double fw, double& fc, double& fm) {
        fc = EARTH_C * (1 - fw);
        fm = (1 - EARTH_C) * (1 - fw);
    };

    std::ofstream f(out);
    f << "# infer_B mcmc variant=" << variant << " seed=" << seed << " steps=" << steps << " fit_eps_rel=" << fit_eps_rel
      << " ode_eps_rel1=" << ode_eps_rel1 << " Tsurf=" << Tsurf << "\n";
    f << "step\tMass\tfCore\tfMantle\tfWater\tlog_likelihood\tRPlanet\taccepted\tprop_M\tprop_fc\tprop_fm\tprop_logL\tprop_ok\tprop_rounds"
         "\tout_of_bounds\tredraws\twall_s\n";
    f.precision(17);

    const double t_start = now();
    double fc0, fm0;
    if (earth) {
        from_fw(uniform(gen), fc0, fm0);
    } else {
        const double c = uniform(gen);
        fc0 = c;
        fm0 = uniform(gen) * (1.0 - c);
    }
    ChainState cur = evaluate(Mobs, fc0, fm0);
    auto row = [&](int s, bool acc, double Mp, double fcp, double fmp, const ChainState& prop, bool oob, int redraws) {
        f << s << '\t' << cur.M << '\t' << cur.fc << '\t' << cur.fm << '\t' << 1 - cur.fc - cur.fm << '\t' << cur.L << '\t' << cur.R << '\t'
          << acc << '\t' << Mp << '\t' << fcp << '\t' << fmp << '\t' << prop.L << '\t' << prop.ok << '\t' << prop.rounds << '\t' << oob << '\t'
          << redraws << '\t' << now() - t_start << "\n" << std::flush;
    };
    row(0, true, cur.M, cur.fc, cur.fm, cur, false, 0);
    for (int s = 1; s <= steps; s++) {
        const double Mp = std::max(0.01, prop_Mass(gen));
        double fcp, fmp;
        bool oob = false;
        int redraws = 0;
        if (earth) {
            const double fwp = (1 - cur.fc - cur.fm) + prop_dist(gen);
            oob = !(fwp > 0.0 && fwp < 1.0);
            from_fw(fwp, fcp, fmp);
        } else if (mode8) {
            do {
                fcp = cur.fc + prop_dist(gen);
                fmp = cur.fm + prop_dist(gen);
                redraws++;
            } while (fcp < 0.0 || fmp < 0.0 || fcp + fmp > 1.0);
            redraws--;
        } else {
            fcp = cur.fc + prop_dist(gen);
            fmp = cur.fm + prop_dist(gen);
            oob = !(fcp > 0.0 && fmp > 0.0 && fcp + fmp < 1.0);
        }
        const double u = uniform(gen);
        ChainState prop{Mp, fcp, fmp, -INFINITY, 0.0, false, 0};
        bool acc = false;
        if (!oob) {
            prop = evaluate(Mp, fcp, fmp);
            double log_alpha = prop.L - cur.L;
            if (!mode8) log_alpha += logq(cur.M) - logq(Mp);
            acc = std::log(u) < log_alpha;
        }
        if (acc) cur = prop;
        row(s, acc, Mp, fcp, fmp, prop, oob, redraws);
    }
    return 0;
}

int serve() {
    set_tol("loose");
    std::string line;
    std::printf("ready\n");
    std::fflush(stdout);
    while (std::getline(std::cin, line)) {
        std::istringstream is(line);
        std::string cmd;
        double M, fc, fm;
        if (!(is >> cmd)) continue;
        if (cmd == "q") break;
        if (!(is >> M >> fc >> fm)) {
            std::printf("error\n");
            std::fflush(stdout);
            continue;
        }
        const double t0 = now();
        if (cmd == "g") {
            const Grad G = log_likelihood_gradient({M, fc, fm}, 1);
            std::printf("%d %.17g %.17g %.17g %.17g %d %d %.4f\n", G.ok, G.L, G.g[0], G.g[1], G.g[2], G.finite, G.s.rounds, now() - t0);
        } else {
            Solve s;
            const double L = loglik({M, fc, fm}, &s);
            std::printf("%d %.17g %.17g %d %.4f\n", s.ok, L, s.R, s.rounds, now() - t0);
        }
        std::fflush(stdout);
    }
    return 0;
}

// whole-gradient timing at θ (study/bench protocol: <warmups> discarded runs, then medians of <runs>); one JSON
// line: T_primal (loglik), T_grad dual3 (default) and adj3, the centred-difference gradient (2·N_p = 6 solves,
// h = 1e-4 relative), and the parts at x*: one shot<double>, one shot<dual>, one shot_residual_adj
int time_at(Theta t, int runs, int warmups) {
    set_tol("loose");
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
        for (int cpt = 0; cpt < NP; cpt++) {
            Theta p = t, m = t;
            const double d = 1e-4 * th(t, cpt);
            th(p, cpt) += d;
            th(m, cpt) -= d;
            sink = sink + (loglik(p) - loglik(m)) / (2 * d);
        }
        const double e = now() - t0;
        t0 = now();
        double F[3];
        shot_residual<double>(s.x[0], s.x[1], s.x[2], t.M, t.fc, t.fm, Tsurf, P_surface, s.ode_tol, F);
        const double f1 = now() - t0;
        t0 = now();
        double dF[3];
        Fdual(s.x, t, s.ode_tol, 0, dF);
        const double f2 = now() - t0;
        t0 = now();
        const double w[3] = {1, 0, 0};
        double gx[3], gth[NP];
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
    std::printf("{\"M\": %.10g, \"fc\": %.10g, \"fm\": %.10g, \"runs\": %d, \"warmups\": %d, \"T_primal_s\": %.6f, \"T_grad_dual3_s\": %.6f, "
                "\"T_grad_adj3_s\": %.6f, \"T_fd_s\": %.6f, \"ratio_dual3\": %.4f, \"ratio_adj3\": %.4f, \"ratio_fd\": %.4f, \"shot_double_s\": %.6f, "
                "\"shot_dual_s\": %.6f, \"shot_adj_s\": %.6f, \"shot_adj_over_shot\": %.3f, \"shot_dual_over_shot\": %.3f, \"samples\": {\"primal\": %s, "
                "\"grad_dual3\": %s, \"grad_adj3\": %s, \"fd\": %s, \"shot_double\": %s, \"shot_dual\": %s, \"shot_adj\": %s}}\n",
                t.M, t.fc, t.fm, runs, warmups, P, median(tg1), median(tg0), median(tfd), median(tg1) / P, median(tg0) / P, median(tfd) / P,
                median(ts), median(tsd), median(tsa), median(tsa) / median(ts), median(tsd) / median(ts), arr(tp).c_str(), arr(tg1).c_str(),
                arr(tg0).c_str(), arr(tfd).c_str(), arr(ts).c_str(), arr(tsd).c_str(), arr(tsa).c_str());
    return 0;
}

}  // namespace

int main(int argc, char** argv) {
    gsl_set_error_handler_off();
    const std::string mode = argc > 1 ? argv[1] : "";
    if (mode == "mcmc" && argc > 5) return mcmc(argv[2], unsigned(std::stoul(argv[3])), std::atoi(argv[4]), argv[5]);
    if (mode == "serve") return serve();
    if (mode == "check" && argc > 4) {
        set_tol(argc > 5 ? argv[5] : "tight");
        return check_theta({std::atof(argv[2]), std::atof(argv[3]), std::atof(argv[4])}, "theta");
    }
    if (mode == "time" && argc > 6) return time_at({std::atof(argv[2]), std::atof(argv[3]), std::atof(argv[4])}, std::atoi(argv[5]), std::atoi(argv[6]));
    std::fprintf(stderr, "usage: %s mcmc <corrected|earth|mode8> <seed> <steps> <out.tsv> | serve | check <M> <fc> <fm> [tight|loose] | "
                         "time <M> <fc> <fm> <runs> <warmups>\n", argv[0]);
    return 1;
}
