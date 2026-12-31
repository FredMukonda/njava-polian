package njava.polian;

import java.util.*;
import static njava.polian.Fig.*;
import static njava.polian.Studies.*;

/** The student models of Scipoly, second part: IV, RDD, SCM, ITS, regression, logit and probit, panel models, t test. */
final class Studies2 {
    private Studies2() {}

    // ------------------------------------------------------------------ instrumental variables
    static Study iv(double[] y, double[][] A, double[][] Z, double[][] X, Opts o) {
        int ke = M.cols(A), kz = M.cols(Z), kx = ncol(X); String[] L = labels(o, 1 + ke + kz + kx, "Y", "X", "Z", "W");
        if (ke > 1 || kz > 1) { List<String> q = new ArrayList<>(); q.add(o.has("names") ? labels(o, 1)[0] : "Y"); String[] g = o.has("names") ? o.names("names") : new String[0];
            for (int i = 0; i < ke + kz + kx; i++) q.add(1 + i < g.length ? g[1 + i] : i < ke ? "X" + (i + 1) : i < ke + kz ? "Z" + (i - ke + 1) : "W" + (i - ke - kz + 1)); L = q.toArray(new String[0]); }
        String yn = L[0]; String[] e = range(L, 1, 1 + ke), z = range(L, 1 + ke, 1 + ke + kz), x = range(L, 1 + ke + kz, 1 + ke + kz + kx); int n = y.length; String N = n(n);
        String[] ex = concat(e, x), zx = concat(z, x); Opts s = Opts.of("names", ex), f = Opts.of("names", zx);
        if (o.has("cluster")) { s.set("cluster", o.vec("cluster")); f.set("cluster", o.vec("cluster")); } else if (o.has("robust")) { s.set("vce", "hc1"); f.set("vce", "hc1"); }
        double[] wt = Wt.of(o, n); if (wt != null) { Wt.add(s, wt); Wt.add(f, wt); }
        Opts q = Opts.of("names", ex, "weights", wt); if (o.has("robust")) q.set("vce", "robust"); if (o.has("cluster")) q.set("cluster", o.vec("cluster"));
        PResult r = Iv.iv(y, A, X, Z, q); List<Journal.Col> C = new ArrayList<>();
        PResult g = Reg.ols(y, M.hcat(A, X), s); C.add(stat(Journal.col("OLS", g), "Dependent variable", Journal.v(yn), "Observations", N, "R-squared", f3(g.r2)));
        for (int i = 0; i < ke; i++) { g = Reg.ols(M.col(A, i), M.hcat(Z, X), f); C.add(stat(Journal.col("First stage", g), "Dependent variable", Journal.v(e[i]), "Observations", N, "R-squared", f3(g.r2))); }
        g = Reg.ols(y, M.hcat(Z, X), f); C.add(stat(Journal.col("Reduced form", g), "Dependent variable", Journal.v(yn), "Observations", N, "R-squared", f3(g.r2)));
        C.add(stat(Journal.col("2SLS", r), "Dependent variable", Journal.v(yn), "Observations", N));
        Journal P = new Journal("Instrumental variables estimates: " + Journal.v(yn), eq(yn, ex) + "; instruments: " + String.join(", ", z)).grid("Estimates", C);
        List<String[]> T = Journal.th(); double[] sy = {16.38, 19.93, 22.30, 24.58, 26.87}; double df = n - kz - kx - 1; if (o.has("cluster")) df = M.unique(o.vec("cluster")).length - 1;
        double[][] F = r.mat("first");
        for (int i = 0; i < ke; i++) { Journal.t(T, "Relevance: first stage for " + Journal.v(e[i]), "Instruments have no effect", fmt("F(%d, %d) = %.2f", kz, (int) df, F[i][0]), F[i][1]); Journal.t(T, "Partial R-squared of the instruments", "", fmt("%.3f", F[i][2]), Double.NaN); }
        if (ke == 1 && wt == null) {
            if (kz <= 5) Journal.t(T, "Stock-Yogo critical value", "Size of a 5% test above 10%", fmt("F = %.2f", sy[kz - 1]), Double.NaN);
            double l = n * F[0][2]; Journal.t(T, "Underidentification (Anderson LM)", "Model is not identified", fmt("chi2(%d) = %.2f", kz, l), Dist.chi2Upper(l, kz));
        }
        double[] en = r.vec("endog"), ov = r.vec("overid"), ar = r.vec("ar");
        Journal.t(T, "Endogeneity (Durbin-Wu-Hausman)", Journal.v(String.join(", ", e)) + " exogenous", fmt("F = %.3f", en[0]), en[1]);
        if (Double.isNaN(ov[0])) T.add(new String[] {"Overidentification", "Instruments are valid", "exactly identified", ""}); else Journal.t(T, "Overidentification (Sargan-Hansen)", "Instruments are valid", fmt("chi2(%d) = %.3f", kz - ke, ov[0]), ov[1]);
        Journal.t(T, "Weak-instrument robust (Anderson-Rubin)", "No effect", fmt("F = %.3f", ar[0]), ar[1]);
        if (wt == null) { double[] u = M.sub(y, M.mul(M.hcat(A, X, M.column(M.ones(n))), r.b)); g = Reg.ols(M.sq(u), M.hcat(Z, X)); double l = n * g.r2; int qq = kz + kx;
        Journal.t(T, "Heteroskedasticity (2SLS residuals)", "Constant error variance", fmt("chi2(%d) = %.3f", qq, l), Dist.chi2Upper(l, qq)); }
        P.add("Tests of the assumptions", T, "l", "l", "r", "r"); P.note("Standard errors in parentheses, 95% confidence intervals in brackets. Standard errors: " + sename(o).toLowerCase(Locale.ROOT) + ".");
        if (kz == ke) P.note("The exclusion restriction cannot be tested when the model is exactly identified.");
        Study S = new Study("iv", P, r); S.wt = wt; Opts ow = Opts.of("weights", wt); stats(S, new String[] {yn}, y); statsX(S, e, A); statsX(S, z, Z); statsX(S, x, X);
        // graphs: first stage and reduced form, controls removed
        double[][] W = M.hcat(X, kz > 1 ? M.cols(Z, M.range(1, kz)) : null); String t; double[] zr, arr, yr; double[] z1 = M.col(Z, 0), a1 = M.col(A, 0);
        if (ncol(W) > 0) { zr = Reg.ols(z1, W, ow).e; arr = Reg.ols(a1, W, ow).e; yr = Reg.ols(y, W, ow).e; t = " (controls removed)"; } else { zr = center(z1, wt); arr = center(a1, wt); yr = center(y, wt); t = " (centred)"; }
        double[][] Qs = {arr, yr}; String[] Ln = {e[0], yn}, h = {"(a) First stage", "(b) Reduced form"}; Fig[] fg = new Fig[2]; double[] uz = M.unique(z1);
        for (int i = 0; i < 2; i++) {
            if (uz.length <= 10) {
                double[] by = new double[uz.length], le = new double[uz.length]; for (int j = 0; j < uz.length; j++) { final double v = uz[j]; int[] kv = where(z1, c -> c == v); double[] w = at(Qs[i], kv); by[j] = Wt.mean(w, at(wt, kv)); le[j] = 1.96 * Wt.se(w, at(wt, kv)); }
                PResult gg = Reg.ols(Qs[i], zr, ow); double a = Wt.mean(z1, wt); double[] v = {M.min(uz), M.max(uz)}; double[] ff = {gg.b[0] * (v[0] - a), gg.b[0] * (v[1] - a)};
                fg[i] = new Fig(h[i], z[0], Ln[i] + t); fg[i].line(v, ff, ORANGE, 1, 2f); fg[i].seg(uz, M.sub(by, le), uz, M.add(by, le), BLUE, 2f); fg[i].dots(uz, by, BLUE, 8);
                double dd = v[1] - v[0]; fg[i].lim(new double[] {v[0] - 0.25 * dd, v[1] + 0.25 * dd}, rng(M.sub(by, le), M.add(by, le))); if (uz.length == 2) fg[i].xlabels(uz, new String[] {Journal.g(uz[0]), Journal.g(uz[1])});
            } else {
                double[][] bb = eqbins(zr, Qs[i], wt, 20); PResult gg = Reg.ols(Qs[i], zr, ow); double[] v = {M.min(bb[0]), M.max(bb[0])}; double[] ll = {gg.b[0] * v[0] + gg.b[1], gg.b[0] * v[1] + gg.b[1]};
                fg[i] = new Fig(h[i], z[0] + t, Ln[i] + t); fg[i].line(v, ll, ORANGE, 1, 2f); fg[i].dots(bb[0], bb[1], BLUE, 7); double dd = v[1] - v[0]; fg[i].lim(new double[] {v[0] - 0.05 * dd, v[1] + 0.05 * dd}, rng(bb[1], ll));
            }
        }
        S.figure = Fig.figure(P.title, 1, 2, fg).key(uz.length <= 10 ? "Mean, 95% interval" : "Mean in 20 groups", BLUE, "dot", 3f).key("Fitted line", ORANGE, "solid", 2f);
        S.caption = Journal.v((uz.length <= 10 ? "Means with 95% intervals at each value of the instrument and the fitted line." : "Means in 20 groups of equal size and the fitted line.") + " (a) " + e[0] + " against the instrument " + z[0] + ". (b) " + yn + " against the instrument.");
        return S;
    }
    static String[] concat(String[] a, String[] b) { String[] c = Arrays.copyOf(a, a.length + b.length); System.arraycopy(b, 0, c, a.length, b.length); return c; }
    static double[] center(double[] x, double[] w) { double m = Wt.mean(x, w); double[] c = new double[x.length]; for (int i = 0; i < x.length; i++) c[i] = x[i] - m; return c; }
    /** Means of x and y in nb groups of equal size. */
    static double[][] eqbins(double[] x, double[] y, int nb) { return eqbins(x, y, null, nb); }
    static double[][] eqbins(double[] x, double[] y, double[] w, int nb) {
        int n = x.length; Integer[] k = new Integer[n]; for (int i = 0; i < n; i++) k[i] = i; Arrays.sort(k, Comparator.comparingDouble(i -> x[i]));
        double[] sx = new double[nb], sy = new double[nb], c = new double[nb]; for (int i = 0; i < n; i++) { int g = Math.min((int) Math.floor((double) i * nb / n), nb - 1); double wi = w == null ? 1 : w[k[i]]; sx[g] += wi * x[k[i]]; sy[g] += wi * y[k[i]]; c[g] += wi; }
        List<double[]> o = new ArrayList<>(); for (int g = 0; g < nb; g++) if (c[g] > 0) o.add(new double[] {sx[g] / c[g], sy[g] / c[g]}); double[][] R = new double[2][o.size()]; for (int i = 0; i < o.size(); i++) { R[0][i] = o.get(i)[0]; R[1][i] = o.get(i)[1]; } return R;
    }

    // ------------------------------------------------------------------ regression discontinuity
    static PResult rdtry(double[] y, double[] x, double c, Opts q) { try { PResult s = Rd.rd(y, x, c, q); return Double.isNaN(s.b[0]) || Double.isNaN(s.se[2]) ? null : s; } catch (RuntimeException e) { return null; } }
    static Study rdd(double[] y, double[] x, double c, Opts o) {
        String[] L = labels(o, 2, "Y", "X"); String yn = L[0], xn = L[1]; boolean fz = o.has("fuzzy"); String tr = fz ? (L.length > 2 ? L[2] : "Treated") : "Treated";
        Opts q = Opts.none(); if (fz) q.set("fuzzy", o.vec("fuzzy")); if (o.has("h")) q.set("h", o.dbl("h", 0)); if (o.has("bandwidth")) q.set("h", o.dbl("bandwidth", 0));
        String cs = Journal.g(c), nn = xn + " >= " + cs; String t = yn + " = a + b*D + f(" + xn + " - " + cs + ") + u,   D = 1(" + nn + ")"; if (fz) t = yn + " = a + b*" + tr + " + f(" + xn + " - " + cs + ") + u,   instrument D = 1(" + nn + ")";
        PResult r = Rd.rd(y, x, c, q); double h = r.num("h"); double[] H = {h, h / 2, 2 * h, h}; String[] nm = {"Main", "Half bandwidth", "Double bandwidth", "Local quadratic"}; List<Journal.Col> C = new ArrayList<>();
        for (int i = 0; i < 4; i++) {
            PResult s = r; if (i > 0) { Opts s1 = q.copy().set("h", H[i]); if (i == 3) s1.set("p", 2); s = rdtry(y, x, c, s1); } if (s == null) continue; double[] nh = s.vec("nh");
            C.add(stat(Journal.col(nm[i], tr, s.b[0], s.se[0], s.ci[2][0], s.ci[2][1], s.p[2]), "Bandwidth", f3(s.num("h")), "Observations left of the cutoff", n(nh[0]), "Observations right of the cutoff", n(nh[1]), "Polynomial order", i == 3 ? "2" : "1", "Kernel", "Triangular"));
        }
        Journal P = new Journal("Regression discontinuity estimates: " + Journal.v(yn), t).grid("Estimates", C); List<String[]> T = Journal.th();
        Rd.Dens m = Rd.rddens(x, c); Journal.t(T, "No manipulation of " + Journal.v(xn) + " (McCrary)", "Density is continuous", fmt("z = %.3f", m.z), m.p);
        if (fz) { PResult f = rdtry(o.vec("fuzzy"), x, c, Opts.of("h", h)); if (f != null) Journal.t(T, "Jump in treatment at the cutoff", "No jump", "b = " + Journal.f(f.b[0]) + fmt(", z = %.3f", f.t[2]), f.p[2]); }
        if (o.has("covariates")) { double[][] V = o.mat("covariates"); String[] cn = o.has("covnames") ? o.names("covnames") : null;
            for (int j = 0; j < M.cols(V); j++) { double[] v = M.col(V, j); int[] z = M.find(Studies.bools(v.length, i -> !Double.isNaN(v[i]) && !Double.isNaN(x[i]))); PResult f = rdtry(at(v, z), at(x, z), c, Opts.none());
                if (f != null) Journal.t(T, "Continuity of " + Journal.nm(cn != null && j < cn.length ? cn[j] : "covariate " + (j + 1)), "No jump in the covariate", "b = " + Journal.f(f.b[0]) + fmt(", z = %.3f", f.t[2]), f.p[2]); } }
        List<double[]> B = new ArrayList<>();
        for (int side = 0; side < 2; side++) {
            final int sd = side; int[] z = where(x, v -> sd == 0 ? v < c : v >= c); double[] yz = at(y, z), xz = at(x, z); if (M.stdev(yz) == 0) continue; double pc = M.median(xz); PResult f = rdtry(yz, xz, pc, Opts.none());
            if (f != null) { B.add(new double[] {pc, f.b[0], f.ci[2][0], f.ci[2][1]}); Journal.t(T, "Placebo cutoff at " + Journal.f(pc), "No jump", "b = " + Journal.f(f.b[0]) + fmt(", z = %.3f", f.t[2]), f.p[2]); }
        }
        int[] z = where(x, v -> Math.abs(v - c) >= 0.1 * h); Opts s1 = q.copy().set("h", h); if (fz) s1.set("fuzzy", at(o.vec("fuzzy"), z)); PResult f = rdtry(at(y, z), at(x, z), c, s1);
        if (f != null) Journal.t(T, "Donut: nothing within " + Journal.f(0.1 * h) + " of the cutoff", "No jump", "b = " + Journal.f(f.b[0]) + fmt(", z = %.3f", f.t[2]), f.p[2]);
        P.add("Tests of the assumptions", T, "l", "l", "r", "r"); P.note("Conventional estimates, with standard errors in parentheses; robust bias-corrected 95% confidence intervals in brackets and stars from the robust p-values (Calonico, Cattaneo and Titiunik 2014).");
        double mx = M.max(y); int cm = 0; for (double v : y) if (v == mx) cm++; double w = (double) cm / y.length; if (w > 0.1 && M.unique(y).length > 10) P.note(fmt("%.1f%% of the observations have the largest value of %s (%s).", 100 * w, Journal.v(yn), Journal.g(mx)));
        Study S = new Study("rdd", P, r); stats(S, new String[] {yn, xn}, y, x); if (fz) stats(S, new String[] {tr}, o.vec("fuzzy"));
        // (a) binned means and cubic fits
        Fig a = new Fig("(a) Outcome and cutoff", xn, yn); List<Double> yy = new ArrayList<>();
        for (int side = 0; side < 2; side++) {
            final int sd = side; int[] k = where(x, v -> sd == 0 ? v < c : v >= c); double[] xz = at(x, k), yz = at(y, k); double[][] bb = eqbins(xz, yz, 15); a.dots(bb[0], bb[1], BLUE, 6); for (double v : bb[1]) yy.add(v);
            double sc = M.maxAbs(Studies2.center0(xz, c)); double[] u = M.scale(Studies2.center0(xz, c), 1 / sc); double[] gg = M.linspace(M.min(u), M.max(u), 60);
            PResult ff = Reg.ols(yz, M.hcat(M.column(u), M.column(M.sq(u)), M.column(M.times(M.sq(u), u)))); if (ff.b.length == 4) { double[] gx = new double[60], gv = new double[60]; for (int i = 0; i < 60; i++) { double g = gg[i]; gv[i] = ff.b[0] * g + ff.b[1] * g * g + ff.b[2] * g * g * g + ff.b[3]; gx[i] = g * sc + c; yy.add(gv[i]); } a.line(gx, gv, ORANGE, 1, 2f); }
        }
        double[] ry = rng(yy.stream().mapToDouble(Double::doubleValue).toArray()); a.vline(c, ry); a.lim(new double[] {M.min(x), M.max(x)}, ry);
        // (b) density histogram
        double bw = (M.max(x) - M.min(x)) / 40; int lo = (int) Math.ceil((c - M.min(x)) / bw), hi = (int) Math.ceil((M.max(x) - c) / bw + 1e-9); double[] ed = new double[lo + hi + 1]; for (int i = 0; i <= lo + hi; i++) ed[i] = c + bw * (i - lo);
        double[] fr = new double[ed.length - 1]; for (int i = 0; i + 1 < ed.length; i++) { int cnt = 0; for (double v : x) if (v >= ed[i] && v < ed[i + 1]) cnt++; fr[i] = cnt / (x.length * bw); } double fm = M.max(fr) * 1.12;
        Fig b = new Fig("(b) Density of " + Journal.v(xn), xn, "Density"); b.bars(Arrays.copyOf(ed, fr.length), fr, bw * 0.92, PALE); b.vline(c, new double[] {0, fm}); b.lim(new double[] {ed[0], ed[ed.length - 1]}, new double[] {0, fm});
        // (c) by bandwidth
        List<double[]> E = new ArrayList<>(); for (double i : new double[] {0.5, 0.75, 1, 1.25, 1.5, 1.75, 2}) { PResult s = rdtry(y, x, c, q.copy().set("h", i * h)); if (s != null) E.add(new double[] {i * h, s.b[0], s.ci[2][0], s.ci[2][1]}); }
        double[][] Em = E.toArray(new double[0][]); double[] v = {0.4 * h, 2.1 * h}; Fig cc = new Fig("(c) Estimate by bandwidth", "Bandwidth", "Effect"); cc.hline(0, v);
        cc.seg(M.col(Em, 0), M.col(Em, 2), M.col(Em, 0), M.col(Em, 3), BLUE, 2f); cc.dots(M.col(Em, 0), M.col(Em, 1), BLUE, 7); cc.lim(v, rng(dv(0), M.col(Em, 2), M.col(Em, 3)));
        // (d) true and placebo cutoffs
        B.add(new double[] {c, r.b[0], r.ci[2][0], r.ci[2][1]}); double[][] Bm = B.toArray(new double[0][]); double dd = M.max(M.col(Bm, 0)) - M.min(M.col(Bm, 0)); if (dd == 0) dd = 1;
        double[] vv = {M.min(M.col(Bm, 0)) - 0.2 * dd, M.max(M.col(Bm, 0)) + 0.2 * dd}; Fig dg = new Fig("(d) True (orange) and placebo cutoffs", "Cutoff", "Effect"); dg.hline(0, vv);
        dg.seg(M.col(Bm, 0), M.col(Bm, 2), M.col(Bm, 0), M.col(Bm, 3), BLUE, 2f); int li = Bm.length - 1; dg.dots(Arrays.copyOf(M.col(Bm, 0), li), Arrays.copyOf(M.col(Bm, 1), li), BLUE, 7); dg.dots(new double[] {c}, new double[] {r.b[0]}, ORANGE, 9);
        dg.lim(vv, rng(dv(0), M.col(Bm, 2), M.col(Bm, 3)));
        S.figure = Fig.figure(P.title, 2, 2, a, b, cc, dg);
        S.caption = "(a) Binned means of " + Journal.v(yn) + " and cubic fits on each side of the cutoff. (b) Density of " + Journal.v(xn) + ". (c) Estimates for bandwidths from half to twice the main one. (d) Estimates at the true and placebo cutoffs. Bars are robust 95% confidence intervals.";
        S.extra.put("h", h); S.extra.put("density", m); return S;
    }
    static double[] center0(double[] x, double c) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] - c; return z; }

    // ------------------------------------------------------------------ synthetic control
    static Study scm(double[] y, double[] id, double[] t, double unit, double start, Opts o) {
        double[][] X = o.mat("predictors"); String[] L = labels(o, 3, "Y", "Unit", "Time"); String yn = L[0]; String[] xn = o.has("prednames") ? o.names("prednames") : null;
        Map<Double, String> lab = new HashMap<>(); if (o.get("unitnames") instanceof String[] un) { double[] u = M.unique(id); for (int i = 0; i < u.length && i < un.length; i++) lab.put(u[i], un[i]); }
        Scm r = Scm.scm(y, id, t, unit, start, X, Opts.none()); int[] pre = where(r.time, v -> v < start), po = where(r.time, v -> v >= start); int J = r.donors.length, np = pre.length; boolean pl = r.pgap != null;
        String[] nm = new String[J]; for (int j = 0; j < J; j++) nm[j] = lab.getOrDefault(r.donors[j], Journal.g(r.donors[j])); String un = lab.getOrDefault(unit, Journal.g(unit));
        Journal P = new Journal("Synthetic control estimates: effect on " + Journal.v(yn), "effect_t = Y1_t - sum of w_j*Yj_t, with w_j >= 0 and sum of w_j = 1");
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Statistic", "Value"}); T.add(new String[] {"Average effect after the start", Journal.f(r.att)}); T.add(new String[] {"Effect, % of the synthetic outcome", fmt("%.1f", 100 * r.att / M.mean(at(r.y0, po)))});
        T.add(new String[] {"RMSPE before the start", Journal.f(r.rmspe[0])}); T.add(new String[] {"RMSPE after the start", Journal.f(r.rmspe[1])}); T.add(new String[] {"Ratio of RMSPE, after/before", f3(r.ratio)});
        T.add(new String[] {"Placebo p-value", Journal.p(r.p)}); T.add(new String[] {"Periods before the start", String.valueOf(np)}); T.add(new String[] {"Periods after the start", String.valueOf(po.length)}); T.add(new String[] {"Donor units", String.valueOf(J)});
        P.add("Estimates", T, "l", "r");
        Integer[] k = new Integer[J]; for (int j = 0; j < J; j++) k[j] = j; Arrays.sort(k, (a, b) -> Double.compare(r.w[b], r.w[a])); List<Integer> kw = new ArrayList<>(); for (int j : k) if (r.w[j] > 0) kw.add(j);
        T = new ArrayList<>(); T.add(new String[] {"Donor", "Weight"}); for (int j : kw) T.add(new String[] {Journal.v(nm[j]), f3(r.w[j])}); P.add("Donor weights", T, "l", "r");
        T = new ArrayList<>(); T.add(new String[] {"Predictor", "Treated", "Synthetic", "Donor mean"}); String[] bn;
        if (X == null) { bn = new String[np]; for (int i = 0; i < np; i++) bn[i] = Journal.v(yn) + " " + Journal.g(r.time[pre[i]]); } else { bn = new String[M.cols(X) + 1]; for (int i = 0; i < M.cols(X); i++) bn[i] = Journal.nm(xn != null && i < xn.length ? xn[i] : "x" + (i + 1)); bn[bn.length - 1] = Journal.v(yn) + " (mean before)"; }
        for (int j = 0; j < bn.length && j < r.balance.length; j++) T.add(new String[] {bn[j], Journal.f(r.balance[j][0]), Journal.f(r.balance[j][1]), Journal.f(r.balance[j][2])}); P.add("Balance before the start", T, "l", "r", "r", "r");
        T = new ArrayList<>(); T.add(new String[] {"Period", "Treated", "Synthetic", "Effect", "Placebo p-value"});
        for (int j : po) { double q = Double.NaN; if (pl) { int c = 0; for (int a = 0; a < J; a++) if (Math.abs(r.pgap[j][a]) >= Math.abs(r.gap[j])) c++; q = (1.0 + c) / (1 + J); } T.add(new String[] {Journal.g(r.time[j]), Journal.f(r.y1[j]), Journal.f(r.y0[j]), Journal.f(r.gap[j]), Journal.p(q)}); }
        P.add("Effect in each period", T, "l", "r", "r", "r", "r"); T = Journal.th();
        if (pl) {
            int c = 0; for (double v : r.pratio) if (v >= r.ratio) c++; Journal.t(T, "Placebo treatment for each donor", "No effect", fmt("rank %d of %d", 1 + c, J + 1), r.p);
            List<Integer> good = new ArrayList<>(); for (int a = 0; a < J; a++) { double s = 0; for (int i : pre) s += r.pgap[i][a] * r.pgap[i][a]; if (Math.sqrt(s / np) <= 2 * r.rmspe[0]) good.add(a); }
            int q = 1; for (int a : good) if (r.pratio[a] >= r.ratio) q++; Journal.t(T, fmt("Same, %d donors with a good fit", good.size()), "No effect", fmt("rank %d of %d", q, good.size() + 1), (double) q / (1 + good.size()));
        }
        if (np >= 4) { double fk = r.time[pre[np / 2]]; int[] z = where(t, v -> v < start); try { Scm s = Scm.scm(at(y, z), at(id, z), at(t, z), unit, fk, at(X, z), Opts.none()); Journal.t(T, "Placebo start in " + Journal.g(fk), "Placebo effect is zero", "effect = " + Journal.f(s.att), s.p); } catch (RuntimeException ex) { } }
        List<Double> Lo = new ArrayList<>(); List<double[]> G = new ArrayList<>();
        for (int j : kw) { final double dj = r.donors[j]; int[] z = where(id, v -> v != dj); try { Scm s = Scm.scm(at(y, z), at(id, z), at(t, z), unit, start, at(X, z), Opts.of("placebo", false)); Lo.add(s.att); G.add(s.y0); } catch (RuntimeException ex) { } }
        if (!Lo.isEmpty()) T.add(new String[] {"Leave one donor out", "Range of the average effect", "[" + Journal.f(Collections.min(Lo)) + ", " + Journal.f(Collections.max(Lo)) + "]", ""});
        T.add(new String[] {"Fit before the start", "RMSPE / std. dev.", f3(r.rmspe[0] / M.stdev(at(r.y1, pre))), ""}); P.add("Tests of the assumptions", T, "l", "l", "r", "r");
        P.note("Treated unit: " + Journal.v(un) + "; start: " + Journal.g(start) + ". Placebo p-values are ranks of the RMSPE ratio among the donors. Good fit: RMSPE before the start at most twice that of the treated unit.");
        Study S = new Study("scm", P, null); S.synth = r; S.names = new String[] {"ATT"}; S.b = new double[] {r.att}; S.extra.put("time", r.time); S.extra.put("treated", r.y1); S.extra.put("synthetic", r.y0); S.extra.put("weights", r.w); S.extra.put("donors", r.donors);
        stats(S, new String[] {yn}, y); if (X != null) statsX(S, xn != null ? xn : new String[] {"x1", "x2", "x3", "x4", "x5", "x6"}, X);
        double[] u = r.time; double v = (u[po[0]] + u[po[0] - 1]) / 2; double[] xr = {M.min(u), M.max(u)}; String tl = L[2];
        Fig a = new Fig("(a) Treated and synthetic unit", tl, yn); a.line(u, r.y1, ORANGE, 1, 2f); a.line(u, r.y0, BLUE, 2, 2f); double[] q = up(rng(r.y1, r.y0), 0.12); a.vline(v, q); a.lim(xr, q).years();
        Fig b = new Fig("(b) Effect (orange), placebos (grey)", tl, "Effect"); double[] all = r.gap.clone();
        if (pl) for (int j = 0; j < J; j++) { double[] gj = M.col(r.pgap, j); b.line(u, gj, LIGHT, 1, 1f); all = M.concat(all, gj); }
        b.hline(0, xr); b.line(u, r.gap, ORANGE, 1, 2.5f); q = rng(all); b.vline(v, q); b.lim(xr, q).years();
        Fig c = new Fig("(c) Leave one donor out (grey)", tl, yn); double[] al2 = M.concat(r.y1, r.y0); for (double[] gj : G) { c.line(u, gj, LIGHT, 1, 1f); al2 = M.concat(al2, gj); }
        c.line(u, r.y1, ORANGE, 1, 2f); c.line(u, r.y0, BLUE, 2, 2f); q = rng(al2); c.vline(v, q); c.lim(xr, q).years();
        List<Fig> F = new ArrayList<>(List.of(a, b, c));
        if (pl) { double[] qq = M.concat(r.pratio, new double[] {r.ratio}); Integer[] kk = new Integer[J + 1]; for (int i = 0; i <= J; i++) kk[i] = i; Arrays.sort(kk, Comparator.comparingDouble(i -> qq[i]));
            double[] sx = new double[J + 1], sy = new double[J + 1]; int zt = 0; for (int i = 0; i <= J; i++) { sx[i] = qq[kk[i]]; sy[i] = i + 1; if (kk[i] == J) zt = i; }
            Fig d = new Fig("(d) RMSPE ratio, treated in orange", "RMSPE after / before", "Rank"); d.dots(sx, sy, BLUE, 6); d.dots(new double[] {sx[zt]}, new double[] {sy[zt]}, ORANGE, 9); d.lim(new double[] {0, M.max(sx) * 1.08}, new double[] {0, J + 2}); F.add(d); }
        S.figure = Fig.figure(P.title, 2, 2, F.toArray(new Fig[0])).key("Treated", ORANGE, "solid", 2f).key("Synthetic", BLUE, "dash", 2f).key("Placebos, leave one out", LIGHT, "solid", 1.5f);
        S.caption = "(a) " + Journal.v(yn) + " in the treated and the synthetic unit. (b) Gap for the treated unit and for each donor as a placebo. (c) Synthetic unit when each donor with a weight is left out. (d) Ratio of RMSPE after to before the start for all units.";
        return S;
    }

    // ------------------------------------------------------------------ residual tests
    static List<String[]> resid(List<String[]> T, PResult r, int[] lags, boolean ts) {
        Reg.Diag D = Reg.diag(r, 1); int k = r.b.length - 1;
        Journal.t(T, "Heteroskedasticity (Breusch-Pagan)", "Constant error variance", fmt("chi2(%d) = %.3f", k, D.bp[0]), D.bp[1]); Journal.t(T, "Heteroskedasticity (White)", "Constant error variance", fmt("chi2 = %.3f", D.white[0]), D.white[1]);
        if (ts) { Journal.t(T, "Autocorrelation (Durbin-Watson)", "No autocorrelation", fmt("d = %.3f", D.dw), Double.NaN); for (int l : lags) { Reg.Diag E = Reg.diag(r, l); Journal.t(T, fmt("Autocorrelation (Breusch-Godfrey, %d lag%s)", l, l == 1 ? "" : "s"), "No autocorrelation", fmt("chi2(%d) = %.3f", l, E.bg[0]), E.bg[1]); } }
        else { Journal.t(T, "Functional form (Ramsey RESET)", "No omitted powers", fmt("F = %.3f", D.reset[0]), D.reset[1]); if (k > 1) Journal.t(T, "Multicollinearity (largest VIF)", "", fmt("%.2f", M.max(D.vif)), Double.NaN); }
        Journal.t(T, "Normality (Jarque-Bera)", "Normal errors", fmt("chi2(2) = %.3f", D.jb[0]), D.jb[1]); return T;
    }
    /** The tests that hold with sampling weights: a robust RESET and the largest variance inflation factor. */
    static List<String[]> residw(List<String[]> T, PResult r, double[] wt, Opts o) {
        List<Integer> jc = new ArrayList<>(); for (int j = 0; j < r.names.length; j++) if (!r.names[j].equals("_cons")) jc.add(j); double[][] X = M.cols(r.X, jc.stream().mapToInt(Integer::intValue).toArray()); int k = M.cols(X), n = r.y.length;
        double m = Wt.mean(r.yhat, wt), sd = Wt.stdev(r.yhat, wt); double[] f2 = new double[n], f3 = new double[n]; for (int i = 0; i < n; i++) { double f = (r.yhat[i] - m) / sd; f2[i] = f * f; f3[i] = f * f * f; }
        if (n > k + 3 && sd > 0) { PResult a = Reg.ols(r.y, M.hcat(X, M.column(f2), M.column(f3)), vce(o, null)); List<Integer> jj = new ArrayList<>(); for (String s : new String[] {"x" + (k + 1), "x" + (k + 2)}) { int i = a.index(s); if (i >= 0) jj.add(i); }
            if (!jj.isEmpty() && jj.size() <= a.df) { Reg.Wald w = Reg.test(a, jj.stream().mapToInt(Integer::intValue).toArray()); Journal.t(T, "Functional form (Ramsey RESET, robust)", "No omitted powers", fmt("F(%d, %d) = %.3f", (int) w.df1, (int) w.df2, w.stat), w.p); } }
        vif(T, X, wt); return T;
    }
    static void vif(List<String[]> T, double[][] X, double[] wt) {
        int k = M.cols(X); if (k < 2) return; double v = 1; for (int j = 0; j < k; j++) { final int jj = j; v = Math.max(v, 1 / (1 - Reg.ols(M.col(X, j), M.cols(X, java.util.stream.IntStream.range(0, k).filter(i -> i != jj).toArray()), Opts.of("weights", wt)).r2)); }
        Journal.t(T, "Multicollinearity (largest VIF)", "", fmt("%.2f", v), Double.NaN);
    }
    static int[] sample(int n) { if (n <= 3000) return M.range(0, n); int[] k = new int[3000]; for (int i = 0; i < 3000; i++) k[i] = (int) Math.round(i * (n - 1) / 2999.0); return k; }

    // ------------------------------------------------------------------ regression
    static Study reg(double[] y, double[][] X, Opts o) {
        int kx = M.cols(X); String[] L = labels(o, 1 + kx, "Y"); String yn = L[0]; String[] xn = range(L, 1, 1 + kx);
        PResult r = Reg.ols(y, X, vce(o, xn)); Journal P = Journal.single(r, "Linear regression: " + Journal.v(yn), eq(yn, xn)); double[] wt = Wt.of(o, y.length); P.tests(wt == null ? resid(Journal.th(), r, new int[] {1}, false) : residw(Journal.th(), r, wt, o));
        Study S = new Study("reg", P, r); S.wt = wt; stats(S, new String[] {yn}, y); statsX(S, xn, X);
        double[] f = r.yhat; int[] k = sample(f.length); double[] v = rng(f);
        Fig a = new Fig("(a) Observed and fitted values", "Fitted value", yn); a.dots(at(f, k), at(y, k), BLUE, 4); a.line(v, v, ORANGE, 1, 2f); a.lim(v, rng(y, f));
        Fig b = new Fig("(b) Residuals", "Fitted value", "Residual"); b.dots(at(f, k), at(r.e, k), BLUE, 4); b.line(v, dv(0, 0), ORANGE, 1, 2f); b.lim(v, rng(r.e));
        S.figure = Fig.figure(P.title, 1, 2, a, b); S.caption = "(a) Observed against fitted values of " + Journal.v(yn) + ". (b) Residuals against fitted values."; return S;
    }

    // ------------------------------------------------------------------ interrupted time series
    static Study its(double[] y0, double[] x0, double s, Opts o) {
        String[] L = labels(o, 1, "Y", "Time"); String yn = L[0]; int n = y0.length; Integer[] k = new Integer[n]; for (int i = 0; i < n; i++) k[i] = i; Arrays.sort(k, Comparator.comparingDouble(i -> x0[i]));
        double[] y = new double[n], x = new double[n]; for (int i = 0; i < n; i++) { y[i] = y0[k[i]]; x[i] = x0[k[i]]; } if (M.unique(x).length < n) throw new IllegalArgumentException("PoliAn its: there must be one row for each period.");
        if (s <= x[0] || s > x[n - 1]) throw new IllegalArgumentException("PoliAn its: the start is not inside the period covered by the time variable.");
        double[] z = new double[n], d = new double[n], w = new double[n]; for (int i = 0; i < n; i++) { z[i] = x[i] - x[0] + 1; d[i] = x[i] >= s ? 1 : 0; w[i] = d[i] * (x[i] - s + 1); }
        String[] nm = {"Time", "Post", "TimeAfter"}; Opts q = vce(o, nm); PResult r = Reg.ols(y, M.hcat(M.column(z), M.column(d), M.column(w)), q); r.title = "Interrupted time series (segmented regression)";
        Journal P = Journal.single(r, "Interrupted time series (segmented regression): " + Journal.v(yn), yn + "_t = b0 + b1*Time_t + b2*Post_t + b3*TimeAfter_t + e_t,   Post = 1 from " + L[1] + " = " + Journal.g(s));
        List<String[]> T = resid(Journal.th(), r, new int[] {1, 4}, true); int np = 0; for (double v : d) if (v == 0) np++;
        if (np >= 12) { int f = np / 2 + 1; double[] kk = new double[np], h = new double[np], hz = new double[np]; for (int i = 0; i < np; i++) { kk[i] = z[i]; h[i] = i + 1 >= f ? 1 : 0; hz[i] = h[i] * (i + 1 - f + 1); }
            PResult s2 = Reg.ols(Arrays.copyOf(y, np), M.hcat(M.column(kk), M.column(h), M.column(hz)), vce(o, null)); Reg.Wald wt = Reg.test(s2, 1, 2);
            Journal.t(T, "Placebo start at time " + Journal.g(z[f - 1]), "No change in level or trend", fmt("F(%d, %d) = %.3f", (int) wt.df1, (int) wt.df2, wt.stat), wt.p); }
        Reg.Wald wt = Reg.test(r, 1, 2); Journal.t(T, "Change in level and trend", "No change at the start", fmt("F(%d, %d) = %.3f", (int) wt.df1, (int) wt.df2, wt.stat), wt.p); P.tests(T);
        Study S = new Study("its", P, r); stats(S, new String[] {yn}, y); S.extra.put("time", z);
        int[] i0 = where(d, v -> v == 0), i1 = where(d, v -> v == 1); double[] cf = new double[i1.length]; for (int i = 0; i < i1.length; i++) cf[i] = r.b[3] + r.b[0] * z[i1[i]];
        Fig a = new Fig("(a) Observed and fitted", "Time", yn); a.dots(z, y, GREY, 4); a.line(at(z, i0), at(r.yhat, i0), BLUE, 1, 2f); a.line(at(z, i1), at(r.yhat, i1), ORANGE, 1, 2f); a.line(at(z, i1), cf, BLUE, 2, 2f);
        a.lim(new double[] {z[0], z[n - 1]}, up(rng(y, cf), 0.1));
        double[] e = center(r.e, null); int Lg = Math.min(20, n / 4); double[] ac = new double[Lg], lg = new double[Lg]; double ss = M.dot(e, e); for (int l = 1; l <= Lg; l++) { double c = 0; for (int i = l; i < n; i++) c += e[i] * e[i - l]; ac[l - 1] = c / ss; lg[l - 1] = l; }
        double bb = 1.96 / Math.sqrt(n); double[] v = {0.3, Lg + 0.7}; Fig b = new Fig("(b) Autocorrelation of the residuals", "Lag", "Autocorrelation"); b.hline(0, v); b.line(v, dv(bb, bb), GREY, 3, 1f); b.line(v, dv(-bb, -bb), GREY, 3, 1f);
        b.seg(lg, new double[Lg], lg, ac, BLUE, 3f); b.dots(lg, ac, BLUE, 5); b.lim(v, rng(M.concat(ac, dv(bb, -bb))));
        S.figure = Fig.figure(P.title, 1, 2, a, b).key("Observed", GREY, "dot", 3f).key("Fitted before", BLUE, "solid", 2f).key("Fitted after", ORANGE, "solid", 2f).key("Earlier trend continued", BLUE, "dash", 2f);
        S.caption = "(a) " + Journal.v(yn) + " with the fitted segments and the earlier trend continued. (b) Autocorrelation of the residuals with 95% limits."; S.fitted = r.yhat; return S;
    }

    // ------------------------------------------------------------------ logit and probit
    static Study binary(double[] y, double[][] X, Opts o, String kind) {
        int kx = M.cols(X); String[] L = labels(o, 1 + kx, "Y"); String yn = L[0]; String[] xn = range(L, 1, 1 + kx); Opts q = Opts.of("names", xn); if (o.has("robust")) q.set("vce", "robust"); if (o.has("cluster")) q.set("cluster", o.vec("cluster")); double[] wt = Wt.of(o, y.length), w1 = Wt.orOnes(wt, y.length); q.set("weights", wt);
        PResult r = Binary.fit(y, X, q, kind); Journal P = Journal.single(r, (kind.equals("logit") ? "Logit" : "Probit") + " estimates: " + Journal.v(yn), kind.equals("logit") ? "Pr(" + yn + " = 1 | X) = exp(Xb) / (1 + exp(Xb))" : "Pr(" + yn + " = 1 | X) = Phi(Xb)");
        int n = y.length, K = r.b.length; double[] h = r.phat; List<String[]> T = Journal.th();
        if (K == kx + 1) {
            double[][] Z = M.hcat(X, M.column(M.ones(n))); double[] xb = M.mul(Z, r.b), f = new double[n], gg = new double[n];
            for (int i = 0; i < n; i++) { if (kind.equals("logit")) { f[i] = h[i] * (1 - h[i]); gg[i] = f[i] * (1 - 2 * h[i]); } else { f[i] = Dist.dnorm(xb[i]); gg[i] = -xb[i] * f[i]; } }
            List<String[]> A = new ArrayList<>(); A.add(new String[] {"Variable", "dP/dx", "Std. error", "95% conf. interval", "p-value"}); double mf = Wt.mean(f, wt); double[] gz = M.tmul(Z, wt == null ? gg : M.times(gg, wt));
            for (int j = 0; j < K - 1; j++) { double[] G = M.scale(gz, r.b[j] / n); G[j] += mf; double b = r.b[j] * mf, s = Math.sqrt(M.dot(G, M.mul(r.V, G))), p = 2 * Dist.qnormUpper(Math.abs(b / s));
                A.add(new String[] {Journal.nm(r.names[j]), Journal.f(b) + Journal.star(p), Journal.f(s, b), "[" + Journal.f(b - 1.959964 * s, b) + ", " + Journal.f(b + 1.959964 * s, b) + "]", Journal.p(p)}); }
            P.add("Average marginal effects", A, "l", "c", "c", "c", "c");
        }
        double m = M.mean(y), Ll = 0; double[] e = new double[n]; for (int i = 0; i < n; i++) { e[i] = Math.max(Math.min(h[i], 1 - 1e-12), 1e-12); Ll += y[i] * Math.log(e[i]) + (1 - y[i]) * Math.log(1 - e[i]); }
        double L0 = n * (m * Math.log(m) + (1 - m) * Math.log(1 - m)), w = 2 * (Ll - L0);
        if (wt != null) { Reg.Wald wd = Reg.test(r, java.util.stream.IntStream.range(0, K).filter(i -> !r.names[i].equals("_cons")).toArray()); Journal.t(T, "Joint significance (Wald)", "All slopes zero", fmt("chi2(%d) = %.3f", (int) wd.df1, wd.stat), wd.p); }
        else Journal.t(T, "Joint significance (likelihood ratio)", "All slopes zero", fmt("chi2(%d) = %.3f", K - 1, w), Dist.chi2Upper(Math.max(w, 0), K - 1));
        double[] xl = new double[n]; for (int i = 0; i < n; i++) xl[i] = kind.equals("logit") ? Math.log(e[i] / (1 - e[i])) : Dist.invnorm(e[i]);
        PResult s = Binary.fit(y, M.hcat(M.column(xl), M.column(M.sq(xl))), wt == null ? null : q.without("names"), kind); Journal.t(T, "Specification (link test)", "No squared term", fmt("z = %.3f", s.t[1]), s.p[1]);
        Integer[] ix = new Integer[n]; for (int i = 0; i < n; i++) ix[i] = i; Arrays.sort(ix, Comparator.comparingDouble(i -> h[i])); int[] gq = new int[n]; for (int j = 0; j < n; j++) { gq[j] = (int) Math.ceil((j + 1) * 10.0 / n); if (j > 0 && h[ix[j]] == h[ix[j - 1]]) gq[j] = gq[j - 1]; }
        List<double[]> Bq = new ArrayList<>(); double hl = 0; int j0 = 0; while (j0 < n) { int j1 = j0; while (j1 + 1 < n && gq[j1 + 1] == gq[j0]) j1++; double a1 = 0, a2 = 0, c = 0; for (int j = j0; j <= j1; j++) { double wi = w1[ix[j]]; a1 += wi * h[ix[j]]; a2 += wi * y[ix[j]]; c += wi; } a1 /= c; a2 /= c; Bq.add(new double[] {a1, a2, c}); hl += c * (a2 - a1) * (a2 - a1) / (a1 * (1 - a1)); j0 = j1 + 1; }
        int kk = Bq.size() - 2; if (kk > 0 && wt == null) Journal.t(T, "Goodness of fit (Hosmer-Lemeshow)", "Predicted = observed", fmt("chi2(%d) = %.3f", kk, hl), Dist.chi2Upper(hl, kk));
        double n1 = M.dot(y, w1); List<Double> tp = new ArrayList<>(List.of(0.0)), fp = new ArrayList<>(List.of(0.0)); double ct = 0, cf = 0;
        for (int j = n - 1; j >= 0; j--) { double v = y[ix[j]], wi = w1[ix[j]]; ct += wi * v; cf += wi * (1 - v); if (j == 0 || h[ix[j - 1]] != h[ix[j]]) { tp.add(ct / n1); fp.add(cf / (n - n1)); } }
        double auc = 0; for (int i = 1; i < tp.size(); i++) auc += (fp.get(i) - fp.get(i - 1)) * (tp.get(i) + tp.get(i - 1)) / 2;
        Journal.t(T, "Area under the ROC curve", "", f3(auc), Double.NaN); double cc = 0; for (int i = 0; i < n; i++) if ((h[i] >= 0.5) == (y[i] == 1)) cc += w1[i]; Journal.t(T, "Correctly classified at 0.5", "", fmt("%.1f%%", 100.0 * cc / n), Double.NaN);
        if (wt != null) vif(T, X, wt); else if (kx > 1) { Reg.Diag D = Reg.diag(Reg.ols(y, X), 1); Journal.t(T, "Multicollinearity (largest VIF)", "", fmt("%.2f", M.max(D.vif)), Double.NaN); }
        P.tests(T); Study S = new Study(kind, P, r); S.wt = wt; S.fitted = h; stats(S, new String[] {yn}, y); statsX(S, xn, X);
        Fig a = new Fig(fmt("(a) ROC curve, area = %.3f", auc), "1 - specificity", "Sensitivity"); a.line(dv(0, 1), dv(0, 1), GREY, 3, 1f); a.line(fp.stream().mapToDouble(Double::doubleValue).toArray(), tp.stream().mapToDouble(Double::doubleValue).toArray(), BLUE, 1, 2f); a.lim(dv(0, 1), dv(0, 1.02));
        double[][] Bm = Bq.toArray(new double[0][]); double top = Math.min(1, Math.max(M.max(M.col(Bm, 0)), M.max(M.col(Bm, 1))) * 1.1); Fig b = new Fig("(b) Observed and predicted by tenth", "Mean predicted probability", "Share with " + Journal.v(yn) + " = 1");
        b.line(dv(0, top), dv(0, top), ORANGE, 1, 1f); b.dots(M.col(Bm, 0), M.col(Bm, 1), BLUE, 8); b.lim(dv(0, top), dv(0, top));
        S.figure = Fig.figure(P.title, 1, 2, a, b); S.caption = "(a) ROC curve. (b) Observed share against mean predicted probability in ten groups of the predicted probability."; S.extra.put("auc", auc); return S;
    }

    // ------------------------------------------------------------------ panel data
    static Study panel(double[] y, double[][] X, double[] id, double[] t, Opts o, String model) {
        int kx = M.cols(X); String[] L = labels(o, 1 + kx, "Y"); String yn = L[0]; String[] xn = range(L, 1, 1 + kx); boolean ft = o.bool("timeeffects", false);
        Opts q = Opts.of("names", xn, "model", model, "time", ft); if (o.has("cluster")) q.set("cluster", o.vec("cluster")); else if (o.has("robust") || o.bool("clustered", false)) q.set("vce", "cluster"); double[] wt = Wt.of(o, y.length); q.set("weights", wt);
        PResult r = Panel.panel(y, X, id, t, q); String ttl = switch (model) { case "fe" -> "Fixed effects"; case "re" -> "Random effects"; default -> "First differences"; };
        String eqt = model.equals("fd") ? "D." + yn + " = b*D.X + D.u" : model.equals("fe") ? yn + "_it = a_i + b*X_it + u_it" : yn + "_it = b0 + b*X_it + a_i + u_it";
        Journal P = Journal.single(r, ttl + " estimates: " + Journal.v(yn), eqt + ", X = (" + String.join(", ", xn) + ")"); List<String[]> T = Journal.th(); int n = y.length; double[] u = M.unique(t); int K = u.length; int[] g = M.gid(id);
        PResult f = wt != null ? r : Panel.panel(y, X, id, t, Opts.of("names", xn, "model", "fe", "time", ft));
        if (!model.equals("fd") && wt == null) { PResult re = Panel.panel(y, X, id, t, Opts.of("names", xn, "model", "re", "time", ft)); double[] H = haus(f, re); if (H[0] < 0) T.add(new String[] {"Hausman", "Random effects consistent", "negative", ""}); else Journal.t(T, "Hausman", "Random effects consistent", fmt("chi2(%d) = %.3f", (int) H[1], H[0]), H[2]); }
        if (!ft && K > 2 && K <= 40 && !model.equals("fd")) {
            List<double[]> D = new ArrayList<>(); String[] cn = new String[K - 1]; for (int i = 1; i < K; i++) { final double ui = u[i]; double[] w = new double[n]; for (int j = 0; j < n; j++) w[j] = t[j] == ui ? 1 : 0; D.add(w); cn[i - 1] = "T" + (i + 1); }
            PResult z = Panel.panel(y, M.hcat(X, cols(D)), id, t, Opts.of("names", concat(xn, cn), "vce", "cluster", "cluster", wt == null ? null : o.vec("cluster"), "weights", wt)); List<Integer> jj = new ArrayList<>(); for (String c : cn) { int i = z.index(c); if (i >= 0) jj.add(i); }
            if (!jj.isEmpty()) { Reg.Wald w = Reg.test(z, jj.stream().mapToInt(Integer::intValue).toArray()); Journal.t(T, "Period effects", "All period effects zero", fmt("F(%d, %d) = %.3f", (int) w.df1, (int) w.df2, w.stat), w.p); }
        }
        if (K > 2 && wt == null) { int[][] pr = pairs(g, t); int[] a1 = pr[0], a0 = pr[1]; double[][] A = new double[a1.length][kx]; double[] dy = new double[a1.length]; for (int j = 0; j < a1.length; j++) { dy[j] = y[a1[j]] - y[a0[j]]; for (int c = 0; c < kx; c++) A[j][c] = X[a1[j]][c] - X[a0[j]][c]; }
            if (ft) { List<double[]> D = new ArrayList<>(); for (int i = 2; i < K; i++) { double ui = u[i]; double[] w = new double[a1.length]; for (int j = 0; j < a1.length; j++) w[j] = t[a1[j]] == ui ? 1 : 0; D.add(w); } A = M.hcat(A, cols(D)); }
            String[] wr = wooldridge(dy, A, a1, a0, g, n); if (!wr[2].equals("too few obs.")) T.add(wr); }
        PResult s = Reg.ols(M.sq(f.e), X); double w = n * s.r2; if (wt == null) Journal.t(T, "Heteroskedasticity (Breusch-Pagan)", "Constant error variance", fmt("chi2(%d) = %.3f", kx, w), Dist.chi2Upper(Math.max(w, 0), kx));
        int N = Reg.max(g) + 1;
        if (n == N * K && K > 2 && N > 2 && wt == null) { int[] tt = M.gid(t); double[][] E = new double[K][N]; for (int i = 0; i < n; i++) E[tt[i]][g[i]] = f.e[i]; double[] cn = new double[N]; boolean ok = true; for (int a = 0; a < N; a++) { double ss = 0; for (int b = 0; b < K; b++) ss += E[b][a] * E[b][a]; cn[a] = Math.sqrt(ss); if (cn[a] <= 1e-10) ok = false; }
            if (ok) { double tot = 0; for (int b = 0; b < K; b++) { double rs = 0; for (int a = 0; a < N; a++) rs += E[b][a] / cn[a]; tot += rs * rs; } double cd = Math.sqrt(2.0 * K / (N * (N - 1.0))) * (tot - N) / 2; Journal.t(T, "Cross-section (Pesaran CD)", "Independent units", fmt("z = %.3f", cd), 2 * Dist.qnormUpper(Math.abs(cd))); } }
        P.tests(T); Study S = new Study(model, P, r); S.wt = wt; stats(S, new String[] {yn}, y); statsX(S, xn, X);
        if (!model.equals("fe")) { coef(S, r, "Estimates, 95% intervals"); return S; }
        double[] v; if (kx == 1 && !ft) { v = M.col(X, 0).clone(); double[] sm = new double[N], cnt = new double[N]; for (int i = 0; i < n; i++) { double wi = wt == null ? 1 : wt[i]; sm[g[i]] += wi * v[i]; cnt[g[i]] += wi; } for (int i = 0; i < n; i++) v[i] -= sm[g[i]] / cnt[g[i]]; }
        else { double[][] A = kx > 1 ? M.cols(X, M.range(1, kx)) : null; if (ft) { List<double[]> D = new ArrayList<>(); for (int i = 1; i < K; i++) { double ui = u[i]; double[] ww = new double[n]; for (int j = 0; j < n; j++) ww[j] = t[j] == ui ? 1 : 0; D.add(ww); } A = M.hcat(A, cols(D)); } v = Panel.panel(M.col(X, 0), A, id, t, Opts.of("model", "fe", "weights", wt)).e; }
        int j = r.index(xn[0]); Fig a = new Fig("(a) Relation within units", xn[0] + ", within units", yn + ", within units");
        if (j >= 0) { double[] ww = M.add(M.scale(v, r.b[j]), r.e); double[] xr = rng(v); a.dots(v, ww, BLUE, 4); a.line(xr, M.scale(xr, r.b[j]), ORANGE, 1, 2f); a.lim(xr, rng(ww)); }
        double[] mm = new double[K], hw = new double[K]; for (int i = 0; i < K; i++) { final double ui = u[i]; int[] kt = where(t, z -> z == ui); double[] e = at(r.e, kt); mm[i] = Wt.mean(e, at(wt, kt)); hw[i] = 1.96 * Wt.se(e, at(wt, kt)); }
        double[] xr = {u[0] - 0.5, u[K - 1] + 0.5}; Fig b = new Fig("(b) Mean residual by period, 95% intervals", o.has("timename") ? String.valueOf(o.get("timename")) : "Period", "Residual"); b.hline(0, xr);
        b.seg(u, M.sub(mm, hw), u, M.add(mm, hw), BLUE, 2f); b.dots(u, mm, BLUE, 6); b.lim(xr, rng(M.sub(mm, hw), M.add(mm, hw))).years();
        S.figure = Fig.figure(P.title, 1, 2, a, b); S.caption = "(a) " + Journal.v(yn) + " against " + Journal.v(xn[0]) + ", both without the fixed effects and the other regressors, and the fitted line. (b) Mean residual in each period."; return S;
    }
    /** Hausman statistic from classical fixed and random effects: {stat, df, p}. */
    static double[] haus(PResult f, PResult e) {
        List<Integer> a = new ArrayList<>(), b = new ArrayList<>(); for (int i = 0; i < f.names.length; i++) { int j = e.index(f.names[i]); if (j >= 0 && !f.names[i].equals("_cons")) { a.add(i); b.add(j); } }
        int k = a.size(); double[] d = new double[k]; double[][] V = new double[k][k]; for (int i = 0; i < k; i++) { d[i] = f.b[a.get(i)] - e.b[b.get(i)]; for (int j = 0; j < k; j++) V[i][j] = f.V[a.get(i)][a.get(j)] - e.V[b.get(i)][b.get(j)]; }
        double H = M.dot(d, M.mul(M.pinv(V), d)); return new double[] {H, k, H >= 0 ? Dist.chi2Upper(H, k) : Double.NaN};
    }

    // ------------------------------------------------------------------ t test
    /** Two means with sampling weights or clusters: the difference and its standard error from a regression on the group. */
    static Study ttestw(double[] y, double[] g, Opts o) {
        String[] L = labels(o, 2, "Y", "Group"); String yn = L[0]; int[] kp = where(g, z -> z == 0 || z == 1); int N = kp.length; double[] cl = o.vec("cluster"), w0 = Wt.of(o, y.length); y = at(y, kp); g = at(g, kp); cl = at(cl, kp); final double[] wt = at(w0, kp), gg = g;
        String[] gn = {Journal.v(L[1]) + " = 0", Journal.v(L[1]) + " = 1"}; double[] m = new double[2], zc = new double[2]; double[][] Y = new double[2][], W = new double[2][]; Opts q = Opts.of("names", new String[] {"Difference"}, "weights", wt); if (cl != null) q.set("cluster", cl); else q.set("vce", "hc1");
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Group", "Obs.", "Mean", "Std. error", "Std. dev.", "95% conf. interval"});
        for (int i = 0; i < 2; i++) { final int ii = i; int[] k = where(gg, z -> z == ii); if (k.length < 2) throw new IllegalArgumentException("PoliAn ttest: each group needs at least two values."); Y[i] = at(y, k); W[i] = Wt.orOnes(at(wt, k), k.length);
            PResult a = Reg.ols(Y[i], (double[][]) null, cl == null ? Opts.of("weights", W[i], "vce", "hc1") : Opts.of("weights", W[i], "cluster", at(cl, k))); m[i] = a.b[0]; zc[i] = a.ci[0][1] - a.b[0];
            T.add(new String[] {gn[i], String.valueOf(k.length), Journal.f(m[i]), Journal.f(a.se[0]), Journal.f(Wt.stdev(Y[i], W[i])), "[" + Journal.f(a.ci[0][0]) + ", " + Journal.f(a.ci[0][1]) + "]"}); }
        PResult f = Reg.ols(y, g, q), r = PResult.of("ttest", "Comparison of two means", new double[] {f.b[0]}, new double[][] {{f.V[0][0]}}, f.df, new String[] {"Difference"}, N, 0.95); double d = r.b[0];
        Journal P = new Journal("Comparison of two means: " + Journal.v(yn), "t = (mean Y1 - mean Y0) / std. error" + (wt == null ? "" : ", with weighted means")); List<String[]> E = new ArrayList<>(); E.add(new String[] {"Standard errors", "Difference (1 - 0)", "Std. error", "95% conf. interval", "t", "df", "p-value"});
        E.add(new String[] {cl == null ? "Robust" : "Clustered (" + M.unique(cl).length + ")", Journal.f(d) + Journal.star(r.p[0]), Journal.f(r.se[0], d), "[" + Journal.f(r.ci[0][0], d) + ", " + Journal.f(r.ci[0][1], d) + "]", f3(r.t[0]), fmt("%.0f", r.df), Journal.p(r.p[0])});
        P.add("Difference in means", E, "l", "c", "c", "c", "r", "r", "r"); P.add("Groups", T, "l", "r", "r", "r", "r", "c");
        if (cl != null && wt == null) P.note("The tests for equal variances, normality and ranks need independent observations and are left out.");
        Study S = new Study("ttest", P, r); S.wt = wt; stats(S, new String[] {yn, L[1]}, y, g); ttfig(S, y, Y, W, m, zc, gn, yn); return S;
    }
    static void ttfig(Study S, double[] y, double[][] Y, double[][] W, double[] m, double[] zc, String[] gn, String yn) {
        double[] Lg = M.linspace(M.min(y), M.max(y), 121); double[][] H = new double[2][]; for (int i = 0; i < 2; i++) { double b = Math.max(1.06 * M.stdev(Y[i]) * Math.pow(Y[i].length, -0.2), (M.max(y) - M.min(y)) / 200); H[i] = dens(Lg, Y[i], Wt.orOnes(W[i], Y[i].length), b); }
        Fig a = new Fig("(a) Distribution", yn, "Density"); a.line(Lg, H[0], BLUE, 1, 2f); a.line(Lg, H[1], ORANGE, 1, 2f); a.lim(dv(M.min(y), M.max(y)), dv(0, 1.15 * Math.max(M.max(H[0]), M.max(H[1]))));
        Fig b = new Fig("(b) Means, 95% intervals", "", yn);
        b.seg(dv(0, 1), M.sub(m, zc), dv(0, 1), M.add(m, zc), BLUE, 2f); b.dots(dv(0, 1), m, BLUE, 8); b.lim(dv(-0.5, 1.5), rng(M.sub(m, zc), M.add(m, zc))).xlabels(dv(0, 1), gn);
        S.figure = Fig.figure(S.journal.title, 1, 2, a, b).key(gn[0], BLUE, "solid", 2f).key(gn[1], ORANGE, "solid", 2f); S.caption = "(a) Density of " + Journal.v(yn) + " in each group. (b) Group means with 95% confidence intervals.";
    }
    static Study ttest(double[] y, double[] g, Opts o) {
        if (o.has("weights") || o.has("cluster")) return ttestw(y, g, o);
        String[] L = labels(o, 2, "Y", "Group"); String yn = L[0]; String[] gn = {Journal.v(L[1]) + " = 0", Journal.v(L[1]) + " = 1"}; double[][] Y = new double[2][]; double[] v = new double[2], h = new double[2], m = new double[2];
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Group", "Obs.", "Mean", "Std. error", "Std. dev.", "95% conf. interval"});
        for (int i = 0; i < 2; i++) { final int ii = i; double[] x = at(y, where(g, z -> z == ii)); int n = x.length; if (n < 2) throw new IllegalArgumentException("PoliAn ttest: each group needs at least two values."); double s = M.stdev(x); v[i] = s * s / n; h[i] = n; m[i] = M.mean(x); Y[i] = x; double z = Dist.tcrit(0.95, n - 1) * s / Math.sqrt(n);
            T.add(new String[] {gn[i], String.valueOf(n), Journal.f(m[i]), Journal.f(s / Math.sqrt(n)), Journal.f(s), "[" + Journal.f(m[i] - z) + ", " + Journal.f(m[i] + z) + "]"}); }
        Journal P = new Journal("Comparison of two means: " + Journal.v(yn), "t = (mean Y1 - mean Y0) / sqrt(s1^2/n1 + s0^2/n0)"); double d = m[1] - m[0], n = h[0] + h[1];
        List<String[]> E = new ArrayList<>(); E.add(new String[] {"Variances", "Difference (1 - 0)", "Std. error", "95% conf. interval", "t", "df", "p-value"}); double se0 = 0, df0 = 0, p0 = 0;
        for (int i = 0; i < 2; i++) { double se, df; String s; if (i == 0) { se = Math.sqrt(v[0] + v[1]); df = Math.pow(v[0] + v[1], 2) / (v[0] * v[0] / (h[0] - 1) + v[1] * v[1] / (h[1] - 1)); s = "Unequal (Welch)"; se0 = se; df0 = df; } else { df = n - 2; se = Math.sqrt((v[0] * h[0] * (h[0] - 1) + v[1] * h[1] * (h[1] - 1)) / df * (1 / h[0] + 1 / h[1])); s = "Equal"; }
            double z = Dist.tcrit(0.95, df), q = Dist.pval(d / se, df); if (i == 0) p0 = q; E.add(new String[] {s, Journal.f(d) + Journal.star(q), Journal.f(se, d), "[" + Journal.f(d - z * se, d) + ", " + Journal.f(d + z * se, d) + "]", f3(d / se), fmt("%.1f", df), Journal.p(q)}); }
        P.add("Difference in means", E, "l", "c", "c", "c", "r", "r", "r"); P.add("Groups", T, "l", "r", "r", "r", "r", "c"); List<String[]> R = Journal.th();
        double[] zz = new double[(int) n], gg = new double[(int) n]; int c = 0; for (int i = 0; i < 2; i++) { double md = M.median(Y[i]); for (double x : Y[i]) { zz[c] = Math.abs(x - md); gg[c++] = i; } }
        PResult s = Reg.ols(zz, gg); Journal.t(R, "Equal variances (Brown-Forsythe)", "Same variance", fmt("F(1, %d) = %.3f", (int) n - 2, s.t[0] * s.t[0]), s.p[0]);
        for (int i = 0; i < 2; i++) { double[] jb = Reg.jarqueBera(Y[i]); Journal.t(R, "Normality (Jarque-Bera), " + gn[i], "Normal distribution", fmt("chi2(2) = %.3f", jb[0]), jb[1]); }
        double[] all = M.concat(Y[0], Y[1]); double[] rk = ranks(all); double tie = tieSum(all), s1 = 0; for (int i = (int) h[0]; i < n; i++) s1 += rk[i];
        double uu = (s1 - h[1] * (n + 1) / 2) / Math.sqrt(h[0] * h[1] / 12 * (n + 1 - tie / (n * (n - 1)))); Journal.t(R, "Wilcoxon rank sum", "Same distribution", fmt("z = %.3f", uu), 2 * Dist.qnormUpper(Math.abs(uu)));
        P.tests(R); double z0 = Dist.tcrit(0.95, df0);
        PResult r = PResult.of("ttest", "Comparison of two means", new double[] {d}, new double[][] {{se0 * se0}}, df0, new String[] {"Difference"}, n, 0.95);
        Study S = new Study("ttest", P, r); stats(S, new String[] {yn, L[1]}, y, g);
        double[] zc = {Dist.tcrit(0.95, h[0] - 1) * Math.sqrt(v[0]), Dist.tcrit(0.95, h[1] - 1) * Math.sqrt(v[1])}; ttfig(S, y, Y, new double[2][], m, zc, gn, yn); return S;
    }
    static double tieSum(double[] x) { double[] s = x.clone(); Arrays.sort(s); double c = 0; int i = 0; while (i < s.length) { int j = i; while (j + 1 < s.length && s[j + 1] == s[i]) j++; double k = j - i + 1; c += k * k * k - k; i = j + 1; } return c; }

    // ------------------------------------------------------------------ any other model: its table and a graph of the estimates
    static Study generic(String cmd, PResult r, String title, String model) {
        Journal P = Journal.single(r, title, model); Study S = new Study(cmd, P, r); coef(S, r, "Estimates, 95% intervals"); return S;
    }
    static void coef(Study S, PResult r, String ttl) {
        List<Integer> k = new ArrayList<>(); for (int i = 0; i < r.names.length; i++) { String nm = r.names[i]; if (!nm.equals("_cons") && !nm.equals("sel:_cons") && !Double.isNaN(r.b[i]) && !nm.equals("rho") && !nm.equals("sigma") && !nm.equals("lambda") && !nm.startsWith("t=")) k.add(i); }
        if (k.isEmpty()) for (int i = 0; i < r.names.length; i++) k.add(i); if (k.size() > 25) k = k.subList(0, 25); int m = k.size();
        double[] yv = new double[m], b = new double[m], lo = new double[m], hi = new double[m]; String[] lab = new String[m];
        for (int i = 0; i < m; i++) { int j = k.get(i); yv[i] = m - i; b[i] = r.b[j]; lo[i] = r.ci[j][0]; hi[i] = r.ci[j][1]; lab[i] = Journal.nm(r.names[j]); }
        Fig a = new Fig(ttl, "Estimate", ""); double[] zl = new double[m + 2], zy = new double[m + 2]; for (int i = 0; i < m + 2; i++) zy[i] = i; a.line(zl, zy, GREY, 1, 1f); a.seg(lo, yv, hi, yv, BLUE, 2f); a.dots(b, yv, BLUE, 8); a.lim(rng(lo, hi, dv(0)), dv(0.4, m + 0.6)).ylabels(yv, lab, Studies.mids(lo, hi));
        S.figure = Fig.figure(S.journal.title, 1, 1, a); S.caption = "Estimates with their 95% confidence intervals.";
    }
}
