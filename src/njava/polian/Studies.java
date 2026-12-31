package njava.polian;

import java.util.*;
import java.util.function.DoublePredicate;
import njava.Plot;
import static njava.polian.Fig.*;

/** The student models of Scipoly: each one gives a journal table with the tests of its assumptions, and its graphs. */
final class Studies {
    private Studies() {}

    // ------------------------------------------------------------------ helpers
    static int[] where(double[] x, DoublePredicate p) { int c = 0; for (double v : x) if (p.test(v)) c++; int[] k = new int[c]; c = 0; for (int i = 0; i < x.length; i++) if (p.test(x[i])) k[c++] = i; return k; }
    static double[] at(double[] x, int[] k) { return x == null ? null : M.rowsOf(x, k); }
    static double[][] at(double[][] x, int[] k) { return x == null ? null : M.rowsOf(x, k); }
    static double mean(double[] x, double[] w, int[] k) { return w == null ? mean(x, k) : Wt.mean(at(x, k), at(w, k)); }
    static double mean(double[] x, int[] k) { double s = 0; for (int i : k) s += x[i]; return s / k.length; }
    static String fmt(String f, Object... a) { return String.format(Locale.ROOT, f, a); }
    static double[] dv(double... v) { return v; }
    static double[] times(double[] a, double[] b) { return M.times(a, b); }
    static int ncol(double[][] X) { return X == null ? 0 : M.cols(X); }

    /** Labels of the variables: defaults, replaced in order by the option names. */
    static String[] labels(Opts o, int need, String... def) {
        List<String> L = new ArrayList<>(Arrays.asList(def)); String[] g = o.has("names") ? o.names("names") : new String[0];
        for (int i = 0; i < g.length; i++) if (i < L.size()) L.set(i, g[i]); else L.add(g[i]);
        while (L.size() < need) L.add("x" + (L.size() - def.length + 1)); return L.toArray(new String[0]);
    }
    static String[] range(String[] a, int from, int to) { return Arrays.copyOfRange(a, from, to); }
    /** Standard errors for regressions: robust, cluster, newey or weights. */
    static Opts vce(Opts o, String[] names) {
        Opts q = Opts.none(); if (names != null) q.set("names", names);
        if (o.has("weights")) { q.set("weights", o.vec("weights")); q.set("vce", "hc1"); }
        if (o.has("robust") && o.bool("robust", true)) q.set("vce", "hc1");
        if (o.has("newey")) { q.set("vce", "nw"); q.set("lags", (int) o.dbl("newey", 1)); }
        if (o.has("cluster")) q = q.without("vce").set("cluster", o.vec("cluster"));   // clusters win: they also allow for unequal variances
        return q;
    }
    static String sename(Opts o) { String s = "Classical"; if (o.has("weights") || o.has("robust")) s = "Robust"; if (o.has("newey")) s = "Newey-West"; if (o.has("cluster")) s = "Clustered"; return s; }
    static void stats(Study s, String[] nm, double[]... v) {
        for (int i = 0; i < v.length; i++) { if (v[i] == null) continue; final double[] vi = v[i]; int[] k = M.find(bools(vi.length, j -> !Double.isNaN(vi[j]))); double[] x = at(vi, k), w = s.wt != null && s.wt.length == vi.length ? at(s.wt, k) : null; if (x.length < 2) continue; s.stats.add(new Object[] {nm[i], x.length, Wt.mean(x, w), Wt.stdev(x, w), M.min(x), M.max(x)}); }
    }
    static void statsX(Study s, String[] nm, double[][] X) { if (X == null) return; for (int j = 0; j < M.cols(X); j++) stats(s, new String[] {nm[j]}, M.col(X, j)); }
    static String eq(String y, String[] x) { StringBuilder s = new StringBuilder(y + " = b0"); for (int i = 0; i < x.length; i++) s.append(" + b").append(i + 1).append('*').append(x[i]); return s + " + u"; }
    static Journal.Col stat(Journal.Col c, String... kv) { for (int i = 0; i + 1 < kv.length; i += 2) c.stat(kv[i], kv[i + 1]); return c; }
    static String n(double n) { return String.valueOf((long) n); }
    static String f3(double x) { return fmt("%.3f", x); }

    // ------------------------------------------------------------------ difference-in-differences
    static Study did(double[] y, double[] d, double[] t, Opts o) {
        double[][] X = o.mat("controls"); int kx = ncol(X); String[] L = labels(o, 3 + kx, "Y", "Treated", "Post");
        String yn = L[0], dn = L[1], tn = L[2], nm = dn + "*" + tn; String[] xn = range(L, 3, 3 + kx);
        double[] dt = times(d, t), wt = Wt.of(o, y.length); int n = y.length; double[] id = o.vec("unit"), tm = o.vec("time");
        String[] all = new String[3 + kx]; all[0] = dn; all[1] = tn; all[2] = nm; System.arraycopy(xn, 0, all, 3, kx);
        PResult r = Reg.ols(y, M.hcat(M.column(d), M.column(t), M.column(dt), X), vce(o, all));
        List<Journal.Col> C = new ArrayList<>();
        C.add(stat(Journal.col("DID", r), "Observations", n(n), "R-squared", f3(r.r2), "Standard errors", sename(o), "Unit and time effects", "No"));
        int[] g = id == null ? null : M.gid(id); int G = g == null ? 0 : Reg.max(g) + 1;
        if (id != null) {
            if (!o.has("cluster")) { PResult s = Reg.ols(y, M.hcat(M.column(d), M.column(t), M.column(dt), X), Opts.of("names", all, "cluster", id, "weights", wt)); C.add(stat(Journal.col("DID", s), "Observations", n(n), "R-squared", f3(s.r2), "Standard errors", "Clustered", "Unit and time effects", "No")); }
            if (tm != null) {
                String[] fn = new String[1 + kx]; fn[0] = nm; System.arraycopy(xn, 0, fn, 1, kx);
                PResult s = Panel.panel(y, M.hcat(M.column(dt), X), id, tm, Opts.of("names", fn, "time", true, "vce", "cluster", "weights", wt));
                C.add(stat(Journal.col("Two-way FE", s, fn), "Observations", n(n), "Within R-squared", f3(s.r2), "Standard errors", "Clustered", "Unit and time effects", "Yes"));
            }
        }
        Journal P = new Journal("Difference-in-differences estimates: " + Journal.v(yn), eq(yn, all)).grid("Estimates", C);
        // Panel B: group means
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Group", "Before", "After", "Difference", "Std. error"}); double[][] B = new double[2][2]; double[] v = new double[2];
        for (int i : new int[] {1, 0}) {
            final int ii = i; for (int e = 0; e < 2; e++) { final int ee = e; int[] k = M.find(bools(n, j -> d[j] == ii && t[j] == ee)); B[i][e] = mean(y, wt, k); }
            int[] z = where(d, x -> x == ii); Opts s = id != null ? Opts.of("cluster", at(id, z)) : Opts.of("vce", "hc1"); s.set("weights", at(wt, z)); v[i] = Reg.ols(at(y, z), at(t, z), s).se[0];
            T.add(new String[] {Journal.v(dn) + " = " + i, Journal.f(B[i][0]), Journal.f(B[i][1]), Journal.f(B[i][1] - B[i][0]), Journal.f(v[i])});
        }
        double e0 = B[1][0] - B[0][0], e1 = B[1][1] - B[0][1];
        T.add(new String[] {"Difference", Journal.f(e0), Journal.f(e1), Journal.f(e1 - e0), Journal.f(Math.sqrt(v[0] * v[0] + v[1] * v[1]))});
        P.add("Mean of " + Journal.v(yn) + " by group and period", T, "l", "r", "r", "r", "r");
        // Panel C: tests
        List<String[]> Q = Journal.th(); Opts s0 = id != null ? Opts.of("cluster", id) : o.has("cluster") ? Opts.of("cluster", o.vec("cluster")) : Opts.of("vce", "hc1"); s0.set("weights", wt);
        PResult ev = null; double[] u = null, rel = null; int np = 0, K = 0; double st = Double.NaN;
        if (tm != null) {
            u = M.unique(tm); st = Double.POSITIVE_INFINITY; for (int i = 0; i < n; i++) if (t[i] == 1) st = Math.min(st, tm[i]); final double st0 = st;
            for (double x : u) if (x < st0) np++; K = u.length;
            List<double[]> R = new ArrayList<>(), D = new ArrayList<>(); List<Double> rl = new ArrayList<>();
            for (int i = 1; i <= K; i++) { final double ui = u[i - 1]; double[] w = new double[n]; for (int j = 0; j < n; j++) w[j] = tm[j] == ui ? 1 : 0; if (i > 1) D.add(w); if (i != np) { R.add(times(w, d)); rl.add((double) (i - np - 1)); } }
            rel = rl.stream().mapToDouble(Double::doubleValue).toArray();
            double[][] A = M.hcat(cols(R), M.column(d), cols(D), X); ev = Reg.ols(y, A, s0.copy().set("const", true)); ev.put("rel", rel);
            if (np > 1) {
                final double[] rr = rel; int[] pre = where(rel, x -> x < 0); Reg.Wald w = Reg.test(ev, pre);
                Journal.t(Q, "Parallel pre-trends (joint)", "No earlier differences", fmt("F(%d, %d) = %.3f", (int) w.df1, (int) w.df2, w.stat), w.p);
                int[] z = where(tm, x -> x < st0); Opts s1 = s0.copy().set("weights", at(wt, z)); if (s0.has("cluster")) s1.set("cluster", at(s0.vec("cluster"), z)); double mt = M.min(tm);
                double[] xx = new double[z.length]; for (int i = 0; i < z.length; i++) xx[i] = tm[z[i]] - mt; double[] dz = at(d, z);
                PResult s = Reg.ols(at(y, z), M.hcat(M.column(times(xx, dz)), M.column(xx), M.column(dz), at(X, z)), s1);
                Journal.t(Q, "Linear trends before the policy", "Equal slopes", fmt("t = %.3f", s.t[0]), s.p[0]);
                double fk = u[np / 2]; double[] h = new double[z.length]; for (int i = 0; i < z.length; i++) h[i] = tm[z[i]] >= fk ? 1 : 0;
                s = Reg.ols(at(y, z), M.hcat(M.column(times(h, dz)), M.column(h), M.column(dz), at(X, z)), s1);
                Journal.t(Q, "Placebo policy in " + Journal.g(fk), "Placebo effect is zero", "b = " + Journal.f(s.b[0]) + fmt(", t = %.2f", s.t[0]), s.p[0]);
            }
            int[] w = where(rel, x -> x >= 0); int q = w.length;
            if (q > 1) { double[][] Rm = new double[q - 1][ev.b.length]; for (int i = 1; i < q; i++) { Rm[i - 1][w[0]] = 1; Rm[i - 1][w[i]] = -1; } Reg.Wald s = Reg.test(ev, Rm, new double[q - 1]); Journal.t(Q, "Constant effect over time", "Equal effects", fmt("F(%d, %d) = %.3f", (int) s.df1, (int) s.df2, s.stat), s.p); }
        }
        if (id != null && tm != null && K > 3 && wt == null) {
            int[][] pr = pairs(g, tm); int[] a1 = pr[0], a0 = pr[1]; List<double[]> D = new ArrayList<>();
            for (int i = 3; i <= K; i++) { double ui = u[i - 1]; double[] w = new double[a1.length]; for (int j = 0; j < a1.length; j++) w[j] = tm[a1[j]] == ui ? 1 : 0; D.add(w); }
            double[] dd = new double[a1.length], dy = new double[a1.length]; for (int j = 0; j < a1.length; j++) { dd[j] = dt[a1[j]] - dt[a0[j]]; dy[j] = y[a1[j]] - y[a0[j]]; }
            double[][] A = M.hcat(M.column(dd), cols(D)); if (X != null) { double[][] dX = new double[a1.length][kx]; for (int j = 0; j < a1.length; j++) for (int c = 0; c < kx; c++) dX[j][c] = X[a1[j]][c] - X[a0[j]][c]; A = M.hcat(A, dX); }
            Q.add(wooldridge(dy, A, a1, a0, g, n));
        }
        if (wt == null) { Reg.Diag Dg = Reg.diag(r, 1);
        Journal.t(Q, "Heteroskedasticity (Breusch-Pagan)", "Constant error variance", fmt("chi2(%d) = %.3f", r.b.length - 1, Dg.bp[0]), Dg.bp[1]);
        Journal.t(Q, "Normality (Jarque-Bera)", "Normal errors", fmt("chi2(2) = %.3f", Dg.jb[0]), Dg.jb[1]); }
        if (id != null && X == null && wt == null) {   // randomisation inference: reassign the treatment across units
            double[] A = new double[G], s1 = new double[G], c1 = new double[G], s0b = new double[G], c0 = new double[G]; boolean[] w = new boolean[G];
            for (int i = 0; i < n; i++) { if (t[i] == 1) { s1[g[i]] += y[i]; c1[g[i]]++; } else { s0b[g[i]] += y[i]; c0[g[i]]++; } if (d[i] > 0) w[g[i]] = true; }
            int n1 = 0; for (int a = 0; a < G; a++) { A[a] = s1[a] / Math.max(c1[a], 1) - s0b[a] / Math.max(c0[a], 1); if (w[a]) n1++; }
            double m1 = 0, m0 = 0; for (int a = 0; a < G; a++) if (w[a]) m1 += A[a]; else m0 += A[a]; double sv = m1 / n1 - m0 / (G - n1);
            Random rg = new Random(12345); int c = 0; double[] Z = A.clone();
            for (int it = 0; it < 999; it++) { shuffle(Z, rg); double a = 0, b2 = 0; for (int j = 0; j < G; j++) if (j < n1) a += Z[j]; else b2 += Z[j]; if (Math.abs(a / n1 - b2 / (G - n1)) >= Math.abs(sv) - 1e-12) c++; }
            Journal.t(Q, "Randomisation inference", "No effect for any unit", "b = " + Journal.f(sv), (c + 1) / 1000.0);
        }
        if (Q.size() > 1) P.add("Tests of the assumptions", Q, "l", "l", "r", "r"); P.note("Standard errors in parentheses, 95% confidence intervals in brackets.");
        String tl = o.has("timename") ? String.valueOf(o.get("timename")) : "Time", ul = o.has("unitname") ? String.valueOf(o.get("unitname")) : "Unit";
        if (tm != null) P.note(tl + " variable; policy starts in " + Journal.g(st) + "."); else P.note("Tests of parallel trends need the time variable: add \"time\", Year.");
        if (id != null) P.note(ul + "s: " + G + ". Tests that use regressions have standard errors clustered by unit.");
        Study S = new Study("did", P, r); S.wt = wt; stats(S, new String[] {yn, dn, tn}, y, d, t); statsX(S, xn, X); S.extra.put("means", B); S.extra.put("unit", id); if (ev != null) S.extra.put("event", ev);
        // graphs
        if (tm != null) {
            double[][] Z = new double[K][2]; for (int i = 0; i < K; i++) { final double ui = u[i]; for (int gg = 0; gg < 2; gg++) { final int g2 = gg; Z[i][gg] = mean(y, wt, M.find(bools(n, j -> tm[j] == ui && d[j] == g2))); } }
            double dm = 0; for (int i = 0; i < np; i++) dm += Z[i][1] - Z[i][0]; dm /= np; double[] cf = new double[K - np + 1], uz = new double[K - np + 1];
            for (int i = np - 1; i < K; i++) { cf[i - np + 1] = Z[i][0] + dm; uz[i - np + 1] = u[i]; }
            double xm = (u[np - 1] + u[np]) / 2; double[] yr = up(rng(M.col(Z, 0), M.col(Z, 1), cf), 0.12);
            Fig a = new Fig("(a) Group means", tl, yn); a.line(u, M.col(Z, 0), BLUE, 1, 2f); a.line(u, M.col(Z, 1), ORANGE, 1, 2f); a.line(uz, cf, ORANGE, 2, 1.5f);
            a.dots(u, M.col(Z, 0), BLUE, 6); a.dots(u, M.col(Z, 1), ORANGE, 6); a.vline(xm, yr); a.lim(new double[] {u[0], u[K - 1]}, yr).years();
            int m = rel.length; double[] k = new double[m + 1], b = new double[m + 1], l = new double[m + 1], h = new double[m + 1];
            for (int i = 0; i < m; i++) { k[i] = rel[i]; b[i] = ev.b[i]; l[i] = ev.ci[i][0]; h[i] = ev.ci[i][1]; } k[m] = -1;
            double[] yr2 = rng(l, h, dv(0)); double[] xr = {M.min(k) - 0.5, M.max(k) + 0.5};
            Fig c = new Fig("(b) Event study, 95% intervals", "Periods since the policy started", "Treated - control"); c.hline(0, xr); c.vline(-0.5, yr2);
            c.seg(k, l, k, h, BLUE, 2f); c.dots(k, b, BLUE, 7); c.lim(xr, yr2).years();
            S.figure = Fig.figure(P.title, 1, 2, a, c).key("Control", BLUE, "solid", 2f).key("Treated", ORANGE, "solid", 2f).key("Treated without the policy", ORANGE, "dash", 1.5f);
            S.caption = "(a) Mean of " + Journal.v(yn) + " in the treated and control groups. (b) Treated-control difference in each period, relative to the last period before the policy.";
        } else {
            double c = B[1][0] + B[0][1] - B[0][0]; Fig a = new Fig("Group means", "", yn); double[] x01 = {0, 1};
            a.line(x01, B[0], BLUE, 1, 2f); a.line(x01, B[1], ORANGE, 1, 2f); a.line(x01, dv(B[1][0], c), ORANGE, 2, 1.5f); a.dots(x01, B[0], BLUE, 7); a.dots(x01, B[1], ORANGE, 7);
            a.lim(new double[] {-0.1, 1.1}, up(rng(B[0][0], B[0][1], B[1][0], B[1][1], c), 0.15)).xlabels(x01, new String[] {"Before", "After"});
            S.figure = Fig.figure(P.title, 1, 1, a).key("Control", BLUE, "solid", 2f).key("Treated", ORANGE, "solid", 2f).key("Treated without the policy", ORANGE, "dash", 1.5f);
            S.caption = "Mean of " + Journal.v(yn) + " before and after the policy in the treated and control groups.";
        }
        return S;
    }
    static double[] mids(double[] a, double[] b) { double[] m = new double[a.length]; for (int i = 0; i < a.length; i++) m[i] = (a[i] + b[i]) / 2; return m; }
    static boolean[] bools(int n, java.util.function.IntPredicate p) { boolean[] b = new boolean[n]; for (int i = 0; i < n; i++) b[i] = p.test(i); return b; }
    static double[][] cols(List<double[]> c) { if (c.isEmpty()) return null; int n = c.get(0).length; double[][] A = new double[n][c.size()]; for (int j = 0; j < c.size(); j++) for (int i = 0; i < n; i++) A[i][j] = c.get(j)[i]; return A; }
    static void shuffle(double[] a, Random r) { for (int i = a.length - 1; i > 0; i--) { int j = r.nextInt(i + 1); double t = a[i]; a[i] = a[j]; a[j] = t; } }
    /** Consecutive observations of the same unit, sorted by unit and time: {later, earlier}. */
    static int[][] pairs(int[] g, double[] tm) {
        Integer[] k = new Integer[g.length]; for (int i = 0; i < k.length; i++) k[i] = i; Arrays.sort(k, (a, b) -> g[a] != g[b] ? Integer.compare(g[a], g[b]) : Double.compare(tm[a], tm[b]));
        List<Integer> A = new ArrayList<>(), B = new ArrayList<>(); for (int i = 1; i < k.length; i++) if (g[k[i]] == g[k[i - 1]]) { A.add(k[i]); B.add(k[i - 1]); }
        return new int[][] {A.stream().mapToInt(Integer::intValue).toArray(), B.stream().mapToInt(Integer::intValue).toArray()};
    }
    /** Wooldridge's test of serial correlation from a first-difference regression. */
    static String[] wooldridge(double[] dy, double[][] A, int[] a1, int[] a0, int[] g, int n) {
        PResult s = Reg.ols(dy, A); double[] E = new double[n]; Arrays.fill(E, Double.NaN); for (int j = 0; j < a1.length; j++) E[a1[j]] = s.e[j];
        List<Integer> w = new ArrayList<>(); for (int j = 0; j < a1.length; j++) if (!Double.isNaN(E[a0[j]]) && !Double.isNaN(E[a1[j]])) w.add(j);
        if (w.size() <= 5) return new String[] {"Serial correlation (Wooldridge)", "No autocorrelation", "too few obs.", ""};
        double[] e1 = new double[w.size()], e0 = new double[w.size()], cl = new double[w.size()]; for (int i = 0; i < w.size(); i++) { int j = w.get(i); e1[i] = E[a1[j]]; e0[i] = E[a0[j]]; cl[i] = g[a1[j]]; }
        s = Reg.ols(e1, e0, Opts.of("cluster", cl, "const", false)); double h = (s.b[0] + 0.5) / s.se[0];
        return new String[] {"Serial correlation (Wooldridge)", "No autocorrelation", fmt("F(1, %d) = %.3f", (int) s.df, h * h), Journal.p(Dist.pval(h, s.df))};
    }

    // ------------------------------------------------------------------ propensity score matching
    static Study psm(double[] y, double[] d, double[][] X, Opts o) {
        int kx = ncol(X); String[] L = labels(o, 2 + kx, "Y", "Treated"); String yn = L[0], dn = L[1]; String[] xn = range(L, 2, 2 + kx);
        String md = o.str("method", "nn"); if (!List.of("nn", "kernel", "radius").contains(md)) throw new IllegalArgumentException("PoliAn psm: the method must be nn, kernel or radius.");
        Opts q = Opts.of("method", md); String w = "ATT"; String est = o.str("estimand", "att");
        if (o.has("neighbours")) { q.set("m", o.integer("neighbours", 1)); }
        if (!est.equals("att")) { q.set("effect", est); w = est.toUpperCase(Locale.ROOT); }
        double[] wt = Wt.of(o, y.length), cl = o.vec("cluster"); Opts sv = Opts.of("weights", wt, cl == null ? "vce" : "cluster", cl == null ? "hc1" : cl);   // the design, for the regressions
        PResult g = Binary.logit(d, X, cl == null ? Opts.of("names", xn, "weights", wt) : sv.copy().set("names", xn)); double[] e = g.phat; int n = y.length;
        if (M.max(e) - M.min(e) < 1e-6) throw new IllegalArgumentException("PoliAn psm: the covariates do not explain the treatment: everyone has the same propensity score.");
        String md0 = w + " = E[Y1 - Y0 | D = 1]"; if (est.equals("ate")) md0 = "ATE = E[Y1 - Y0]";
        if (o.has("caliper") && md.equals("nn")) { md0 += ", caliper " + Journal.g(o.dbl("caliper", 0)) + " sd"; q.set("caliper", o.dbl("caliper", 0) * M.stdev(e)); q.set("support", false); } else if (o.has("caliper")) q.set("caliper", o.dbl("caliper", 0.05));
        md0 += ", matched on P(X) = Pr(" + dn + " = 1 | X)"; q.set("ps", e); q.set("weights", wt); q.set("cluster", cl);
        PResult r = Effects.psmatch(y, d, X, q); String lb = w; List<Journal.Col> C = new ArrayList<>(); String N = n(n);
        PResult s = Reg.ols(y, d, sv.copy().set("names", new String[] {lb})); C.add(stat(Journal.col("Difference", s, lb), "Observations", N, "Covariates", "No"));
        String[] rn = new String[1 + kx]; rn[0] = lb; System.arraycopy(xn, 0, rn, 1, kx); s = Reg.ols(y, M.hcat(M.column(d), X), sv.copy().set("names", rn)); C.add(stat(Journal.col("Regression", s, lb), "Observations", N, "Covariates", "Yes"));
        r.names = new String[] {lb}; int kp = ((int[]) r.get("keep")).length;
        C.add(stat(Journal.col(md.equals("nn") ? "PSM" : "PSM, " + md, r, lb), "Observations", N, "Covariates", "Yes", "Matched", String.valueOf(r.get("matched")), "Off support", String.valueOf(n - kp)));
        if (md.equals("nn")) { Opts q5 = q.copy().set("m", 5); PResult s5 = Effects.psmatch(y, d, X, q5); s5.names = new String[] {lb}; C.add(stat(Journal.col("PSM (5)", s5, lb), "Observations", N, "Covariates", "Yes", "Matched", String.valueOf(s5.get("matched")), "Off support", String.valueOf(n - ((int[]) s5.get("keep")).length))); }
        if (est.equals("att") || est.equals("ate")) {
            PResult a; String h; if (est.equals("att")) { a = Effects.ate(y, d, X, Opts.of("effect", "att", "method", "ipw", "weights", wt, "cluster", cl)); h = "IPW"; } else { a = Effects.ate(y, d, X, Opts.of("weights", wt, "cluster", cl)); h = "Doubly robust"; }
            a.names = a.names.clone(); a.names[0] = lb; C.add(stat(Journal.col(h, a, lb), "Observations", N, "Covariates", "Yes"));
        }
        Journal P = new Journal("Propensity score matching estimates: effect of " + Journal.v(dn) + " on " + Journal.v(yn), md0).grid("Estimates", C);
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Variable", "Coefficient", "Std. error", "95% conf. interval", "p-value"});
        for (int i = 0; i < g.b.length; i++) T.add(new String[] {Journal.nm(g.names[i]), Journal.f(g.b[i]) + Journal.star(g.p[i]), Journal.f(g.se[i], g.b[i]), "[" + Journal.f(g.ci[i][0], g.b[i]) + ", " + Journal.f(g.ci[i][1], g.b[i]) + "]", Journal.p(g.p[i])});
        P.add("Propensity score (logit)", T, "l", "c", "c", "c", "c");
        double[] W = r.vec("w"); double[][] Mb = balance(P, X, d, W, wt, xn, "matching");
        List<String[]> Q = pstests(Journal.th(), e, d, X, W, wt, "matching");
        if (est.equals("att") && r.get("tau") != null && wt == null) {
            double[] tau = Arrays.stream(r.vec("tau")).filter(z -> !Double.isNaN(z)).toArray(); if (M.mean(tau) < 0) tau = M.scale(tau, -1);
            for (double G : new double[] {1.25, 1.5, 2, 3}) Journal.t(Q, "Rosenbaum bound, Gamma = " + Journal.g(G), "No effect", "largest p-value", rosen(tau, G));
        }
        P.add("Tests of the assumptions", Q, "l", "l", "r", "r");
        P.note("Standard errors in parentheses, 95% confidence intervals in brackets.", md.equals("nn") ? "PSM (5) uses the 5 nearest neighbours. Abadie-Imbens standard errors for matching, robust for the other columns." : (cl == null ? "Bootstrap standard errors for matching, robust for the other columns." : "Bootstrap of whole clusters for matching, clustered standard errors for the other columns."), "Bias is the difference in means as a percentage of the standard deviation."); if (cl != null) P.note("The balance tests do not use the clusters.");
        Study S = new Study("psm", P, r); S.score = e; S.wt = wt; S.extra.put("logit", g); stats(S, new String[] {yn, dn}, y, d); statsX(S, xn, X);
        psfig(S, e, d, W, Mb, xn, "matching"); return S;
    }
    /** Wilcoxon signed rank test with hidden bias of at most G (Rosenbaum 2002), largest one-sided p-value. */
    static double rosen(double[] v0, double G) {
        double[] v = Arrays.stream(v0).filter(z -> z != 0).toArray(); int n = v.length; if (n < 2) return Double.NaN; double[] R = ranks(abs(v));
        double T = 0, sR = 0, s2 = 0; for (int i = 0; i < n; i++) { if (v[i] > 0) T += R[i]; sR += R[i]; s2 += R[i] * R[i]; } double q = G / (1 + G);
        return Dist.qnormUpper((T - q * sR) / Math.sqrt(q * (1 - q) * s2));
    }
    static double[] abs(double[] v) { double[] a = new double[v.length]; for (int i = 0; i < v.length; i++) a[i] = Math.abs(v[i]); return a; }
    static double[] ranks(double[] x) {
        int n = x.length; Integer[] k = new Integer[n]; for (int i = 0; i < n; i++) k[i] = i; Arrays.sort(k, Comparator.comparingDouble(i -> x[i])); double[] R = new double[n]; int i = 0;
        while (i < n) { int j = i; while (j < n - 1 && x[k[j + 1]] == x[k[i]]) j++; for (int a = i; a <= j; a++) R[k[a]] = (i + j) / 2.0 + 1; i = j + 1; }
        return R;
    }
    /** Kernel density of x with weights w at the points L. */
    static double[] dens(double[] L, double[] x, double[] w, double b) {
        double sw = M.sum(w), c = b * Math.sqrt(2 * Math.PI); double[] h = new double[L.length];
        for (int i = 0; i < L.length; i++) { double s = 0; for (int j = 0; j < x.length; j++) { double z = (L[i] - x[j]) / b; s += Math.exp(-z * z / 2) * w[j]; } h[i] = s / sw / c; }
        return h;
    }
    /** Means before and after matching or weighting; returns the bias before and after. */
    static double[][] balance(Journal P, double[][] X, double[] d, double[] W, double[] wt, String[] xn, String kd) {
        int n = d.length; int[] a1 = where(d, v -> v == 1), a0 = where(d, v -> v == 0); int[] z = M.find(bools(n, i -> W[i] > 0)); int k = M.cols(X); double[][] Mb = new double[k][2];
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"", "Before " + kd, "", "", "After " + kd, "", "", ""}); T.add(new String[] {"Covariate", "Treated", "Control", "Bias, %", "Treated", "Control", "Bias, %", "p-value"});
        for (int j = 0; j < k; j++) {
            double[] x = M.col(X, j); double sd = Math.sqrt((Wt.variance(at(x, a1), at(wt, a1)) + Wt.variance(at(x, a0), at(wt, a0))) / 2);
            double m1 = 0, w1 = 0, m0 = 0, w0 = 0; for (int i = 0; i < n; i++) if (W[i] > 0) { if (d[i] == 1) { m1 += x[i] * W[i]; w1 += W[i]; } else { m0 += x[i] * W[i]; w0 += W[i]; } }
            double[] b = {mean(x, wt, a1), mean(x, wt, a0), m1 / w1, m0 / w0}; Mb[j][0] = 100 * (b[0] - b[1]) / sd; Mb[j][1] = 100 * (b[2] - b[3]) / sd;
            PResult s = Reg.ols(at(x, z), at(d, z), Opts.of("weights", at(W, z), "vce", "hc1"));
            T.add(new String[] {Journal.nm(xn[j]), Journal.f(b[0]), Journal.f(b[1]), fmt("%.1f", Mb[j][0]), Journal.f(b[2]), Journal.f(b[3]), fmt("%.1f", Mb[j][1]), Journal.p(s.p[0])});
        }
        T.add(new String[] {"Mean |bias|", "", "", fmt("%.1f", M.mean(abs(M.col(Mb, 0)))), "", "", fmt("%.1f", M.mean(abs(M.col(Mb, 1)))), ""});
        P.add("Covariate balance", T, "l", "r", "r", "r", "r", "r", "r", "r"); Journal.Sec s = P.last(); s.rule = 2; s.span = new int[][] {{2, 4}, {5, 7}};
        return Mb;
    }
    static List<String[]> pstests(List<String[]> T, double[] e, double[] d, double[][] X, double[] W, double[] wt, String kd) {
        int n = d.length; double lo = Math.max(M.min(at(e, where(d, v -> v == 1))), M.min(at(e, where(d, v -> v == 0)))), hi = Math.min(M.max(at(e, where(d, v -> v == 1))), M.max(at(e, where(d, v -> v == 0))));
        int c = 0; for (double v : e) if (v >= lo && v <= hi) c++;
        Journal.t(T, "Common support [" + fmt("%.3f, %.3f", lo, hi) + "]", "", fmt("%.1f%% of obs.", 100.0 * c / n), Double.NaN);
        PResult s = Reg.ols(d, X, Opts.of("vce", "hc1", "weights", wt)); Journal.t(T, "Joint balance before " + kd, "Covariates balanced", fmt("F(%d, %d) = %.3f", M.cols(X), (int) s.df, s.F), s.Fp);
        int[] z = M.find(bools(n, i -> W[i] > 0)); s = Reg.ols(at(d, z), at(X, z), Opts.of("weights", at(W, z), "vce", "hc1"));
        Journal.t(T, "Joint balance after " + kd, "Covariates balanced", fmt("F(%d, %d) = %.3f", M.cols(X), (int) s.df, s.F), s.Fp);
        double[] x = new double[n]; for (int i = 0; i < n; i++) x[i] = Math.log(e[i] / (1 - e[i])); s = Binary.logit(d, M.hcat(M.column(x), M.column(M.sq(x))), Opts.of("weights", wt));
        Journal.t(T, "Link test of the score", "No squared term", fmt("z = %.3f", s.t[1]), s.p[1]); return T;
    }
    static void psfig(Study S, double[] e, double[] d, double[] W, double[][] Mb, String[] xn, String kd) {
        int[] a1 = where(d, v -> v == 1), a0 = where(d, v -> v == 0); int[] m0 = M.find(bools(d.length, i -> d[i] == 0 && W[i] > 0)); double[] L = M.linspace(0, 1, 101);
        double[] x1 = at(e, a1), x0 = at(e, a0); double b1 = Math.max(1.06 * M.stdev(x1) * Math.pow(x1.length, -0.2), 0.01), b0 = Math.max(1.06 * M.stdev(x0) * Math.pow(x0.length, -0.2), 0.01);
        double[] H1 = dens(L, x1, Wt.orOnes(at(S.wt, a1), x1.length), b1), H0 = dens(L, x0, Wt.orOnes(at(S.wt, a0), x0.length), b0), H2 = dens(L, at(e, m0), at(W, m0), b1);
        Fig a = new Fig("(a) Propensity score", "Propensity score", "Density"); a.line(L, H1, ORANGE, 1, 2.5f); a.line(L, H0, BLUE, 1, 2f); a.line(L, H2, BLUE, 2, 2f); double top = M.max(M.concat(H1, H0, H2));
        double[] v = at(W, a1); boolean tw = kd.equals("weighting") && M.max(v) - M.min(v) > 1e-8 * M.max(v); if (tw) { double[] H3 = dens(L, x1, v, b1); a.line(L, H3, ORANGE, 2, 2f); top = Math.max(top, M.max(H3)); }
        a.lim(new double[] {0, 1}, new double[] {0, top * 1.12});
        int k = Mb.length; double[] yy = new double[k], A0 = abs(M.col(Mb, 0)), A1 = abs(M.col(Mb, 1)); String[] lab = new String[k]; for (int i = 0; i < k; i++) { yy[i] = k - i; lab[i] = Journal.nm(xn[i]); }
        Fig c = new Fig("(b) Covariate balance", "Absolute standardised bias, %", ""); double[] vx = new double[k + 2], vy = new double[k + 2]; for (int i = 0; i < k + 2; i++) { vx[i] = 10; vy[i] = i; } c.line(vx, vy, GREY, 3, 1f); c.seg(A0, yy, A1, yy, LIGHT, 2f); c.dots(A0, yy, BLUE, 8);
        c.dots(A1, yy, ORANGE, 8); c.lim(new double[] {0, Math.max(M.max(M.concat(A0, A1)) * 1.15, 12)}, new double[] {0.4, k + 0.6}).ylabels(yy, lab, mids(A0, A1));
        S.figure = Fig.figure(S.journal.title, 1, 2, a, c);
        if (tw) S.figure.key("Treated, before " + kd, ORANGE, "solid", 2.5f); else S.figure.key("Treated", ORANGE, "solid", 2.5f);
        S.figure.key("Control, before " + kd, BLUE, "solid", 2f).key("Control, after " + kd, BLUE, "dash", 2f); if (tw) S.figure.key("Treated, after " + kd, ORANGE, "dash", 2f);
        S.figure.key("Bias before", BLUE, "box", 2f).key("Bias after", ORANGE, "box", 2f);
        S.caption = "(a) Density of the propensity score in the treated and control groups. (b) Absolute standardised bias of each covariate; the dotted line marks 10 percent.";
    }
}
