package njava.polian;

import java.util.*;

/** Panel data, difference-in-differences and event studies (Scipoly sp_panel, sp_hausman, sp_did, sp_ddd, sp_event). */
public final class Panel {
    private Panel() {}

    public static PResult panel(double[] y, double[][] X, double[] id, double[] t) { return panel(y, X, id, t, null); }
    public static PResult panel(double[] y, double[] x, double[] id, double[] t) { return panel(y, M.column(x), id, t, null); }
    public static PResult panel(double[] y, double[] x, double[] id, double[] t, Opts o) { return panel(y, M.column(x), id, t, o); }

    /** Pooled, fixed effects ("fe", default), random effects ("re"), between ("be") or first differences ("fd"). */
    public static PResult panel(double[] y, double[][] X, double[] id, double[] t, Opts opts) {
        opts = Opts.or(opts); Reg.check(y, "y"); Reg.check(X, "X"); int n = y.length; String md = opts.str("model", "fe"); double[] wt = Wt.of(opts, n);
        if (wt != null && !md.equals("fe") && !md.equals("pooled")) throw new IllegalArgumentException("PoliAn panel: weights work with fixed effects (fe) and pooled OLS only.");
        String[] nm = Reg.names(opts, M.cols(X), "x"); int[] g = M.gid(id); int G = Reg.max(g) + 1; double[] ut = M.unique(t); int[] tt = M.gid(t);
        Set<Long> cells = new HashSet<>(); for (int i = 0; i < n; i++) cells.add((long) g[i] * (ut.length + 1) + tt[i]);
        if (cells.size() < n) throw new IllegalArgumentException("PoliAn panel: repeated time periods within a unit.");
        double level = opts.dbl("level", 0.95); String vt = opts.str("vce", "ols"); if (opts.has("cluster") || (wt != null && vt.equals("ols"))) vt = "cluster";
        double[] cl = new double[n]; for (int i = 0; i < n; i++) cl[i] = g[i] + 1; if (opts.has("cluster")) cl = opts.vec("cluster");
        if (opts.bool("time", false)) {
            double[][] Dt = new double[n][ut.length - 1]; String[] tn = new String[ut.length - 1];
            for (int j = 1; j < ut.length; j++) { tn[j - 1] = "t=" + Effects.g(ut[j]); for (int i = 0; i < n; i++) Dt[i][j - 1] = tt[i] == j ? 1 : 0; }
            X = M.hcat(X, Dt); nm = Reg.append(nm, tn);
        }
        double[] T = new double[G], w1 = Wt.orOnes(wt, n), Tw = new double[G]; for (int i = 0; i < n; i++) { T[g[i]]++; Tw[g[i]] += w1[i]; } int k = M.cols(X);
        double[] ym = new double[G]; double[][] Xm = new double[G][k];
        for (int i = 0; i < n; i++) { ym[g[i]] += w1[i] * y[i]; for (int j = 0; j < k; j++) Xm[g[i]][j] += w1[i] * X[i][j]; }
        for (int a = 0; a < G; a++) { ym[a] /= Tw[a]; for (int j = 0; j < k; j++) Xm[a][j] /= Tw[a]; }
        List<String[]> ex = new ArrayList<>(); PResult r; PResult fw = null; double dfe = 0, s2e = 0; int[] kk = null; double[][] Xd = null; List<String> dr = new ArrayList<>();
        if (md.equals("fe") || md.equals("re")) {
            double my = Wt.mean(y, wt); double[] mX = M.colMeans(wt == null ? X : M.mulRows(X, wt)); double[] yw = new double[n]; double[][] Xw = new double[n][k]; Xd = new double[n][k];
            for (int i = 0; i < n; i++) { yw[i] = y[i] - ym[g[i]] + my; for (int j = 0; j < k; j++) { Xd[i][j] = X[i][j] - Xm[g[i]][j]; Xw[i][j] = Xd[i][j] + mX[j]; } }
            List<Integer> kl = new ArrayList<>();
            for (int j : M.keep(Xd)) if (M.norm(M.col(Xd, j)) > 1e-8 * M.norm(M.col(X, j))) kl.add(j);
            kk = kl.stream().mapToInt(Integer::intValue).toArray(); for (int j = 0; j < k; j++) if (!kl.contains(j)) dr.add(nm[j]);
            int kw = kk.length; if (kw == 0) throw new IllegalArgumentException("PoliAn panel: no regressor varies within units.");
            String[] nk = new String[kw]; for (int a = 0; a < kw; a++) nk[a] = nm[kk[a]];
            fw = Reg.ols(yw, M.cols(Xw, kk), Opts.of("names", nk, "vce", "ols", "level", level, "weights", wt)); dfe = n - G - kw; s2e = M.dot(fw.e, fw.e) / dfe;
        }
        switch (md) {
            case "fe" -> {
                int kw = kk.length; PResult q;
                if (vt.equals("ols")) { q = PResult.of("sp_panel", "", fw.b, M.scale(fw.V, fw.df / dfe), dfe, fw.names, n, level); }
                else {
                    double[] yw = M.add(M.sub(y, M.rowsOf(ym, g)), M.fill(n, Wt.mean(y, wt))); double[] mX = M.colMeans(wt == null ? X : M.mulRows(X, wt)); double[][] Xw = new double[n][kw];
                    for (int i = 0; i < n; i++) for (int a = 0; a < kw; a++) Xw[i][a] = Xd[i][kk[a]] + mX[kk[a]];
                    Opts fo = Opts.of("names", Arrays.copyOf(fw.names, kw), "vce", vt, "level", level, "weights", wt); if (vt.equals("cluster")) fo.set("cluster", cl);
                    PResult rr = Reg.ols(yw, Xw, fo); double a = vt.equals("cluster") ? 1 : rr.df / dfe; double df = vt.equals("cluster") ? rr.df : dfe;
                    q = PResult.of("sp_panel", "", rr.b, M.scale(rr.V, a), df, rr.names, n, level);
                }
                double[] bw = Arrays.copyOf(fw.b, kw); double cons = fw.b[fw.b.length - 1]; double[] al = new double[G];
                for (int a = 0; a < G; a++) { double s = ym[a] - cons; for (int j = 0; j < kw; j++) s -= Xm[a][kk[j]] * bw[j]; al[a] = s; }
                PResult p = Reg.ols(y, M.cols(X, kk)); double Fu = ((M.dot(p.e, p.e) - M.dot(fw.e, fw.e)) / (G - 1)) / s2e; double Q = Dist.fUpper(Math.max(Fu, 0), G - 1, dfe);
                r = q; r.r2 = fw.r2; r.put("alpha", al); if (wt == null) { double su = M.stdev(al); r.put("sigma_e", Math.sqrt(s2e)); r.put("sigma_u", su); r.put("rho", su * su / (su * su + s2e)); r.put("Fu", Fu); r.put("Fup", Q); r.put("s2e", s2e); }
                double[] e = new double[n]; for (int i = 0; i < n; i++) { double s = y[i] - ym[g[i]]; for (int j = 0; j < kw; j++) s -= Xd[i][kk[j]] * r.b[j]; e[i] = s; } r.e = e;
                r.title = "Fixed effects (within) regression"; if (!dr.isEmpty()) r.notes.add("Dropped (no variation within units, or collinear): " + String.join(", ", dr));
                ex.add(new String[] {"Within R-squared", String.format(Locale.ROOT, "%.4f", fw.r2)}); if (wt == null) ex.add(new String[] {"F test: all unit effects zero", String.format(Locale.ROOT, "%.3f (p = %.4f)", Fu, Q)});
            }
            case "re" -> {
                PResult bt = Reg.ols(ym, Xm); int kb = bt.b.length; double sT = 0; for (double v : T) sT += 1 / v; double Th = G / sT;
                double s2u = Math.max(0, M.dot(bt.e, bt.e) / (G - kb) - s2e / Th); double[] th = new double[G]; for (int a = 0; a < G; a++) th[a] = 1 - Math.sqrt(s2e / (T[a] * s2u + s2e));
                double[] ys = new double[n]; double[][] Xs = new double[n][k + 1];
                for (int i = 0; i < n; i++) { double tg = th[g[i]]; ys[i] = y[i] - tg * ym[g[i]]; for (int j = 0; j < k; j++) Xs[i][j] = X[i][j] - tg * Xm[g[i]][j]; Xs[i][k] = 1 - tg; }
                Opts o = Opts.of("level", level, "vce", vt, "const", false, "names", Reg.append(nm, "_cons")); if (vt.equals("cluster")) o.set("cluster", cl);
                PResult rr = Reg.ols(ys, Xs, o); double sc = vt.equals("ols") ? s2e / (M.dot(rr.e, rr.e) / rr.df) : 1;
                PResult q = PResult.of("sp_panel", "Random effects GLS regression", rr.b, M.scale(rr.V, sc), Double.POSITIVE_INFINITY, rr.names, n, level); q.notes.addAll(rr.notes); r = q;
                r.put("sigma_e", Math.sqrt(s2e)); r.put("sigma_u", Math.sqrt(s2u)); r.put("rho", s2u / (s2u + s2e)); r.put("theta", th); r.put("s2e", s2e); r.r2 = Double.NaN;
                r.X = Xs; r.e = rr.e; r.y = ys;
                ex.add(new String[] {"Theta (smallest, largest)", String.format(Locale.ROOT, "%.4f, %.4f", M.min(th), M.max(th))});
            }
            case "pooled" -> { Opts o = Opts.of("level", level, "vce", vt, "names", nm, "weights", wt); if (vt.equals("cluster")) o.set("cluster", cl); r = Reg.ols(y, X, o); r.title = "Pooled OLS regression"; }
            case "be" -> { Opts o = Opts.of("level", level, "vce", vt.equals("cluster") ? "ols" : vt, "names", nm); r = Reg.ols(ym, Xm, o); r.title = "Between regression (unit means)"; }
            case "fd" -> {
                Integer[] s = new Integer[n]; for (int i = 0; i < n; i++) s[i] = i; final int m1 = ut.length + 1;
                Arrays.sort(s, Comparator.comparingLong(i -> (long) g[i] * m1 + tt[i]));
                List<Integer> I1 = new ArrayList<>(), I0 = new ArrayList<>();
                for (int i = 1; i < n; i++) { int a = s[i], b = s[i - 1]; if (g[a] == g[b] && tt[a] == tt[b] + 1) { I1.add(a); I0.add(b); } }
                int m = I1.size(); double[] dy = new double[m]; double[][] dX = new double[m][k]; double[] c1 = new double[m];
                for (int i = 0; i < m; i++) { int a = I1.get(i), b = I0.get(i); dy[i] = y[a] - y[b]; for (int j = 0; j < k; j++) dX[i][j] = X[a][j] - X[b][j]; c1[i] = cl[a]; }
                Opts o = Opts.of("level", level, "vce", vt, "names", nm, "const", opts.bool("const", false)); if (vt.equals("cluster")) o.set("cluster", c1);
                r = Reg.ols(dy, dX, o); r.title = "First-difference regression";
            }
            default -> throw new IllegalArgumentException("PoliAn panel: unknown model " + md);
        }
        r.cmd = "sp_panel"; r.put("model", md); r.put("units", G);
        String tx = vt.equals("cluster") ? "Clustered (" + M.unique(cl).length + " clusters)" : vt.equals("ols") ? "Classical" : vt;
        r.info.clear(); r.info("Observations", Effects.g(r.n)); r.info("Units; periods per unit", String.format(Locale.ROOT, "%d; %d to %d", G, (int) M.min(T), (int) M.max(T)));
        if (r.extra.containsKey("rho")) r.info("sigma_u; sigma_e; rho", String.format(Locale.ROOT, "%.4f; %.4f; %.4f", r.num("sigma_u"), r.num("sigma_e"), r.num("rho")));
        r.info.addAll(ex); r.info("Standard errors", tx);
        return r;
    }

    /** Hausman test, fixed against random effects. */
    public static final class Hausman {
        public double stat, df, p; public double[] diff; public boolean notPd;
        public String summary() { return String.format(Locale.ROOT, "Hausman test: chi2(%d) = %.4f, p = %.4f", (int) df, stat, p) + (notPd ? "\nNote: the variance difference is not positive definite, so treat this test with caution." : ""); }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public static Hausman hausman(PResult fe, PResult re) {
        List<Integer> a = new ArrayList<>(), b = new ArrayList<>();
        for (int i = 0; i < fe.names.length; i++) { int j = re.index(fe.names[i]); if (j >= 0 && !fe.names[i].equals("_cons")) { a.add(i); b.add(j); } }
        int m = a.size(); double[] d = new double[m]; double[][] D = new double[m][m];
        for (int i = 0; i < m; i++) { d[i] = fe.b[a.get(i)] - re.b[b.get(i)]; for (int j = 0; j < m; j++) D[i][j] = fe.V[a.get(i)][a.get(j)] - re.V[b.get(i)][b.get(j)]; }
        Hausman h = new Hausman(); h.diff = d; h.stat = M.dot(d, M.mul(M.pinv(D), d)); h.df = m; h.p = h.stat >= 0 ? Dist.chi2Upper(h.stat, m) : Double.NaN;
        if (m > 0) { double[] ev = new org.hipparchus.linear.EigenDecompositionSymmetric(M.rm(M.sym(D))).getEigenvalues(); h.notPd = M.min(ev) < 0; }
        return h;
    }

    public static PResult did(double[] y, double[] treat, double[] post) { return did(y, treat, post, null, null); }
    public static PResult did(double[] y, double[] treat, double[] post, double[][] X) { return did(y, treat, post, X, null); }
    /** Difference-in-differences with two groups and two periods; the first coefficient (DID) is the effect. */
    public static PResult did(double[] y, double[] treat, double[] post, double[][] X, Opts opts) {
        opts = Opts.or(opts); int n = y.length;
        for (int i = 0; i < n; i++) if ((treat[i] != 0 && treat[i] != 1) || (post[i] != 0 && post[i] != 1)) throw new IllegalArgumentException("PoliAn did: treat and post must be 0 or 1.");
        int kx = X == null ? 0 : M.cols(X); String[] nx = Reg.names(opts, kx, "x"); double[][] m = new double[2][2]; double[] w1 = Wt.orOnes(Wt.of(opts, n), n);
        for (int a = 0; a <= 1; a++) for (int b = 0; b <= 1; b++) { double s = 0, c = 0; for (int i = 0; i < n; i++) if (treat[i] == a && post[i] == b) { s += w1[i] * y[i]; c += w1[i]; } if (c == 0) throw new IllegalArgumentException("PoliAn did: a group-period cell is empty."); m[a][b] = s / c; }
        double[][] Z = new double[n][3]; for (int i = 0; i < n; i++) { Z[i][0] = treat[i] * post[i]; Z[i][1] = treat[i]; Z[i][2] = post[i]; }
        Opts o = opts.copy().set("names", Reg.append(new String[] {"DID", "treat", "post"}, nx));
        PResult r = Reg.ols(y, M.hcat(Z, X), o); r.cmd = "sp_did"; r.title = "Difference-in-differences"; r.put("means", m);
        r.notes.add(String.format(Locale.ROOT, "Means: control %.4f -> %.4f, treated %.4f -> %.4f; raw DID %.4f", m[0][0], m[0][1], m[1][0], m[1][1], m[1][1] - m[1][0] - m[0][1] + m[0][0]));
        return r;
    }

    public static PResult ddd(double[] y, double[] treat, double[] post, double[] elig) { return ddd(y, treat, post, elig, null, null); }
    /** Triple difference; the first coefficient (DDD) is the effect. */
    public static PResult ddd(double[] y, double[] treat, double[] post, double[] elig, double[][] X, Opts opts) {
        opts = Opts.or(opts); int n = y.length; int kx = X == null ? 0 : M.cols(X); String[] nx = Reg.names(opts, kx, "x");
        double[][] Z = new double[n][7]; for (int i = 0; i < n; i++) { double a = treat[i], b = post[i], c = elig[i]; Z[i] = new double[] {a * b * c, a, b, c, a * b, a * c, b * c}; }
        Opts o = opts.copy().set("names", Reg.append(new String[] {"DDD", "treat", "post", "elig", "treat*post", "treat*elig", "post*elig"}, nx));
        PResult r = Reg.ols(y, M.hcat(Z, X), o); r.cmd = "sp_ddd"; r.title = "Triple difference"; return r;
    }

    public static PResult event(double[] y, double[] id, double[] t, double[] start) { return event(y, id, t, start, null); }
    /** Event study with unit and period effects; the period before the start is the reference. */
    public static PResult event(double[] y, double[] id, double[] t, double[] start, Opts opts) {
        opts = Opts.or(opts); int n = y.length; boolean[] nev = new boolean[n]; double[] rel = new double[n]; double lo = Double.POSITIVE_INFINITY, hi = Double.NEGATIVE_INFINITY; boolean any = false;
        for (int i = 0; i < n; i++) { nev[i] = Double.isNaN(start[i]) || Double.isInfinite(start[i]) || start[i] == 0; rel[i] = nev[i] ? -1 : t[i] - start[i]; if (!nev[i]) { any = true; lo = Math.min(lo, rel[i]); hi = Math.max(hi, rel[i]); } }
        if (!any) throw new IllegalArgumentException("PoliAn event: no treated unit.");
        if (opts.has("window")) { double[] w = opts.vec("window"); lo = Math.max(lo, w[0]); hi = Math.min(hi, w[1]); }
        double[] R = new double[n]; for (int i = 0; i < n; i++) R[i] = nev[i] ? -1 : Math.max(Math.min(rel[i], hi), lo);
        List<double[]> D = new ArrayList<>(); List<String> nm = new ArrayList<>(); List<Double> ks = new ArrayList<>();
        for (double kv = lo; kv <= hi; kv++) {
            if (kv == -1) continue; boolean has = false; for (double v : R) if (v == kv) { has = true; break; } if (!has) continue;
            double[] c = new double[n]; for (int i = 0; i < n; i++) c[i] = R[i] == kv && !nev[i] ? 1 : 0; D.add(c); nm.add("t" + String.format(Locale.ROOT, "%+d", (int) kv)); ks.add(kv);
        }
        double[][] Dm = new double[n][D.size()]; for (int j = 0; j < D.size(); j++) for (int i = 0; i < n; i++) Dm[i][j] = D.get(j)[i];
        double[][] X = opts.mat("x"); double level = opts.dbl("level", 0.95);
        double[] clu; if (opts.has("cluster")) clu = opts.vec("cluster"); else { int[] gi = M.gid(id); clu = new double[n]; for (int i = 0; i < n; i++) clu[i] = gi[i] + 1; }
        String[] names = nm.toArray(new String[0]); if (X != null) { String[] xn = new String[M.cols(X)]; for (int j = 0; j < xn.length; j++) xn[j] = "x" + (j + 1); names = Reg.append(names, xn); }
        PResult f = panel(y, M.hcat(Dm, X), id, t, Opts.of("time", true, "vce", "cluster", "cluster", clu, "level", level, "names", names, "weights", opts.get("weights")));
        int K = nm.size(); int[] j = new int[K];
        for (int i = 0; i < K; i++) { j[i] = f.index(nm.get(i)); if (j[i] < 0) throw new IllegalArgumentException("PoliAn event: not every period effect is identified. A never-treated group or a shorter window is needed."); }
        PResult r = PResult.of("sp_event", "Event study with unit and period effects", M.rowsOf(f.b, j), M.sub(f.V, j, j), f.df, nm.toArray(new String[0]), f.n, level);
        double[] rk = ks.stream().mapToDouble(Double::doubleValue).toArray(); r.put("rel", rk); r.info.addAll(f.info);
        List<Integer> pre = new ArrayList<>(); for (int i = 0; i < K; i++) if (rk[i] < -1) pre.add(i);
        if (!pre.isEmpty() && pre.size() <= r.df) { Reg.Wald w = Reg.test(r, pre.stream().mapToInt(Integer::intValue).toArray()); r.put("pre", w); r.info("Pre-trend test (H0 parallel)", String.format(Locale.ROOT, "%s = %.3f (p = %.4f)", w.dist, w.stat, w.p)); }
        Set<Double> starts = new HashSet<>(); for (int i = 0; i < n; i++) if (!nev[i]) starts.add(start[i]);
        if (starts.size() > 1) { r.notes.add("Warning: units start at different times. If effects differ across cohorts or grow over time,"); r.notes.add("two-way fixed effects estimates can be misleading (Goodman-Bacon 2021; Sun and Abraham 2021)."); }
        r.put("panel", f);
        return r;
    }
}
