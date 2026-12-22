package njava.polian;

import java.util.*;

/** Linear regression, Wald tests and diagnostics (Scipoly sp_ols, sp_test, sp_diag, sp_fwl, sp_ovb, sp_predict). */
public final class Reg {
    private Reg() {}

    static void check(double[] v, String nm) { if (v == null) return; for (double x : v) if (Double.isNaN(x) || Double.isInfinite(x)) throw new IllegalArgumentException("PoliAn: " + nm + " has missing or infinite values. Use PoliAn.dropna first."); }
    static void check(double[][] v, String nm) { if (v == null) return; for (double[] r : v) check(r, nm); }

    static String[] names(Opts o, int k, String stem) {
        String[] nm = new String[k]; for (int i = 0; i < k; i++) nm[i] = stem + (i + 1);
        if (o.has("names")) { String[] g = o.names("names"); if (g.length != k) throw new IllegalArgumentException("PoliAn: " + g.length + " names given for " + k + " variables."); nm = g.clone(); }
        return nm;
    }

    /** Covariance of b = B X'y with the vce of the options; returns V, sets df and text. */
    static double[][] vce(double[][] X, double[] e, double[][] B, Opts o, double[] dfOut, String[] txtOut) {
        int n = X.length, k = M.cols(X); String typ = o.str("vce", "ols"); double df = n - k; double[][] V; String txt;
        if (o.has("cluster") && !o.has("vce")) typ = "cluster";
        switch (typ) {
            case "ols" -> { V = M.scale(B, M.dot(e, e) / (n - k)); txt = "Classical (homoskedastic)"; }
            case "cluster" -> {
                if (!o.has("cluster")) throw new IllegalArgumentException("PoliAn: the option cluster is required for clustered errors.");
                double[][] C = o.mat("cluster"); if (C.length == 1 && n > 1) C = M.t(C);
                if (C.length != n) throw new IllegalArgumentException("PoliAn: cluster must have one row per observation.");
                int nc = M.cols(C); if (nc > 2) throw new IllegalArgumentException("PoliAn: at most two-way clustering is supported.");
                double[][] U = M.mulRows(X, e); double[][] Mm = new double[k][k]; int[] Gs = new int[nc];
                for (int j = 0; j < nc; j++) {
                    int[] g = M.gid(M.col(C, j)); int G = max(g) + 1; Gs[j] = G;
                    if (G < 2) throw new IllegalArgumentException("PoliAn: at least two clusters are needed.");
                    double[][] S = M.gsum(U, g, G); Mm = M.add(Mm, M.scale(M.tmul(S, S), (double) G / (G - 1) * (n - 1.0) / (n - k)));
                }
                if (nc == 2) {
                    int[] g1 = M.gid(M.col(C, 0)), g2 = M.gid(M.col(C, 1)); double[] c12 = new double[n]; int m2 = max(g2) + 2;
                    for (int i = 0; i < n; i++) c12[i] = (g1[i] + 1.0) * m2 + (g2[i] + 1);
                    int[] g = M.gid(c12); int G = max(g) + 1; double[][] S = M.gsum(U, g, G);
                    Mm = M.sub(Mm, M.scale(M.tmul(S, S), (double) G / (G - 1) * (n - 1.0) / (n - k)));
                }
                V = M.mul(M.mul(B, Mm), B); int gm = Integer.MAX_VALUE; for (int G : Gs) gm = Math.min(gm, G); df = gm - 1;
                StringBuilder s = new StringBuilder(); for (int j = 0; j < nc; j++) s.append(j > 0 ? " x " : "").append(Gs[j]);
                txt = "Cluster-robust (" + s + " clusters)";
            }
            case "nw" -> {
                int L = o.integer("lags", (int) Math.floor(4 * Math.pow(n / 100.0, 2.0 / 9))); double[][] U = M.mulRows(X, e); double[][] Mm = M.tmul(U, U);
                for (int l = 1; l <= L; l++) {
                    double[][] A = new double[k][k]; for (int i = l; i < n; i++) for (int a = 0; a < k; a++) for (int b = 0; b < k; b++) A[a][b] += U[i][a] * U[i - l][b];
                    double w = 1 - l / (L + 1.0); for (int a = 0; a < k; a++) for (int b = 0; b < k; b++) Mm[a][b] += w * (A[a][b] + A[b][a]);
                }
                V = M.scale(M.mul(M.mul(B, Mm), B), (double) n / (n - k)); txt = "Newey-West (" + L + (L == 1 ? " lag)" : " lags)");
            }
            default -> {
                double[][] XB = M.mul(X, B); double[] h = new double[n]; for (int i = 0; i < n; i++) h[i] = M.dot(XB[i], X[i]);
                double[] w = new double[n];
                for (int i = 0; i < n; i++) w[i] = switch (typ) { case "hc0" -> 1; case "hc1", "robust" -> (double) n / (n - k); case "hc2" -> 1 / (1 - h[i]); case "hc3" -> 1 / ((1 - h[i]) * (1 - h[i])); default -> throw new IllegalArgumentException("PoliAn: unknown vce type " + typ); };
                double[] ew = new double[n]; for (int i = 0; i < n; i++) ew[i] = e[i] * Math.sqrt(w[i]);
                double[][] U = M.mulRows(X, ew); V = M.mul(M.mul(B, M.tmul(U, U)), B);
                txt = "Heteroskedasticity-robust (" + typ.toUpperCase(Locale.ROOT) + ")";
            }
        }
        dfOut[0] = df; txtOut[0] = txt; return V;
    }
    static int max(int[] a) { int m = Integer.MIN_VALUE; for (int v : a) m = Math.max(m, v); return m; }

    public static PResult ols(double[] y, double[][] X) { return ols(y, X, null); }
    public static PResult ols(double[] y, double[] x) { return ols(y, M.column(x), null); }
    public static PResult ols(double[] y, double[] x, Opts o) { return ols(y, M.column(x), o); }

    /** Linear regression with classical, robust, clustered or Newey-West errors; constant last. */
    public static PResult ols(double[] y, double[][] X, Opts o) {
        o = Opts.or(o); int n = y.length; if (X == null) X = new double[n][0];
        check(y, "y"); check(X, "X");
        if (X.length != n) throw new IllegalArgumentException("PoliAn: y and X must have the same number of rows.");
        String[] nm = names(o, M.cols(X), "x"); boolean con = o.bool("const", true); String note = null;
        if (con) { X = M.hcat(X, M.ones(n)); nm = append(nm, "_cons"); }
        int m = M.cols(X);
        // check in the order [const, X...]
        int[] ord = new int[m]; ord[0] = m - 1; for (int j = 0; j < m - 1; j++) ord[j + 1] = j;
        if (!con) for (int j = 0; j < m; j++) ord[j] = j == 0 ? m - 1 : j - 1;
        int[] kp = M.keep(M.cols(X, ord)); Set<Integer> keepSet = new HashSet<>(); for (int j : kp) keepSet.add(ord[j]);
        List<Integer> kk = new ArrayList<>(); for (int j = 0; j < m; j++) if (keepSet.contains(j)) kk.add(j);
        if (kk.size() < m) {
            List<String> dr = new ArrayList<>(); for (int j = 0; j < m; j++) if (!keepSet.contains(j)) dr.add(nm[j]);
            note = "Dropped because of collinearity: " + String.join(", ", dr);
            int[] ki = kk.stream().mapToInt(Integer::intValue).toArray(); X = M.cols(X, ki); String[] n2 = new String[ki.length]; for (int i = 0; i < ki.length; i++) n2[i] = nm[ki[i]]; nm = n2;
        }
        int k = M.cols(X); if (n <= k) throw new IllegalArgumentException("PoliAn: more coefficients than observations.");
        double[] ys = y.clone(); double[][] Xs = X; double[] wt = M.ones(n);
        if (o.has("weights")) {
            wt = o.vec("weights").clone(); for (double w : wt) if (w < 0) throw new IllegalArgumentException("PoliAn: weights must not be negative.");
            double mw = M.mean(wt); double[] sw = new double[n]; for (int i = 0; i < n; i++) { wt[i] /= mw; sw[i] = Math.sqrt(wt[i]); ys[i] = y[i] * sw[i]; }
            Xs = M.mulRows(X, sw);
        }
        double[][] B = M.inv(M.tmul(Xs, Xs)); double[] b = M.solve(Xs, ys); double[] e = M.sub(ys, M.mul(Xs, b));
        double[] dfo = new double[1]; String[] txt = new String[1]; double[][] V = vce(Xs, e, B, o, dfo, txt);
        PResult r = PResult.of("sp_ols", "Linear regression", b, V, dfo[0], nm, n, o.dbl("level", 0.95));
        double ssr = M.dot(e, e), my = 0; if (con) { for (int i = 0; i < n; i++) my += wt[i] * y[i]; my /= n; }
        double tss = 0; for (int i = 0; i < n; i++) tss += wt[i] * (y[i] - my) * (y[i] - my);
        r.r2 = 1 - ssr / tss; r.r2a = 1 - (1 - r.r2) * (n - (con ? 1 : 0)) / (n - k); r.rmse = Math.sqrt(ssr / (n - k));
        r.yhat = M.mul(X, b); r.e = M.sub(y, r.yhat); r.X = X; r.y = y.clone(); r.k = k;
        List<Integer> ks = new ArrayList<>(); for (int j = 0; j < k; j++) if (!nm[j].equals("_cons")) ks.add(j);
        if (!ks.isEmpty() && ks.size() <= r.df) { Wald w = test(r, ks.stream().mapToInt(Integer::intValue).toArray()); r.F = w.stat; r.Fp = w.p; }
        r.info("Observations", String.valueOf(n)); r.info("R-squared", String.format(Locale.ROOT, "%.4f", r.r2)); r.info("Root MSE", String.format(Locale.ROOT, "%.5g", r.rmse));
        r.info("F statistic (p-value)", String.format(Locale.ROOT, "%.4g (%.4f)", r.F, r.Fp)); r.info("Standard errors", txt[0]);
        if (note != null) r.notes.add(note);
        return r;
    }
    static String[] append(String[] a, String... b) { String[] o = Arrays.copyOf(a, a.length + b.length); System.arraycopy(b, 0, o, a.length, b.length); return o; }

    /** Result of a Wald test. */
    public static final class Wald {
        public double stat, p, df1, df2; public String dist;
        public String summary() { return dist.equals("F") ? String.format(Locale.ROOT, "F(%d, %d) = %.4f, p = %.4f", (int) df1, (int) df2, stat, p) : String.format(Locale.ROOT, "chi2(%d) = %.4f, p = %.4f", (int) df1, stat, p); }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }

    /** Test that the coefficients with these 0-based indices are zero. */
    public static Wald test(PResult r, int... idx) {
        double[][] R = new double[idx.length][r.b.length]; for (int i = 0; i < idx.length; i++) R[i][idx[i]] = 1;
        return test(r, R, new double[idx.length]);
    }
    /** Test that the named coefficients are zero. */
    public static Wald test(PResult r, String... names) {
        if (names.length == 1 && names[0].trim().contains(" ")) names = names[0].trim().split("\\s+");
        int[] j = new int[names.length];
        for (int i = 0; i < names.length; i++) { j[i] = r.index(names[i]); if (j[i] < 0) throw new IllegalArgumentException("PoliAn: unknown coefficient " + names[i]); }
        return test(r, j);
    }
    /** Wald test of R b = q. */
    public static Wald test(PResult r, double[][] R, double[] q) {
        int m = R.length; double[] d = M.sub(M.mul(R, r.b), q);
        double[][] RVR = M.mul(M.mul(R, r.V), M.t(R)); double W = M.dot(d, M.solve(RVR, d));
        Wald w = new Wald(); w.df1 = m; w.df2 = r.df;
        if (Double.isInfinite(r.df)) { w.dist = "chi2"; w.stat = W; w.p = Dist.chi2Upper(Math.max(W, 0), m); }
        else { w.dist = "F"; w.stat = W / m; w.p = Dist.fUpper(Math.max(W, 0) / m, m, r.df); }
        return w;
    }

    /** Diagnostics: each test is [statistic, p-value]. */
    public static final class Diag {
        public double[] bp, white, bg, reset, jb, vif; public double dw;
        public String summary() {
            StringBuilder s = new StringBuilder("Diagnostics                         statistic   p-value\n");
            s.append(String.format(Locale.ROOT, "Breusch-Pagan  (H0 homoskedastic) %10.3f %9.4f%n", bp[0], bp[1]));
            s.append(String.format(Locale.ROOT, "White          (H0 homoskedastic) %10.3f %9.4f%n", white[0], white[1]));
            s.append(String.format(Locale.ROOT, "Breusch-Godfrey (H0 no autocorr.) %10.3f %9.4f%n", bg[0], bg[1]));
            s.append(String.format(Locale.ROOT, "Durbin-Watson                     %10.3f%n", dw));
            s.append(String.format(Locale.ROOT, "RESET       (H0 functional form)  %10.3f %9.4f%n", reset[0], reset[1]));
            s.append(String.format(Locale.ROOT, "Jarque-Bera    (H0 normal errors) %10.3f %9.4f%n", jb[0], jb[1]));
            s.append(String.format(Locale.ROOT, "Largest variance inflation factor %10.3f", vif.length == 0 ? Double.NaN : M.max(vif)));
            return s.toString();
        }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }

    public static Diag diag(PResult r) { return diag(r, 1); }
    public static Diag diag(PResult r, int lags) {
        double[][] X = r.X; double[] e = r.e; int n = (int) r.n; Diag D = new Diag();
        List<Integer> jc = new ArrayList<>(); for (int j = 0; j < r.names.length; j++) if (!r.names[j].equals("_cons")) jc.add(j);
        double[][] Xs = M.cols(X, jc.stream().mapToInt(Integer::intValue).toArray()); int k = M.cols(Xs);
        double[] e2 = M.sq(e);
        PResult a = ols(e2, Xs); D.bp = new double[] {n * a.r2, Dist.chi2Upper(Math.max(n * a.r2, 0), k)};
        List<double[]> Wc = new ArrayList<>(); for (int j = 0; j < k; j++) Wc.add(M.col(Xs, j));
        for (int i = 0; i < k; i++) for (int j = i; j < k; j++) { double[] v = new double[n]; for (int l = 0; l < n; l++) v[l] = Xs[l][i] * Xs[l][j]; Wc.add(v); }
        double[][] W1 = new double[n][Wc.size() + 1]; for (int l = 0; l < n; l++) { W1[l][0] = 1; for (int j = 0; j < Wc.size(); j++) W1[l][j + 1] = Wc.get(j)[l]; }
        int[] kw = M.keep(W1); int[] kw2 = Arrays.stream(kw).filter(v -> v > 0).toArray();
        double[][] W = M.cols(W1, kw2); int q = M.cols(W);
        if (n > q + 1) { a = ols(e2, W); D.white = new double[] {n * a.r2, Dist.chi2Upper(Math.max(n * a.r2, 0), q)}; } else D.white = new double[] {Double.NaN, Double.NaN};
        double[][] L = new double[n][lags]; for (int l = 1; l <= lags; l++) for (int i = l; i < n; i++) L[i][l - 1] = e[i - l];
        if (n > k + lags + 1) { a = ols(e, M.hcat(Xs, L)); double s = n * (1 - M.dot(a.e, a.e) / M.dot(e, e)); D.bg = new double[] {s, Dist.chi2Upper(Math.max(s, 0), lags)}; } else D.bg = new double[] {Double.NaN, Double.NaN};
        double s = 0; for (int i = 1; i < n; i++) s += (e[i] - e[i - 1]) * (e[i] - e[i - 1]); D.dw = s / M.dot(e, e);
        double sd = M.stdev(r.yhat); double[] f2 = new double[n], f3 = new double[n]; for (int i = 0; i < n; i++) { double f = r.yhat[i] / sd; f2[i] = f * f; f3[i] = f * f * f; }
        D.reset = new double[] {Double.NaN, Double.NaN};
        if (n > k + 3) { a = ols(r.y, M.hcat(Xs, M.column(f2), M.column(f3))); double w = ((M.dot(e, e) - M.dot(a.e, a.e)) / 2) / (M.dot(a.e, a.e) / a.df); D.reset = new double[] {w, Dist.fUpper(Math.max(w, 0), 2, a.df)}; }
        D.jb = jarqueBera(e);
        D.vif = new double[k];
        for (int j = 0; j < k; j++) { D.vif[j] = 1; if (k > 1) { int[] oth = new int[k - 1]; int c = 0; for (int l = 0; l < k; l++) if (l != j) oth[c++] = l; a = ols(M.col(Xs, j), M.cols(Xs, oth)); D.vif[j] = 1 / (1 - a.r2); } }
        return D;
    }
    static double[] jarqueBera(double[] e) {
        int n = e.length; double m = M.mean(e), m2 = 0, m3 = 0, m4 = 0;
        for (double v : e) { double z = v - m; m2 += z * z; m3 += z * z * z; m4 += z * z * z * z; } m2 /= n; m3 /= n; m4 /= n;
        double jb = n / 6.0 * (Math.pow(m3 / Math.pow(m2, 1.5), 2) + Math.pow(m4 / (m2 * m2) - 3, 2) / 4);
        return new double[] {jb, Dist.chi2Upper(jb, 2)};
    }

    /** Partial regression (Frisch-Waugh-Lovell). */
    public static final class Fwl { public double[] b, ry, full; public double[][] rx; }
    public static Fwl fwl(double[] y, double[][] x, double[][] Z) {
        int n = y.length; double[][] W = M.hcat(Z, M.ones(n)); Fwl f = new Fwl();
        f.ry = M.sub(y, M.mul(W, M.solve(W, y)));
        f.rx = M.sub(x, M.mul(W, M.solve(W, x)));
        f.b = M.solve(f.rx, f.ry); PResult r = ols(y, M.hcat(x, Z)); f.full = Arrays.copyOf(r.b, M.cols(x)); return f;
    }
    public static Fwl fwl(double[] y, double[] x, double[][] Z) { return fwl(y, M.column(x), Z); }
    public static Fwl fwl(double[] y, double[] x, double[] z) { return fwl(y, M.column(x), M.column(z)); }

    /** Omitted variable bias: short = long + gamma * delta. */
    public static final class Ovb {
        public double shortB, longB, gamma, delta, bias;
        public String summary() { return String.format(Locale.ROOT, "Short %.4f = long %.4f + bias %.4f (effect %.4f x slope %.4f)", shortB, longB, bias, gamma, delta); }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public static Ovb ovb(double[] y, double[] x, double[] c) { return ovb(y, x, c, null); }
    public static Ovb ovb(double[] y, double[] x, double[] c, double[][] Z) {
        PResult s = ols(y, M.hcat(M.column(x), Z)), l = ols(y, M.hcat(M.column(x), M.column(c), Z)), a = ols(c, M.hcat(M.column(x), Z));
        Ovb o = new Ovb(); o.shortB = s.b[0]; o.longB = l.b[0]; o.gamma = l.b[1]; o.delta = a.b[0]; o.bias = o.gamma * o.delta; return o;
    }

    /** Predictions [yhat, se] from a linear model; X without the constant. */
    public static double[][] predict(PResult r, double[][] X) {
        if (r.names[r.names.length - 1].equals("_cons") && M.cols(X) == r.b.length - 1) X = M.hcat(X, M.ones(X.length));
        double[] yh = M.mul(X, r.b); double[][] XV = M.mul(X, r.V); double[][] o = new double[X.length][2];
        for (int i = 0; i < X.length; i++) { o[i][0] = yh[i]; o[i][1] = Math.sqrt(M.dot(XV[i], X[i])); }
        return o;
    }
}
