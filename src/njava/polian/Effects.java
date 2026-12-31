package njava.polian;

import java.util.*;

/** Treatment effects and matching (Scipoly sp_ate, sp_match, sp_psmatch, sp_balance, sp_strata, sp_simpson, sp_potential). */
public final class Effects {
    private Effects() {}

    static int count(double[] d, double v) { int c = 0; for (double x : d) if (x == v) c++; return c; }
    static int[] where(double[] d, double v) { boolean[] b = new boolean[d.length]; for (int i = 0; i < d.length; i++) b[i] = d[i] == v; return M.find(b); }

    // ------------------------------------------------------------------ sp_ate
    public static PResult ate(double[] y, double[] d) { return ate(y, d, null, null); }
    public static PResult ate(double[] y, double[] d, double[][] X) { return ate(y, d, X, null); }

    public static PResult ate(double[] y, double[] d, double[][] X, Opts o) {
        o = Opts.or(o); Reg.check(y, "y"); Reg.check(d, "d"); Reg.check(X, "X");
        if (X != null && M.cols(X) == 0) X = null;
        for (double v : d) if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn ate: d must be 0/1 with at least two units in each group.");
        if (count(d, 1) < 2 || count(d, 0) < 2) throw new IllegalArgumentException("PoliAn ate: d must be 0/1 with at least two units in each group.");
        String meth = o.str("method", X == null ? "diff" : "aipw"), eff = o.str("effect", "ate"); double lev = o.dbl("level", 0.95);
        List<String> note = new ArrayList<>(); double[] ps = null, wt = Wt.of(o, y.length), cl = o.vec("cluster"); if (cl != null && cl.length != y.length) throw new IllegalArgumentException("PoliAn ate: cluster must have one row per observation.");
        String[] nm = {eff.toUpperCase(Locale.ROOT), "Mean if treated", "Mean if untreated"};
        double[] B; double[][] V; int n; String ttl;
        if (meth.equals("diff") && (wt != null || cl != null)) {
            double[] d0 = new double[d.length]; for (int i = 0; i < d.length; i++) d0[i] = 1 - d[i]; Opts q = Opts.of("const", false, "weights", wt); if (cl != null) q.set("cluster", cl); else q.set("vce", "hc1");
            PResult l = Reg.ols(y, M.hcat(M.column(d), d0), q); double[][] R = {{1, -1}, {1, 0}, {0, 1}}; B = M.mul(R, l.b); V = M.mul(M.mul(R, l.V), M.t(R)); n = y.length; ttl = "Difference in means";
        } else if (meth.equals("diff")) {
            int[] a = where(d, 1), b = where(d, 0); double[] ya = M.rowsOf(y, a), yb = M.rowsOf(y, b);
            double m1 = M.mean(ya), m0 = M.mean(yb), v1 = M.variance(ya) / a.length, v0 = M.variance(yb) / b.length;
            V = new double[][] {{v1 + v0, v1, -v0}, {v1, v1, 0}, {-v0, 0, v0}}; B = new double[] {m1 - m0, m1, m0}; n = y.length; ttl = "Difference in means";
        } else {
            if (X == null) throw new IllegalArgumentException("PoliAn ate: method " + meth + " needs covariates X.");
            if (eff.equals("att") && meth.equals("aipw")) throw new IllegalArgumentException("PoliAn ate: aipw estimates the ATE only. Use ra or ipw for the ATT.");
            if (!List.of("ra", "ipw", "aipw").contains(meth) || !List.of("ate", "att").contains(eff)) throw new IllegalArgumentException("PoliAn ate: unknown method or effect.");
            if (!meth.equals("ra")) {
                PResult l = Binary.logit(d, X, Opts.of("weights", wt)); ps = l.phat; double tr = o.dbl("trim", 0);
                if (tr > 0) {
                    boolean[] kb = new boolean[ps.length]; for (int i = 0; i < ps.length; i++) kb[i] = ps[i] >= tr && ps[i] <= 1 - tr; int[] k = M.find(kb);
                    note.add(String.format(Locale.ROOT, "Trimmed %d observations outside [%s, %s].", y.length - k.length, g(tr), g(1 - tr)));
                    y = M.rowsOf(y, k); d = M.rowsOf(d, k); X = M.rowsOf(X, k); wt = Wt.at(wt, k); if (cl != null) cl = M.rowsOf(cl, k); l = Binary.logit(d, X, Opts.of("weights", wt)); ps = l.phat;
                }
                if (M.min(ps) < 0.01 || M.max(ps) > 0.99) note.add("Warning: some propensity scores are below 0.01 or above 0.99 (weak overlap).");
            }
            n = y.length; double[][] Z = M.hcat(X, M.ones(n)); Z = M.cols(Z, M.keep(Z)); int kz = M.cols(Z);
            int[] a = where(d, 1), b = where(d, 0); List<Double> th = new ArrayList<>();
            if (!meth.equals("ipw")) {
                double[][] Za = M.rowsOf(Z, a), Zb = M.rowsOf(Z, b);
                if (M.keep(Za).length < kz || M.keep(Zb).length < kz) throw new IllegalArgumentException("PoliAn ate: covariates are collinear within a treatment group.");
                double[] ya = M.rowsOf(y, a), yb = M.rowsOf(y, b); if (wt != null) { double[] sa = Wt.sqrt(M.rowsOf(wt, a)), sb = Wt.sqrt(M.rowsOf(wt, b)); Za = M.mulRows(Za, sa); Zb = M.mulRows(Zb, sb); ya = M.times(ya, sa); yb = M.times(yb, sb); }
                for (double v : M.solve(Za, ya)) th.add(v); for (double v : M.solve(Zb, yb)) th.add(v);
            }
            if (!meth.equals("ra")) {
                double[] gg = new double[kz];
                for (int it = 0; it < 60; it++) {
                    double[] p = new double[n], w = new double[n], r = new double[n]; double[] zg = M.mul(Z, gg);
                    for (int i = 0; i < n; i++) { p[i] = 1 / (1 + Math.exp(-zg[i])); w[i] = p[i] * (1 - p[i]); r[i] = d[i] - p[i]; if (wt != null) { w[i] *= wt[i]; r[i] *= wt[i]; } }
                    double[] s = M.solve(M.tmul(Z, M.mulRows(Z, w)), M.tmul(Z, r)); gg = M.add(gg, s); if (M.maxAbs(s) < 1e-12) break;
                }
                for (double v : gg) th.add(v);
            }
            int q = th.size(); double[] t0 = new double[q + 2]; for (int i = 0; i < q; i++) t0[i] = th.get(i);
            double[] t1 = t0.clone(); t1[q] = 1; t1[q + 1] = 1;
            double[][] m0 = temom(t0, y, d, Z, wt, meth, eff), w1 = temom(t1, y, d, Z, wt, meth, eff);
            double s1 = 0, s1d = 0, s2 = 0, s2d = 0; for (int i = 0; i < n; i++) { s1 += m0[i][q]; s1d += m0[i][q] - w1[i][q]; s2 += m0[i][q + 1]; s2d += m0[i][q + 1] - w1[i][q + 1]; }
            t0[q] = s1 / s1d; t0[q + 1] = s2 / s2d; q += 2;
            double[][] mm = temom(t0, y, d, Z, wt, meth, eff); double[][] G = new double[q][q];
            for (int j = 0; j < q; j++) {
                double h = 1e-5 * Math.max(1, Math.abs(t0[j])); double[] u = t0.clone(), v = t0.clone(); u[j] += h; v[j] -= h;
                double[] mu = M.colMeans(temom(u, y, d, Z, wt, meth, eff)), mv = M.colMeans(temom(v, y, d, Z, wt, meth, eff));
                for (int i = 0; i < q; i++) G[i][j] = (mu[i] - mv[i]) / (2 * h);
            }
            double[][] Gi = M.inv(G); double sa = 1; if (cl != null) { int[] g = M.gid(cl); int nc = Reg.max(g) + 1; if (nc < 2) throw new IllegalArgumentException("PoliAn ate: at least two clusters are needed."); mm = M.gsum(mm, g, nc); sa = nc / (nc - 1.0); }
            double[][] W = M.scale(M.mul(M.mul(Gi, M.scale(M.tmul(mm, mm), sa / n)), M.t(Gi)), 1.0 / n);
            double[][] R = new double[3][q]; R[0][q - 2] = 1; R[0][q - 1] = -1; R[1][q - 2] = 1; R[2][q - 1] = 1;
            B = M.mul(R, t0); V = M.mul(M.mul(R, W), M.t(R));
            ttl = "Treatment effect by " + (meth.equals("ra") ? "regression adjustment" : meth.equals("ipw") ? "inverse probability weighting" : "augmented IPW (doubly robust)");
        }
        PResult r = PResult.of("sp_ate", ttl, B, V, Double.POSITIVE_INFINITY, nm, n, lev); r.notes.addAll(note); r.put("ps", ps); if (ps != null) r.phat = ps;
        r.info("Observations (treated)", String.format(Locale.ROOT, "%d (%d)", n, count(d, 1))); r.info("Standard errors", cl == null ? "Robust" : "Cluster-robust (" + M.unique(cl).length + " clusters)");
        return r;
    }
    static String g(double v) { return new java.text.DecimalFormat("0.######", java.text.DecimalFormatSymbols.getInstance(Locale.ROOT)).format(v); }

    static double[][] temom(double[] th, double[] y, double[] d, double[][] X, double[] wt, String meth, String eff) {
        int k = M.cols(X), n = y.length; double[] w = eff.equals("att") ? d : M.ones(n);
        int i0 = 0; List<double[]> cols = new ArrayList<>(); double[] b1 = null, b0 = null, p = null;
        if (!meth.equals("ipw")) {
            b1 = Arrays.copyOfRange(th, 0, k); b0 = Arrays.copyOfRange(th, k, 2 * k); i0 = 2 * k;
            double[] x1 = M.mul(X, b1), x0 = M.mul(X, b0);
            for (int j = 0; j < k; j++) { double[] c = new double[n]; for (int i = 0; i < n; i++) c[i] = X[i][j] * d[i] * (y[i] - x1[i]); cols.add(c); }
            for (int j = 0; j < k; j++) { double[] c = new double[n]; for (int i = 0; i < n; i++) c[i] = X[i][j] * (1 - d[i]) * (y[i] - x0[i]); cols.add(c); }
        }
        if (!meth.equals("ra")) {
            double[] gg = Arrays.copyOfRange(th, i0, i0 + k); double[] z = M.mul(X, gg); p = new double[n]; for (int i = 0; i < n; i++) p[i] = 1 / (1 + Math.exp(-z[i])); i0 += k;
            for (int j = 0; j < k; j++) { double[] c = new double[n]; for (int i = 0; i < n; i++) c[i] = X[i][j] * (d[i] - p[i]); cols.add(c); }
        }
        double t1 = th[i0], t0 = th[i0 + 1]; double[] c1 = new double[n], c0 = new double[n];
        double[] x1 = b1 == null ? null : M.mul(X, b1), x0 = b0 == null ? null : M.mul(X, b0);
        for (int i = 0; i < n; i++) {
            switch (meth) {
                case "ra" -> { c1[i] = w[i] * (x1[i] - t1); c0[i] = w[i] * (x0[i] - t0); }
                case "ipw" -> { if (eff.equals("ate")) { c1[i] = d[i] / p[i] * (y[i] - t1); c0[i] = (1 - d[i]) / (1 - p[i]) * (y[i] - t0); } else { c1[i] = d[i] * (y[i] - t1); c0[i] = (1 - d[i]) * p[i] / (1 - p[i]) * (y[i] - t0); } }
                default -> { c1[i] = x1[i] + d[i] * (y[i] - x1[i]) / p[i] - t1; c0[i] = x0[i] + (1 - d[i]) * (y[i] - x0[i]) / (1 - p[i]) - t0; }
            }
        }
        cols.add(c1); cols.add(c0);
        double[][] m = new double[n][cols.size()]; for (int j = 0; j < cols.size(); j++) { double[] c = cols.get(j); for (int i = 0; i < n; i++) m[i][j] = wt == null ? c[i] : wt[i] * c[i]; }
        return m;
    }

    // ------------------------------------------------------------------ matching
    /** Nearest neighbours in D: the M closest, keeping ties, within the caliper. */
    static int[] nn(double[] D, int Mn, double cal) {
        int n = D.length; if (n == 0) return new int[0];
        double[] s = D.clone(); Arrays.sort(s); double c = s[Math.min(Mn, n) - 1];
        double tol = c + 1e-10 * Math.max(c, 1e-10); List<Integer> J = new ArrayList<>();
        for (int i = 0; i < n; i++) if (D[i] <= tol && D[i] <= cal) J.add(i);
        return J.stream().mapToInt(Integer::intValue).toArray();
    }

    /**
     * Nearest neighbours on the propensity score with sampling weights. People with the same score can have different covariates, so each
     * person keeps their own weight (Austin, Jembere and Chiu 2018): the means of the two arms are weighted by w times the number of times used.
     * One neighbour with the weight of the treated person would describe the sample and not the population. Abadie-Imbens variance for w * (y - mean).
     */
    static PResult smatch(double[] y, double[] d, double[] p, double[] sw, String eff, int Mn, double cal, double lev) {
        int n = y.length; int[] t1 = where(d, 1), t0 = where(d, 0), use = eff.equals("ate") ? M.range(0, n) : eff.equals("atu") ? t0 : t1; int[][] P = new int[n][]; double[] K = new double[n], K2 = new double[n], w = new double[n]; int N = 0;
        for (int i : use) {
            int[] o = d[i] == 0 ? t1 : t0; double[] D = new double[o.length]; for (int a = 0; a < o.length; a++) D[a] = Math.abs(p[o[a]] - p[i]);
            int[] J = nn(D, Mn, cal); if (J.length == 0) continue; int m = J.length; P[i] = new int[m]; N++; w[i] += 1; for (int a = 0; a < m; a++) { int j = o[J[a]]; P[i][a] = j; K[j] += 1.0 / m; K2[j] += 1.0 / ((double) m * m); }
        }
        if (N == 0) throw new IllegalArgumentException("PoliAn: no unit could be matched within the caliper.");
        double[] S = new double[2], mu = new double[2], Q = new double[n]; for (int i = 0; i < n; i++) { w[i] = sw[i] * (w[i] + K[i]); int g = (int) d[i]; S[g] += w[i]; mu[g] += w[i] * y[i]; } mu[0] /= S[0]; mu[1] /= S[1];
        for (int i = 0; i < n; i++) { int g = (int) d[i]; Q[i] = sw[i] * (y[i] - mu[g]) / S[g]; } double V = 0;
        for (int i : use) if (P[i] != null) { double q = 0; for (int j : P[i]) q += Q[j]; q = Q[i] - q / P[i].length; V += q * q; }
        for (int i = 0; i < n; i++) {
            if (!(K[i] > 0)) continue; final int ii = i; int[] o = Arrays.stream(d[i] == 0 ? t0 : t1).filter(v -> v != ii).toArray(); double[] D = new double[o.length]; for (int a = 0; a < o.length; a++) D[a] = Math.abs(p[o[a]] - p[i]);
            int[] J = nn(D, 2, Double.POSITIVE_INFINITY); if (J.length == 0) continue; int m = J.length; double q = 0; for (int j : J) q += Q[o[j]]; q /= m;
            V += (eff.equals("ate") ? K[i] * K[i] + 2 * K[i] - K2[i] : K[i] * K[i] - K2[i]) * (double) m / (m + 1) * (Q[i] - q) * (Q[i] - q);
        }
        PResult r = PResult.of("sp_match", "", new double[] {mu[1] - mu[0]}, new double[][] {{V}}, Double.POSITIVE_INFINITY, new String[] {eff.toUpperCase(Locale.ROOT)}, n, lev);
        r.put("w", w); r.put("K", K); r.put("matched", N); r.put("tried", use.length); r.put("pairs", P); return r;
    }
    static PResult wmatch(double[] y, double[] d, double[][] X, double[] wt, double[][] A, String eff, int Mn, double cal, boolean bc, double[][] Xb, double lev) {
        int n = y.length; int[] t1 = where(d, 1), t0 = where(d, 0); double[] sw = Wt.orOnes(wt, n); double[][] R = M.cholU(A); double[][] Z = M.mul(X, M.t(R)); int q = M.cols(Z);
        double[] K = new double[n], K2 = new double[n], tau = M.fill(n, Double.NaN), w = new double[n]; double[][] mu = new double[n][2]; int[] nm = new int[n];
        int[] use = eff.equals("ate") ? M.range(0, n) : eff.equals("atu") ? t0 : t1;
        int[][] P = new int[n][];
        for (int i : use) {
            int[] o = d[i] == 0 ? t1 : t0; double[] D = new double[o.length];
            for (int a = 0; a < o.length; a++) { double s = 0; for (int c = 0; c < q; c++) { double v = Z[o[a]][c] - Z[i][c]; s += v * v; } D[a] = Math.sqrt(s); }
            int[] J = nn(D, Mn, cal);
            if (J.length > 0) { int[] j = new int[J.length]; for (int a = 0; a < J.length; a++) j[a] = o[J[a]]; int m = j.length; nm[i] = m; P[i] = j; double S = 0; for (int jj : j) S += sw[jj]; for (int jj : j) { double c = sw[i] * sw[jj] / S; K[jj] += c; K2[jj] += c * c; } }
        }
        List<Integer> usl = new ArrayList<>(); for (int i : use) if (nm[i] > 0) usl.add(i);
        int N = usl.size(); if (N == 0) throw new IllegalArgumentException("PoliAn: no unit could be matched within the caliper.");
        if (bc) {
            for (int gi = 0; gi <= 1; gi++) {
                List<Integer> ql = new ArrayList<>(); for (int i = 0; i < n; i++) if (d[i] == gi && K[i] > 0) ql.add(i);
                if (ql.isEmpty()) continue;
                int[] qa = ql.stream().mapToInt(Integer::intValue).toArray(); int kb = M.cols(Xb) + 1;
                double[][] W = new double[qa.length][kb]; double[] ys = new double[qa.length];
                for (int a = 0; a < qa.length; a++) { double s = Math.sqrt(K[qa[a]]); for (int c = 0; c < kb - 1; c++) W[a][c] = Xb[qa[a]][c] * s; W[a][kb - 1] = s; ys[a] = s * y[qa[a]]; }
                int[] kk = M.keep(W); double[] bb = new double[kb]; double[] sol = M.solve(M.cols(W, kk), ys); for (int a = 0; a < kk.length; a++) bb[kk[a]] = sol[a];
                for (int i = 0; i < n; i++) { double v = bb[kb - 1]; for (int c = 0; c < kb - 1; c++) v += Xb[i][c] * bb[c]; mu[i][gi] = v; }
            }
        }
        double est = 0, SW = 0;
        for (int i : usl) {
            int[] j = P[i]; int gcol = (int) (1 - d[i]); // Scipoly g = 2 - d(i), 1-based column -> 0-based 1-d
            double yc = 0, S = 0; for (int jj : j) { yc += sw[jj] * (y[jj] + mu[i][gcol] - mu[jj][gcol]); S += sw[jj]; } yc /= S;
            tau[i] = (2 * d[i] - 1) * (y[i] - yc); est += sw[i] * tau[i]; SW += sw[i];
        }
        est /= SW; double[] s2 = new double[n];
        for (int i = 0; i < n; i++) {
            if (!(K[i] > 0)) continue;
            int[] o0 = d[i] == 0 ? t0 : t1; final int ii = i; int[] o = Arrays.stream(o0).filter(v -> v != ii).toArray(); double[] D = new double[o.length];
            for (int a = 0; a < o.length; a++) { double s = 0; for (int c = 0; c < q; c++) { double v = Z[o[a]][c] - Z[i][c]; s += v * v; } D[a] = Math.sqrt(s); }
            int[] J = nn(D, 2, Double.POSITIVE_INFINITY);
            if (J.length > 0) { int m = J.length; double my = 0; for (int jj : J) my += y[o[jj]]; my /= m; s2[i] = (double) m / (m + 1) * (y[i] - my) * (y[i] - my); }
        }
        double V = 0; for (int i : usl) V += sw[i] * sw[i] * (tau[i] - est) * (tau[i] - est);
        for (int i = 0; i < n; i++) { double a = eff.equals("ate") ? K[i] * K[i] + 2 * sw[i] * K[i] - K2[i] : K[i] * K[i] - K2[i]; V += a * s2[i]; }
        V /= SW * SW;
        PResult r = PResult.of("sp_match", "", new double[] {est}, new double[][] {{V}}, Double.POSITIVE_INFINITY, new String[] {eff.toUpperCase(Locale.ROOT)}, n, lev);
        for (int i : usl) w[i] = sw[i]; for (int i = 0; i < n; i++) w[i] += K[i];
        r.put("w", w); r.put("K", K); r.put("matched", N); r.put("tried", use.length); r.put("tau", tau); r.put("pairs", P);
        return r;
    }

    public static PResult match(double[] y, double[] d, double[][] X) { return match(y, d, X, null); }
    /** Nearest-neighbour covariate matching with Abadie-Imbens standard errors. */
    public static PResult match(double[] y, double[] d, double[][] X, Opts o) {
        o = Opts.or(o); Reg.check(y, "y"); Reg.check(d, "d"); Reg.check(X, "X");
        String met = o.str("metric", "mahalanobis"), eff = o.str("effect", "att"); int Mn = o.integer("m", 1); boolean bc = o.bool("biasadj", false);
        for (double v : d) if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn match: d must be 0/1 and effect att, ate or atu.");
        if (!List.of("att", "ate", "atu").contains(eff)) throw new IllegalArgumentException("PoliAn match: d must be 0/1 and effect att, ate or atu.");
        int k = M.cols(X), n = X.length; double[] mX = M.colMeans(X); double[][] U = new double[n][k]; for (int i = 0; i < n; i++) for (int j = 0; j < k; j++) U[i][j] = X[i][j] - mX[j];
        double[][] S = M.scale(M.tmul(U, U), 1.0 / (n - 1)); double[][] A;
        switch (met) {
            case "mahalanobis" -> A = M.inv(S);
            case "ivariance" -> { A = new double[k][k]; for (int j = 0; j < k; j++) A[j][j] = 1 / S[j][j]; }
            case "euclidean" -> A = M.eye(k);
            default -> throw new IllegalArgumentException("PoliAn match: unknown metric.");
        }
        PResult r = wmatch(y, d, X, Wt.of(o, n), M.sym(A), eff, Mn, o.dbl("caliper", Double.POSITIVE_INFINITY), bc, X, o.dbl("level", 0.95));
        r.title = "Nearest-neighbour matching (" + met + ")";
        r.info("Observations", String.valueOf(n)); r.info("Matched", r.get("matched") + " of " + r.get("tried"));
        r.info("Neighbours; bias adjustment", Mn + "; " + (bc ? "yes" : "no")); r.info("Standard errors", "Abadie-Imbens robust");
        return r;
    }

    static double[] psw(double[] y, double[] d, double[] ps, double[] sw, String meth, double h, double[] wOut, int[] NOut) {
        int[] a = where(d, 1), b = where(d, 0); double[] w = new double[y.length]; double s = 0, S = 0; int N = 0;
        for (int i : a) {
            double[] kk = new double[b.length]; double q = 0;
            for (int j = 0; j < b.length; j++) { double u = Math.abs(ps[b[j]] - ps[i]) / h; kk[j] = meth.equals("kernel") ? (u < 1 ? 1 - u * u : 0) : (u <= 1 ? 1 : 0); if (sw != null) kk[j] *= sw[b[j]]; q += kk[j]; }
            if (q > 0) { double wi = sw == null ? 1 : sw[i], sy = 0; for (int j = 0; j < b.length; j++) { kk[j] /= q; sy += kk[j] * y[b[j]]; w[b[j]] += wi * kk[j]; } s += wi * (y[i] - sy); S += wi; w[i] = wi; N++; }
        }
        if (wOut != null) System.arraycopy(w, 0, wOut, 0, w.length); if (NOut != null) NOut[0] = N;
        return new double[] {N > 0 ? s / S : Double.NaN};
    }

    public static PResult psmatch(double[] y, double[] d, double[][] X) { return psmatch(y, d, X, null); }
    /** Propensity score matching: nearest neighbour, radius or kernel. */
    public static PResult psmatch(double[] y, double[] d, double[][] X, Opts o) {
        o = Opts.or(o); Reg.check(y, "y"); Reg.check(d, "d"); int n = y.length; String lk = o.str("link", "logit"), meth = o.str("method", "nn"), eff = o.str("effect", "att"); double lev = o.dbl("level", 0.95); double[] wt = Wt.of(o, n);
        double[] ps = o.has("ps") ? o.vec("ps") : Binary.fit(d, X, Opts.of("weights", wt), lk).phat;
        int[] a = where(d, 1), b = where(d, 0); int[] kp = M.range(0, n);
        if (o.bool("support", true)) {
            boolean[] ok = new boolean[n]; Arrays.fill(ok, true);
            double mb0 = Double.POSITIVE_INFINITY, mb1 = Double.NEGATIVE_INFINITY, ma0 = Double.POSITIVE_INFINITY, ma1 = Double.NEGATIVE_INFINITY;
            for (int i : b) { mb0 = Math.min(mb0, ps[i]); mb1 = Math.max(mb1, ps[i]); } for (int i : a) { ma0 = Math.min(ma0, ps[i]); ma1 = Math.max(ma1, ps[i]); }
            if (!eff.equals("atu")) for (int i : a) ok[i] = ps[i] >= mb0 && ps[i] <= mb1;
            if (!eff.equals("att")) for (int i : b) ok[i] = ps[i] >= ma0 && ps[i] <= ma1;
            kp = M.find(ok);
        }
        double[] Y = M.rowsOf(y, kp), D = M.rowsOf(d, kp), p = M.rowsOf(ps, kp), wk = Wt.at(wt, kp); double[] w = new double[n]; PResult r; String se, tr; int N;
        if (meth.equals("nn")) {
            if (o.has("cluster")) throw new IllegalArgumentException("PoliAn psmatch: \"cluster\" is not available for nearest-neighbour matching. Use \"method\", \"kernel\" (or \"radius\"), which draws whole clusters for its standard errors, or ate(Y, D, X, \"cluster\", id).");
            int Mn = o.integer("m", 1); double cp = o.dbl("caliper", Double.POSITIVE_INFINITY); r = wk != null ? smatch(Y, D, p, wk, eff, Mn, cp, lev) : wmatch(Y, D, M.column(p), null, new double[][] {{1}}, eff, Mn, cp, false, null, lev);
            se = "Abadie-Imbens, score taken as known"; double[] rw = r.vec("w"); for (int i = 0; i < kp.length; i++) w[kp[i]] = rw[i]; N = (Integer) r.get("matched"); tr = "nearest neighbour (" + Mn + ")";
        } else if (meth.equals("kernel") || meth.equals("radius")) {
            if (!eff.equals("att")) throw new IllegalArgumentException("PoliAn psmatch: radius and kernel matching estimate the ATT only.");
            double h = meth.equals("kernel") ? o.dbl("bw", 0.06) : o.dbl("caliper", 0.05);
            double[] ww = new double[Y.length]; int[] No = new int[1]; double e = psw(Y, D, p, wk, meth, h, ww, No)[0]; N = No[0]; for (int i = 0; i < kp.length; i++) w[kp[i]] = ww[i];
            int Bn = o.integer("reps", 200); Random rng = new Random(o.integer("seed", 12345)); List<Double> bs = new ArrayList<>();
            int[][] mem = null; if (o.has("cluster")) { int[] g = M.gid(o.vec("cluster")); int G = Reg.max(g) + 1; if (G < 2) throw new IllegalArgumentException("PoliAn psmatch: at least two clusters are needed."); mem = new int[G][]; for (int c = 0; c < G; c++) { final int cc = c; mem[c] = java.util.stream.IntStream.range(0, n).filter(i -> g[i] == cc).toArray(); } }
            for (int it = 0; it < Bn; it++) {
                int[] j;   // a bootstrap sample of rows, or of whole clusters
                if (mem == null) { j = new int[n]; for (int i = 0; i < n; i++) j[i] = rng.nextInt(n); }
                else { int[][] pk = new int[mem.length][]; for (int c = 0; c < pk.length; c++) pk[c] = mem[rng.nextInt(mem.length)]; j = Arrays.stream(pk).flatMapToInt(Arrays::stream).toArray(); }
                final int nj = j.length; double[] yj = M.rowsOf(y, j), dj = M.rowsOf(d, j), wj = Wt.at(wt, j); double sd = M.sum(dj);
                if (sd > 1 && sd < nj - 1) {
                    double[] pj = null;
                    if (o.has("ps")) pj = M.rowsOf(ps, j); else { try { pj = Binary.fit(dj, M.rowsOf(X, j), Opts.of("weights", wj), lk).phat; } catch (RuntimeException ex) { pj = null; } }
                    if (pj != null) {
                        int[] q;
                        if (o.bool("support", true)) {
                            double lo = Double.POSITIVE_INFINITY, hi = Double.NEGATIVE_INFINITY; for (int i = 0; i < nj; i++) if (dj[i] == 0) { lo = Math.min(lo, pj[i]); hi = Math.max(hi, pj[i]); }
                            boolean[] qb = new boolean[nj]; for (int i = 0; i < nj; i++) qb[i] = dj[i] == 0 || (pj[i] >= lo && pj[i] <= hi); q = M.find(qb);
                        } else q = M.range(0, nj);
                        double v = psw(M.rowsOf(yj, q), M.rowsOf(dj, q), M.rowsOf(pj, q), Wt.at(wj, q), meth, h, null, null)[0]; if (!Double.isNaN(v)) bs.add(v);
                    }
                }
            }
            double[] bsa = bs.stream().mapToDouble(Double::doubleValue).toArray();
            r = PResult.of("sp_psmatch", "", new double[] {e}, new double[][] {{bsa.length > 1 ? M.variance(bsa) : Double.NaN}}, Double.POSITIVE_INFINITY, new String[] {"ATT"}, n, lev);
            se = (mem == null ? "Bootstrap (" : "Cluster bootstrap (" + mem.length + " clusters, ") + bsa.length + " replications)"; tr = meth + " (" + g(h) + ")"; r.put("boot", bsa);
        } else throw new IllegalArgumentException("PoliAn psmatch: unknown method " + meth);
        r.cmd = "sp_psmatch"; r.title = "Propensity score matching: " + tr; r.put("ps", ps); r.phat = ps; r.put("w", w); r.put("keep", kp); r.put("matched", N);
        r.info.clear(); r.info("Observations (off support)", n + " (" + (n - kp.length) + ")"); r.info("Matched", String.valueOf(N)); r.info("Standard errors", se);
        return r;
    }

    // ------------------------------------------------------------------ balance, cells, Simpson, potential outcomes
    public static final class Balance {
        public String[] names; public double[] before, after, vr, p;
        public String summary() {
            StringBuilder s = new StringBuilder(String.format(Locale.ROOT, "%-16s%12s%12s%12s%12s%n", "Covariate", "Before (%)", "After (%)", "Var. ratio", "p before"));
            for (int j = 0; j < names.length; j++) s.append(String.format(Locale.ROOT, "%-16s%12.2f%12.2f%12.3f%12.4f%n", names[j], before[j], after[j], vr[j], p[j]));
            double mb = 0, ma = 0; for (int j = 0; j < names.length; j++) { mb += Math.abs(before[j]); ma += Math.abs(after[j]); }
            s.append(String.format(Locale.ROOT, "%-16s%12.2f%12.2f", "Mean absolute", mb / names.length, ma / names.length)); return s.toString();
        }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public static Balance balance(double[][] X, double[] d, double[] w) { return balance(X, d, w, null); }
    public static Balance balance(double[][] X, double[] d, double[] w, String[] names) {
        int k = M.cols(X); if (names == null) { names = new String[k]; for (int j = 0; j < k; j++) names[j] = "x" + (j + 1); }
        int[] a = where(d, 1), b = where(d, 0); Balance T = new Balance(); T.names = names; T.before = new double[k]; T.after = new double[k]; T.vr = new double[k]; T.p = new double[k];
        for (int j = 0; j < k; j++) {
            double[] x = M.col(X, j), xa = M.rowsOf(x, a), xb = M.rowsOf(x, b), wa = M.rowsOf(w, a), wb = M.rowsOf(w, b);
            double s = Math.sqrt((M.variance(xa) + M.variance(xb)) / 2); double m1 = M.dot(wa, xa) / M.sum(wa), m0 = M.dot(wb, xb) / M.sum(wb);
            T.before[j] = 100 * (M.mean(xa) - M.mean(xb)) / s; T.after[j] = 100 * (m1 - m0) / s;
            double v1 = 0, v0 = 0; for (int i = 0; i < xa.length; i++) v1 += wa[i] * (xa[i] - m1) * (xa[i] - m1); for (int i = 0; i < xb.length; i++) v0 += wb[i] * (xb[i] - m0) * (xb[i] - m0);
            T.vr[j] = (v1 / M.sum(wa)) / (v0 / M.sum(wb)); T.p[j] = Reg.ols(x, d).p[0];
        }
        return T;
    }

    public static PResult strata(double[] y, double[] d, double[][] S) { return strata(y, d, S, null); }
    public static PResult strata(double[] y, double[] d, double[] s) { return strata(y, d, M.column(s), null); }
    /** Exact matching on cells of discrete covariates: [ATE; ATT; ATU; regression weights]. */
    public static PResult strata(double[] y, double[] d, double[][] S, Opts o) {
        o = Opts.or(o); int n = y.length; double[] c = M.ones(n), sw = Wt.orOnes(Wt.of(o, n), n);
        for (int j = 0; j < M.cols(S); j++) { int[] g = M.gid(M.col(S, j)); int mg = Reg.max(g) + 1; double[] cc = new double[n]; for (int i = 0; i < n; i++) cc[i] = c[i] * (mg + 1) + (g[i] + 1); int[] gg = M.gid(cc); for (int i = 0; i < n; i++) c[i] = gg[i] + 1; }
        int G = (int) M.max(c); List<double[]> T = new ArrayList<>(); List<Double> v = new ArrayList<>(); int dr = 0, used = 0;
        for (int j = 1; j <= G; j++) {
            final int jj = j; int[] ka = java.util.stream.IntStream.range(0, n).filter(i -> c[i] == jj && d[i] == 1).toArray(), kb = java.util.stream.IntStream.range(0, n).filter(i -> c[i] == jj && d[i] == 0).toArray();
            int n1 = ka.length, n0 = kb.length;
            if (n1 > 0 && n0 > 0) {
                double[] A = M.rowsOf(y, ka), Bb = M.rowsOf(y, kb), wa = M.rowsOf(sw, ka), wb = M.rowsOf(sw, kb); double ea = Wt.se(A, wa), eb = Wt.se(Bb, wb); used += n1 + n0;
                T.add(new double[] {j, M.sum(wa), M.sum(wb), Wt.mean(A, wa) - Wt.mean(Bb, wb)}); v.add(n1 > 1 && n0 > 1 ? ea * ea + eb * eb : Double.NaN);
            } else dr += n1 + n0;
        }
        if (T.isEmpty()) throw new IllegalArgumentException("PoliAn strata: no cell has both treated and untreated units.");
        int m = T.size(); double[][] W = new double[m][4]; double s0 = 0, s1 = 0, s2 = 0, s3 = 0;
        for (double[] t : T) { s0 += t[1] + t[2]; s1 += t[1]; s2 += t[2]; s3 += t[1] * t[2] / (t[1] + t[2]); }
        double[] eff = new double[m]; for (int i = 0; i < m; i++) { double[] t = T.get(i); W[i][0] = (t[1] + t[2]) / s0; W[i][1] = t[1] / s1; W[i][2] = t[2] / s2; W[i][3] = t[1] * t[2] / (t[1] + t[2]) / s3; eff[i] = t[3]; }
        double[] bb = M.tmul(W, eff); double[][] V = new double[4][4]; for (int a = 0; a < 4; a++) for (int b2 = 0; b2 < 4; b2++) { double s = 0; for (int i = 0; i < m; i++) s += W[i][a] * v.get(i) * W[i][b2]; V[a][b2] = s; }
        PResult r = PResult.of("sp_strata", "Exact matching on cells", bb, V, Double.POSITIVE_INFINITY, new String[] {"ATE", "ATT", "ATU", "Regression weights"}, used, o.dbl("level", 0.95));
        r.put("cells", T.toArray(new double[0][])); r.info("Observations used (dropped)", String.format(Locale.ROOT, "%d (%d)", used, dr)); r.info("Cells used", String.valueOf(m));
        if (v.stream().anyMatch(x -> Double.isNaN(x))) r.notes.add("Standard errors need at least two treated and two untreated units in every cell.");
        return r;
    }

    public static final class Simpson {
        public double[] group, groups; public double overall; public boolean reversal; public double[][] table;
        public String summary() {
            StringBuilder s = new StringBuilder(String.format(Locale.ROOT, "%-12s%12s%8s%12s%8s%12s%n", "Group", "Untreated", "n", "Treated", "n", "Difference"));
            for (int j = 0; j < table.length; j++) { String L = j < groups.length ? g(groups[j]) : "All"; double[] t = table[j]; s.append(String.format(Locale.ROOT, "%-12s%12.4f%8d%12.4f%8d%12.4f%n", L, t[0], (int) t[1], t[2], (int) t[3], t[2] - t[0])); }
            if (reversal) s.append("The sign reverses when groups are pooled: Simpson paradox.\n");
            return s.toString().stripTrailing();
        }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public static Simpson simpson(double[] y, double[] d, double[] g) {
        double[] u = M.unique(g); int[] c = M.gid(g); int G = u.length; Simpson s = new Simpson(); s.groups = u; s.group = new double[G]; s.table = new double[G + 1][4];
        for (int j = 0; j <= G; j++) {
            double s0 = 0, s1 = 0; int n0 = 0, n1 = 0;
            for (int i = 0; i < y.length; i++) if (j == G || c[i] == j) { if (d[i] == 0) { s0 += y[i]; n0++; } else if (d[i] == 1) { s1 += y[i]; n1++; } }
            double m0 = n0 > 0 ? s0 / n0 : Double.NaN, m1 = n1 > 0 ? s1 / n1 : Double.NaN; s.table[j] = new double[] {m0, n0, m1, n1};
            if (j < G) s.group[j] = m1 - m0; else s.overall = m1 - m0;
        }
        boolean allPos = true, allNeg = true; for (double v : s.group) { allPos &= v > 0; allNeg &= v < 0; }
        s.reversal = allPos && s.overall < 0 || allNeg && s.overall > 0; return s;
    }

    public static final class Potential {
        public double ate, att, atu, naive, selection, heterogeneity;
        public String summary() { return String.format(Locale.ROOT, "ATE %.4f  ATT %.4f  ATU %.4f%nNaive difference %.4f = ATE %.4f + selection bias %.4f + heterogeneity bias %.4f", ate, att, atu, naive, ate, selection, heterogeneity); }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public static Potential potential(double[] y0, double[] y1, double[] d) {
        int[] a = where(d, 1), b = where(d, 0); double p = M.mean(d); Potential t = new Potential(); double[] e = M.sub(y1, y0);
        t.ate = M.mean(e); t.att = M.mean(M.rowsOf(e, a)); t.atu = M.mean(M.rowsOf(e, b)); t.naive = M.mean(M.rowsOf(y1, a)) - M.mean(M.rowsOf(y0, b));
        t.selection = M.mean(M.rowsOf(y0, a)) - M.mean(M.rowsOf(y0, b)); t.heterogeneity = (1 - p) * (t.att - t.atu); return t;
    }
}
