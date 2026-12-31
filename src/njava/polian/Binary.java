package njava.polian;

import java.util.*;

/** Logit and probit by Newton-Raphson (Scipoly sp_logit, sp_probit). */
public final class Binary {
    private Binary() {}

    public static PResult logit(double[] y, double[][] X) { return fit(y, X, null, "logit"); }
    public static PResult logit(double[] y, double[][] X, Opts o) { return fit(y, X, o, "logit"); }
    public static PResult probit(double[] y, double[][] X) { return fit(y, X, null, "probit"); }
    public static PResult probit(double[] y, double[][] X, Opts o) { return fit(y, X, o, "probit"); }
    public static PResult logit(double[] y, double[] x) { return fit(y, M.column(x), null, "logit"); }
    public static PResult probit(double[] y, double[] x) { return fit(y, M.column(x), null, "probit"); }

    public static PResult fit(double[] y, double[][] X, Opts o, String lk) {
        o = Opts.or(o); Reg.check(y, "y"); Reg.check(X, "X"); int n = y.length; if (X == null) X = new double[n][0];
        String[] nm = Reg.names(o, M.cols(X), "x");
        for (double v : y) if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn: the dependent variable must be 0 or 1.");
        X = M.hcat(X, M.ones(n)); nm = Reg.append(nm, "_cons"); int m = M.cols(X); double[] wt = Wt.of(o, n);
        int[] ord = new int[m]; ord[0] = m - 1; for (int j = 0; j < m - 1; j++) ord[j + 1] = j;
        int[] ks = M.keep(M.cols(X, ord)); int[] kk = Arrays.stream(ks).map(j -> ord[j]).sorted().toArray(); String note = null;
        if (kk.length < m) {
            List<String> dr = new ArrayList<>(); Set<Integer> s = new HashSet<>(); for (int j : kk) s.add(j); for (int j = 0; j < m; j++) if (!s.contains(j)) dr.add(nm[j]);
            note = "Dropped because of collinearity: " + String.join(", ", dr); X = M.cols(X, kk); String[] n2 = new String[kk.length]; for (int i = 0; i < kk.length; i++) n2[i] = nm[kk[i]]; nm = n2;
        }
        int k = M.cols(X); double[] sc = new double[k];
        for (int j = 0; j < k; j++) { double s = 0; for (int i = 0; i < n; i++) s += X[i][j] * X[i][j]; sc[j] = Math.sqrt(s / n); }
        double[][] Xs = new double[n][k]; for (int i = 0; i < n; i++) for (int j = 0; j < k; j++) Xs[i][j] = X[i][j] / sc[j];
        double[] b = new double[k]; boolean conv = false; double[][] H = null; double[] s = new double[n];
        for (int it = 0; it < 100; it++) {
            double[] z = M.mul(Xs, b); double[] w = new double[n];
            for (int i = 0; i < n; i++) {
                if (lk.equals("logit")) { double p = 1 / (1 + Math.exp(-z[i])); s[i] = y[i] - p; w[i] = p * (1 - p); }
                else { double q = 2 * y[i] - 1; double lm = q * Math.exp(-0.5 * z[i] * z[i] - 0.5 * Math.log(2 * Math.PI) - Dist.lnpnorm(q * z[i])); s[i] = lm; w[i] = lm * (lm + z[i]); }
                if (wt != null) { s[i] *= wt[i]; w[i] *= wt[i]; }
            }
            H = M.tmul(Xs, M.mulRows(Xs, w)); double[] d = M.solve(H, M.tmul(Xs, s)); b = M.add(b, d);
            if (M.maxAbs(d) < 1e-10) { conv = true; break; }
            if (M.maxAbs(b) > 1e3) break;
        }
        if (!conv) throw new IllegalArgumentException("PoliAn: " + lk + " did not converge. A regressor may predict the outcome perfectly.");
        double[] z = M.mul(Xs, b); for (int j = 0; j < k; j++) b[j] /= sc[j];
        double[] p = new double[n], f = new double[n];
        for (int i = 0; i < n; i++) { if (lk.equals("logit")) { p[i] = 1 / (1 + Math.exp(-z[i])); f[i] = p[i] * (1 - p[i]); } else { p[i] = Dist.pnorm(z[i]); f[i] = Dist.dnorm(z[i]); } }
        double[][] Hi = M.inv(H); double[][] Vi = new double[k][k]; for (int a = 0; a < k; a++) for (int c = 0; c < k; c++) Vi[a][c] = Hi[a][c] / (sc[a] * sc[c]);
        String txt = "Observed information";
        if (!o.str("vce", "oim").equals("oim") || o.has("cluster") || wt != null) {
            // scores at the final Newton step (as Scipoly)
            double[][] U = M.mulRows(X, s); double a;
            if (o.has("cluster")) { int[] g = M.gid(o.vec("cluster")); int G = Reg.max(g) + 1; U = M.gsum(U, g, G); a = (double) G / (G - 1); txt = "Cluster-robust (" + G + " clusters)"; }
            else { a = (double) n / (n - 1); txt = "Robust"; }
            Vi = M.scale(M.mul(M.mul(Vi, M.tmul(U, U)), Vi), a);
        }
        String ttl = Character.toUpperCase(lk.charAt(0)) + lk.substring(1) + " regression";
        PResult r = PResult.of("sp_" + lk, ttl, b, Vi, Double.POSITIVE_INFINITY, nm, n, o.dbl("level", 0.95));
        double e = 1e-300, ll = 0; for (int i = 0; i < n; i++) ll += (wt == null ? 1 : wt[i]) * (y[i] * Math.log(Math.max(p[i], e)) + (1 - y[i]) * Math.log(Math.max(1 - p[i], e)));
        double m1 = Wt.mean(y, wt); r.ll = ll; r.ll0 = n * (m1 * Math.log(m1) + (1 - m1) * Math.log(1 - m1)); r.r2p = 1 - r.ll / r.ll0;
        r.phat = p; r.xb = z; double mf = Wt.mean(f, wt); r.ame = M.scale(b, mf); r.X = X; r.y = y.clone(); r.k = k; if (note != null) r.notes.add(note);
        r.info("Observations", String.valueOf(n)); r.info(wt == null ? "Log likelihood" : "Log pseudolikelihood", String.format(Locale.ROOT, "%.4f", r.ll)); r.info("Pseudo R-squared", String.format(Locale.ROOT, "%.4f", r.r2p)); r.info("Standard errors", txt);
        return r;
    }
}
