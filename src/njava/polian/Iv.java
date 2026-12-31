package njava.polian;

import java.util.*;

/** Instrumental variables by 2SLS with first-stage, endogeneity, overidentification and Anderson-Rubin tests (sp_iv). */
public final class Iv {
    private Iv() {}

    public static PResult iv(double[] y, double[] d, double[] x, double[] z) { return iv(y, M.column(d), x == null ? null : M.column(x), M.column(z), null); }
    public static PResult iv(double[] y, double[][] D, double[][] X, double[][] Z) { return iv(y, D, X, Z, null); }

    public static PResult iv(double[] y, double[][] D, double[][] X, double[][] Z, Opts opts) {
        opts = Opts.or(opts); int n = y.length; if (X != null && M.cols(X) == 0) X = null;
        Reg.check(y, "y"); Reg.check(D, "D"); Reg.check(X, "X"); Reg.check(Z, "Z");
        int kd = M.cols(D), kx = X == null ? 0 : M.cols(X), kz = Z == null ? 0 : M.cols(Z);
        if (kz < kd) throw new IllegalArgumentException("PoliAn iv: at least as many instruments as endogenous regressors are needed.");
        String[] nm;
        if (opts.has("names")) nm = Reg.append(Reg.names(opts, kd + kx, "x"), "_cons");
        else { nm = new String[kd + kx + 1]; for (int j = 0; j < kd; j++) nm[j] = "d" + (j + 1); for (int j = 0; j < kx; j++) nm[kd + j] = "x" + (j + 1); nm[kd + kx] = "_cons"; }
        double[][] E = M.hcat(X, M.ones(n)); double[][] W = M.hcat(Z, E); double[][] F = M.hcat(D, E); int k = M.cols(F);
        if (M.keep(W).length < M.cols(W)) throw new IllegalArgumentException("PoliAn iv: instruments and controls are collinear.");
        double[] wt = Wt.of(opts, n), y0 = y; double[][] F0 = F; if (wt != null) { double[] sw = Wt.sqrt(wt); y = M.times(y, sw); F = M.mulRows(F, sw); W = M.mulRows(W, sw); }   // weighted: every row times the root of its weight
        double[][] Fh = M.mul(W, M.solve(W, F)); double[][] A = M.tmul(Fh, F);
        if (M.keep(Fh).length < k) throw new IllegalArgumentException("PoliAn iv: the model is not identified.");
        double[] b = M.solve(A, M.tmul(Fh, y)); double[] e = M.sub(y, M.mul(F, b)); double[][] B = M.inv(M.tmul(Fh, Fh));
        boolean sm = opts.bool("small", false); String vt = opts.str("vce", "ols"); if (opts.has("cluster")) vt = "cluster"; else if (wt != null && vt.equals("ols")) vt = "robust";
        double df = Double.POSITIVE_INFINITY, a = 1; int G = 0; double[][] U = M.mulRows(Fh, e); double[][] V; String tx; int[] g = null;
        switch (vt) {
            case "ols" -> { V = M.scale(B, M.dot(e, e) / n); if (sm) a = (double) n / (n - k); tx = "Classical"; }
            case "cluster" -> { g = M.gid(opts.vec("cluster")); G = Reg.max(g) + 1; double[][] S = M.gsum(U, g, G); V = M.scale(M.mul(M.mul(B, M.tmul(S, S)), B), (double) G / (G - 1)); if (sm) a = (n - 1.0) / (n - k); tx = "Cluster-robust (" + G + " clusters)"; }
            default -> { V = M.mul(M.mul(B, M.tmul(U, U)), B); if (sm) a = (double) n / (n - k); tx = "Heteroskedasticity-robust"; }
        }
        if (sm) df = G > 0 ? G - 1 : n - k;
        PResult r = PResult.of("sp_iv", "Instrumental variables (2SLS) regression", b, M.scale(V, a), df, nm, n, opts.dbl("level", 0.95)); r.yhat = M.mul(F0, b); r.e = wt == null ? e : M.sub(y0, r.yhat); r.y = y0.clone(); r.X = F0; double[] w1 = Wt.orOnes(wt, n);
        Opts o = Opts.none(); if (vt.equals("cluster")) o.set("cluster", opts.vec("cluster")); else if (!vt.equals("ols")) o.set("vce", "hc1"); if (wt != null) o.set("weights", wt); Opts oq = wt == null ? null : Opts.of("weights", wt);
        double[][] first = new double[kd][3]; List<PResult> fs = new ArrayList<>(); double[][] Vh = new double[n][kd];
        for (int j = 0; j < kd; j++) {
            double[] dj = M.col(D, j); PResult f = Reg.ols(dj, M.hcat(Z, X), o); Reg.Wald w = Reg.test(f, M.range(0, kz)); PResult q = Reg.ols(dj, X == null ? new double[n][0] : X, oq);
            first[j] = new double[] {w.stat, w.p, 1 - M.dot(M.sq(f.e), w1) / M.dot(M.sq(q.e), w1)}; fs.add(f); for (int i = 0; i < n; i++) Vh[i][j] = f.e[i];
        }
        PResult f = Reg.ols(y0, M.hcat(Vh, D, X), o); Reg.Wald w = Reg.test(f, M.range(0, kd)); double[] endog = {w.stat, w.p};
        f = Reg.ols(y0, M.hcat(Z, X), o); w = Reg.test(f, M.range(0, kz)); double[] ar = {w.stat, w.p}; double[] overid = {Double.NaN, Double.NaN}; String ov = "exactly identified";
        if (kz > kd) {
            double J; String lb;
            if (vt.equals("ols")) { double[] eh = M.mul(W, M.solve(W, e)); J = n * M.dot(eh, eh) / M.dot(e, e); lb = "Sargan"; }
            else {
                double[][] Q = M.mulRows(W, e); if (vt.equals("cluster")) Q = M.gsum(Q, g, G);
                double[][] Si = M.inv(M.scale(M.tmul(Q, Q), 1.0 / n)); double[][] H = M.tmul(W, F);
                double[][] HS = M.mul(M.t(H), Si); double[] bg = M.solve(M.mul(HS, H), M.mul(HS, M.tmul(W, y)));
                double[] mm = M.tmul(W, M.sub(y, M.mul(F, bg))); J = M.dot(mm, M.mul(Si, mm)) / n; lb = "Hansen J";
            }
            double Qp = Dist.chi2Upper(J, kz - kd); overid = new double[] {J, Qp}; ov = String.format(Locale.ROOT, "%s chi2(%d) = %.3f (p = %.4f)", lb, kz - kd, J, Qp);
        }
        r.put("first", first); r.put("firststage", fs); r.put("endog", endog); r.put("ar", ar); r.put("overid", overid);
        double fmin = Double.POSITIVE_INFINITY; for (double[] row : first) fmin = Math.min(fmin, row[0]);
        r.info("Observations", String.valueOf(n)); r.info("Standard errors", tx); r.info("First-stage F (smallest)", String.format(Locale.ROOT, "%.2f", fmin));
        r.info("Endogeneity test (H0 exogenous)", String.format(Locale.ROOT, "F = %.3f (p = %.4f)", endog[0], endog[1])); r.info("Overidentification (H0 valid)", ov);
        r.info("Anderson-Rubin (H0 no effect)", String.format(Locale.ROOT, "F = %.3f (p = %.4f)", ar[0], ar[1]));
        if (fmin < 10) r.notes.add("Warning: first-stage F below 10. The instruments are weak, so rely on the Anderson-Rubin test.");
        return r;
    }
}
