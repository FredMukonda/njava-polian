package njava.polian;

import java.util.*;

/** Heckman selection and endogenous treatment models, by maximum likelihood or two steps (sp_heckman, sp_etreg). */
public final class Selection {
    private Selection() {}

    static String[] nms(Opts o, String key, int k, String stem) { String[] a = o.has(key) ? o.names(key) : null; if (a == null) { a = new String[k]; for (int j = 0; j < k; j++) a[j] = stem + (j + 1); } return Reg.append(a, "_cons"); }
    /** The weights, for maximum likelihood; the two-step formulas have no version for weights, clusters or robust errors. */
    static double[] design(Opts o, int n, String cmd) {
        if (o.str("method", "ml").equals("twostep")) for (String k : new String[] {"weights", "cluster", "vce"}) if (o.has(k)) throw new IllegalArgumentException("PoliAn " + cmd + ": \"" + (k.equals("vce") ? "robust" : k) + "\" is not available with \"twostep\". Leave out \"twostep\" to use maximum likelihood.");
        return Wt.of(o, n);
    }
    static String[] sel(String[] nz) { String[] o = new String[nz.length]; for (int i = 0; i < nz.length; i++) o[i] = "sel: " + nz[i]; return o; }

    public static PResult heckman(double[] y, double[][] X, double[][] Z, double[] s) { return heckman(y, X, Z, s, null); }
    public static PResult heckman(double[] y, double[][] X, double[][] Z, double[] s, Opts opts) {
        opts = Opts.or(opts); int n = s.length; int ns = 0; for (double v : s) { if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn heckman: s must be 0/1 with some unselected observations."); if (v == 1) ns++; }
        if (ns == n) throw new IllegalArgumentException("PoliAn heckman: s must be 0/1 with some unselected observations.");
        y = y.clone(); X = M.copy(X); for (int i = 0; i < n; i++) if (s[i] == 0) { y[i] = 0; for (int j = 0; j < X[i].length; j++) if (Double.isNaN(X[i][j])) X[i][j] = 0; }
        Reg.check(y, "y"); Reg.check(X, "X"); Reg.check(Z, "Z");
        String[] nx = nms(opts, "xnames", M.cols(X), "x"), nz = nms(opts, "znames", M.cols(Z), "z");
        double[] w = design(opts, n, "heckman"); PResult p = Binary.probit(s, Z); X = M.hcat(X, M.ones(n)); Z = M.hcat(Z, M.ones(n)); if (p.b.length < M.cols(Z)) throw new IllegalArgumentException("PoliAn heckman: selection regressors are collinear.");
        int[] i1 = Effects.where(s, 1); double[][] Z1 = M.rowsOf(Z, i1); double[] zg = M.mul(Z1, p.b); int m1 = i1.length;
        double[] h = new double[m1], dl = new double[m1]; for (int i = 0; i < m1; i++) { h[i] = Math.exp(-0.5 * zg[i] * zg[i] - 0.5 * Math.log(2 * Math.PI) - Dist.lnpnorm(zg[i])); dl[i] = h[i] * (h[i] + zg[i]); }
        double[][] W = M.hcat(M.rowsOf(X, i1), M.column(h)); if (M.keep(W).length < M.cols(W)) throw new IllegalArgumentException("PoliAn heckman: outcome regressors are collinear.");
        TwoStep ts = twostep(M.rowsOf(y, i1), W, h, dl, Z1, p.V); int k = M.cols(X);
        if (opts.str("method", "ml").equals("twostep")) {
            PResult r = twostepResult("sp_heckman", "Heckman selection model, two-step", ts, p, k, M.cols(Z), nx, nz, n, opts);
            r.put("mills", h); r.info("Observations (selected)", String.format(Locale.ROOT, "%d (%d)", n, ns)); r.info("rho; sigma", String.format(Locale.ROOT, "%.4f; %.4f", ts.ro, ts.sg)); r.info("Standard errors", "Heckman two-step");
            return r;
        }
        double ro = Math.max(Math.min(ts.ro, 0.85), -0.85); double[] th = start(ts, p, k, ro);
        Ml ml = ml(th, y, X, Z, s, w, "heck"); if (!ml.conv) throw new IllegalArgumentException("PoliAn heckman: the likelihood did not converge. Try method = twostep.");
        return mlout("sp_heckman", "Heckman selection model, maximum likelihood", ml, y, X, Z, s, w, "heck", nx, nz, opts);
    }

    public static PResult etreg(double[] y, double[][] X, double[] d, double[][] Z) { return etreg(y, X, d, Z, null); }
    public static PResult etreg(double[] y, double[][] X, double[] d, double[][] Z, Opts opts) {
        opts = Opts.or(opts); Reg.check(y, "y"); Reg.check(X, "X"); Reg.check(d, "d"); Reg.check(Z, "Z"); int n = y.length; int nd = 0;
        for (double v : d) { if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn etreg: d must be 0/1."); if (v == 1) nd++; }
        String[] nx = Reg.append(new String[] {"treatment"}, nms(opts, "xnames", X == null ? 0 : M.cols(X), "x")), nz = nms(opts, "znames", M.cols(Z), "z");
        double[] w = design(opts, n, "etregress"); PResult p = Binary.probit(d, Z); X = M.hcat(M.column(d), X, M.column(M.ones(n))); Z = M.hcat(Z, M.ones(n)); if (p.b.length < M.cols(Z)) throw new IllegalArgumentException("PoliAn etreg: treatment regressors are collinear.");
        double[] zg = M.mul(Z, p.b); double[] h = new double[n], dl = new double[n];
        for (int i = 0; i < n; i++) { double q = 2 * d[i] - 1; h[i] = q * Math.exp(-0.5 * zg[i] * zg[i] - 0.5 * Math.log(2 * Math.PI) - Dist.lnpnorm(q * zg[i])); dl[i] = h[i] * (h[i] + zg[i]); }
        double[][] W = M.hcat(X, M.column(h)); if (M.keep(W).length < M.cols(W)) throw new IllegalArgumentException("PoliAn etreg: outcome regressors are collinear.");
        TwoStep ts = twostep(y, W, h, dl, Z, p.V); int k = M.cols(X);
        if (opts.str("method", "ml").equals("twostep")) {
            PResult r = twostepResult("sp_etreg", "Endogenous treatment effect, two-step", ts, p, k, M.cols(Z), nx, nz, n, opts);
            r.info("Observations (treated)", String.format(Locale.ROOT, "%d (%d)", n, nd)); r.info("rho; sigma", String.format(Locale.ROOT, "%.4f; %.4f", ts.ro, ts.sg)); r.info("Standard errors", "Two-step");
            return r;
        }
        double ro = Math.max(Math.min(ts.ro, 0.85), -0.85); double[] th = start(ts, p, k, ro);
        Ml ml = ml(th, y, X, Z, d, w, "etr"); if (!ml.conv) throw new IllegalArgumentException("PoliAn etreg: the likelihood did not converge. Try method = twostep.");
        return mlout("sp_etreg", "Endogenous treatment effect, maximum likelihood", ml, y, X, Z, d, w, "etr", nx, nz, opts);
    }

    static double[] start(TwoStep ts, PResult p, int k, double ro) {
        double[] th = new double[k + p.b.length + 2]; System.arraycopy(ts.b, 0, th, 0, k); System.arraycopy(p.b, 0, th, k, p.b.length);
        th[th.length - 2] = Math.log(ts.sg); th[th.length - 1] = 0.5 * Math.log((1 + ro) / (1 - ro)); return th;
    }
    static PResult twostepResult(String cmd, String ttl, TwoStep ts, PResult p, int k, int m, String[] nx, String[] nz, int n, Opts opts) {
        int q = k + m + 1; double[][] VV = new double[q][q]; int[] jj = new int[k + 1]; for (int i = 0; i < k; i++) jj[i] = i; jj[k] = k + m;
        for (int a = 0; a <= k; a++) for (int b = 0; b <= k; b++) VV[jj[a]][jj[b]] = ts.V[a][b];
        for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) VV[k + a][k + b] = p.V[a][b];
        double[] bb = new double[q]; System.arraycopy(ts.b, 0, bb, 0, k); System.arraycopy(p.b, 0, bb, k, m); bb[q - 1] = ts.b[ts.b.length - 1];
        PResult r = PResult.of(cmd, ttl, bb, VV, Double.POSITIVE_INFINITY, Reg.append(Reg.append(nx, sel(nz)), "lambda"), n, opts.dbl("level", 0.95));
        r.put("sigma", ts.sg); r.put("rho", ts.ro); r.put("method", "twostep"); return r;
    }

    static final class TwoStep { double[] b; double[][] V; double sg, ro; }
    static TwoStep twostep(double[] y, double[][] W, double[] h, double[] dl, double[][] Z, double[][] Vg) {
        TwoStep t = new TwoStep(); t.b = M.solve(W, y); double[] e = M.sub(y, M.mul(W, t.b)); int n = y.length; double bl = t.b[t.b.length - 1];
        double s2 = M.dot(e, e) / n + bl * bl * M.mean(dl); t.sg = Math.sqrt(s2); t.ro = bl / t.sg; double r2 = Math.min(t.ro * t.ro, 1);
        double[][] B = M.inv(M.tmul(W, W)); double[][] Q = M.tmul(W, M.mulRows(Z, dl)); double[] w1 = new double[n]; for (int i = 0; i < n; i++) w1[i] = 1 - r2 * dl[i];
        double[][] mid = M.add(M.tmul(W, M.mulRows(W, w1)), M.scale(M.mul(M.mul(Q, Vg), M.t(Q)), r2));
        t.V = M.scale(M.mul(M.mul(B, mid), B), s2); return t;
    }

    static double[] selll(double[] th, double[] y, double[][] X, double[][] Z, double[] s, double[] w, String typ) {
        int k = M.cols(X), m = M.cols(Z), n = Z.length; double[] b = Arrays.copyOfRange(th, 0, k), g = Arrays.copyOfRange(th, k, k + m);
        double sg = Math.exp(th[k + m]), ro = Math.tanh(th[k + m + 1]), c = Math.sqrt(Math.max(1 - ro * ro, 1e-14)); double[] zg = M.mul(Z, g); double[] l = new double[n];
        double ls = Math.log(sg) + 0.5 * Math.log(2 * Math.PI);
        for (int i = 0; i < n; i++) {
            if (typ.equals("heck")) {
                if (s[i] == 0) l[i] = Dist.lnpnorm(-zg[i]);
                else { double e = (y[i] - M.dot(X[i], b)) / sg; l[i] = Dist.lnpnorm((zg[i] + ro * e) / c) - 0.5 * e * e - ls; }
            } else { double e = (y[i] - M.dot(X[i], b)) / sg; double q = 2 * s[i] - 1; l[i] = Dist.lnpnorm(q * (zg[i] + ro * e) / c) - 0.5 * e * e - ls; }
            if (w != null) l[i] *= w[i];
        }
        return l;
    }
    static double[][] score(double[] th, double[] y, double[][] X, double[][] Z, double[] s, double[] w, String typ) {
        int q = th.length, n = Z.length; double[][] S = new double[n][q];
        for (int j = 0; j < q; j++) {
            double h = 1e-5 * Math.max(Math.abs(th[j]), 1e-2); double[] u = th.clone(), v = th.clone(); u[j] = th[j] + h; v[j] = th[j] - h;
            double[] lu = selll(u, y, X, Z, s, w, typ), lv = selll(v, y, X, Z, s, w, typ); for (int i = 0; i < n; i++) S[i][j] = (lu[i] - lv[i]) / (u[j] - v[j]);
        }
        return S;
    }
    static double[] colSums(double[][] S) { double[] g = new double[M.cols(S)]; for (double[] r : S) for (int j = 0; j < g.length; j++) g[j] += r[j]; return g; }

    static final class Ml { double[] th; double[][] H; double ll; boolean conv; }
    static Ml ml(double[] th, double[] y, double[][] X, double[][] Z, double[] s, double[] w, String typ) {
        double ll = M.sum(selll(th, y, X, Z, s, w, typ)); boolean conv = false; int q = th.length; double[][] H = null;
        for (int it = 1; it <= 200; it++) {
            double[][] S = score(th, y, X, Z, s, w, typ); double[] g = colSums(S);
            if (it <= 4) H = M.scale(M.tmul(S, S), -1);
            else {
                H = new double[q][q];
                for (int j = 0; j < q; j++) {
                    double h = 1e-4 * Math.max(Math.abs(th[j]), 1e-2); double[] u = th.clone(), v = th.clone(); u[j] += h; v[j] -= h;
                    double[] su = colSums(score(u, y, X, Z, s, w, typ)), sv = colSums(score(v, y, X, Z, s, w, typ)); for (int i = 0; i < q; i++) H[i][j] = (su[i] - sv[i]) / (2 * h);
                }
                H = M.sym(H); double[] ev = new org.hipparchus.linear.EigenDecompositionSymmetric(M.rm(H)).getEigenvalues(); if (M.max(ev) >= 0) H = M.scale(M.tmul(S, S), -1);
            }
            double[] d = M.solve(M.scale(H, -1), g); double dec = M.dot(g, d); if (it > 5 && dec < 1e-9) { conv = true; break; }
            double a = 1; boolean ok = false; double[] t = null; double l = Double.NaN;
            while (a > 1e-8) { t = M.add(th, M.scale(d, a)); l = M.sum(selll(t, y, X, Z, s, w, typ)); if (!Double.isNaN(l) && l > ll - 1e-12) { ok = true; break; } a /= 2; }
            if (!ok) { conv = dec < 1e-5; if (it > 4) break; } else { th = t; ll = l; }
        }
        Ml m = new Ml(); m.th = th; m.H = H; m.ll = ll; m.conv = conv; return m;
    }

    static PResult mlout(String cmd, String ttl, Ml ml, double[] y, double[][] X, double[][] Z, double[] s, double[] w, String typ, String[] nx, String[] nz, Opts opts) {
        double[] th = ml.th; double[][] V = M.inv(M.scale(ml.H, -1)); int n = Z.length; String tx = "Observed information";
        if (opts.has("cluster") || w != null || !opts.str("vce", "oim").equals("oim")) {
            double[][] S = score(th, y, X, Z, s, w, typ); double a;
            if (opts.has("cluster")) { int[] g = M.gid(opts.vec("cluster")); int G = Reg.max(g) + 1; S = M.gsum(S, g, G); a = (double) G / (G - 1); tx = "Cluster-robust (" + G + " clusters)"; }
            else { a = (double) n / (n - 1); tx = "Robust"; }
            V = M.scale(M.mul(M.mul(V, M.tmul(S, S)), V), a);
        }
        int q = th.length; double sg = Math.exp(th[q - 2]), ro = Math.tanh(th[q - 1]); double[][] J = new double[q + 1][q];
        for (int i = 0; i < q - 2; i++) J[i][i] = 1; J[q - 2][q - 1] = 1 - ro * ro; J[q - 1][q - 2] = sg; J[q][q - 2] = ro * sg; J[q][q - 1] = sg * (1 - ro * ro);
        double[] bb = new double[q + 1]; System.arraycopy(th, 0, bb, 0, q - 2); bb[q - 2] = ro; bb[q - 1] = sg; bb[q] = ro * sg;
        PResult r = PResult.of(cmd, ttl, bb, M.mul(M.mul(J, V), M.t(J)), Double.POSITIVE_INFINITY, Reg.append(Reg.append(nx, sel(nz)), "rho", "sigma", "lambda"), n, opts.dbl("level", 0.95));
        r.ll = ml.ll; double[] ath = {th[q - 1], Math.sqrt(V[q - 1][q - 1])}; double p = Dist.pval(ath[0] / ath[1], Double.POSITIVE_INFINITY);
        r.put("athrho", ath); r.put("rho_p", p); r.put("method", "ml"); r.put("rho", ro); r.put("sigma", sg);
        r.info("Observations (selected/treated)", String.format(Locale.ROOT, "%d (%d)", n, (int) M.sum(s))); r.info(w == null ? "Log likelihood" : "Log pseudolikelihood", String.format(Locale.ROOT, "%.4f", ml.ll));
        r.info("Test of rho = 0 (no selection)", String.format(Locale.ROOT, "p = %.4f", p)); r.info("Standard errors", tx);
        return r;
    }
}
