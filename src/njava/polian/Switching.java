package njava.polian;

import java.util.*;
import static njava.polian.Fig.*;
import static njava.polian.Studies.*;

/**
 * Endogenous switching regression: each group has its own outcome equation, and who is in which group depends on
 * things we do not see (Maddala 1983; Lokshin and Sajaia 2004, Stata's movestay).
 * <pre>
 *   D = 1 if Z*g + u > 0                      the switch
 *   Y = X*b1 + e1  if D = 1                   regime 1
 *   Y = X*b0 + e0  if D = 0                   regime 0
 * </pre>
 * The errors are jointly normal, with rho1 = corr(e1, u) and rho0 = corr(e0, u). Full information maximum likelihood
 * with analytic scores, or two steps ("method", "twostep") with standard errors that allow for the first step.
 */
public final class Switching {
    private Switching() {}

    private static final double L2PI = 0.5 * Math.log(2 * Math.PI);
    /** The inverse Mills ratio phi(q)/Phi(q), accurate far in the tail. */
    static double mills(double q) { return Math.exp(-0.5 * q * q - L2PI - Dist.lnpnorm(q)); }

    /** The data on a common scale: y divided by its spread, the regressors centred and divided by theirs, constants last. */
    private static final class Data {
        double[] y, d; double[][] X, Z; int n, k, m, n1, n0, q; double sy, w1, w0; double[] w; double[] mx, sx, mz, sz;
        Data(double[] y0, double[][] X0, double[] d0, double[][] Z0, double[] wt) {
            n = y0.length; d = d0; sy = M.stdev(y0); if (!(sy > 0)) throw new IllegalArgumentException("PoliAn esr: the outcome does not vary.");
            y = M.scale(y0, 1 / sy); k = ncol(X0) + 1; m = M.cols(Z0) + 1; mx = new double[k - 1]; sx = new double[k - 1]; mz = new double[m - 1]; sz = new double[m - 1];
            X = std(X0, k, mx, sx); Z = std(Z0, m, mz, sz); w = Wt.orOnes(wt, n); for (int i = 0; i < n; i++) if (d[i] == 1) { n1++; w1 += w[i]; } else w0 += w[i]; n0 = n - n1; q = 2 * k + m + 4;
        }
        double[][] std(double[][] A, int c, double[] mean, double[] sd) {
            double[][] B = new double[n][c]; for (int i = 0; i < n; i++) B[i][c - 1] = 1;
            for (int j = 0; j < c - 1; j++) { double[] v = M.col(A, j); mean[j] = M.mean(v); sd[j] = M.stdev(v); for (int i = 0; i < n; i++) B[i][j] = (v[i] - mean[j]) / sd[j]; }
            return B;
        }
        /** Coefficients on the scale of the data. */
        double[] raw(double[] b, double[] mean, double[] sd, double s) {
            int c = b.length; double[] r = new double[c]; r[c - 1] = b[c - 1] * s; for (int j = 0; j < c - 1; j++) { r[j] = b[j] / sd[j] * s; r[c - 1] -= r[j] * mean[j]; } return r;
        }
    }

    // th = b1 (k), b0 (k), g (m), ln s1, ln s0, atanh r1, atanh r0
    private static double loglik(double[] th, Data D, double[][] S) {
        int k = D.k, m = D.m; double ll = 0;
        for (int i = 0; i < D.n; i++) {
            boolean one = D.d[i] == 1; int o = one ? 0 : k, w = one ? 0 : 1; double q = one ? 1 : -1, zg = 0, xb = 0;
            for (int j = 0; j < m; j++) zg += D.Z[i][j] * th[2 * k + j]; for (int j = 0; j < k; j++) xb += D.X[i][j] * th[o + j];
            double ls = th[2 * k + m + w], s = Math.exp(ls), a = th[2 * k + m + 2 + w], r = Math.tanh(a), c = 1 / Math.cosh(a), e = (D.y[i] - xb) / s, h = q * (zg + r * e) / c;
            ll += D.w[i] * (Dist.lnpnorm(h) - 0.5 * e * e - ls - L2PI);
            if (S != null) {
                double l = mills(h), de = l * q * r / c - e; double[] t = S[i]; Arrays.fill(t, 0);
                for (int j = 0; j < k; j++) t[o + j] = -de * D.X[i][j] / s; for (int j = 0; j < m; j++) t[2 * k + j] = l * q / c * D.Z[i][j];
                t[2 * k + m + w] = -e * de - 1; t[2 * k + m + 2 + w] = l * q * (e + r * zg) / c;
                if (D.w[i] != 1) for (int j = 0; j < t.length; j++) t[j] *= D.w[i];
            }
        }
        return ll;
    }
    private static double[][] hessian(double[] th, Data D) {
        int q = D.q; double[][] H = new double[q][], S = new double[D.n][q];
        for (int j = 0; j < q; j++) {
            double h = 1e-5 * Math.max(Math.abs(th[j]), 1); double[] u = th.clone(), v = th.clone(); u[j] += h; v[j] -= h;
            loglik(u, D, S); double[] a = Selection.colSums(S); loglik(v, D, S); H[j] = M.scale(M.sub(a, Selection.colSums(S)), 1 / (2 * h));
        }
        return M.sym(H);
    }
    private static final class Fit { double[] th; double[][] H; double ll; }
    /** Newton's method; far from the maximum, where the Hessian is not negative definite, the outer product of the scores. Null if it does not converge. */
    private static Fit maximise(double[] th, Data D) {
        double[][] S = new double[D.n][D.q]; double ll = loglik(th, D, S); if (Double.isNaN(ll) || Double.isInfinite(ll)) return null;
        for (int it = 0; it < 200; it++) {
            double[] g = Selection.colSums(S); double[][] H = hessian(th, D); for (double[] r : H) for (double v : r) if (Double.isNaN(v) || Double.isInfinite(v)) return null;
            boolean nd = M.max(new org.hipparchus.linear.EigenDecompositionSymmetric(M.rm(H)).getEigenvalues()) < 0;
            double[] dir; try { dir = M.solve(nd ? M.scale(H, -1) : M.tmul(S, S), g); } catch (RuntimeException e) { return null; }
            double dec = M.dot(g, dir); if (nd && dec < 1e-10) { if (Math.max(Math.abs(th[D.q - 1]), Math.abs(th[D.q - 2])) > 6) return null; Fit f = new Fit(); f.th = th; f.H = H; f.ll = ll; return f; }
            double a = Math.min(1, 5 / Math.max(M.maxAbs(dir), 1e-300)); double[] t = null; double l = Double.NaN; boolean ok = false;
            while (a > 1e-10) { t = M.add(th, M.scale(dir, a)); l = loglik(t, D, null); if (l > ll - 1e-10 * Math.abs(ll)) { ok = true; break; } a /= 2; }
            if (!ok) return null; th = t; ll = loglik(th, D, S);
        }
        return null;
    }

    /** What we report, from a parameter vector: b1, b0, g on the scale of the data, then the pairs of the error terms, then the effects. */
    private static double[] report(double[] th, Data D, boolean ml) {
        int k = D.k, m = D.m; double[] b1 = D.raw(Arrays.copyOfRange(th, 0, k), D.mx, D.sx, D.sy), b0 = D.raw(Arrays.copyOfRange(th, k, 2 * k), D.mx, D.sx, D.sy), g = D.raw(Arrays.copyOfRange(th, 2 * k, 2 * k + m), D.mz, D.sz, 1);
        double[] a = Arrays.copyOfRange(th, 2 * k + m, th.length), err;
        if (ml) { double s1 = Math.exp(a[0]) * D.sy, s0 = Math.exp(a[1]) * D.sy; err = new double[] {s1, s0, Math.tanh(a[2]), Math.tanh(a[3])}; } else err = new double[] {a[0] * D.sy, a[1] * D.sy};
        return M.concat(means(cells(th, D, ml), D), b1, b0, g, err);
    }
    /** For each person: expected outcome in regime 1 and in regime 0 given the regime chosen, and the gain without the selection terms. */
    private static double[][] cells(double[] th, Data D, boolean ml) {
        int k = D.k, m = D.m; double c1 = th[2 * k + m], c0 = th[2 * k + m + 1]; if (ml) { c1 = Math.exp(c1) * Math.tanh(th[2 * k + m + 2]); c0 = Math.exp(c0) * Math.tanh(th[2 * k + m + 3]); }
        double[][] C = new double[D.n][3];
        for (int i = 0; i < D.n; i++) {
            double x1 = 0, x0 = 0, zg = 0; for (int j = 0; j < k; j++) { x1 += D.X[i][j] * th[j]; x0 += D.X[i][j] * th[k + j]; } for (int j = 0; j < m; j++) zg += D.Z[i][j] * th[2 * k + j];
            double l = D.d[i] == 1 ? mills(zg) : -mills(-zg); C[i][0] = (x1 + c1 * l) * D.sy; C[i][1] = (x0 + c0 * l) * D.sy; C[i][2] = (x1 - x0) * D.sy;
        }
        return C;
    }
    /** ATT, ATU, ATE. */
    private static double[] means(double[][] C, Data D) {
        double[] e = new double[3]; for (int i = 0; i < D.n; i++) { double g = C[i][0] - C[i][1]; if (D.d[i] == 1) e[0] += D.w[i] * g / D.w1; else e[1] += D.w[i] * g / D.w0; e[2] += D.w[i] * C[i][2] / D.n; } return e;
    }
    private static double[][] jacobian(double[] th, Data D, boolean ml) {
        double[][] J = null;
        for (int j = 0; j < th.length; j++) {
            double h = 1e-5 * Math.max(Math.abs(th[j]), 1); double[] u = th.clone(), v = th.clone(); u[j] += h; v[j] -= h; double[] a = report(u, D, ml), b = report(v, D, ml);
            if (J == null) J = new double[a.length][th.length]; for (int i = 0; i < a.length; i++) J[i][j] = (a[i] - b[i]) / (2 * h);
        }
        return J;
    }

    /**
     * The switching regression. X explains the outcome in both regimes; Z explains the switch, and X always enters the switch too,
     * so Z needs only the instruments (columns of Z that repeat X are left out). Options: "method", "twostep"; "vce", "robust";
     * "cluster", id; "level"; "xnames", "znames", "dname".
     * The result has ATT, ATU, ATE, then the coefficients of regime 1, regime 0 and the switch, then sigma and rho (or the selection terms).
     */
    public static PResult esr(double[] y, double[][] X, double[] d, double[][] Z, Opts opts) {
        opts = Opts.or(opts); int n = y.length, kx = ncol(X); if (kx == 0) X = null;
        if (d.length != n || (X != null && X.length != n) || (Z != null && Z.length != n)) throw new IllegalArgumentException("PoliAn esr: Y, X, D and Z must have the same number of rows.");
        Reg.check(y, "Y"); Reg.check(X, "X"); Reg.check(d, "D"); Reg.check(Z, "Z");
        String meth = opts.str("method", "ml"); if (!meth.equals("ml") && !meth.equals("twostep")) throw new IllegalArgumentException("PoliAn esr: the method must be ml or twostep.");
        double[] wt = Wt.of(opts, n); if (wt != null && meth.equals("twostep")) throw new IllegalArgumentException("PoliAn esr: \"weights\" is not available with \"twostep\". Leave out \"twostep\" to use maximum likelihood.");
        int n1 = 0; for (double v : d) { if (v != 0 && v != 1) throw new IllegalArgumentException("PoliAn esr: D must be 0 or 1 (1 = in regime 1)."); if (v == 1) n1++; }
        if (n1 == 0 || n1 == n) throw new IllegalArgumentException("PoliAn esr: D must have both 0 and 1.");
        String[] nx = nms(opts, "xnames", kx, "x"), nz = nms(opts, "znames", ncol(Z), "z"); String dn = opts.has("dname") ? String.valueOf(opts.get("dname")) : "D"; List<String> notes = new ArrayList<>();
        for (int g = 1; g >= 0; g--) {   // each regime must be able to estimate its own equation
            final int gg = g; int[] w = where(d, v -> v == gg); double[][] A = M.hcat(M.column(M.ones(w.length)), at(X, w)); if (w.length < kx + 3) throw new IllegalArgumentException("PoliAn esr: only " + w.length + " observations have " + dn + " = " + g + ", too few for this model.");
            int[] kp = M.keep(A); if (kp.length < kx + 1) { List<String> bad = new ArrayList<>(); for (int j = 1; j <= kx; j++) if (Arrays.binarySearch(kp, j) < 0) bad.add(nx[j - 1]); throw new IllegalArgumentException("PoliAn esr: where " + dn + " = " + g + ", these X variables do not vary or repeat others: " + String.join(", ", bad) + ". Leave them out."); }
        }
        // the switch: X, then the columns of Z that add something
        double[][] A = M.hcat(M.column(M.ones(n)), X, Z); int[] kp = M.keep(A); List<Integer> iv = new ArrayList<>(); List<String> sn = new ArrayList<>(Arrays.asList(nx)); for (int j : kp) if (j > kx) { iv.add(j); sn.add(nz[j - kx - 1]); }
        double[][] W = M.cols(A, java.util.stream.IntStream.concat(java.util.stream.IntStream.rangeClosed(1, kx), iv.stream().mapToInt(Integer::intValue)).toArray());
        if (M.cols(W) == 0) throw new IllegalArgumentException("PoliAn esr: give at least one variable that explains " + dn + ".");
        Data D = new Data(y, X, d, W, wt); PResult p = Binary.probit(d, W); int k = D.k, m = D.m;
        // the probit on the scaled data, and the two steps
        double[] g = new double[m]; g[m - 1] = p.b[m - 1]; for (int j = 0; j < m - 1; j++) { g[j] = p.b[j] * D.sz[j]; g[m - 1] += p.b[j] * D.mz[j]; }
        double[] zg = M.mul(D.Z, g), lam = new double[n], dl = new double[n]; for (int i = 0; i < n; i++) { lam[i] = d[i] == 1 ? mills(zg[i]) : -mills(-zg[i]); dl[i] = lam[i] * (lam[i] + zg[i]); }
        double[] ts = new double[2 * k + m + 2], sg = new double[2], ro = new double[2]; System.arraycopy(g, 0, ts, 2 * k, m); double[][] R = new double[n][ts.length];   // R: the influence of each person on the estimates
        double[][] Us = new double[n][]; for (int i = 0; i < n; i++) Us[i] = M.scale(D.Z[i], lam[i]); double[][] Ig = M.mul(Us, M.inv(M.tmul(D.Z, M.mulRows(D.Z, dl))));
        for (int i = 0; i < n; i++) System.arraycopy(Ig[i], 0, R[i], 2 * k, m);
        for (int r = 0; r < 2; r++) {
            final int v = 1 - r; int[] w = where(d, a -> a == v); double[][] Q = M.hcat(at(D.X, w), at(lam, w));
            if (M.keep(Q).length < k + 1) throw new IllegalArgumentException("PoliAn esr: where " + dn + " = " + v + ", the selection term repeats the X variables. Give an instrument in Z that is not in X.");
            double[] yw = at(D.y, w), b = M.solve(Q, yw), e = M.sub(yw, M.mul(Q, b)); double[][] B = M.inv(M.tmul(Q, Q)), C = M.tmul(Q, M.mulRows(at(D.Z, w), M.scale(at(dl, w), b[k])));
            int[] c = new int[k + 1]; for (int j = 0; j < k; j++) c[j] = r * k + j; c[k] = 2 * k + m + r; for (int j = 0; j <= k; j++) ts[c[j]] = b[j];
            double[][] I1 = M.mul(M.mulRows(Q, e), B), I2 = M.mul(Ig, M.mul(M.t(C), B)); for (int i = 0; i < n; i++) for (int j = 0; j <= k; j++) R[i][c[j]] = I2[i][j]; for (int i = 0; i < w.length; i++) for (int j = 0; j <= k; j++) R[w[i]][c[j]] += I1[i][j];
            sg[r] = Math.sqrt(M.dot(e, e) / w.length + b[k] * b[k] * M.mean(at(dl, w))); ro[r] = b[k] / sg[r];
        }
        boolean ml = meth.equals("ml"); double[] th; double[][] V; double ll = Double.NaN; String se;
        if (ml) {
            Fit best = null; double[] base = new double[D.q]; System.arraycopy(ts, 0, base, 0, 2 * k + m); base[2 * k + m] = Math.log(sg[0]); base[2 * k + m + 1] = Math.log(sg[1]);
            double[][] st = {{atanh(ro[0]), atanh(ro[1])}, {0, 0}, {0.7, -0.7}, {-0.7, 0.7}, {0.7, 0.7}, {-0.7, -0.7}};
            for (int s = 0; s < st.length; s++) { if (s >= 2 && best != null) break; double[] t = base.clone(); t[D.q - 2] = st[s][0]; t[D.q - 1] = st[s][1]; Fit f = maximise(t, D); if (f != null && (best == null || f.ll > best.ll + 1e-6)) best = f; }
            if (best == null) throw new IllegalArgumentException("PoliAn esr: the likelihood did not converge (a correlation may be going to 1 or -1). Try \"twostep\", or a stronger instrument.");
            th = best.th; ll = best.ll - n * Math.log(D.sy); V = M.inv(M.scale(best.H, -1)); se = "Observed information";
            if (opts.has("cluster") || wt != null || !opts.str("vce", "oim").equals("oim")) { double[][] S = new double[n][D.q]; loglik(th, D, S); R = M.mul(S, V); se = null; }
        } else { th = ts; V = null; se = null; }
        if (se == null) {
            double[][] U = R; double a = (double) n / (n - 1); se = "Robust"; if (opts.has("cluster")) { int[] id = M.gid(opts.vec("cluster")); int G = Reg.max(id) + 1; if (G < 2) throw new IllegalArgumentException("PoliAn esr: at least two clusters are needed."); U = M.gsum(R, id, G); a = (double) G / (G - 1); se = "Cluster-robust (" + G + " clusters)"; }
            V = M.scale(M.tmul(U, U), a);
            if (!ml) se += ", allowing for the first step";
        }
        double[][] J = jacobian(th, D, ml); double[] b = report(th, D, ml); List<String> nm = new ArrayList<>(List.of("ATT", "ATU", "ATE"));
        for (int r = 1; r >= 0; r--) for (String s : Reg.append(nx, "_cons")) nm.add(dn + "=" + r + ": " + s); for (String s : sn) nm.add("sel: " + s); nm.add("sel: _cons");
        nm.addAll(ml ? List.of("sigma1", "sigma0", "rho1", "rho0") : List.of("lambda1", "lambda0"));
        PResult r = PResult.of("sp_esr", "Endogenous switching regression, " + (ml ? "maximum likelihood" : "two-step"), b, M.mul(M.mul(J, V), M.t(J)), Double.POSITIVE_INFINITY, nm.toArray(new String[0]), n, opts.dbl("level", 0.95));
        r.ll = ll; r.phat = new double[n]; r.y = y.clone(); r.yhat = new double[n]; r.e = new double[n]; double[][] C = cells(th, D, ml); double[] gs = Arrays.copyOfRange(th, 2 * k, 2 * k + m); double[] z = M.mul(D.Z, gs); double[] y1 = M.col(C, 0), y0 = M.col(C, 1);
        for (int i = 0; i < n; i++) { r.phat[i] = Dist.pnorm(z[i]); r.yhat[i] = d[i] == 1 ? y1[i] : y0[i]; r.e[i] = y[i] - r.yhat[i]; }
        r.xb = z; r.put("method", meth); r.put("y1", y1); r.put("y0", y0); r.put("gain", M.sub(y1, y0)); r.put("kx", kx); r.put("kz", iv.size()); r.put("vce", se);
        if (!ml) { r.put("sigma", new double[] {sg[0] * D.sy, sg[1] * D.sy}); r.put("rho", ro); }
        // tests: 3 + 0..k-1 is regime 1, then regime 0, then the switch
        int s0 = 3 + 2 * k, e0 = s0 + m;
        if (kx > 0) { double[][] Q = new double[kx][b.length]; for (int j = 0; j < kx; j++) { Q[j][3 + j] = 1; Q[j][3 + k + j] = -1; } r.put("slopes", wald(r, Q)); }
        if (!iv.isEmpty()) { double[][] Q = new double[iv.size()][b.length]; for (int j = 0; j < iv.size(); j++) Q[j][s0 + kx + j] = 1; r.put("instruments", wald(r, Q)); }
        { double[][] Q = new double[1][b.length]; Q[0][0] = 1; Q[0][1] = -1; r.put("attatu", wald(r, Q)); }
        if (ml && se.startsWith("Observed")) {
            double l0 = p.ll; for (int v = 0; v < 2; v++) { final int vv = v; int[] w = where(d, a -> a == vv); double[] f = M.sub(at(y, w), M.mul(M.hcat(at(X, w), M.ones(w.length)), M.solve(M.hcat(at(X, w), M.ones(w.length)), at(y, w)))); double s2 = M.dot(f, f) / w.length; l0 -= w.length * (0.5 * Math.log(s2) + 0.5 + L2PI); }
            double lr = Math.max(2 * (ll - l0), 0); r.ll0 = l0; r.put("independence", new double[] {lr, 2, Dist.chi2Upper(lr, 2)}); r.put("indepname", "LR");
        } else {
            // on the scale of atanh(rho) for maximum likelihood, of the selection terms for two steps
            int q = th.length; double[] a = {th[q - 2], th[q - 1]}; double[][] v = {{V[q - 2][q - 2], V[q - 2][q - 1]}, {V[q - 1][q - 2], V[q - 1][q - 1]}}; double w = M.dot(a, M.mul(M.inv(v), a)); r.put("independence", new double[] {w, 2, Dist.chi2Upper(w, 2)}); r.put("indepname", "Wald");
        }
        r.info("Observations (" + dn + " = 1)", fmt("%d (%d)", n, n1)); if (ml) r.info(wt == null ? "Log likelihood" : "Log pseudolikelihood", fmt("%.4f", ll)); double[] in = r.vec("independence");
        r.info("Test of no selection: both correlations are zero", fmt("chi2(2) = %.3f, p = %.4f", in[0], in[2])); r.info("Standard errors", se);
        if (iv.isEmpty()) notes.add("Z adds nothing to X, so the model has no instrument: it is identified only by the assumption of normal errors.");
        r.notes.addAll(notes); return r;
    }
    private static double atanh(double r) { r = Math.max(Math.min(r, 0.85), -0.85); return 0.5 * Math.log((1 + r) / (1 - r)); }
    private static String[] nms(Opts o, String key, int k, String stem) {
        String[] a = o.has(key) ? o.names(key) : null; if (a != null && a.length != k) throw new IllegalArgumentException("PoliAn esr: " + a.length + " " + key + " given for " + k + " variables.");
        if (a == null) { a = new String[k]; for (int j = 0; j < k; j++) a[j] = stem + (j + 1); } return a;
    }
    private static double[] wald(PResult r, double[][] Q) {
        double[] a = M.mul(Q, r.b); double w; try { w = M.dot(a, M.solve(M.mul(M.mul(Q, r.V), M.t(Q)), a)); } catch (RuntimeException e) { w = Double.NaN; } return new double[] {w, Q.length, Double.isNaN(w) ? Double.NaN : Dist.chi2Upper(w, Q.length)};
    }

    // ------------------------------------------------------------------ the journal table and the graphs
    static Study study(double[] y, double[][] X, double[] d, double[][] Z, Opts o) {
        int kx = ncol(X), kz = ncol(Z), n = y.length; String[] L = labels(o, 2, "Y", "D"); String yn = L[0], dn = L[1];   // names: "y d", then the X and the Z if you like
        if (L.length > 2 && L.length != 2 + kx + kz && L.length != 2 + kx) throw new IllegalArgumentException("PoliAn esr: names needs the outcome and the group, or also the " + kx + " X and the " + kz + " Z variables, in this order: \"y d x1 z1\".");
        Opts q = Opts.of("dname", dn); if (o.has("twostep")) { if (o.bool("twostep", true)) q.set("method", "twostep"); } else if (o.has("method")) q.set("method", o.get("method")); if (o.has("robust") && o.bool("robust", true)) q.set("vce", "robust"); if (o.has("cluster")) q.set("cluster", o.get("cluster")); double[] wt = Wt.of(o, n); if (wt != null) q.set("weights", wt);
        if (o.has("xnames")) q.set("xnames", o.get("xnames")); else if (L.length > 2) q.set("xnames", range(L, 2, 2 + kx)); if (o.has("znames")) q.set("znames", o.get("znames")); else if (L.length == 2 + kx + kz && kz > 0 && L.length > 2) q.set("znames", range(L, 2 + kx, L.length));
        PResult r = esr(y, X, d, Z, q); boolean ml = r.get("method").equals("ml"); int k = kx + 1, s0 = 3 + 2 * k, ne = ml ? 4 : 2, e0 = r.b.length - ne, m = e0 - s0; String dv = Journal.v(dn);
        List<Journal.Col> C = new ArrayList<>(); int n1 = 0; for (double v : d) if (v == 1) n1++;
        C.add(stat(part(dv + " = 1", r, 3, k), "Dependent variable", Journal.v(yn), "Observations", n(n1))); C.add(stat(part(dv + " = 0", r, 3 + k, k), "Dependent variable", Journal.v(yn), "Observations", n(n - n1))); C.add(stat(part("Switch (probit)", r, s0, m), "Dependent variable", dv, "Observations", n(n)));
        String[] xn = new String[kx]; for (int j = 0; j < kx; j++) xn[j] = r.names[3 + j].substring((dn + "=1: ").length()); List<String> zn = new ArrayList<>(); for (int j = s0; j < e0 - 1; j++) zn.add(r.names[j].substring(5));
        String xs = String.join(", ", xn), eq = yn + " = a1 + X*b1 + e1 if " + dn + " = 1\n" + yn + " = a0 + X*b0 + e0 if " + dn + " = 0\n" + dn + " = 1 if g0 + Z*g + u > 0" + (kx > 0 ? "\nX: " + xs : "") + "\nZ: " + String.join(", ", zn);
        Journal P = new Journal("Endogenous switching regression" + (ml ? "" : " (two-step)") + ": " + Journal.v(yn), eq);
        // the effects
        double[] y1 = r.vec("y1"), y0 = r.vec("y0"); int[] a1 = where(d, v -> v == 1), a0 = where(d, v -> v == 0); double[] E1 = {mean(y1, wt, a1), mean(y1, wt, a0)}, E0 = {mean(y0, wt, a1), mean(y0, wt, a0)};
        // everyone: the average of X*b1 and X*b0, without the selection terms
        double[] xb = {r.b[3 + kx], r.b[3 + k + kx]}; for (int j = 0; j < kx; j++) { double mj = Wt.mean(M.col(X, j), wt); xb[0] += r.b[3 + j] * mj; xb[1] += r.b[3 + k + j] * mj; }
        List<String[]> T = new ArrayList<>(); T.add(new String[] {"Average for", "If " + dv + "=1", "If " + dv + "=0", "Effect", "Std. error", "95% conf. interval", "p-value"}); String[] who = {dv + "=1 (ATT)", dv + "=0 (ATU)", "Everyone (ATE)"};
        for (int i = 0; i < 3; i++) T.add(new String[] {who[i], Journal.f(i == 2 ? xb[0] : E1[i]), Journal.f(i == 2 ? xb[1] : E0[i]), Journal.f(r.b[i]) + Journal.star(r.p[i]), Journal.f(r.se[i], r.b[i]), "[" + Journal.f(r.ci[i][0], r.b[i]) + ", " + Journal.f(r.ci[i][1], r.b[i]) + "]", Journal.p(r.p[i])});
        P.add("Expected " + Journal.v(yn) + " and the effect of " + dv, T, "l", "r", "r", "r", "r", "r", "r"); P.grid("The equations", C);
        T = new ArrayList<>(); T.add(new String[] {"Parameter", "Estimate", "Std. error", "95% conf. interval", "p-value"});
        String[] en = ml ? new String[] {"sigma1: std. dev. of e1", "sigma0: std. dev. of e0", "rho1: correlation of e1 and u", "rho0: correlation of e0 and u"} : new String[] {"Selection term, " + dv + " = 1", "Selection term, " + dv + " = 0"};
        for (int i = 0; i < ne; i++) { int j = e0 + i; boolean sig = ml && i < 2; T.add(new String[] {en[i], Journal.f(r.b[j]) + (sig ? "" : Journal.star(r.p[j])), Journal.f(r.se[j], r.b[j]), "[" + Journal.f(r.ci[j][0], r.b[j]) + ", " + Journal.f(r.ci[j][1], r.b[j]) + "]", sig ? "" : Journal.p(r.p[j])}); }
        P.add("Selection on what we do not observe", T, "l", "r", "r", "r", "r");
        List<String[]> Q = Journal.th(); double[] w = r.vec("independence"); Journal.t(Q, "No selection (" + r.get("indepname") + ")", ml ? "rho1 = rho0 = 0" : "Both selection terms are zero", fmt("chi2(2) = %.3f", w[0]), w[2]);
        w = r.vec("slopes"); if (w != null) Journal.t(Q, "One equation is enough (slopes)", "Equal slopes in both regimes", fmt("chi2(%d) = %.3f", (int) w[1], w[0]), w[2]);
        w = r.vec("attatu"); Journal.t(Q, "Same effect in both groups", "ATT = ATU", fmt("chi2(1) = %.3f", w[0]), w[2]);
        w = r.vec("instruments"); if (w != null) Journal.t(Q, "Instruments explain " + dv, "Instruments have no effect", fmt("chi2(%d) = %.3f", (int) w[1], w[0]), w[2]);
        P.add("Tests of the assumptions", Q, "l", "l", "r", "r");
        if (ml) P.note((wt == null ? "Log likelihood: " : "Log pseudolikelihood: ") + fmt("%.3f", r.ll) + "."); P.note("Standard errors: " + r.get("vce") + ". Those of the effects are by the delta method.");
        P.note("Standard errors in parentheses, 95% confidence intervals in brackets.", "ATT and ATU compare each group with itself in the other regime, and include the selection terms.");
        if ((int) r.get("kz") > 0) P.note("That the instruments do not affect " + Journal.v(yn) + " directly is an assumption that the model does not test."); for (String s : r.notes) P.note(s);
        Study S = new Study("esr", P, r); S.wt = wt; S.score = r.phat; for (String s : new String[] {"y1", "y0", "gain"}) S.extra.put(s, r.get(s)); stats(S, new String[] {yn, dn}, y, d); statsX(S, xn, X); if (kz > 0) { double[][] W = Z; String[] za = q.has("znames") ? q.names("znames") : nms(q, "znames", kz, "z"); for (int j = 0; j < kz; j++) if (!Arrays.asList(xn).contains(za[j])) stats(S, new String[] {za[j]}, M.col(W, j)); }
        graphs(S, r, d, E1, E0, yn, dv, a1, a0); return S;
    }
    private static Journal.Col part(String h, PResult r, int from, int len) {
        Journal.Col c = new Journal.Col(); c.h = h; for (int j = from; j < from + len; j++) { c.names.add(r.names[j].substring(r.names[j].indexOf(": ") + 2)); c.v.add(new double[] {r.b[j], r.se[j], r.ci[j][0], r.ci[j][1], r.p[j]}); } return c;
    }
    private static double[][] density(double[] v, double[] w, double lo, double hi) {
        double[] g = M.linspace(lo, hi, 121); double s = M.stdev(v); double bw = Math.max(1.06 * s * Math.pow(v.length, -0.2), (hi - lo) / 200); return new double[][] {g, dens(g, v, Wt.orOnes(w, v.length), bw)};
    }
    private static void graphs(Study S, PResult r, double[] d, double[] E1, double[] E0, String yn, String dv, int[] a1, int[] a0) {
        double[] at = {1, 2, 3}, b = Arrays.copyOf(r.b, 3), lo = new double[3], hi = new double[3]; for (int i = 0; i < 3; i++) { lo[i] = r.ci[i][0]; hi[i] = r.ci[i][1]; }
        double[] xr = {0.4, 3.6}; Fig a = new Fig("(a) Effect of " + dv, "", "Effect on " + Journal.v(yn)); a.hline(0, xr); a.seg(at, lo, at, hi, GREY, 2f); a.dots(at, b, BLUE, 9); double[] yr = rng(lo, hi, new double[] {0}); double sp = yr[1] - yr[0]; a.lim(xr, new double[] {yr[0] - 0.12 * sp, yr[1]}).xlabels(at, new String[] {"ATT", "ATU", "ATE"});
        // (b) each group in both regimes: the orange dot is regime 1, the blue one regime 0
        double[] x2 = {1, 2}; xr = new double[] {0.4, 2.6}; Fig c = new Fig("(b) Expected outcome of each group", "", Journal.v(yn)); c.seg(x2, E0, x2, E1, LIGHT, 2.5f); c.dots(x2, E1, ORANGE, 9); c.dots(x2, E0, BLUE, 9); yr = rng(E1, E0); sp = yr[1] - yr[0]; c.lim(xr, new double[] {yr[0] - 0.2 * sp, yr[1] + 0.1 * sp}).xlabels(x2, new String[] {dv + " = 1", dv + " = 0"});
        double[] g = r.vec("gain"), g1 = at(g, a1), g0 = at(g, a0); Fig e = new Fig("(c) Expected gain of each person", "Gain in " + Journal.v(yn), "Density");
        double[] gr = rng(g); if (M.stdev(g1) > 1e-9 * Math.abs(M.mean(g1)) && M.stdev(g0) > 1e-9 * Math.abs(M.mean(g0))) { double[][] d1 = density(g1, Wt.at(S.wt, a1), gr[0], gr[1]), d0 = density(g0, Wt.at(S.wt, a0), gr[0], gr[1]); e.line(d1[0], d1[1], ORANGE, 1, 2.5f); e.line(d0[0], d0[1], BLUE, 1, 2f); e.lim(gr, new double[] {0, 1.12 * Math.max(M.max(d1[1]), M.max(d0[1]))}); }
        else { e.dots(new double[] {M.mean(g1)}, new double[] {1}, ORANGE, 9); e.dots(new double[] {M.mean(g0)}, new double[] {1}, BLUE, 9); e.lim(gr, new double[] {0, 2}); }
        Fig f = new Fig("(d) Probability of " + dv + " = 1", "Probability", "Density"); double[][] p1 = density(at(r.phat, a1), Wt.at(S.wt, a1), 0, 1), p0 = density(at(r.phat, a0), Wt.at(S.wt, a0), 0, 1); f.line(p1[0], p1[1], ORANGE, 1, 2.5f); f.line(p0[0], p0[1], BLUE, 1, 2f); f.lim(new double[] {0, 1}, new double[] {0, 1.12 * Math.max(M.max(p1[1]), M.max(p0[1]))});
        S.figure = Fig.figure(S.journal.title, 2, 2, a, c, e, f).key("(b) outcome if " + dv + " = 1; (c), (d) group " + dv + " = 1", ORANGE, "solid", 2.5f).key("(b) outcome if " + dv + " = 0; (c), (d) group " + dv + " = 0", BLUE, "solid", 2f);
        S.caption = "(a) Average effects with 95% confidence intervals. (b) Expected " + Journal.v(yn) + " of each group in both regimes: orange if " + dv + " = 1, blue if " + dv + " = 0. (c) Expected gain of each person, by group (orange: " + dv + " = 1). (d) Probability of " + dv + " = 1 from the switch, by group.";
    }
}
