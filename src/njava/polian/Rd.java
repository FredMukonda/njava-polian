package njava.polian;

import java.util.*;

/** Regression discontinuity: rdrobust-style estimates and bandwidths, McCrary test, binned means (sp_rd, sp_rdbw, sp_rddens, sp_rdplot). */
public final class Rd {
    private Rd() {}

    static double[] kw(double[] x, double c, double h, String kern) {
        double[] w = new double[x.length];
        for (int i = 0; i < x.length; i++) { double u = (x[i] - c) / h; boolean in = Math.abs(u) <= 1;
            w[i] = !in ? 0 : switch (kern) { case "uniform" -> 0.5 / h; case "epanechnikov" -> 0.75 * (1 - u * u) / h; default -> (1 - Math.abs(u)) / h; }; }
        return w;
    }
    static double[][] poly(double[] x, int p) { double[][] R = new double[x.length][p + 1]; for (int i = 0; i < x.length; i++) { double v = 1; for (int j = 0; j <= p; j++) { R[i][j] = v; v *= x[i]; } } return R; }
    /** inverse of X'WX for powers of x, scaled by s for accuracy. */
    static double[][] xxi(double[][] X, double[][] WX, double s) {
        int m = M.cols(X); double[] q = new double[m]; for (int j = 0; j < m; j++) q[j] = Math.pow(s, j);
        double[][] A = M.tmul(X, WX); for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) A[a][b] /= q[a] * q[b];
        double[][] G = M.inv(A); for (int a = 0; a < m; a++) for (int b = 0; b < m; b++) G[a][b] /= q[a] * q[b]; return G;
    }
    /** Nearest-neighbour residuals (x sorted, ties kept together). */
    static double[][] rdres(double[] x, double[][] Y, int Mn) {
        int n = x.length, kd = M.cols(Y); double[][] R = new double[n][kd]; int[] grp = new int[n]; List<Integer> f = new ArrayList<>();
        for (int i = 0; i < n; i++) { boolean st = i == 0 || x[i] != x[i - 1]; if (st) f.add(i); grp[i] = f.size() - 1; }
        int[] ct = new int[f.size()]; for (int a = 0; a < f.size(); a++) ct[a] = (a + 1 < f.size() ? f.get(a + 1) : n) - f.get(a);
        int[] dup = new int[n], did = new int[n]; for (int i = 0; i < n; i++) { dup[i] = ct[grp[i]]; did[i] = i - f.get(grp[i]) + 1; }
        int m = Math.min(Mn, n - 1);
        for (int i = 0; i < n; i++) {
            int rp = dup[i] - did[i], lp = did[i] - 1;
            while (lp + rp < m) {
                if (i - lp - 1 < 0) rp += dup[i + rp + 1];
                else if (i + rp + 1 > n - 1) lp += dup[i - lp - 1];
                else { double a = x[i] - x[i - lp - 1], b = x[i + rp + 1] - x[i];
                    if (a > b) rp += dup[i + rp + 1]; else if (a < b) lp += dup[i - lp - 1]; else { int z = dup[i + rp + 1]; lp += dup[i - lp - 1]; rp += z; } }
            }
            int J = lp + rp;
            for (int c = 0; c < kd; c++) { double s = 0; for (int l = i - lp; l <= i + rp; l++) s += Y[l][c]; R[i][c] = Math.sqrt((double) J / (J + 1)) * (Y[i][c] - (s - Y[i][c]) / J); }
        }
        return R;
    }
    static double fact(int k) { double f = 1; for (int i = 2; i <= k; i++) f *= i; return f; }
    static double[] times(double[][] A, double[] s) { return M.mul(A, s); }

    /** variance, bias and regularisation constants for one side: {V, B, R, rate} */
    static double[] rdc(double[][] Y, double[] x, double c, int o, int nu, int oB, double hV, double hB, String kern, int Mn, boolean fz, boolean reg) {
        double[] w = kw(x, c, hV, kern); int[] i = M.find(pos(w)); double[] e = M.rowsOf(w, i); double[] xi = M.rowsOf(x, i); double[] u = new double[i.length]; for (int a = 0; a < i.length; a++) u[a] = xi[a] - c;
        double[][] X = poly(u, o); double[][] D = M.rowsOf(Y, i); double[][] WX = M.mulRows(X, e); double[][] G = xxi(X, WX, hV); double[][] b = M.mul(G, M.tmul(WX, D));
        double[] s = {1};
        if (fz) { double tY = fact(nu) * b[nu][0], tT = fact(nu) * b[nu][1]; s = new double[] {1 / tT, -tY / (tT * tT)}; }
        double[] r = M.mul(rdres(xi, D, Mn), s); double[][] U = M.mulRows(WX, r); double[][] VV = M.mul(M.mul(G, M.tmul(U, U)), G);
        double[] pw = new double[i.length]; for (int a = 0; a < i.length; a++) pw[a] = Math.pow(u[a] / hV, o + 1); double[] v = M.tmul(WX, pw); double[] q = M.mul(G, v); double BC = Math.pow(hV, nu) * q[nu];
        w = kw(x, c, hB, kern); i = M.find(pos(w)); e = M.rowsOf(w, i); xi = M.rowsOf(x, i); u = new double[i.length]; for (int a = 0; a < i.length; a++) u[a] = xi[a] - c;
        X = poly(u, oB); D = M.rowsOf(Y, i); WX = M.mulRows(X, e); G = xxi(X, WX, hB); b = M.mul(G, M.tmul(WX, D)); double rg = 0;
        if (reg) { r = M.mul(rdres(xi, D, Mn), s); U = M.mulRows(WX, r); double[][] VB = M.mul(M.mul(G, M.tmul(U, U)), G); rg = 3 * BC * BC * VB[oB][oB]; }
        double B = Math.sqrt(2.0 * (o + 1 - nu)) * BC * M.dot(b[oB], s); double V = (2 * nu + 1) * Math.pow(hV, 2 * nu + 1) * VV[nu][nu]; double R = 2.0 * (o + 1 - nu) * rg;
        return new double[] {V, B, R, 1.0 / (2 * o + 3)};
    }
    static boolean[] pos(double[] w) { boolean[] b = new boolean[w.length]; for (int i = 0; i < w.length; i++) b[i] = w[i] > 0; return b; }

    static Integer[] order(double[] x) { Integer[] k = new Integer[x.length]; for (int i = 0; i < x.length; i++) k[i] = i; Arrays.sort(k, Comparator.comparingDouble(i -> x[i])); return k; }

    /** MSE-optimal bandwidths {h, b} (one common bandwidth, "mserd"). */
    public static double[] rdbw(double[] y, double[] x, double c) { return rdbw(y, x, c, null); }
    public static double[] rdbw(double[] y, double[] x0, double c, Opts opts) {
        opts = Opts.or(opts); int p = opts.integer("p", 1), q = opts.integer("q", p + 1); String kern = opts.str("kernel", "triangular"); int Mn = opts.integer("nnmatch", 3);
        double[] T = opts.vec("fuzzy"); Integer[] k = order(x0); int n = x0.length; double[] x = new double[n]; for (int i = 0; i < n; i++) x[i] = x0[k[i]];
        boolean fz = T != null; double[][] Y = new double[n][fz ? 2 : 1]; for (int i = 0; i < n; i++) { Y[i][0] = y[k[i]]; if (fz) Y[i][1] = T[k[i]]; }
        boolean[] lb = new boolean[n]; for (int i = 0; i < n; i++) lb[i] = x[i] < c; int[] l = M.find(lb); boolean[] rb = new boolean[n]; for (int i = 0; i < n; i++) rb[i] = !lb[i]; int[] r = M.find(rb);
        if (fz) { double[] Tl = M.col(M.rowsOf(Y, l), 1), Tr = M.col(M.rowsOf(Y, r), 1); if (M.variance(Tl) == 0 || M.variance(Tr) == 0) { fz = false; Y = M.cols(Y, 0); } }
        double C = kern.equals("epanechnikov") ? 2.34 : kern.equals("uniform") ? 1.843 : 2.576;
        double[] xl = M.rowsOf(x, l), xr = M.rowsOf(x, r); double[] ulA = M.unique(xl); double[] ul = new double[ulA.length]; for (int i = 0; i < ul.length; i++) ul[i] = ulA[ulA.length - 1 - i]; double[] ur = M.unique(xr);
        int mu = ul.length + ur.length; double mx = Math.max(Math.abs(c - x[0]), Math.abs(c - x[n - 1]));
        double c0 = Math.min(C * Math.min(M.stdev(x), (M.quantile(x, 0.75) - M.quantile(x, 0.25)) / 1.349) * Math.pow(mu, -0.2), mx), lo = 0;
        if (1 - (double) ul.length / l.length >= 0.1 || 1 - (double) ur.length / r.length >= 0.1) { lo = Math.max(Math.abs(ul[Math.min(10, ul.length) - 1] - c), Math.abs(ur[Math.min(10, ur.length) - 1] - c)) + 1e-8; c0 = Math.max(c0, lo); }
        double[][] Yl = M.rowsOf(Y, l), Yr = M.rowsOf(Y, r);
        double[] a1 = rdc(Yl, xl, c, q + 1, q + 1, q + 2, c0, Math.abs(c - xl[0]), kern, Mn, fz, false), a2 = rdc(Yr, xr, c, q + 1, q + 1, q + 2, c0, Math.abs(c - xr[xr.length - 1]), kern, Mn, fz, false);
        double d = Math.max(Math.min(Math.pow((a1[0] + a2[0]) / Math.pow(a2[1] - a1[1], 2), a1[3]), mx), lo);
        a1 = rdc(Yl, xl, c, q, p + 1, q + 1, c0, d, kern, Mn, fz, true); a2 = rdc(Yr, xr, c, q, p + 1, q + 1, c0, d, kern, Mn, fz, true);
        double b = Math.min(Math.pow((a1[0] + a2[0]) / (Math.pow(a2[1] - a1[1], 2) + a1[2] + a2[2]), a1[3]), mx);
        a1 = rdc(Yl, xl, c, p, 0, q, c0, b, kern, Mn, fz, true); a2 = rdc(Yr, xr, c, p, 0, q, c0, b, kern, Mn, fz, true);
        double h = Math.min(Math.pow((a1[0] + a2[0]) / (Math.pow(a2[1] - a1[1], 2) + a1[2] + a2[2]), a1[3]), mx);
        return new double[] {h, b};
    }

    public static PResult rd(double[] y, double[] x, double c) { return rd(y, x, c, null); }
    /** Sharp or fuzzy regression discontinuity: rows Conventional, Bias-corrected, Robust. */
    public static PResult rd(double[] y, double[] x0, double c, Opts opts) {
        opts = Opts.or(opts); double[] T = opts.vec("fuzzy"); Reg.check(y, "y"); Reg.check(x0, "x"); Reg.check(T, "fuzzy");
        if (c <= M.min(x0) || c > M.max(x0)) throw new IllegalArgumentException("PoliAn rd: the cutoff is outside the range of x.");
        int n = x0.length, nl = 0; for (double v : x0) if (v < c) nl++;
        if (n < 20 || nl < 8 || n - nl < 8) throw new IllegalArgumentException("PoliAn rd: too few observations near the cutoff.");
        int p = opts.integer("p", 1), q = opts.integer("q", p + 1); String kern = opts.str("kernel", "triangular"); int Mn = opts.integer("nnmatch", 3); double lev = opts.dbl("level", 0.95); String hw = "MSE-optimal";
        if (!List.of("triangular", "epanechnikov", "uniform").contains(kern) || q <= p) throw new IllegalArgumentException("PoliAn rd: unknown kernel, or q not larger than p.");
        double h, b; if (opts.has("h")) { h = opts.dbl("h", 0); b = opts.dbl("b", h); hw = "chosen by the user"; } else { double[] hb = rdbw(y, x0, c, opts); h = hb[0]; b = hb[1]; }
        Integer[] k = order(x0); double[] x = new double[n]; boolean fz = T != null; double[][] D = new double[n][fz ? 2 : 1];
        for (int i = 0; i < n; i++) { x[i] = x0[k[i]]; D[i][0] = y[k[i]]; if (fz) D[i][1] = T[k[i]]; }
        int kd = M.cols(D); double[][][] BP = new double[2][][], BC = new double[2][][], VC = new double[2][][], VR = new double[2][][]; int[] nh = new int[2];
        for (int sd = 0; sd < 2; sd++) {
            boolean[] side = new boolean[n]; for (int i = 0; i < n; i++) side[i] = sd == 0 ? x[i] < c : x[i] >= c; int[] i0 = M.find(side);
            double[] z = M.rowsOf(x, i0); double[][] Y = M.rowsOf(D, i0); double[] wh = kw(z, c, h, kern), wb = kw(z, c, b, kern); for (double v : wh) if (v > 0) nh[sd]++;
            double mhb = Math.max(h, b); boolean[] jb = new boolean[z.length]; for (int i = 0; i < z.length; i++) jb[i] = z[i] >= c - mhb && z[i] <= c + mhb && (wh[i] > 0 || wb[i] > 0); int[] j = M.find(jb);
            z = M.rowsOf(z, j); Y = M.rowsOf(Y, j); wh = M.rowsOf(wh, j); wb = M.rowsOf(wb, j);
            double[] u = new double[z.length]; for (int i = 0; i < z.length; i++) u[i] = z[i] - c;
            double[][] Rq = poly(u, q); int[] pc = M.range(0, p + 1); double[][] Rp = M.cols(Rq, pc);
            if (nh[sd] < p + 2) throw new IllegalArgumentException("PoliAn rd: too few observations inside the bandwidth.");
            double[][] WP = M.mulRows(Rp, wh), WQ = M.mulRows(Rq, wb); double[][] Gp = xxi(Rp, WP, h), Gq = xxi(Rq, WQ, b);
            double[] pw = new double[u.length]; for (int i = 0; i < u.length; i++) pw[i] = Math.pow(u[i] / h, p + 1); double[] L = M.tmul(WP, pw);
            double[][] A = M.mul(WQ, Gq); double hp = Math.pow(h, p + 1); double[][] Q = new double[u.length][p + 1];
            for (int i = 0; i < u.length; i++) for (int a = 0; a <= p; a++) Q[i][a] = WP[i][a] - hp * A[i][p + 1] * L[a];
            BP[sd] = M.mul(Gp, M.tmul(WP, Y)); BC[sd] = M.mul(Gp, M.tmul(Q, Y)); double[][] E = rdres(z, Y, Mn);
            double[] ep = M.mul(WP, Gp[0]), eq = M.mul(Q, Gp[0]); // Gp(1,:) * WP' as a column
            VC[sd] = M.mulRows(E, ep); VR[sd] = M.mulRows(E, eq);
        }
        double[] tp = new double[kd], tb = new double[kd]; for (int a = 0; a < kd; a++) { tp[a] = BP[1][0][a] - BP[0][0][a]; tb[a] = BC[1][0][a] - BC[0][0][a]; }
        double[] s = {1}; double e1 = tp[0], e2 = tb[0]; String ttl = "Sharp regression discontinuity"; Double jd = null;
        if (fz) { s = new double[] {1 / tp[1], -tp[0] / (tp[1] * tp[1])}; e1 = tp[0] / tp[1]; e2 = e1 - ((tp[0] - tb[0]) * s[0] + (tp[1] - tb[1]) * s[1]); ttl = "Fuzzy regression discontinuity"; jd = tp[1]; }
        double vc = M.dot(M.sq(M.mul(VC[0], s)), M.ones(VC[0].length)) + M.dot(M.sq(M.mul(VC[1], s)), M.ones(VC[1].length));
        double vr = M.dot(M.sq(M.mul(VR[0], s)), M.ones(VR[0].length)) + M.dot(M.sq(M.mul(VR[1], s)), M.ones(VR[1].length));
        PResult r = PResult.of("sp_rd", ttl, new double[] {e1, e2, e2}, new double[][] {{vc, 0, 0}, {0, vc, 0}, {0, 0, vr}}, Double.POSITIVE_INFINITY, new String[] {"Conventional", "Bias-corrected", "Robust"}, n, lev);
        r.put("h", h); r.put("b_bw", b); r.put("nh", new double[] {nh[0], nh[1]}); r.put("jump_d", jd); r.put("c", c); r.put("kernel", kern); r.put("p", p); r.put("q", q);
        r.info("Observations (left, right)", nl + ", " + (n - nl)); r.info("Within bandwidth (left, right)", nh[0] + ", " + nh[1]);
        r.info("Bandwidth h; bias bandwidth b", String.format(Locale.ROOT, "%.4f; %.4f (%s)", h, b, hw)); r.info("Kernel; polynomial orders", String.format(Locale.ROOT, "%s; %d, %d", kern, p, q));
        if (fz) r.info("Jump in treatment at the cutoff", String.format(Locale.ROOT, "%.4f", jd));
        r.notes.add("Report the conventional estimate with the robust confidence interval and p-value.");
        return r;
    }

    /** McCrary density test. */
    public static final class Dens {
        public double theta, se, z, p, bw, bin, c; public double[] f, mids, heights;
        public String summary() { return String.format(Locale.ROOT, "McCrary density test at %s: log difference %.4f (se %.4f), z = %.3f, p = %.4f", Effects.g(c), theta, se, z, p); }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
        /** Fitted local linear density at the points g (relative to the cutoff), side 0 left, 1 right. */
        public double[] fit(double[] g, int side) {
            List<Integer> j = new ArrayList<>(); for (int i = 0; i < mids.length; i++) if (side == 0 ? mids[i] < 0 : mids[i] > 0) j.add(i);
            double[] v = new double[g.length];
            for (int a = 0; a < g.length; a++) {
                double s00 = 0, s01 = 0, s11 = 0, t0 = 0, t1 = 0;
                for (int i : j) { double u = Math.sqrt(Math.max(1 - Math.abs(mids[i] - g[a]) / bw, 0)); double r0 = u, r1 = (mids[i] - g[a]) * u, yy = u * heights[i]; s00 += r0 * r0; s01 += r0 * r1; s11 += r1 * r1; t0 += r0 * yy; t1 += r1 * yy; }
                double det = s00 * s11 - s01 * s01; v[a] = (s11 * t0 - s01 * t1) / det;
            }
            return v;
        }
    }
    public static Dens rddens(double[] x, double c) { return rddens(x, c, null); }
    public static Dens rddens(double[] x, double c, Opts opts) {
        opts = Opts.or(opts); Reg.check(x, "x"); int n = x.length, nl = 0; for (double v : x) if (v < c) nl++;
        if (nl < 20 || n - nl < 20) throw new IllegalArgumentException("PoliAn rddens: too few observations on one side.");
        double w = opts.dbl("bin", 2 * M.stdev(x) / Math.sqrt(n)); int[] k = new int[n]; int lo = Integer.MAX_VALUE, hi = Integer.MIN_VALUE;
        for (int i = 0; i < n; i++) { k[i] = (int) Math.floor((x[i] - c) / w + 1e-9); lo = Math.min(lo, k[i]); hi = Math.max(hi, k[i]); }
        int K = hi - lo + 1; double[] f = new double[K], z = new double[K]; for (int v : k) f[v - lo] += 1.0 / (n * w); for (int i = 0; i < K; i++) z[i] = (lo + i + 0.5) * w;
        double h;
        if (opts.has("bw")) h = opts.dbl("bw", 0);
        else {
            double hs = 0;
            for (int s = 0; s < 2; s++) {
                boolean[] bi = new boolean[K]; for (int i = 0; i < K; i++) bi[i] = s == 0 ? z[i] < 0 : z[i] > 0; int[] i0 = M.find(bi);
                if (i0.length < 8) throw new IllegalArgumentException("PoliAn rddens: too few bins; choose a smaller bin width.");
                double[] zz = M.rowsOf(z, i0), fi = M.rowsOf(f, i0); double sc = M.maxAbs(zz); double[] zs = M.scale(zz, 1 / sc); double[][] R = poly(zs, 4);
                double[] bb = M.solve(R, fi); double[] e = M.sub(fi, M.mul(R, bb)); double sq = 0;
                for (int i = 0; i < zs.length; i++) { double qv = (2 * bb[2] + 6 * bb[3] * zs[i] + 12 * bb[4] * zs[i] * zs[i]) / (sc * sc); sq += qv * qv; }
                hs += 3.348 * Math.pow(M.dot(e, e) / (i0.length - 5) * sc / sq, 0.2);
            }
            h = hs / 2;
        }
        double[] d = new double[2];
        for (int s = 0; s < 2; s++) {
            boolean[] bi = new boolean[K]; for (int i = 0; i < K; i++) bi[i] = s == 0 ? z[i] < 0 && z[i] > -h : z[i] > 0 && z[i] < h; int[] i0 = M.find(bi);
            if (i0.length < 3) throw new IllegalArgumentException("PoliAn rddens: bandwidth too small.");
            double[][] R = new double[i0.length][2]; double[] yy = new double[i0.length];
            for (int a = 0; a < i0.length; a++) { double u = Math.sqrt(1 - Math.abs(z[i0[a]]) / h); R[a][0] = u; R[a][1] = z[i0[a]] * u; yy[a] = u * f[i0[a]]; }
            d[s] = M.solve(R, yy)[0];
        }
        if (Math.min(d[0], d[1]) <= 0) throw new IllegalArgumentException("PoliAn rddens: estimated density is not positive at the cutoff; choose a different bandwidth.");
        Dens m = new Dens(); m.theta = Math.log(d[1]) - Math.log(d[0]); m.se = Math.sqrt(24.0 / 5 / (n * h) * (1 / d[0] + 1 / d[1])); m.z = m.theta / m.se; m.p = Dist.pval(m.z, Double.POSITIVE_INFINITY);
        m.bw = h; m.bin = w; m.f = d; m.c = c; m.mids = z; m.heights = f; return m;
    }

    /** Binned means [bin centre, mean, count] on each side of the cutoff, and the polynomial fit (for plots). */
    public static double[][] bins(double[] y, double[] x, double c, int nl, int nr) {
        List<double[]> B = new ArrayList<>();
        for (int s = 0; s < 2; s++) {
            List<Integer> i = new ArrayList<>(); for (int a = 0; a < x.length; a++) if (s == 0 ? x[a] < c : x[a] >= c) i.add(a);
            int nb = s == 0 ? nl : nr; double lo = s == 0 ? M.min(x) : c, hi = s == 0 ? c : M.max(x); double[] e = M.linspace(lo, hi, nb + 1);
            for (int j = 0; j < nb; j++) { double sum = 0; int cnt = 0; for (int a : i) { double v = x[a]; if (v >= e[j] && (j < nb - 1 ? v < e[j + 1] : v <= e[j + 1])) { sum += y[a]; cnt++; } } if (cnt > 0) B.add(new double[] {(e[j] + e[j + 1]) / 2, sum / cnt, cnt}); }
        }
        return B.toArray(new double[0][]);
    }
    /** Polynomial of order p fitted on one side (side 0 left, 1 right), evaluated on g. */
    public static double[] sideFit(double[] y, double[] x, double c, int side, int p, double[] g) {
        List<Integer> i = new ArrayList<>(); for (int a = 0; a < x.length; a++) if (side == 0 ? x[a] < c : x[a] >= c) i.add(a);
        double[] z = new double[i.size()], v = new double[i.size()]; double sc = 0; for (int a = 0; a < z.length; a++) { z[a] = x[i.get(a)] - c; v[a] = y[i.get(a)]; sc = Math.max(sc, Math.abs(z[a])); }
        double[] bb = M.solve(poly(M.scale(z, 1 / sc), p), v); double[] gg = new double[g.length]; for (int a = 0; a < g.length; a++) gg[a] = (g[a] - c) / sc;
        return M.mul(poly(gg, p), bb);
    }
}
