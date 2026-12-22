package njava.polian;

import java.util.*;

/** Synthetic control for one treated unit with placebo tests on every donor (sp_scm). */
public final class Scm {
    public double[] w, donors, time, y1, y0, gap, rmspe, pratio, V; public double att, ratio, p = Double.NaN, start, unit; public int n;
    public double[][] balance, pgap; public String[] predictors;

    public static Scm scm(double[] y, double[] id, double[] t, double unit, double start) { return scm(y, id, t, unit, start, null, null); }
    public static Scm scm(double[] y, double[] id, double[] t, double unit, double start, double[][] X) { return scm(y, id, t, unit, start, X, null); }

    public static Scm scm(double[] y, double[] id, double[] t, double unit, double start, double[][] X, Opts opts) {
        opts = Opts.or(opts); int n = y.length; if (X != null && M.cols(X) == 0) X = null;
        if (id.length != n || t.length != n || (X != null && X.length != n)) throw new IllegalArgumentException("PoliAn scm: the variables must have the same number of rows.");
        double[] tt = M.unique(t), u = M.unique(id); int T = tt.length; if (Arrays.binarySearch(u, unit) < 0) throw new IllegalArgumentException("PoliAn scm: the treated unit is not in the data.");
        List<Integer> kl = new ArrayList<>(); for (int i = 0; i < T; i++) if (tt[i] < start) kl.add(i); int[] k = kl.stream().mapToInt(Integer::intValue).toArray();
        if (k.length < 2 || k.length == T) throw new IllegalArgumentException("PoliAn scm: at least two periods before the start and one after it are needed.");
        List<double[]> Yc = new ArrayList<>(), Pc = new ArrayList<>(); List<Double> keep = new ArrayList<>();
        for (double ui : u) {
            List<Integer> j = new ArrayList<>(); for (int i = 0; i < n; i++) if (id[i] == ui) j.add(i); j.sort(Comparator.comparingDouble(i -> t[i]));
            boolean bad = j.size() != T; double[] v = new double[j.size()];
            for (int a = 0; a < j.size(); a++) { v[a] = y[j.get(a)]; if (!bad && (t[j.get(a)] != tt[a] || Double.isNaN(v[a]))) bad = true; }
            List<Double> m = new ArrayList<>();
            if (!bad && X != null) for (int c = 0; c < M.cols(X); c++) { double s = 0; int cnt = 0; for (int a : k) { double q = X[j.get(a)][c]; if (!Double.isNaN(q)) { s += q; cnt++; } } if (cnt == 0) bad = true; else m.add(s / cnt); }
            if (bad) { if (ui == unit) throw new IllegalArgumentException("PoliAn scm: the treated unit must have one complete row in every period."); }
            else { Yc.add(v); keep.add(ui); if (X != null) { double s = 0; for (int a : k) s += v[a]; m.add(s / k.length); Pc.add(m.stream().mapToDouble(Double::doubleValue).toArray()); } }
        }
        if (keep.size() < 3) throw new IllegalArgumentException("PoliAn scm: at least two donor units with complete data are needed.");
        int U = keep.size(); double[][] Y = new double[T][U]; for (int a = 0; a < U; a++) for (int i = 0; i < T; i++) Y[i][a] = Yc.get(a)[i];
        double[][] P = null; if (X != null) { int q = Pc.get(0).length; P = new double[q][U]; for (int a = 0; a < U; a++) for (int i = 0; i < q; i++) P[i][a] = Pc.get(a)[i]; }
        int ti = keep.indexOf(unit); int[] o = M.range(0, U); o = Arrays.stream(o).filter(v -> v != ti).toArray();
        List<Integer> postl = new ArrayList<>(); for (int i = 0; i < T; i++) if (tt[i] >= start) postl.add(i); int[] post = postl.stream().mapToInt(Integer::intValue).toArray();
        double[][] Vout = new double[1][]; double[] w = scw(Y, P, ti, o, k, Vout);
        Scm r = new Scm(); r.w = w; r.donors = new double[o.length]; for (int a = 0; a < o.length; a++) r.donors[a] = keep.get(o[a]); r.time = tt; r.y1 = M.col(Y, ti); r.y0 = M.mul(M.cols(Y, o), w);
        r.gap = M.sub(r.y1, r.y0); r.att = M.mean(M.rowsOf(r.gap, post)); r.rmspe = new double[] {Math.sqrt(M.mean(M.sq(M.rowsOf(r.gap, k)))), Math.sqrt(M.mean(M.sq(M.rowsOf(r.gap, post))))};
        r.ratio = r.rmspe[1] / Math.max(r.rmspe[0], Math.ulp(1.0)); r.V = Vout[0]; r.n = n; r.start = start; r.unit = unit;
        if (P != null) { r.balance = new double[P.length][3]; double[] syn = M.mul(M.cols(P, o), w); for (int i = 0; i < P.length; i++) { double s = 0; for (int a : o) s += P[i][a]; r.balance[i] = new double[] {P[i][ti], syn[i], s / o.length}; } }
        else { r.balance = new double[k.length][3]; for (int a = 0; a < k.length; a++) { int i = k[a]; double s = 0, sy = 0; for (int b = 0; b < o.length; b++) { s += Y[i][o[b]]; sy += Y[i][o[b]] * w[b]; } r.balance[a] = new double[] {Y[i][ti], sy, s / o.length}; } }
        if (opts.bool("placebo", true) && o.length > 2) {
            r.pgap = new double[T][o.length]; r.pratio = new double[o.length]; int c = 0;
            for (int j : o) {
                int[] d = Arrays.stream(o).filter(v -> v != j).toArray(); double[] v = scw(Y, P, j, d, k, new double[1][]); double[] g = M.sub(M.col(Y, j), M.mul(M.cols(Y, d), v));
                for (int i = 0; i < T; i++) r.pgap[i][c] = g[i]; r.pratio[c] = Math.sqrt(M.mean(M.sq(M.rowsOf(g, post)))) / Math.max(Math.sqrt(M.mean(M.sq(M.rowsOf(g, k)))), Math.ulp(1.0)); c++;
            }
            int cnt = 0; for (double v : r.pratio) if (v >= r.ratio) cnt++; r.p = (1.0 + cnt) / (1 + o.length);
        }
        return r;
    }

    static double[] scw(double[][] Y, double[][] P, int i, int[] o, int[] k, double[][] Vout) {
        double[][] Z; double[] V;
        if (P == null) { Z = M.rowsOf(Y, k); V = M.fill(k.length, 1.0 / k.length); }
        else {
            int[] a = new int[o.length + 1]; a[0] = i; System.arraycopy(o, 0, a, 1, o.length); int q = P.length; Z = new double[q][M.cols(P)];
            for (int r = 0; r < q; r++) { double[] row = M.rowsOf(P[r], a); double s = M.stdev(row); if (s == 0) s = 1; for (int c = 0; c < M.cols(P); c++) Z[r][c] = P[r][c] / s; }
            double[][] L = new double[a.length][q + 1]; for (int r = 0; r < a.length; r++) { L[r][0] = 1; for (int c = 0; c < q; c++) L[r][c + 1] = Z[c][a[r]]; }
            double[][] R = new double[a.length][k.length]; for (int r = 0; r < a.length; r++) for (int c = 0; c < k.length; c++) R[r][c] = Y[k[c]][a[r]];
            double[][] B = M.mul(M.pinv(L), R); V = new double[q]; for (int c = 0; c < q; c++) { double s = 0; for (int l = 0; l < k.length; l++) s += B[c + 1][l] * B[c + 1][l]; V[c] = s; }
            double sv = M.sum(V); for (int c = 0; c < q; c++) V[c] /= sv;
        }
        Vout[0] = V; int q = Z.length, J = o.length; double[][] A = new double[q][J]; double[] b = new double[q];
        for (int r = 0; r < q; r++) { double sv = Math.sqrt(V[r]); for (int c = 0; c < J; c++) A[r][c] = sv * Z[r][o[c]]; b[r] = sv * Z[r][i]; }
        double cc = 0; for (int r = 0; r < q; r++) for (int c = 0; c < J; c++) cc += A[r][c] * A[r][c]; cc = Math.max(Math.sqrt(cc / (q * J)), 1e-12);
        // Scipoly: c = max(sqrt(mean(A.^2)), 1e-12) where mean is over all entries
        double[][] G = new double[q + 1][J]; for (int r = 0; r < q; r++) for (int c = 0; c < J; c++) G[r][c] = (A[r][c] - b[r]) / cc; Arrays.fill(G[q], 1);
        double[] h = new double[q + 1]; h[q] = 1; double[] w = new double[J]; boolean[] on = new boolean[J]; double tol = 1e-11;
        for (int it = 0; it < 30 * J; it++) {
            double[] res = M.sub(h, M.mul(G, w)); double[] g = M.tmul(G, res); int j = -1; double mx = Double.NEGATIVE_INFINITY;
            for (int c = 0; c < J; c++) { double v = on[c] ? Double.NEGATIVE_INFINITY : g[c]; if (v > mx) { mx = v; j = c; } }
            if (mx <= tol) break;
            on[j] = true;
            while (true) {
                int[] qi = M.find(on); double[] z = new double[J]; double[] sol = M.mul(M.pinv(M.cols(G, qi)), h); for (int a = 0; a < qi.length; a++) z[qi[a]] = sol[a];
                boolean any = false; double amin = Double.POSITIVE_INFINITY;
                for (int c = 0; c < J; c++) if (on[c] && z[c] <= 1e-14) { any = true; amin = Math.min(amin, w[c] / Math.max(w[c] - z[c], 1e-300)); }
                if (!any) { w = z; break; }
                for (int c = 0; c < J; c++) w[c] += amin * (z[c] - w[c]);
                boolean anyOn = false; for (int c = 0; c < J; c++) { if (on[c] && w[c] <= 1e-12) on[c] = false; if (!on[c]) w[c] = 0; anyOn |= on[c]; }
                if (!anyOn) break;
            }
        }
        for (int c = 0; c < J; c++) w[c] = Math.max(w[c], 0); double s = M.sum(w); for (int c = 0; c < J; c++) { w[c] /= s; if (w[c] < 1e-7) w[c] = 0; } s = M.sum(w); for (int c = 0; c < J; c++) w[c] /= s;
        return w;
    }

    public String summary() {
        StringBuilder s = new StringBuilder();
        s.append(Report.title("Synthetic control: unit " + Effects.g(unit) + ", start " + Effects.g(start))).append('\n');
        s.append(Report.kv("Effect (mean gap after start)", String.format(Locale.ROOT, "%.4f", att))).append('\n');
        s.append(Report.kv("RMSPE before; after", String.format(Locale.ROOT, "%.4f; %.4f", rmspe[0], rmspe[1]))).append('\n');
        s.append(Report.kv("Ratio; placebo p-value", String.format(Locale.ROOT, "%.3f; %s", ratio, Double.isNaN(p) ? "-" : String.format(Locale.ROOT, "%.3f", p)))).append('\n');
        s.append("Donor weights:\n");
        for (int i = 0; i < w.length; i++) if (w[i] > 0) s.append(String.format(Locale.ROOT, "  unit %-10s %.4f%n", Effects.g(donors[i]), w[i]));
        return s.toString().stripTrailing();
    }
    public void show() { System.out.println(summary()); }
    @Override public String toString() { return summary(); }
}
