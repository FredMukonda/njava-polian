package njava.polian;

import java.util.*;

/**
 * Example data with known true effects (port of sp_data). "simpson" is the book Table 1.1; the others are simulated:
 * rct, obs, cluster, panel, did, ddd, event, iv, heckman, etreg, rd, fuzzy. Draws use java.util.Random, so the numbers
 * differ from Scilab's, but the designs and true effects are the same.
 */
public final class SimData {
    public final String name; public double truth = Double.NaN; public double[] truths; public final Map<String, Object> vars = new LinkedHashMap<>();
    private SimData(String name) { this.name = name; }

    public double[] v(String k) { Object o = vars.get(k); if (o == null) throw new IllegalArgumentException("PoliAn data " + name + ": no variable " + k + ". It has " + vars.keySet()); return o instanceof double[][] m ? M.col(m, 0) : (double[]) o; }
    public double[][] m(String k) { Object o = vars.get(k); if (o == null) throw new IllegalArgumentException("PoliAn data " + name + ": no variable " + k + ". It has " + vars.keySet()); return o instanceof double[] a ? M.column(a) : (double[][]) o; }
    public Set<String> names() { return vars.keySet(); }
    @Override public String toString() { return "PoliAn data \"" + name + "\": " + vars.keySet() + (Double.isNaN(truth) ? "" : ", true effect " + Effects.g(truth)); }

    public static SimData of(String name) { return of(name, 0, 2020); }
    public static SimData of(String name, int n, long seed) {
        SimData d = new SimData(name); Random g = new Random(seed); int m = n;
        switch (name) {
            case "simpson" -> {
                double[] id = M.seq(1, 16), age = new double[16], tr = new double[16]; for (int i = 0; i < 16; i++) age[i] = i < 8 ? 30 : 40;
                double[] t = {0, 0, 0, 0, 0, 0, 1, 1, 0, 0, 0, 1, 1, 1, 1, 1}; System.arraycopy(t, 0, tr, 0, 16);
                d.vars.put("id", id); d.vars.put("age", age); d.vars.put("treat", tr); d.vars.put("health", new double[] {75, 78, 80, 80, 82, 85, 87, 93, 56, 60, 64, 60, 62, 65, 68, 70});
            }
            case "rct" -> { if (m == 0) m = 500; double[][] X = nor(g, m, 2); double[] dd = new double[m], y = new double[m]; for (int i = 0; i < m; i++) { dd[i] = g.nextDouble() < 0.5 ? 1 : 0; y[i] = 1 + 2 * dd[i] + X[i][0] - 0.5 * X[i][1] + g.nextGaussian(); } d.vars.put("X", X); d.vars.put("d", dd); d.vars.put("y", y); d.truth = 2; }
            case "obs" -> {
                if (m == 0) m = 800; double[][] X = nor(g, m, 2); double[] dd = new double[m], y0 = new double[m], y1 = new double[m], y = new double[m]; double se = 0, sa = 0; int na = 0;
                for (int i = 0; i < m; i++) { double p = 1 / (1 + Math.exp(-(-0.4 + 0.8 * X[i][0] - 0.5 * X[i][1]))); dd[i] = g.nextDouble() < p ? 1 : 0; }
                for (int i = 0; i < m; i++) { y0[i] = 1 + 1.5 * X[i][0] - X[i][1] + g.nextGaussian(); y1[i] = y0[i] + 2 + 0.5 * X[i][0]; y[i] = dd[i] * y1[i] + (1 - dd[i]) * y0[i]; se += y1[i] - y0[i]; if (dd[i] == 1) { sa += y1[i] - y0[i]; na++; } }
                d.vars.put("X", X); d.vars.put("d", dd); d.vars.put("y0", y0); d.vars.put("y1", y1); d.vars.put("y", y); d.truth = se / m; d.vars.put("att", new double[] {sa / na});
            }
            case "cluster" -> {
                if (m == 0) m = 40; double[] u = new double[m], z = new double[m]; for (int i = 0; i < m; i++) u[i] = g.nextGaussian(); for (int i = 0; i < m; i++) z[i] = g.nextDouble() < 0.5 ? 1 : 0;
                int N = 25 * m; double[] gg = new double[N], x = new double[N], y = new double[N]; for (int i = 0; i < N; i++) { int c = i / 25; gg[i] = c + 1; x[i] = z[c]; y[i] = 1 + 0.5 * x[i] + u[c] + g.nextGaussian(); }
                d.vars.put("g", gg); d.vars.put("x", x); d.vars.put("y", y); d.truth = 0.5;
            }
            case "panel" -> {
                if (m == 0) m = 100; int T = 6, N = m * T; double[] a = new double[m]; for (int i = 0; i < m; i++) a[i] = g.nextGaussian();
                double[] id = new double[N], t = new double[N], x = new double[N], y = new double[N]; for (int i = 0; i < N; i++) { int u = i / T; id[i] = u + 1; t[i] = i % T + 1; x[i] = 0.8 * a[u] + g.nextGaussian(); }
                for (int i = 0; i < N; i++) y[i] = 1 + 1.5 * x[i] + 2 * a[i / T] + g.nextGaussian();
                d.vars.put("id", id); d.vars.put("t", t); d.vars.put("x", x); d.vars.put("y", y); d.truth = 1.5;
            }
            case "did" -> {
                if (m == 0) m = 200; int N = 2 * m; double[] a = new double[m]; for (int i = 0; i < m; i++) a[i] = g.nextGaussian();
                double[] id = new double[N], post = new double[N], tr = new double[N], y = new double[N];
                for (int i = 0; i < N; i++) { int u = i / 2; id[i] = u + 1; post[i] = i % 2; tr[i] = u + 1 <= m / 2.0 ? 1 : 0; y[i] = 5 + a[u] + tr[i] + 0.7 * post[i] + 1.2 * tr[i] * post[i] + g.nextGaussian(); }
                d.vars.put("id", id); d.vars.put("post", post); d.vars.put("treat", tr); d.vars.put("y", y); d.truth = 1.2;
            }
            case "ddd" -> {
                if (m == 0) m = 2000; double[] a = new double[m], b = new double[m], c = new double[m], y = new double[m];
                for (int j = 0; j < 3; j++) for (int i = 0; i < m; i++) { double v = g.nextDouble() < 0.5 ? 1 : 0; if (j == 0) a[i] = v; else if (j == 1) b[i] = v; else c[i] = v; }
                for (int i = 0; i < m; i++) y[i] = 2 + 0.5 * a[i] + 0.3 * b[i] + 0.4 * c[i] + 0.6 * a[i] * b[i] + 0.2 * a[i] * c[i] - 0.3 * b[i] * c[i] + 1.5 * a[i] * b[i] * c[i] + g.nextGaussian();
                d.vars.put("treat", a); d.vars.put("post", b); d.vars.put("elig", c); d.vars.put("y", y); d.truth = 1.5;
            }
            case "event" -> {
                if (m == 0) m = 120; int T = 8, N = m * T; double[] a = new double[m]; for (int i = 0; i < m; i++) a[i] = g.nextGaussian();
                double[] id = new double[N], t = new double[N], st = new double[N], y = new double[N];
                for (int i = 0; i < N; i++) { int u = i / T; id[i] = u + 1; t[i] = i % T + 1; st[i] = u < m / 2 ? 5 : Double.POSITIVE_INFINITY; double k = t[i] - st[i]; double e = k >= 0 ? 1 + 0.5 * k : 0; y[i] = a[u] + 0.3 * t[i] + e + 0.8 * g.nextGaussian(); }
                d.vars.put("id", id); d.vars.put("t", t); d.vars.put("start", st); d.vars.put("y", y); d.truths = new double[] {1, 1.5, 2, 2.5}; d.truth = 1;
            }
            case "iv" -> {
                if (m == 0) m = 1000; double[] u = new double[m]; for (int i = 0; i < m; i++) u[i] = g.nextGaussian(); double[][] z = nor(g, m, 2); double[] x = new double[m], dd = new double[m], y = new double[m];
                for (int i = 0; i < m; i++) x[i] = g.nextGaussian(); for (int i = 0; i < m; i++) dd[i] = 0.6 * z[i][0] + 0.4 * z[i][1] + 0.3 * x[i] + u[i] + g.nextGaussian(); for (int i = 0; i < m; i++) y[i] = 1 + 0.8 * dd[i] + 0.5 * x[i] - 1.2 * u[i] + g.nextGaussian();
                d.vars.put("z", z); d.vars.put("x", x); d.vars.put("d", dd); d.vars.put("y", y); d.truth = 0.8;
            }
            case "heckman" -> {
                if (m == 0) m = 2000; double[] x = new double[m]; for (int i = 0; i < m; i++) x[i] = g.nextGaussian(); double[][] z = new double[m][2]; for (int i = 0; i < m; i++) { z[i][0] = x[i]; z[i][1] = g.nextGaussian(); }
                double[] v = new double[m], u = new double[m], s = new double[m], y = new double[m]; for (int i = 0; i < m; i++) v[i] = g.nextGaussian(); for (int i = 0; i < m; i++) u[i] = 0.6 * v[i] + 0.8 * g.nextGaussian();
                for (int i = 0; i < m; i++) { s[i] = 0.3 + 0.5 * z[i][0] + z[i][1] + v[i] > 0 ? 1 : 0; y[i] = s[i] == 1 ? 1 + 2 * x[i] + 1.5 * u[i] : Double.NaN; }
                d.vars.put("x", x); d.vars.put("z", z); d.vars.put("s", s); d.vars.put("y", y); d.truth = 2;
            }
            case "etreg" -> {
                if (m == 0) m = 2000; double[] x = new double[m]; for (int i = 0; i < m; i++) x[i] = g.nextGaussian(); double[][] z = new double[m][2]; for (int i = 0; i < m; i++) { z[i][0] = x[i]; z[i][1] = g.nextGaussian(); }
                double[] v = new double[m], u = new double[m], dd = new double[m], y = new double[m]; for (int i = 0; i < m; i++) v[i] = g.nextGaussian(); for (int i = 0; i < m; i++) u[i] = 0.5 * v[i] + Math.sqrt(0.75) * g.nextGaussian();
                for (int i = 0; i < m; i++) { dd[i] = -0.2 + 0.4 * z[i][0] + 0.9 * z[i][1] + v[i] > 0 ? 1 : 0; y[i] = 1 + 1.5 * dd[i] + 0.7 * x[i] + u[i]; }
                d.vars.put("x", x); d.vars.put("z", z); d.vars.put("d", dd); d.vars.put("y", y); d.truth = 1.5;
            }
            case "rd" -> {
                if (m == 0) m = 1500; double[] x = new double[m], y = new double[m]; for (int i = 0; i < m; i++) x[i] = 2 * beta22(g) - 1;
                for (int i = 0; i < m; i++) y[i] = 0.5 + 0.8 * x[i] + 0.6 * x[i] * x[i] + (x[i] >= 0 ? 1 : 0) + 0.4 * g.nextGaussian();
                d.vars.put("x", x); d.vars.put("y", y); d.truth = 1;
            }
            case "fuzzy" -> {
                if (m == 0) m = 3000; double[] x = new double[m], u = new double[m], dd = new double[m], y = new double[m]; for (int i = 0; i < m; i++) x[i] = 2 * beta22(g) - 1; for (int i = 0; i < m; i++) u[i] = g.nextGaussian();
                for (int i = 0; i < m; i++) dd[i] = g.nextDouble() < 0.2 + 0.6 * (x[i] >= 0 ? 1 : 0) ? 1 : 0; for (int i = 0; i < m; i++) y[i] = 0.5 + 0.8 * x[i] + 1.5 * dd[i] + 0.4 * u[i];
                d.vars.put("x", x); d.vars.put("d", dd); d.vars.put("y", y); d.truth = 1.5;
            }
            default -> throw new IllegalArgumentException("PoliAn data: unknown data set " + name + ". Use simpson, rct, obs, cluster, panel, did, ddd, event, iv, heckman, etreg, rd or fuzzy.");
        }
        return d;
    }
    static double[][] nor(Random g, int m, int k) { double[][] X = new double[m][k]; for (int j = 0; j < k; j++) for (int i = 0; i < m; i++) X[i][j] = g.nextGaussian(); return X; }
    /** Beta(2,2): the middle of three uniforms. */
    static double beta22(Random g) { double a = g.nextDouble(), b = g.nextDouble(), c = g.nextDouble(); return Math.max(Math.min(a, b), Math.min(Math.max(a, b), c)); }
}
