package njava.polian;

import java.util.Arrays;
import org.hipparchus.linear.*;

/** Small dense matrix helpers used by PoliAn (row-major double[][]). */
public final class M {
    private M() {}

    public static double[][] zeros(int r, int c) { return new double[r][c]; }
    public static double[][] eye(int n) { double[][] a = new double[n][n]; for (int i = 0; i < n; i++) a[i][i] = 1; return a; }
    public static double[][] copy(double[][] a) { double[][] b = new double[a.length][]; for (int i = 0; i < a.length; i++) b[i] = a[i].clone(); return b; }
    public static int rows(double[][] a) { return a.length; }
    public static int cols(double[][] a) { return a == null || a.length == 0 ? 0 : a[0].length; }
    public static double[] ones(int n) { double[] o = new double[n]; Arrays.fill(o, 1); return o; }
    public static double[] fill(int n, double v) { double[] o = new double[n]; Arrays.fill(o, v); return o; }

    public static double[][] t(double[][] a) {
        int r = a.length, c = cols(a); double[][] o = new double[c][r];
        for (int i = 0; i < r; i++) for (int j = 0; j < c; j++) o[j][i] = a[i][j];
        return o;
    }
    public static double[][] mul(double[][] a, double[][] b) {
        int n = a.length, k = cols(a), m = cols(b); double[][] o = new double[n][m];
        for (int i = 0; i < n; i++) { double[] ai = a[i], oi = o[i]; for (int l = 0; l < k; l++) { double v = ai[l]; if (v == 0) continue; double[] bl = b[l]; for (int j = 0; j < m; j++) oi[j] += v * bl[j]; } }
        return o;
    }
    /** a' * b */
    public static double[][] tmul(double[][] a, double[][] b) {
        int n = a.length, k = cols(a), m = cols(b); double[][] o = new double[k][m];
        for (int i = 0; i < n; i++) { double[] ai = a[i], bi = b[i]; for (int l = 0; l < k; l++) { double v = ai[l]; if (v == 0) continue; double[] ol = o[l]; for (int j = 0; j < m; j++) ol[j] += v * bi[j]; } }
        return o;
    }
    public static double[] mul(double[][] a, double[] x) { double[] o = new double[a.length]; for (int i = 0; i < a.length; i++) { double s = 0; for (int j = 0; j < x.length; j++) s += a[i][j] * x[j]; o[i] = s; } return o; }
    /** a' * x */
    public static double[] tmul(double[][] a, double[] x) { int k = cols(a); double[] o = new double[k]; for (int i = 0; i < a.length; i++) for (int j = 0; j < k; j++) o[j] += a[i][j] * x[i]; return o; }
    public static double dot(double[] a, double[] b) { double s = 0; for (int i = 0; i < a.length; i++) s += a[i] * b[i]; return s; }
    public static double[][] add(double[][] a, double[][] b) { double[][] o = copy(a); for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) o[i][j] += b[i][j]; return o; }
    public static double[][] sub(double[][] a, double[][] b) { double[][] o = copy(a); for (int i = 0; i < a.length; i++) for (int j = 0; j < a[i].length; j++) o[i][j] -= b[i][j]; return o; }
    public static double[][] scale(double[][] a, double s) { double[][] o = copy(a); for (double[] r : o) for (int j = 0; j < r.length; j++) r[j] *= s; return o; }
    public static double[] add(double[] a, double[] b) { double[] o = a.clone(); for (int i = 0; i < o.length; i++) o[i] += b[i]; return o; }
    public static double[] sub(double[] a, double[] b) { double[] o = a.clone(); for (int i = 0; i < o.length; i++) o[i] -= b[i]; return o; }
    public static double[] scale(double[] a, double s) { double[] o = a.clone(); for (int i = 0; i < o.length; i++) o[i] *= s; return o; }
    public static double[][] sym(double[][] V) { int k = V.length; double[][] o = new double[k][k]; for (int i = 0; i < k; i++) for (int j = 0; j < k; j++) o[i][j] = (V[i][j] + V[j][i]) / 2; return o; }

    static RealMatrix rm(double[][] a) { return new Array2DRowRealMatrix(a, true); }
    public static double[][] inv(double[][] a) {
        if (a.length == 0) return new double[0][0];
        return new LUDecomposition(rm(a), 1e-300).getSolver().getInverse().getData();
    }
    /** Moore-Penrose pseudo-inverse. */
    public static double[][] pinv(double[][] a) {
        if (a.length == 0) return new double[0][0];
        SingularValueDecomposition s = new SingularValueDecomposition(rm(a));
        double[] sv = s.getSingularValues(); double tol = Math.max(a.length, cols(a)) * (sv.length > 0 ? sv[0] : 0) * Math.ulp(1.0);
        RealMatrix U = s.getU(), Vt = s.getVT(); int r = sv.length; double[][] o = new double[cols(a)][a.length];
        for (int l = 0; l < r; l++) { if (sv[l] <= tol) continue; double w = 1 / sv[l];
            for (int i = 0; i < o.length; i++) for (int j = 0; j < a.length; j++) o[i][j] += Vt.getEntry(l, i) * w * U.getEntry(j, l); }
        return o;
    }
    /** Least squares (or exact) solution of X b = y. */
    public static double[] solve(double[][] X, double[] y) {
        if (X.length == cols(X)) return new LUDecomposition(rm(X), 1e-300).getSolver().solve(new ArrayRealVector(y, false)).toArray();
        return new QRDecomposition(rm(X), 1e-300).getSolver().solve(new ArrayRealVector(y, false)).toArray();
    }
    public static double[][] solve(double[][] X, double[][] Y) {
        if (X.length == cols(X)) return new LUDecomposition(rm(X), 1e-300).getSolver().solve(rm(Y)).getData();
        return new QRDecomposition(rm(X), 1e-300).getSolver().solve(rm(Y)).getData();
    }
    /** Upper triangular R with R'R = A. */
    public static double[][] cholU(double[][] a) {
        CholeskyDecomposition c = new CholeskyDecomposition(rm(a), 1e-12, 1e-14);
        return c.getLT().getData();
    }
    public static double[] diag(double[][] a) { double[] d = new double[a.length]; for (int i = 0; i < a.length; i++) d[i] = a[i][i]; return d; }

    public static double[] col(double[][] a, int j) { double[] o = new double[a.length]; for (int i = 0; i < a.length; i++) o[i] = a[i][j]; return o; }
    public static double[][] column(double[] x) { double[][] o = new double[x.length][1]; for (int i = 0; i < x.length; i++) o[i][0] = x[i]; return o; }
    public static double[][] hcat(double[][]... blocks) {
        int n = -1; for (double[][] b : blocks) if (b != null && cols(b) > 0) { n = b.length; break; }
        if (n < 0) { for (double[][] b : blocks) if (b != null) { n = b.length; break; } if (n < 0) n = 0; }
        int c = 0; for (double[][] b : blocks) c += b == null ? 0 : cols(b);
        double[][] o = new double[n][c]; int at = 0;
        for (double[][] b : blocks) { if (b == null) continue; int m = cols(b); if (m == 0) continue; if (b.length != n) throw new IllegalArgumentException("PoliAn: blocks have different numbers of rows (" + b.length + " and " + n + ")."); for (int i = 0; i < n; i++) System.arraycopy(b[i], 0, o[i], at, m); at += m; }
        return o;
    }
    public static double[][] hcat(double[][] a, double[] x) { return hcat(a, column(x)); }
    public static double[][] cols(double[][] a, int... idx) { double[][] o = new double[a.length][idx.length]; for (int i = 0; i < a.length; i++) for (int j = 0; j < idx.length; j++) o[i][j] = a[i][idx[j]]; return o; }
    public static double[][] rowsOf(double[][] a, int[] idx) { double[][] o = new double[idx.length][]; for (int i = 0; i < idx.length; i++) o[i] = a[idx[i]].clone(); return o; }
    public static double[] rowsOf(double[] a, int[] idx) { double[] o = new double[idx.length]; for (int i = 0; i < idx.length; i++) o[i] = a[idx[i]]; return o; }
    public static double[][] sub(double[][] a, int[] r, int[] c) { double[][] o = new double[r.length][c.length]; for (int i = 0; i < r.length; i++) for (int j = 0; j < c.length; j++) o[i][j] = a[r[i]][c[j]]; return o; }
    public static double[][] of(double[] x) { return column(x); }

    public static int[] find(boolean[] b) { int n = 0; for (boolean v : b) if (v) n++; int[] o = new int[n]; n = 0; for (int i = 0; i < b.length; i++) if (b[i]) o[n++] = i; return o; }
    public static int[] range(int a, int b) { int[] r = new int[Math.max(0, b - a)]; for (int i = 0; i < r.length; i++) r[i] = a + i; return r; }

    public static double sum(double[] x) { double s = 0; for (double v : x) s += v; return s; }
    public static double mean(double[] x) { return sum(x) / x.length; }
    public static double variance(double[] x) { double m = mean(x), s = 0; for (double v : x) s += (v - m) * (v - m); return s / (x.length - 1); }
    public static double stdev(double[] x) { return Math.sqrt(variance(x)); }
    public static double max(double[] x) { double m = Double.NEGATIVE_INFINITY; for (double v : x) if (v > m) m = v; return m; }
    public static double min(double[] x) { double m = Double.POSITIVE_INFINITY; for (double v : x) if (v < m) m = v; return m; }
    public static double maxAbs(double[] x) { double m = 0; for (double v : x) m = Math.max(m, Math.abs(v)); return m; }
    public static double norm(double[] x) { return Math.sqrt(dot(x, x)); }
    public static double[] colMeans(double[][] a) { int k = cols(a); double[] m = new double[k]; for (double[] r : a) for (int j = 0; j < k; j++) m[j] += r[j]; for (int j = 0; j < k; j++) m[j] /= a.length; return m; }
    public static double[] unique(double[] x) { return Arrays.stream(x).map(v -> v + 0.0).distinct().sorted().toArray(); }   // -0 counts as 0
    public static double[] sq(double[] x) { double[] o = new double[x.length]; for (int i = 0; i < x.length; i++) o[i] = x[i] * x[i]; return o; }
    public static double[] times(double[] a, double[] b) { double[] o = new double[a.length]; for (int i = 0; i < a.length; i++) o[i] = a[i] * b[i]; return o; }
    public static double[] linspace(double a, double b, int n) { double[] o = new double[n]; for (int i = 0; i < n; i++) o[i] = n == 1 ? a : a + (b - a) * i / (n - 1); return o; }
    public static double[] seq(double a, double b) { int n = (int) Math.floor(b - a + 1e-9) + 1; double[] o = new double[Math.max(n, 0)]; for (int i = 0; i < o.length; i++) o[i] = a + i; return o; }

    /** Indices of linearly independent columns, in order (Gram-Schmidt, tolerance 1e-9). */
    public static int[] keep(double[][] X) {
        int n = X.length, k = cols(X); java.util.List<double[]> Q = new java.util.ArrayList<>(); int[] out = new int[k]; int c = 0;
        for (int j = 0; j < k; j++) {
            double[] v = col(X, j); double n0 = norm(v);
            for (int rep = 0; rep < 2; rep++) for (double[] q : Q) { double d = dot(q, v); for (int i = 0; i < n; i++) v[i] -= d * q[i]; }
            double nv = norm(v);
            if (n0 > 0 && nv > 1e-9 * n0) { out[c++] = j; for (int i = 0; i < n; i++) v[i] /= nv; Q.add(v); }
        }
        return Arrays.copyOf(out, c);
    }
    /** Map identifiers to 0..G-1 by sorted unique value. */
    public static int[] gid(double[] id) { double[] u = unique(id); int[] g = new int[id.length]; for (int i = 0; i < id.length; i++) g[i] = Arrays.binarySearch(u, id[i] + 0.0); return g; }
    public static double[][] gsum(double[][] X, int[] g, int G) { int k = cols(X); double[][] S = new double[G][k]; for (int i = 0; i < X.length; i++) for (int j = 0; j < k; j++) S[g[i]][j] += X[i][j]; return S; }
    public static double[][] mulRows(double[][] X, double[] w) { double[][] o = new double[X.length][]; for (int i = 0; i < X.length; i++) { o[i] = X[i].clone(); for (int j = 0; j < o[i].length; j++) o[i][j] *= w[i]; } return o; }
    public static double quantile(double[] x, double p) { double[] s = x.clone(); Arrays.sort(s); int n = s.length; double h = (n - 1) * p; int f = (int) Math.floor(h); return s[f] + (h - f) * (s[Math.min(f + 1, n - 1)] - s[f]); }
    public static double median(double[] x) { double[] s = x.clone(); Arrays.sort(s); int n = s.length; return n % 2 == 1 ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2; }
    public static double[] cumsum(double[] x) { double[] o = new double[x.length]; double s = 0; for (int i = 0; i < x.length; i++) { s += x[i]; o[i] = s; } return o; }
    public static double[] concat(double[]... xs) { int n = 0; for (double[] x : xs) n += x.length; double[] o = new double[n]; int at = 0; for (double[] x : xs) { System.arraycopy(x, 0, o, at, x.length); at += x.length; } return o; }
    public static double[][] vcat(double[][] a, double[][] b) { double[][] o = new double[a.length + b.length][]; for (int i = 0; i < a.length; i++) o[i] = a[i].clone(); for (int i = 0; i < b.length; i++) o[a.length + i] = b[i].clone(); return o; }
    public static double[] b01(boolean[] b) { double[] o = new double[b.length]; for (int i = 0; i < b.length; i++) o[i] = b[i] ? 1 : 0; return o; }
}
