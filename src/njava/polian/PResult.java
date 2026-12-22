package njava.polian;

import java.util.*;

/**
 * The common result of a PoliAn estimator (port of Scipoly's result struct): names, b, V, se, t, df, p, ci, n, level,
 * info and notes, plus the fields a model adds (r2, F, yhat, e, ...). Extra fields are kept in {@link #extra}.
 */
public class PResult {
    public String cmd, title;
    public String[] names;
    public double[] b, se, t, p;
    public double[][] V, ci;
    public double df, n, level;
    public final List<String[]> info = new ArrayList<>();
    public final List<String> notes = new ArrayList<>();
    // regression
    public double r2 = Double.NaN, r2a = Double.NaN, rmse = Double.NaN, F = Double.NaN, Fp = Double.NaN;
    public double[] yhat, e, y;
    public double[][] X;
    public int k;
    // likelihood models
    public double ll = Double.NaN, ll0 = Double.NaN, r2p = Double.NaN;
    public double[] phat, xb, ame;
    /** Model-specific fields by name, e.g. "means", "first", "overid", "h". */
    public final Map<String, Object> extra = new LinkedHashMap<>();

    public static PResult of(String cmd, String title, double[] b, double[][] V, double df, String[] names, double n, double level) {
        PResult r = new PResult();
        r.cmd = cmd; r.title = title; r.names = names; r.b = b.clone(); r.V = M.sym(V);
        int k = b.length; r.se = new double[k]; r.t = new double[k]; r.p = new double[k]; r.ci = new double[k][2];
        double z = Dist.tcrit(level, df);
        for (int i = 0; i < k; i++) {
            r.se[i] = Math.sqrt(Math.max(r.V[i][i], 0));
            r.t[i] = r.se[i] > 0 ? r.b[i] / r.se[i] : Double.NaN;
            r.p[i] = Dist.pval(r.t[i], df);
            r.ci[i][0] = r.b[i] - z * r.se[i]; r.ci[i][1] = r.b[i] + z * r.se[i];
        }
        r.df = df; r.n = n; r.level = level;
        return r;
    }

    public void info(String label, String value) { info.add(new String[] {label, value}); }
    public Object get(String name) { return extra.get(name); }
    public double num(String name) { Object o = extra.get(name); return o == null ? Double.NaN : ((Number) o).doubleValue(); }
    public double[] vec(String name) { return (double[]) extra.get(name); }
    public double[][] mat(String name) { return (double[][]) extra.get(name); }
    public void put(String name, Object v) { extra.put(name, v); }

    /** Index of a coefficient by name, -1 if absent. */
    public int index(String name) { for (int i = 0; i < names.length; i++) if (names[i].equals(name)) return i; return -1; }
    public double coef(String name) { int i = index(name); return i < 0 ? Double.NaN : b[i]; }
    public double[] lower() { return M.col(ci, 0); }
    public double[] upper() { return M.col(ci, 1); }

    /** Table of estimates, like sp_print. */
    public String summary() { return Report.result(this); }
    public void show() { System.out.println(summary()); }
    @Override public String toString() { return summary(); }
}
