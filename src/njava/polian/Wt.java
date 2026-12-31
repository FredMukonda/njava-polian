package njava.polian;

/**
 * Sampling weights (the "weights" option): each row counts as many times as the people it stands for. Weights are scaled
 * to have mean 1, so their units do not matter. All helpers take null for "no weights" and then give the usual formula.
 */
public final class Wt {
    private Wt() {}

    /** The option weights, checked and scaled to have mean 1; null if there are none. */
    static double[] of(Opts o, int n) {
        if (o == null || !o.has("weights")) return null;
        double[] w = o.vec("weights"); check(w, n); return M.scale(w, n / M.sum(w));
    }
    static void check(double[] w, int n) {
        if (w.length != n) throw new IllegalArgumentException("PoliAn: weights must have one number for each row (" + n + "), but there are " + w.length + ".");
        double s = 0; for (double v : w) { if (Double.isNaN(v) || Double.isInfinite(v)) throw new IllegalArgumentException("PoliAn: weights has missing or infinite values."); if (v < 0) throw new IllegalArgumentException("PoliAn: weights must not be negative."); s += v; }
        if (!(s > 0)) throw new IllegalArgumentException("PoliAn: the weights are all zero.");
    }
    static double[] orOnes(double[] w, int n) { return w == null ? M.ones(n) : w; }
    static double[] sqrt(double[] w) { double[] s = new double[w.length]; for (int i = 0; i < s.length; i++) s[i] = Math.sqrt(w[i]); return s; }
    /** Weighted mean. */
    public static double mean(double[] x, double[] w) { return w == null ? M.mean(x) : M.dot(x, w) / M.sum(w); }
    /** Weighted variance; with equal weights, the usual one with n - 1. */
    public static double variance(double[] x, double[] w) {
        if (w == null) return M.variance(x); int n = x.length; double m = mean(x, w), s = 0; for (int i = 0; i < n; i++) s += w[i] * (x[i] - m) * (x[i] - m); return s / M.sum(w) * n / (n - 1);
    }
    public static double stdev(double[] x, double[] w) { return Math.sqrt(variance(x, w)); }
    /** Robust standard error of a weighted mean; with equal weights, sd / sqrt(n). */
    public static double se(double[] x, double[] w) {
        int n = x.length; if (w == null) return M.stdev(x) / Math.sqrt(n); double m = mean(x, w), s = 0; for (int i = 0; i < n; i++) { double u = w[i] * (x[i] - m); s += u * u; } return Math.sqrt(s * n / (n - 1)) / M.sum(w);
    }
    static double[] at(double[] w, int[] k) { return w == null ? null : M.rowsOf(w, k); }
    /** Adds weights to options for a regression: robust standard errors, or clustered ones if the options have a cluster. */
    static Opts add(Opts q, double[] w) { if (w != null) { q.set("weights", w); if (!q.has("cluster") && !q.has("vce")) q.set("vce", "hc1"); } return q; }
}
