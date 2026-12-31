package njava.polian;

import java.util.*;

/**
 * PoliAn: policy analysis and causal inference in NJava (a port of Scipoly). Each model takes vectors, as in Scipoly,
 * and gives a Study: the journal table with the tests of the assumptions (show), the graphs (plot), Word (publish),
 * LaTeX (latex) and the skeleton of a full paper (paper). Options come in pairs after the data: "time", Year, "unit", City.
 * <pre>
 *   PData D = read("did_data.csv");
 *   Study res = did(Y, Treated, Post, "time", Year, "unit", City, "names", "Employment Treated Post");
 *   res.show();  res.plot("Minimum wage and employment");  res.publish("did_results");  res.latex("did_results");
 * </pre>
 */
public final class PoliAn {
    private PoliAn() {}
    public static final String VERSION = "1.2.0";
    static final Set<String> FLAGS = Set.of("robust", "twostep", "timeeffects", "att", "clustered", "placebo");

    /** Options from pairs: "time", Year, "robust" (alone), "names", "y d t". */
    public static Opts opts(Object... a) {
        Opts o = Opts.none(); int i = 0;
        while (i < a.length) {
            if (!(a[i] instanceof String k)) throw new IllegalArgumentException("PoliAn: expected the name of an option, such as \"time\", but got " + a[i] + ".");
            String key = k.toLowerCase(Locale.ROOT);
            if (FLAGS.contains(key) && (i + 1 >= a.length || !(a[i + 1] instanceof Boolean))) { o.set(key, true); i++; continue; }
            if (i + 1 >= a.length) throw new IllegalArgumentException("PoliAn: the option \"" + k + "\" needs a value after it.");
            if (key.equals("weight") || key.equals("pweight") || key.equals("pweights")) key = "weights"; Object v = a[i + 1]; if (v instanceof boolean[] b) v = M.b01(b); if (v instanceof int[] n) v = Arrays.stream(n).asDoubleStream().toArray(); o.set(key, v); i += 2;
        }
        return o;
    }

    // ------------------------------------------------------------------ data
    /** Reads a CSV file, or one of the PoliAn data sets (see files()). */
    public static PData read(String file) { return PData.read(file); }
    /** The data files that come with PoliAn. */
    public static List<String> files() { return PData.files(); }
    /** 1 where the condition holds, else 0. */
    public static double[] gt(double[] x, double v) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] > v ? 1 : 0; return z; }
    public static double[] ge(double[] x, double v) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] >= v ? 1 : 0; return z; }
    public static double[] lt(double[] x, double v) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] < v ? 1 : 0; return z; }
    public static double[] le(double[] x, double v) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] <= v ? 1 : 0; return z; }
    public static double[] eq(double[] x, double v) { double[] z = new double[x.length]; for (int i = 0; i < x.length; i++) z[i] = x[i] == v ? 1 : 0; return z; }
    /** The positions where x is not zero (Scilab's find). */
    public static int[] find(double[] x) { int c = 0; for (double v : x) if (v != 0) c++; int[] k = new int[c]; c = 0; for (int i = 0; i < x.length; i++) if (x[i] != 0) k[c++] = i; return k; }
    /** The elements at the positions k. */
    public static double[] pick(double[] x, int[] k) { return M.rowsOf(x, k); }
    public static double[][] pick(double[][] X, int[] k) { return M.rowsOf(X, k); }
    /** Columns side by side. */
    public static double[][] bind(double[]... x) { double[][] X = new double[x[0].length][x.length]; for (int j = 0; j < x.length; j++) for (int i = 0; i < x[0].length; i++) X[i][j] = x[j][i]; return X; }
    /** 1, 2, ..., n. */
    public static double[] count(int n) { return M.seq(1, n); }
    /** Product of two 0/1 variables (an interaction). */
    public static double[] times(double[] a, double[] b) { return M.times(a, b); }


    // ------------------------------------------------------------------ missing values
    static final String[] ROWOPTS = {"time", "unit", "cluster", "weights", "controls", "fuzzy", "predictors"};
    /**
     * Checks the options that describe how the sample was drawn or how the errors are related: "weights", "cluster", "newey" (and "strata", which
     * no model has). A model that cannot use one says so, instead of leaving it out in silence.
     */
    static Opts design(Opts o, int n, String cmd, String... ok) {
        for (String k : new String[] {"weights", "cluster", "newey", "strata"}) {
            if (!o.has(k) || Arrays.asList(ok).contains(k)) continue; String why = switch (k) {
                case "weights" -> switch (cmd) {
                    case "re", "fd" -> "Use fe, which takes weights."; case "scm" -> "Synthetic control compares whole units, such as provinces: use the weights to work out the mean of each unit and period first.";
                    case "its" -> "The model has one row for each period: use the weights to work out the mean of each period first."; case "rdd" -> "Without them, the result describes the people in the sample and not the population.";
                    default -> ""; };
                case "cluster" -> switch (cmd) { case "nnmatch" -> "Use ate(Y, D, X, \"cluster\", id), or psm with \"method\", \"kernel\"."; case "stratify" -> "Use ate(Y, D, X, \"cluster\", id)."; case "its" -> "Use \"newey\", 4 for errors that are related over time."; default -> ""; };
                case "newey" -> "It is for reg, did, ddd and its.";
                default -> "No PoliAn model uses strata. Leave the option out and keep \"weights\" and \"cluster\": the standard errors are then usually a little too large, not too small."; };
            throw new IllegalArgumentException("PoliAn " + cmd + ": this model cannot use the option \"" + k + "\"." + (why.isEmpty() ? "" : " " + why));
        }
        if (o.has("weights")) { double[] w = o.vec("weights"); if (w.length != n) Wt.check(w, n); double t = 0; for (double v : w) { if (v < 0) throw new IllegalArgumentException("PoliAn " + cmd + ": weights must not be negative."); if (v > 0) t += v; } if (t == 0) throw new IllegalArgumentException("PoliAn " + cmd + ": the weights are all zero or missing."); }
        if (o.has("cluster") && o.mat("cluster").length != n) throw new IllegalArgumentException("PoliAn " + cmd + ": cluster must have one number for each row (" + n + "), but there are " + o.mat("cluster").length + ".");
        return o;
    }
    /** Rows with no missing value in any of the parts (double[] or double[][]) and in the row options. */
    static int[] complete(int n, Opts o, Object... parts) {
        boolean[] ok = new boolean[n]; Arrays.fill(ok, true);
        List<Object> all = new ArrayList<>(Arrays.asList(parts)); for (String k : ROWOPTS) if (o.has(k)) all.add(o.get(k));
        for (Object p : all) {
            if (p instanceof double[] v && v.length == n) { for (int i = 0; i < n; i++) if (Double.isNaN(v[i])) ok[i] = false; }
            else if (p instanceof double[][] X && X.length == n) { for (int i = 0; i < n; i++) for (double v : X[i]) if (Double.isNaN(v)) ok[i] = false; }
        }
        if (o.has("weights")) { double[] w = o.vec("weights"); if (w.length == n) for (int i = 0; i < n; i++) if (w[i] == 0) ok[i] = false; }   // stands for nobody
        return M.find(ok);
    }
    static Opts keep(Opts o, int n, int[] k) {
        Opts q = o.copy(); for (String key : ROWOPTS) if (o.has(key)) { Object v = o.get(key); if (v instanceof double[] a && a.length == n) q.set(key, M.rowsOf(a, k)); else if (v instanceof double[][] X && X.length == n) q.set(key, M.rowsOf(X, k)); }
        q.set("dropped", n - k.length); return q;
    }
    static double[] sub(double[] x, int[] k) { return x == null ? null : M.rowsOf(x, k); }
    static double[][] sub(double[][] x, int[] k) { return x == null ? null : M.rowsOf(x, k); }
    static Study noted(Study s, Opts o) { int d = (int) o.dbl("dropped", 0); String z = o.has("weights") ? " or a zero weight" : "";
        if (d > 0) s.journal.note(d + (d == 1 ? " row with a missing value" + z + " was" : " rows with missing values" + z + " were") + " dropped.");
        if (o.has("weights")) s.journal.note("Estimates, means and tests use the sampling weights; tests that need a simple random sample are left out."); return s; }

    // ------------------------------------------------------------------ the models
    /** Linear regression: reg(Y, X) with "robust", "cluster", id, "names", "y x1 x2". */
    public static Study reg(double[] y, double[][] X, Object... a) { int n = y.length; Opts o = design(opts(a), n, "reg", "weights", "cluster", "newey"); int[] k = complete(n, o, y, X); if (k.length < n) { y = sub(y, k); X = sub(X, k); o = keep(o, n, k); } return noted(Studies2.reg(y, X, o), o); }
    public static Study reg(double[] y, double[] x, Object... o) { return reg(y, M.column(x), o); }
    /** Difference-in-differences: did(Y, Treated, Post, "time", Year, "unit", City); "controls", X; "cluster", id; "robust". */
    public static Study did(double[] y, double[] d, double[] t, Object... a) { int n = y.length; Opts o = design(opts(a), n, "did", "weights", "cluster", "newey"); int[] k = complete(n, o, y, d, t); if (k.length < n) { y = sub(y, k); d = sub(d, k); t = sub(t, k); o = keep(o, n, k); } return noted(Studies.did(y, d, t, o), o); }
    /** Propensity score matching: psm(Y, Treated, X); "method", "kernel"/"radius"; "neighbours", 5; "caliper", 0.2; "estimand", "ate". */
    public static Study psm(double[] y, double[] d, double[][] X, Object... a) { int n = y.length; Opts o = design(opts(a), n, "psm", "weights", "cluster");
        if (o.has("cluster") && o.str("method", "nn").equals("nn")) throw new IllegalArgumentException("PoliAn psm: nearest-neighbour matching cannot use the option \"cluster\". Add \"method\", \"kernel\" (or \"radius\"), which draws whole clusters for its standard errors, or use ate(Y, D, X, \"cluster\", id).");
         int[] k = complete(n, o, y, d, X); if (k.length < n) { y = sub(y, k); d = sub(d, k); X = sub(X, k); o = keep(o, n, k); } return noted(Studies.psm(y, d, X, o), o); }
    /** Instrumental variables, 2SLS: iv(Y, X, Z, W) with X endogenous, Z the instruments and W the controls (W may be null). */
    public static Study iv(double[] y, double[] x, double[] z, double[] w, Object... o) { return iv(y, M.column(x), M.column(z), w == null ? null : M.column(w), o); }
    public static Study iv(double[] y, double[] x, double[] z, double[][] W, Object... o) { return iv(y, M.column(x), M.column(z), W, o); }
    public static Study iv(double[] y, double[][] X, double[][] Z, double[][] W, Object... a) { int n = y.length; Opts o = design(opts(a), n, "iv", "weights", "cluster"); int[] k = complete(n, o, y, X, Z, W); if (k.length < n) { y = sub(y, k); X = sub(X, k); Z = sub(Z, k); W = sub(W, k); o = keep(o, n, k); } return noted(Studies2.iv(y, X, Z, W, o), o); }
    /** Regression discontinuity: rdd(Y, X, C); "fuzzy", D; "h", 5; "covariates", Xc. */
    public static Study rdd(double[] y, double[] x, double c, Object... a) { int n = y.length; Opts o = design(opts(a), n, "rdd"); int[] k = complete(n, o, y, x); if (k.length < n) { y = sub(y, k); x = sub(x, k); o = keep(o, n, k); if (o.has("covariates")) o.set("covariates", sub(o.mat("covariates"), k)); } return noted(Studies2.rdd(y, x, c, o), o); }
    /** Synthetic control: scm(Y, unit, year, treatedUnit, start); "predictors", X. */
    public static Study scm(double[] y, double[] unit, double[] time, double treatedUnit, double start, Object... o) { return Studies2.scm(y, unit, time, treatedUnit, start, design(opts(o), y.length, "scm")); }
    /** Interrupted time series: its(Y, Time, Start); "newey", 4 or "robust". */
    public static Study its(double[] y, double[] time, double start, Object... a) { int n = y.length; Opts o = design(opts(a), n, "its", "newey"); int[] k = complete(n, o, y, time); if (k.length < n) { y = sub(y, k); time = sub(time, k); o = keep(o, n, k); } return noted(Studies2.its(y, time, start, o), o); }
    /** Logit and probit: logit(Y, X). */
    public static Study logit(double[] y, double[][] X, Object... o) { return bin(y, X, opts(o), "logit"); }
    public static Study logit(double[] y, double[] x, Object... o) { return bin(y, M.column(x), opts(o), "logit"); }
    public static Study probit(double[] y, double[][] X, Object... o) { return bin(y, X, opts(o), "probit"); }
    static Study bin(double[] y, double[][] X, Opts o, String kind) { int n = y.length; design(o, n, kind, "weights", "cluster"); int[] k = complete(n, o, y, X); if (k.length < n) { y = sub(y, k); X = sub(X, k); o = keep(o, n, k); } return noted(Studies2.binary(y, X, o, kind), o); }
    static Study pan(double[] y, double[][] X, double[] id, double[] t, Opts o, String m) { int n = y.length; design(o, n, m, m.equals("fe") ? new String[] {"weights", "cluster"} : new String[] {"cluster"}); int[] k = complete(n, o, y, X, id, t); if (k.length < n) { y = sub(y, k); X = sub(X, k); id = sub(id, k); t = sub(t, k); o = keep(o, n, k); } return noted(Studies2.panel(y, X, id, t, o, m), o); }
    public static Study probit(double[] y, double[] x, Object... o) { return bin(y, M.column(x), opts(o), "probit"); }
    /** Fixed effects, random effects, first differences: fe(Y, X, id, year); "timeeffects"; "clustered". */
    public static Study fe(double[] y, double[][] X, double[] id, double[] t, Object... o) { return pan(y, X, id, t, opts(o), "fe"); }
    public static Study fe(double[] y, double[] x, double[] id, double[] t, Object... o) { return pan(y, M.column(x), id, t, opts(o), "fe"); }
    public static Study re(double[] y, double[][] X, double[] id, double[] t, Object... o) { return pan(y, X, id, t, opts(o), "re"); }
    public static Study re(double[] y, double[] x, double[] id, double[] t, Object... o) { return pan(y, M.column(x), id, t, opts(o), "re"); }
    public static Study fd(double[] y, double[][] X, double[] id, double[] t, Object... o) { return pan(y, X, id, t, opts(o), "fd"); }
    public static Study fd(double[] y, double[] x, double[] id, double[] t, Object... o) { return pan(y, M.column(x), id, t, opts(o), "fd"); }
    /** Two means: ttest(Y, Group). */
    public static Study ttest(double[] y, double[] g, Object... a) { int n = y.length; Opts o = design(opts(a), n, "ttest", "weights", "cluster"); int[] k = complete(n, o, y, g); if (k.length < n) { y = sub(y, k); g = sub(g, k); o = keep(o, n, k); } return noted(Studies2.ttest(y, g, o), o); }

    static String[] nm(Opts o, int k, String... def) { return Studies.labels(o, k, def); }
    /** Average treatment effect: ate(Y, D, X); "method", "ipw"/"ra"/"aipw"; "att". */
    public static Study ate(double[] y, double[] d, double[][] X, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "ate", "weights", "cluster"); int[] k = complete(n, o, y, d, X); if (k.length < n) { y = sub(y, k); d = sub(d, k); X = sub(X, k); o = keep(o, n, k); }
        Opts q = Opts.of("method", o.str("method", "aipw"), "weights", o.get("weights"), "cluster", o.get("cluster")); if (o.has("att")) q.set("effect", "att"); String[] L = nm(o, 2 + Studies.ncol(X), "Y", "D");
        PResult r = Effects.ate(y, d, X, q); return noted(Studies2.generic("ate", r, "Treatment effect of " + Journal.v(L[1]) + " on " + Journal.v(L[0]), (o.has("att") ? "ATT" : "ATE") + " = E[ E(Y|D=1,X) - E(Y|D=0,X) ]"), o);
    }
    /** Nearest-neighbour matching on the covariates: nnmatch(Y, D, X); "m", 1; "metric", "mahalanobis"; "biasadj". */
    public static Study nnmatch(double[] y, double[] d, double[][] X, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "nnmatch", "weights"); int[] k = complete(n, o, y, d, X); if (k.length < n) { y = sub(y, k); d = sub(d, k); X = sub(X, k); o = keep(o, n, k); }
        String[] L = nm(o, 2, "Y", "D"); PResult r = Effects.match(y, d, X, o.without("names")); return noted(Studies2.generic("nnmatch", r, "Nearest-neighbour matching: effect of " + Journal.v(L[1]) + " on " + Journal.v(L[0]), "ATT = E[Y1 - Y0 | D = 1]"), o);
    }
    /** Stratification: stratify(Y, D, group). */
    public static Study stratify(double[] y, double[] d, double[] g, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "stratify", "weights"); int[] k = complete(n, o, y, d, g); if (k.length < n) { y = sub(y, k); d = sub(d, k); g = sub(g, k); o = keep(o, n, k); }
        String[] L = nm(o, 2, "Y", "D"); PResult r = Effects.strata(y, d, M.column(g), Opts.of("weights", o.get("weights"))); return noted(Studies2.generic("stratify", r, "Stratification: effect of " + Journal.v(L[1]) + " on " + Journal.v(L[0]), "ATE = sum of (N_g / N) * (mean Y1_g - mean Y0_g)"), o);
    }
    /** Event study: event(Y, unit, time, start); "window", new double[]{-4, 4}. start is the first treated period of each row (NaN if never treated). */
    public static Study event(double[] y, double[] id, double[] t, double[] start, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "event", "weights", "cluster"); if (o.has("weights")) { int[] k = complete(n, o, y, id, t); if (k.length < n) { y = sub(y, k); id = sub(id, k); t = sub(t, k); start = sub(start, k); o = keep(o, n, k); } }
        String[] L = nm(o, 1, "Y"); PResult r = Panel.event(y, id, t, start, o.without("names")); Study S = Studies2.generic("event", r, "Event study: " + Journal.v(L[0]), "Y_it = a_i + l_t + sum of d_k * D_it(k) + u_it, k = -1 left out");
        S.figure = eventFig(r, S.journal.title); S.caption = "Effect in each period relative to the start of the treatment, with 95% confidence intervals. The period before the start is the reference."; return noted(S, o);
    }
    static njava.Plot.Figure eventFig(PResult r, String title) {
        double[] rel = r.vec("rel"); int m = rel.length; double[] k = new double[m + 1], b = new double[m + 1], l = new double[m + 1], h = new double[m + 1];
        for (int i = 0; i < m; i++) { k[i] = rel[i]; b[i] = r.b[i]; l[i] = r.ci[i][0]; h[i] = r.ci[i][1]; } k[m] = -1;
        double[] yr = Fig.rng(l, h, new double[] {0}); double[] xr = {M.min(k) - 0.5, M.max(k) + 0.5}; Fig f = new Fig("Event study, 95% intervals", "Periods since the start", "Effect");
        f.hline(0, xr); f.vline(-0.5, yr); f.seg(k, l, k, h, Fig.BLUE, 2f); f.dots(k, b, Fig.BLUE, 7); f.lim(xr, yr).years(); return Fig.figure(title, 1, 1, f);
    }
    /** Triple difference: ddd(Y, Treated, Post, Eligible). */
    public static Study ddd(double[] y, double[] d, double[] t, double[] g, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "ddd", "weights", "cluster", "newey"); int[] k = complete(n, o, y, d, t, g); if (k.length < n) { y = sub(y, k); d = sub(d, k); t = sub(t, k); g = sub(g, k); o = keep(o, n, k); }
        String[] L = nm(o, 4, "Y", "Treated", "Post", "Eligible"); Opts q = Studies.vce(o, null); for (String s : new String[] {"vce", "lags", "level"}) if (o.has(s) && !(s.equals("vce") && o.has("cluster"))) q.set(s, o.get(s)); PResult r = Panel.ddd(y, d, t, g, o.mat("controls"), q);
        r.names = r.names.clone(); String[] nn = {"DDD", L[1], L[2], L[3], L[1] + "*" + L[2], L[1] + "*" + L[3], L[2] + "*" + L[3]}; System.arraycopy(nn, 0, r.names, 0, Math.min(nn.length, r.names.length));
        return noted(Studies2.generic("ddd", r, "Triple difference: " + Journal.v(L[0]), L[0] + " = b0 + ... + b7*" + L[1] + "*" + L[2] + "*" + L[3] + " + u"), o);
    }
    /** Sample selection (Heckman): heckman(Y, X, Z, S) where S = 1 if Y is observed; "twostep". */
    public static Study heckman(double[] y, double[][] X, double[][] Z, double[] s, Object... a) {
        int n = s.length; Opts o = design(opts(a), n, "heckman", "weights", "cluster"); double[] ys = y.clone(); double[][] Xs = M.copy(X); for (int i = 0; i < n; i++) if (s[i] == 0) { ys[i] = 0; Arrays.fill(Xs[i], 0); }   // Y and X may be missing where S = 0
        int[] k = complete(n, o, ys, Xs, Z, s); if (k.length < n) { y = sub(y, k); X = sub(X, k); Z = sub(Z, k); s = sub(s, k); o = keep(o, n, k); }
        Opts q = Opts.of("weights", o.get("weights"), "cluster", o.get("cluster")); if (o.has("twostep")) q.set("method", "twostep"); if (o.has("robust")) q.set("vce", "robust"); if (o.has("xnames")) q.set("xnames", o.get("xnames")); if (o.has("znames")) q.set("znames", o.get("znames"));
        String[] L = nm(o, 1, "Y"); return noted(Studies2.generic("heckman", Selection.heckman(y, X, Z, s, q), "Sample selection model: " + Journal.v(L[0]), L[0] + " = Xb + u, observed if Zg + v > 0"), o);
    }
    /** Endogenous treatment: etregress(Y, X, D, Z); "twostep". */
    public static Study etregress(double[] y, double[][] X, double[] d, double[][] Z, Object... a) {
        int n = y.length; Opts o = design(opts(a), n, "etregress", "weights", "cluster"); int[] k = complete(n, o, y, X, d, Z); if (k.length < n) { y = sub(y, k); X = sub(X, k); d = sub(d, k); Z = sub(Z, k); o = keep(o, n, k); }
        Opts q = Opts.of("weights", o.get("weights"), "cluster", o.get("cluster")); if (o.has("twostep")) q.set("method", "twostep"); if (o.has("robust")) q.set("vce", "robust"); if (o.has("xnames")) q.set("xnames", o.get("xnames")); if (o.has("znames")) q.set("znames", o.get("znames"));
        String[] L = nm(o, 2, "Y", "D"); PResult r = Selection.etreg(y, X, d, Z, q); r.names = r.names.clone(); r.names[0] = L[1]; return noted(Studies2.generic("etregress", r, "Endogenous treatment model: " + Journal.v(L[0]), L[0] + " = Xb + d*" + L[1] + " + u, " + L[1] + " = 1(Zg + v > 0)"), o);
    }
    /**
     * Endogenous switching regression: esr(Y, X, D, Z), where each group (D = 1, D = 0) has its own equation and Z holds the instruments.
     * Maximum likelihood (Stata's movestay), or "twostep"; "robust"; "cluster", id; "names", "y d x1 x2 z1". Gives ATT, ATU and ATE.
     */
    public static Study esr(double[] y, double[][] X, double[] d, double[][] Z, Object... a) { int n = y.length; Opts o = design(opts(a), n, "esr", "weights", "cluster"); int[] k = complete(n, o, y, X, d, Z); if (k.length < n) { y = sub(y, k); X = sub(X, k); d = sub(d, k); Z = sub(Z, k); o = keep(o, n, k); } return noted(Switching.study(y, X, d, Z, o), o); }
    public static Study esr(double[] y, double[] x, double[] d, double[] z, Object... a) { return esr(y, M.column(x), d, M.column(z), a); }
    public static Study esr(double[] y, double[][] X, double[] d, double[] z, Object... a) { return esr(y, X, d, M.column(z), a); }
    public static Study esr(double[] y, double[] x, double[] d, double[][] Z, Object... a) { return esr(y, M.column(x), d, Z, a); }
    /** Costs and benefits of a policy from an estimated effect: policy(res, k, N, value, cost). */
    public static Policy policy(Study s, int k, double N, double value, double cost) { return Policy.of(s.res, k, N, value, cost); }

    /** Several results side by side in one table. */
    public static String compare(Study... s) { List<PResult> L = new ArrayList<>(); String[] lab = new String[s.length]; for (int i = 0; i < s.length; i++) { L.add(s[i].res); lab[i] = "(" + (i + 1) + ") " + s[i].cmd; } return Report.compare(L, lab); }
    /** A full paper from one or more results: paper("my_paper", res1, res2, "title", "...", "author", "...", "institution", "..."). */
    public static void paper(String file, Object... a) {
        List<Study> L = new ArrayList<>(); List<String> o = new ArrayList<>(); for (Object x : a) if (x instanceof Study s) L.add(s); else o.add(String.valueOf(x));
        if (L.isEmpty()) throw new IllegalArgumentException("PoliAn: give the result of a model, for example paper(\"my_paper\", res)."); Paper.write(L, file, o.toArray(new String[0]));
    }

    /** A short guide. */
    public static void guide() {
        System.out.println("""
          PoliAn """ + VERSION + """
           : policy analysis and causal inference (port of SciPoly). Data in data/polian: PoliAn.files()
            PData D = read("did_data.csv");  D.show();  D.head(5);  double[] y = D.num("Employment");  D.matrix("age education")
            gt(x, 20)  ge(Year, 2010)  eq(x, 1)  find(x)  pick(x, k)  bind(a, b, c)  count(n)  times(a, b)
          Models (vectors, as in Scipoly; options in pairs after the data; "names", "y x1 x2" labels the variables)
            reg(Y, X)  did(Y, Treated, Post, "time", Year, "unit", City)  psm(Y, Treated, X)  iv(Y, X, Z, W)
            rdd(Y, X, C)  scm(Y, unit, year, 21, 2010)  its(Y, Time, Start, "newey", 4)  logit(Y, X)  probit(Y, X)
            fe(Y, X, id, year)  re(...)  fd(...)  ttest(Y, Group)  ate(Y, D, X)  nnmatch(Y, D, X)  stratify(Y, D, G)
            event(Y, id, t, start)  ddd(Y, T, P, G)  heckman(Y, X, Z, S)  etregress(Y, X, D, Z)  policy(res, 0, N, value, cost)
            esr(Y, X, D, Z)   endogenous switching regression: an equation for each group; ATT, ATU, ATE; "twostep"
            Surveys: "weights", w and "cluster", id in reg, logit, probit, ate, psm (clusters: kernel or radius), iv, ttest, did, ddd,
              event, fe, heckman, etregress, esr; "weights" alone in nnmatch, stratify. Other models stop with a message.
          Results
            res.show()  res.plot()  res.plot("My title")  res.publish("my_results")  res.latex("my_results")  res.table()
            res.paper("my_paper", "title", "My title", "author", "My name")  paper("my_paper", res1, res2)  compare(res1, res2)
            res.b  res.se  res.p  res.ci  res.names  res.fitted  res.residuals  res.score  res.res (the model)  res.synth (scm)
          Building blocks: Reg.ols, Reg.test, Reg.diag, Binary.logit, Effects.ate/match/psmatch, Panel.panel/did/event,
            Iv.iv, Selection.heckman/etreg, Switching.esr, Rd.rd/rdbw/rddens, Scm.scm, Dag.of(...).adjust("x", "y"), SimData.of("rct")
        """);
    }
}
