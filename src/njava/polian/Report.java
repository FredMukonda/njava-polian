package njava.polian;

import java.util.*;
import njava.Out;

/** Text reports for PoliAn results in the NJava house style. */
public final class Report {
    private Report() {}

    static String title(String t) { return Out.title(t); }
    static String kv(String k, String v) { return Out.kv(k, v); }
    static String stars(double p) { return Double.isNaN(p) ? "" : p < 0.01 ? "***" : p < 0.05 ? "**" : p < 0.1 ? "*" : ""; }
    static final String KEY = "* p < 0.10, ** p < 0.05, *** p < 0.01";

    static String num(double v) {
        if (Double.isNaN(v)) return "-";
        if (Double.isInfinite(v)) return v > 0 ? "Inf" : "-Inf";
        double a = Math.abs(v);
        if (a != 0 && (a >= 1e6 || a < 1e-4)) return String.format(Locale.ROOT, "%.3e", v);
        if (a >= 1000) return String.format(Locale.ROOT, "%.1f", v);
        if (a < 0.01) return String.format(Locale.ROOT, "%.5f", v);
        return String.format(Locale.ROOT, "%.4f", v);
    }

    /** Estimates table of any result, like Scipoly's sp_print. */
    public static String result(PResult r) {
        StringBuilder s = new StringBuilder(); s.append(title(r.title)).append('\n');
        for (String[] x : r.info) s.append(kv(x[0], x[1])).append('\n');
        String z = Double.isInfinite(r.df) ? "z" : "t";
        String[] head = {"", "Estimate", "Std. err.", z, "P>|" + z + "|", "[" + Math.round(100 * r.level) + "% conf.", "interval]", ""};
        String[][] rows = new String[r.b.length][];
        for (int i = 0; i < r.b.length; i++) rows[i] = new String[] {r.names[i], num(r.b[i]), num(r.se[i]), Double.isNaN(r.t[i]) ? "-" : String.format(Locale.ROOT, "%.2f", r.t[i]), Double.isNaN(r.p[i]) ? "-" : String.format(Locale.ROOT, "%.3f", r.p[i]), num(r.ci[i][0]), num(r.ci[i][1]), stars(r.p[i])};
        s.append(Out.section("Estimates")).append('\n');
        s.append(Out.block(head, rows, new boolean[] {false, true, true, true, true, true, true, false}, 1));
        for (String nt : r.notes) s.append(Out.reading(nt)).append('\n');
        s.append(KEY);
        return Out.fit(s);
    }

    /** Several results side by side: estimate with stars and (standard error). */
    public static String compare(List<PResult> R, String... labels) {
        List<String> nm = new ArrayList<>(); for (PResult r : R) for (String x : r.names) if (!nm.contains(x)) nm.add(x);
        int m = R.size(); String[] head = new String[m + 1]; head[0] = ""; for (int j = 0; j < m; j++) head[j + 1] = j < labels.length ? labels[j] : "(" + (j + 1) + ")";
        List<String[]> rows = new ArrayList<>();
        for (String x : nm) {
            String[] a = new String[m + 1], b = new String[m + 1]; a[0] = x; b[0] = "";
            for (int j = 0; j < m; j++) { PResult r = R.get(j); int q = r.index(x); a[j + 1] = q < 0 ? "" : String.format(Locale.ROOT, "%.4f%s", r.b[q], stars(r.p[q])); b[j + 1] = q < 0 ? "" : String.format(Locale.ROOT, "(%.4f)", r.se[q]); }
            rows.add(a); rows.add(b);
        }
        String[] nr = new String[m + 1]; nr[0] = "N"; for (int j = 0; j < m; j++) nr[j + 1] = Effects.g(R.get(j).n); rows.add(nr);
        boolean[] right = new boolean[m + 1]; Arrays.fill(right, true); right[0] = false;
        StringBuilder s = new StringBuilder(title("Comparison of models")).append('\n').append(Out.section("Estimates")).append('\n');
        s.append(Out.block(head, rows.toArray(new String[0][]), right, 1)).append("Standard errors in parentheses. ").append(KEY);
        return Out.fit(s);
    }
}
