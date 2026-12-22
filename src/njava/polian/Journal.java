package njava.polian;

import java.util.*;

/**
 * A journal-style table (Scipoly's publish.sci): a title, the model, panels of cells and notes.
 * Printed in the console with plain ASCII rules, and written to Word (RTF) and LaTeX.
 */
public final class Journal {
    public String title, model; public final List<Sec> sec = new ArrayList<>(); public final List<String> notes = new ArrayList<>();

    /** One panel: cells with the header in row 0, alignment l/c/r per column, the row after which estimates end, rows holding intervals, spanned headings. */
    public static final class Sec {
        public String title; public String[][] cells; public String[] al; public int rule; public int[] ci = new int[0]; public int[][] span = new int[0][];
        Sec copy() { Sec s = new Sec(); s.title = title; s.cells = new String[cells.length][]; for (int i = 0; i < cells.length; i++) s.cells[i] = cells[i].clone(); s.al = al.clone(); s.rule = rule; s.ci = ci.clone(); s.span = span; return s; }
    }

    public Journal(String title, String model) {
        this.title = title;
        List<String> parts = new ArrayList<>(); for (String l : (model == null ? "" : model).split("\n")) if (!l.isBlank()) parts.add(l.strip());
        this.model = String.join(";  ", parts);
    }

    // ------------------------------------------------------------------ numbers as printed in a paper
    /** A number with the decimals a paper would use; ref is the estimate that sets the decimals (NaN for itself). */
    public static String f(double x) { return f(x, Double.NaN); }
    public static String f(double v, double ref) {
        if (Double.isNaN(v)) return ""; if (Double.isInfinite(v)) return "inf";
        double a = Math.abs(v), m = Double.isNaN(ref) ? a : Math.abs(ref); int d;
        if (m >= 1e5) d = 0; else if (m >= 1000) d = 1; else if (m >= 0.001 || m == 0) d = 3; else d = Math.min(1 + (int) Math.ceil(-Math.log10(m)), 9);
        String q = String.format(Locale.ROOT, "%." + d + "f", a); if (Double.parseDouble(q) == 0) v = 0;
        int k = q.indexOf('.'); if (k < 0) k = q.length(); String h = q.substring(0, k), e = q.substring(k);
        while (h.length() > 3) { e = "," + h.substring(h.length() - 3) + e; h = h.substring(0, h.length() - 3); }
        String s = h + e; return v < 0 ? "-" + s : s;
    }
    public static String p(double p) { return Double.isNaN(p) ? "" : p < 0.001 ? "<0.001" : String.format(Locale.ROOT, "%.3f", p); }
    public static String star(double p) { return Double.isNaN(p) ? "" : p < 0.01 ? "***" : p < 0.05 ? "**" : p < 0.1 ? "*" : ""; }
    /** Names of coefficients as printed. */
    public static String nm(String v) { return v.equals("_cons") ? "Constant" : v.equals("sel:_cons") || v.equals("sel: _cons") ? "sel: constant" : v.replace("*", " x ").replace("_", " "); }
    public static String v(String x) { return x.replace("_", " "); }
    static String g(double x) { return Effects.g(x); }

    // ------------------------------------------------------------------ building
    public Journal add(String ttl, String[][] cells, String... al) {
        for (String[] row : cells) if (row[0].startsWith("Observations") || row[0].equals("Matched"))
            for (int j = 1; j < row.length; j++) { try { double v = Double.parseDouble(row[j]); if (g(v).equals(row[j]) && v >= 1000) row[j] = row[j].substring(0, row[j].length() - 3) + "," + row[j].substring(row[j].length() - 3); } catch (NumberFormatException ignored) {} }
        Sec s = new Sec(); s.title = ttl; s.cells = cells; s.al = al; sec.add(s); return this;
    }
    public Journal add(String ttl, List<String[]> cells, String... al) { return add(ttl, cells.toArray(new String[0][]), al); }
    public Sec last() { return sec.get(sec.size() - 1); }

    /** One column of estimates for a grid. */
    public static final class Col {
        public String h; public List<String> names = new ArrayList<>(); public List<double[]> v = new ArrayList<>(); /* b, se, lo, hi, p */ public List<String[]> st = new ArrayList<>();
        public Col stat(String k, String val) { st.add(new String[] {k, val}); return this; }
    }
    public static Col col(String h, PResult r, String... only) {
        Col c = new Col(); c.h = h; List<Integer> k = new ArrayList<>();
        if (only == null || only.length == 0) for (int i = 0; i < r.names.length; i++) k.add(i); else for (String o : only) { int i = r.index(o); if (i >= 0) k.add(i); }
        for (int i : k) { c.names.add(r.names[i]); c.v.add(new double[] {r.b[i], r.se[i], r.ci[i][0], r.ci[i][1], r.p[i]}); }
        return c;
    }
    public static Col col(String h, String name, double b, double se, double lo, double hi, double p) { Col c = new Col(); c.h = h; c.names.add(name); c.v.add(new double[] {b, se, lo, hi, p}); return c; }

    /** Several models side by side: estimate with stars, (standard error), [confidence interval]. */
    public Journal grid(String ttl, List<Col> C) {
        int n = C.size(); List<String> V = new ArrayList<>(), S = new ArrayList<>();
        for (Col c : C) { for (String x : c.names) if (!V.contains(x)) V.add(x); for (String[] s : c.st) if (!S.contains(s[0])) S.add(s[0]); }
        if (V.remove("_cons")) V.add("_cons");
        List<String[]> T = new ArrayList<>(); String[] a = new String[n + 1], b = new String[n + 1]; a[0] = ""; b[0] = "";
        for (int j = 0; j < n; j++) { a[j + 1] = "(" + (j + 1) + ")"; b[j + 1] = C.get(j).h; } T.add(a); T.add(b);
        for (String x : V) {
            String[] r1 = blank(n + 1), r2 = blank(n + 1), r3 = blank(n + 1); r1[0] = nm(x);
            for (int j = 0; j < n; j++) { int k = C.get(j).names.indexOf(x); if (k < 0) continue; double[] q = C.get(j).v.get(k); r1[j + 1] = f(q[0]) + star(q[4]); r2[j + 1] = Double.isNaN(q[1]) ? "" : "(" + f(q[1], q[0]) + ")"; r3[j + 1] = Double.isNaN(q[2]) ? "" : "[" + f(q[2], q[0]) + ", " + f(q[3], q[0]) + "]"; }
            T.add(r1); T.add(r2); T.add(r3);
        }
        int r = T.size(); // 1-based index of the last estimate row = r
        for (String s : S) { String[] row = blank(n + 1); row[0] = s; for (int j = 0; j < n; j++) for (String[] q : C.get(j).st) if (q[0].equals(s)) { row[j + 1] = q[1]; break; } T.add(row); }
        String[] al = new String[n + 1]; al[0] = "l"; for (int j = 1; j <= n; j++) al[j] = "c";
        add(ttl, T, al); Sec s = last(); s.rule = r; s.ci = new int[V.size()]; for (int i = 0; i < V.size(); i++) s.ci[i] = 2 + 3 * i + 2; // 0-based rows of intervals
        return this;
    }
    static String[] blank(int n) { String[] s = new String[n]; Arrays.fill(s, ""); return s; }

    /** One model in detail, with the tests it reports moved to a panel of tests. */
    public static Journal single(PResult r, String ttl, String model) {
        Journal P = new Journal(ttl, model); List<String[]> T = new ArrayList<>();
        T.add(new String[] {"Variable", "Coefficient", "Std. error", r.level != 0.95 ? String.format(Locale.ROOT, "%s%% conf. interval", g(100 * r.level)) : "95% conf. interval", "p-value"});
        for (int i = 0; i < r.b.length; i++) T.add(new String[] {nm(r.names[i]), f(r.b[i]) + star(r.p[i]), f(r.se[i], r.b[i]), "[" + f(r.ci[i][0], r.b[i]) + ", " + f(r.ci[i][1], r.b[i]) + "]", p(r.p[i])});
        P.add("Estimates", T, "l", "c", "c", "c", "c"); List<String[]> Q = new ArrayList<>(); List<String[]> F = th();
        for (String[] x : r.info) {
            int j = x[1].indexOf("p = ");
            if (j >= 0 && x[0].toLowerCase(Locale.ROOT).contains("test")) {
                String h0 = x[0], h1 = ""; int k = x[0].indexOf(':'); if (k >= 0) { h0 = x[0].substring(0, k); h1 = x[0].substring(k + 1).strip(); }
                k = h0.indexOf(" (H0 "); if (k >= 0) { h1 = h0.substring(k + 5).replace(")", ""); h0 = h0.substring(0, k); }
                String s = x[1].substring(0, j).replace("(p", "").strip(); if (s.endsWith("(")) s = s.substring(0, s.length() - 1).strip();
                if (h0.equals("F test")) { h0 = "Unit effects"; h1 = "All unit effects zero"; s = "F = " + s; } else if (h0.equals("Pre-trend test")) { h0 = "Parallel pre-trends (joint)"; h1 = "No earlier differences"; } else if (h0.contains("Test of rho = 0")) { h0 = "Selection on unobservables"; h1 = "rho = 0"; int ir = r.index("rho"); if (ir >= 0) s = String.format(Locale.ROOT, "z = %.3f", r.t[ir]); }
                double pv; try { pv = Double.parseDouble(x[1].substring(j + 4).replace(")", "").strip()); } catch (NumberFormatException e) { pv = Double.NaN; }
                t(F, h0, h1, s, pv);
            } else if (!x[0].equals("Standard errors")) Q.add(new String[] {x[0], x[1]}); else P.notes.add("Standard errors: " + x[1] + ".");
        }
        if (!Q.isEmpty()) { Q.add(0, new String[] {"Statistic", "Value"}); P.add("Model statistics", Q, "l", "r"); }
        if (F.size() > 1) P.tests(F);
        return P;
    }

    public static List<String[]> th() { List<String[]> T = new ArrayList<>(); T.add(new String[] {"Test", "Null hypothesis", "Statistic", "p-value"}); return T; }
    public static void t(List<String[]> T, String name, String h0, String s, double p) { if (s.contains("NaN")) s = "too few obs."; T.add(new String[] {name, h0, s, p(p)}); }
    /** Adds tests to the panel of tests, or starts one. */
    public Journal tests(List<String[]> T) {
        for (Sec s : sec) if (s.title.equals("Tests of the assumptions")) { List<String[]> c = new ArrayList<>(Arrays.asList(s.cells)); c.addAll(T.subList(1, T.size())); s.cells = c.toArray(new String[0][]); return this; }
        return add("Tests of the assumptions", T, "l", "l", "r", "r");
    }
    public Journal note(String... n) { notes.addAll(Arrays.asList(n)); return this; }

    // ------------------------------------------------------------------ console text
    static String pad(String x, int w, String a) {
        int k = Math.max(w - x.length(), 0); if (k == 0) return x;
        if (a.equals("l")) return x + " ".repeat(k); if (a.equals("r")) return " ".repeat(k) + x;
        int n = x.replace("*", "").length(); int i = Math.min((w - n) / 2, k); String s = " ".repeat(Math.max(i, 0)) + x; if (k > i) s += " ".repeat(k - i); return s;
    }
    static List<String> wrap(String x, int w) {
        List<String> L = new ArrayList<>(); String t = ""; String[] q = x.trim().split("\\s+"); if (x.isBlank()) { L.add(""); return L; }
        for (String s : q) { if (t.isEmpty()) t = s; else if (t.length() + 1 + s.length() > w) { L.add(t); t = s; } else t = t + " " + s; } L.add(t); return L;
    }
    static int[] cw(Sec s) {
        String[][] c = s.cells; int from = s.span.length > 0 ? 1 : 0; int m = c[0].length; int[] g = new int[m];
        for (int i = from; i < c.length; i++) for (int j = 0; j < m; j++) g[j] = Math.max(g[j], c[i][j].length());
        g[0] += 2; boolean allc = m > 2 && s.rule > 0; for (int j = 1; j < m; j++) if (!s.al[j].equals("c")) allc = false;
        if (allc) { int mx = 0; for (int j = 1; j < m; j++) mx = Math.max(mx, g[j]); for (int j = 1; j < m; j++) g[j] = mx; }
        return g;
    }
    /** The table as text for the console (plain ASCII, wraps long labels). */
    public String text() {
        int LIM = Math.max(64, Math.min(92, njava.Out.width - 1)), W = 70; List<int[]> G = new ArrayList<>(); boolean cut = false; List<Sec> S = new ArrayList<>();
        for (Sec s0 : sec) {
            Sec s = s0.copy(); int[] g = cw(s); int gap = 2 * (g.length - 1);
            if (sum(g) + gap > LIM && s.ci.length > 0) {
                Set<Integer> drop = new HashSet<>(); for (int r : s.ci) drop.add(r); List<String[]> keep = new ArrayList<>(); for (int i = 0; i < s.cells.length; i++) if (!drop.contains(i)) keep.add(s.cells[i]);
                s.cells = keep.toArray(new String[0][]); s.rule -= s.ci.length; s.ci = new int[0]; cut = true; g = cw(s);
            }
            while (sum(g) + gap > LIM) { int bj = -1, bv = 0; for (int j = 0; j < g.length; j++) if (s.al[j].equals("l") && g[j] > bv) { bv = g[j]; bj = j; } if (bv <= 18) break; g[bj] = bv - 1; }
            S.add(s); G.add(g); W = Math.max(W, sum(g) + gap);
        }
        String d = "=".repeat(W), h = "-".repeat(W); StringBuilder o = new StringBuilder(); o.append(title).append('\n').append(d).append('\n');
        for (int si = 0; si < S.size(); si++) {
            Sec s = S.get(si); String[][] c = s.cells; int[] g = G.get(si); int m = c[0].length; int x = W - sum(g); int[] e = new int[m];
            x = m == 2 ? Math.min(x, 12) : Math.min(x, 10 * (m - 1)); if (m > 1) { for (int j = 1; j < m; j++) e[j] = x / (m - 1); e[1] += x - sum(e); }
            int[] u = new int[m]; int[] z = new int[m]; int acc = 0; for (int j = 0; j < m; j++) { u[j] = g[j] + e[j]; acc += u[j]; z[j] = acc; }
            if (si > 0) o.append(h).append('\n');
            o.append("Panel ").append((char) ('A' + si)).append(". ").append(s.title).append('\n'); int hr = 1 + (s.rule > 0 ? 1 : 0);
            for (int r = 0; r < c.length; r++) {
                if (r == 0 && s.span.length > 0) {
                    StringBuilder t = new StringBuilder(), b = new StringBuilder();
                    for (int[] sp : s.span) { int a = z[sp[0] - 2] + 3, q = z[sp[1] - 1]; t.append(" ".repeat(Math.max(0, a - 1 - t.length()))).append(pad(c[0][sp[0] - 1], q - a + 1, "c")); b.append(" ".repeat(Math.max(0, a - 1 - b.length()))).append("-".repeat(q - a + 1)); }
                    o.append(t).append('\n').append(b).append('\n'); continue;
                }
                List<List<String>> q = new ArrayList<>(); int nl = 1;
                for (int j = 0; j < m; j++) { List<String> L; if (s.al[j].equals("l")) { int w = g[j]; if (j == 0) w -= 2; L = wrap(c[r][j], Math.max(w, 4)); } else L = List.of(c[r][j]); q.add(L); nl = Math.max(nl, L.size()); }
                for (int l = 0; l < nl; l++) {
                    StringBuilder t = new StringBuilder();
                    for (int j = 0; j < m; j++) {
                        String a = s.al[j], v = l < q.get(j).size() ? q.get(j).get(l) : "";
                        if (j == 0) t.append(pad((l > 0 ? "    " : "  ") + v, u[0], "l"));
                        else if (a.equals("l")) { int f = Math.min(e[j], 3); t.append(" ".repeat(f)).append(pad(v, u[j] - f, a)); }
                        else t.append(pad(v, u[j], a));
                    }
                    o.append(t.toString().stripTrailing()).append('\n');
                }
                if (r + 1 == hr) o.append(h).append('\n'); else if (r + 1 == s.rule && r + 1 < c.length) o.append('\n');
            }
        }
        o.append(d).append('\n'); List<String> n = new ArrayList<>(); if (!model.isEmpty()) n.add("Model: " + model + ".");
        for (String s : notes) n.add(cut ? s.replace(", 95% confidence intervals in brackets", "") : s);
        if (cut) n.add("The 95% confidence intervals are in the Word file: publish."); n.add("* p < 0.10, ** p < 0.05, *** p < 0.01.");
        for (String w : wrap("Notes: " + String.join(" ", n), W)) o.append(w).append('\n');
        return o.toString().stripTrailing();
    }
    static int sum(int[] a) { int s = 0; for (int v : a) s += v; return s; }
    @Override public String toString() { return text(); }
    public void show() { System.out.println(text()); }

    // ------------------------------------------------------------------ Word (RTF)
    static String rt(String x) {
        String s = x.replace("\\", "\\\\").replace("{", "\\{").replace("}", "\\}").replace(" x ", " \\'d7 ");
        if (s.startsWith("-") && s.length() > 1) s = "\\u8722?" + s.substring(1);
        s = s.replace("[-", "[\\u8722?").replace(", -", ", \\u8722?");
        StringBuilder b = new StringBuilder(); for (char ch : s.toCharArray()) { if (ch > 127) b.append("\\u").append((int) (ch > 32767 ? ch - 65536 : ch)).append('?'); else b.append(ch); } return b.toString();
    }
    /** The table as RTF rows (lab is "Table 1. " or ""). */
    public List<String> rtf(String lab) {
        int W = 9638, n = sec.size(); List<String> R = new ArrayList<>(); R.add("{\\pard\\keepn\\sa80\\fs22\\b " + lab + rt(title) + "\\par}");
        for (int i = 0; i < n; i++) {
            Sec s = sec.get(i); String[][] c = s.cells; int m = c[0].length; int[] g0 = cw(s); int[] g = new int[m]; double tot = 0; for (int v : g0) tot += v + 2; int acc = 0;
            for (int j = 0; j < m; j++) { acc += (int) Math.round((g0[j] + 2) / tot * W); g[j] = acc; } g[m - 1] = W; int hr = 1 + (s.rule > 0 ? 1 : 0), q = c.length;
            String b = i == 0 ? "\\clbrdrt\\brdrs\\brdrw25" : "\\clbrdrt\\brdrs\\brdrw10";
            if (!s.title.isEmpty()) R.add("\\trowd\\trgaph60\\trkeep" + b + "\\clvertalc\\cellx" + W + "\\pard\\plain\\intbl\\keepn\\sb40\\sa20\\b\\i\\fs19 Panel " + (char) ('A' + i) + ". " + rt(s.title) + "\\i0\\b0\\sb0\\sa0\\cell\\row");
            for (int r = 0; r < q; r++) {
                StringBuilder t = new StringBuilder("\\trowd\\trgaph60\\trkeep\\trrh250"); String bb = r == 0 && s.title.isEmpty() ? "\\clbrdrt\\brdrs\\brdrw25" : "";
                if (r == 0 && s.span.length > 0) {
                    List<Integer> k = new ArrayList<>(), e = new ArrayList<>(); k.add(1); e.add(s.span[0][0] - 1); for (int[] sp : s.span) { k.add(sp[0]); e.add(sp[1]); }
                    for (int j = 0; j < k.size(); j++) { String bd = j > 0 ? "\\clbrdrb\\brdrs\\brdrw5" : ""; t.append(bd).append("\\clvertalc\\cellx").append(g[e.get(j) - 1] - (j > 0 && j < k.size() - 1 ? 60 : 0)); }
                    if (e.get(e.size() - 1) < m) { t.append("\\cellx").append(g[m - 1]); k.add(m); }
                    for (int j : k) t.append("\\pard\\plain\\intbl\\keepn\\qc\\fs18\\b ").append(rt(c[0][j - 1])).append("\\b0\\cell");
                    R.add(t + "\\row"); continue;
                }
                if (r + 1 == hr || (r + 1 == s.rule && r + 1 < q)) bb += "\\clbrdrb\\brdrs\\brdrw5"; if (r == q - 1 && i == n - 1) bb = "\\clbrdrb\\brdrs\\brdrw25";
                for (int j = 0; j < m; j++) t.append(bb).append("\\clvertalc\\cellx").append(g[j]);
                for (int j = 0; j < m; j++) {
                    String al = s.al[j], o = al.equals("c") ? "\\qc" : al.equals("r") ? "\\qr" : "\\ql"; String kp = (r < q - 1 || i < n - 1) ? "\\keepn" : ""; if (n > 2 && i < n - 1 && r == q - 1) kp = "";
                    String w = r + 1 <= hr ? "\\b" : ""; o += j == 0 ? "\\li120" : "\\li0"; t.append("\\pard\\plain\\intbl").append(kp).append(o).append("\\fs18").append(w).append(' ').append(rt(c[r][j])).append("\\b0\\cell");
                }
                R.add(t + "\\row");
            }
        }
        if (notes.isEmpty() && model.isEmpty()) return R;
        List<String> nt = new ArrayList<>(); if (!model.isEmpty()) nt.add("Model: " + model + "."); nt.addAll(notes); nt.add("* p < 0.10, ** p < 0.05, *** p < 0.01.");
        R.add("{\\pard\\sb80\\sa200\\fs16 {\\i Notes:} " + rt(String.join(" ", nt)) + "\\par}"); return R;
    }

    // ------------------------------------------------------------------ LaTeX
    static String tx(String x) {
        char B = '\u0001'; String s = x.replace("\\", String.valueOf(B)); for (String c : new String[] {"&", "%", "$", "#", "_", "{", "}"}) s = s.replace(c, "\\" + c);
        s = s.replace(">=", "$\\geq$").replace("<=", "$\\leq$").replace("<", "$<$").replace(">", "$>$").replace("|", "$|$").replace("~", "\\textasciitilde{}").replace("^", "\\textasciicircum{}").replace(String.valueOf(B), "\\textbackslash{}");
        s = s.replace("chi2(", "$\\chi^2$(").replace("chi2 ", "$\\chi^2$ ").replace(" x ", " $\\times$ ").replace("R-squared", "$R^2$").replace("[-", "[$-$").replace(", -", ", $-$").replace("= -", "= $-$");
        if (s.startsWith("-") && s.length() > 1) s = "$-$" + s.substring(1);
        int k = s.length(); while (k > 0 && s.charAt(k - 1) == '*') k--; int n = s.length() - k; if (n > 0 && k > 0) s = s.substring(0, k) + "\\rlap{$^{" + "*".repeat(n) + "}$}";
        return s;
    }
    /** The table as LaTeX code (packages booktabs and caption). */
    public List<String> latex() {
        List<String> R = new ArrayList<>(List.of("\\begin{table}[!htbp]", "\\centering\\footnotesize", "\\caption{" + tx(title) + "}")); int n = sec.size();
        for (int i = 0; i < n; i++) {
            Sec s = sec.get(i); String[][] c = s.cells; int m = c[0].length, hr = 1 + (s.rule > 0 ? 1 : 0); StringBuilder al = new StringBuilder(); for (int j = 1; j < m; j++) al.append(s.al[j]);
            R.add("\\begin{tabular*}{\\textwidth}{@{}l@{\\extracolsep{\\fill}}" + al + "@{}}"); R.add(i == 0 ? "\\toprule" : "\\midrule");
            if (!s.title.isEmpty()) R.add("\\multicolumn{" + m + "}{@{}l}{\\textit{Panel " + (char) ('A' + i) + ". " + tx(s.title) + "}} \\\\[2pt]");
            for (int r = 0; r < c.length; r++) {
                if (r == 0 && s.span.length > 0) {
                    StringBuilder t = new StringBuilder(), b = new StringBuilder(); int e = 1;
                    for (int[] u : s.span) { t.append("&".repeat(u[0] - e)).append(" \\multicolumn{").append(u[1] - u[0] + 1).append("}{c}{").append(tx(c[0][u[0] - 1])).append("} "); b.append("\\cmidrule(lr){").append(u[0]).append("-").append(u[1]).append("}"); e = u[1]; }
                    R.add(t + "&".repeat(m - e) + " \\\\"); R.add(b.toString()); continue;
                }
                StringBuilder t = new StringBuilder(); for (int j = 0; j < m; j++) { if (j > 0) t.append(" & "); t.append(tx(c[r][j])); } R.add(t + " \\\\");
                if (r + 1 == hr) R.add("\\midrule"); else if (r + 1 == s.rule && r + 1 < c.length) R.add("\\addlinespace");
            }
            if (i == n - 1) R.add("\\bottomrule"); R.add("\\end{tabular*}"); if (i < n - 1) R.add("\\par\\nointerlineskip\\vspace{2pt}");
        }
        if (notes.isEmpty() && model.isEmpty()) { R.add("\\end{table}"); return R; }
        List<String> z = new ArrayList<>(); if (!model.isEmpty()) z.add(tx("Model: " + model + ".")); for (String s : notes) z.add(tx(s)); z.add("* $p<0.10$, ** $p<0.05$, *** $p<0.01$.");
        R.add("\\par\\vspace{4pt}"); R.add("\\begin{minipage}{\\textwidth}\\scriptsize\\textit{Notes:}"); R.addAll(wrap(String.join(" ", z), 100)); R.add("\\end{minipage}"); R.add("\\end{table}");
        return R;
    }
}
