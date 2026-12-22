package njava.polian;

import java.io.IOException;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;

/** A data set read from a CSV file (Scilab's readtable): columns by name as numbers or text. */
public final class PData {
    public final String file; public final String[] names; final List<String[]> rows;
    PData(String file, String[] names, List<String[]> rows) { this.file = file; this.names = names; this.rows = rows; }

    /** Reads a CSV file: a path, or a file in the folder data/polian of NJava (did_data.csv, student/clinic.csv, zambia/...). */
    public static PData read(String file) {
        Path p = find(file); List<String> L;
        try { L = Files.readAllLines(p, StandardCharsets.UTF_8); } catch (IOException e) { try { L = Files.readAllLines(p, StandardCharsets.ISO_8859_1); } catch (IOException e2) { throw new RuntimeException("PoliAn: I could not read " + p, e2); } }
        while (!L.isEmpty() && L.get(L.size() - 1).isBlank()) L.remove(L.size() - 1);
        if (L.isEmpty()) throw new IllegalArgumentException("PoliAn: " + p + " is empty.");
        String h = L.get(0); if (h.startsWith("\uFEFF")) h = h.substring(1); char sep = h.indexOf(',') >= 0 ? ',' : h.indexOf(';') >= 0 ? ';' : '\t';
        String[] nm = split(h, sep); for (int i = 0; i < nm.length; i++) nm[i] = nm[i].strip();
        List<String[]> R = new ArrayList<>(); for (int i = 1; i < L.size(); i++) { if (L.get(i).isBlank()) continue; String[] r = split(L.get(i), sep); R.add(Arrays.copyOf(r, nm.length)); }
        return new PData(p.toString(), nm, R);
    }
    static String[] split(String s, char sep) {
        List<String> o = new ArrayList<>(); StringBuilder b = new StringBuilder(); boolean q = false;
        for (int i = 0; i < s.length(); i++) { char c = s.charAt(i); if (c == '"') { if (q && i + 1 < s.length() && s.charAt(i + 1) == '"') { b.append('"'); i++; } else q = !q; } else if (c == sep && !q) { o.add(b.toString()); b.setLength(0); } else b.append(c); }
        o.add(b.toString()); return o.toArray(new String[0]);
    }
    /** Where PoliAn keeps its data: NJava\data\polian (or NJEcon\data\polian). */
    public static Path folder() {
        List<Path> c = new ArrayList<>(); Path pk = njava.Pkg.dataDir("polian"); if (pk != null) c.add(pk); for (String k : new String[] {"njecon.root", "njava.home"}) { String v = System.getProperty(k); if (v != null) c.add(Path.of(v).resolve("data").resolve("polian")); }
        Path here = Path.of(System.getProperty("user.dir")).toAbsolutePath(); c.add(here.resolve("data").resolve("polian")); c.add(here.resolveSibling("NJEcon").resolve("data").resolve("polian")); c.add(here.getParent() == null ? here : here.getParent().resolve("data").resolve("polian"));
        for (Path p : c) if (Files.isDirectory(p)) return p; return c.get(c.size() - 2);
    }
    static Path find(String f) {
        Path p = Path.of(f); if (Files.exists(p)) return p; Path d = folder();
        for (String s : new String[] {f, "student/" + f, "zambia/" + f, f + ".csv", "student/" + f + ".csv", "zambia/" + f + ".csv"}) { Path q = d.resolve(s); if (Files.exists(q)) return q; }
        throw new IllegalArgumentException("PoliAn: no file called " + f + " here or in " + d + ". Give the full path, or see PoliAn.files().");
    }
    /** The data files that come with PoliAn. */
    public static List<String> files() {
        List<String> o = new ArrayList<>(); Path d = folder(); if (!Files.isDirectory(d)) return o;
        try (var s = Files.walk(d)) { s.filter(Files::isRegularFile).filter(x -> x.toString().endsWith(".csv")).sorted().forEach(x -> o.add(d.relativize(x).toString().replace('\\', '/'))); } catch (IOException e) { }
        return o;
    }

    public int n() { return rows.size(); }
    int idx(String name) { for (int i = 0; i < names.length; i++) if (names[i].equalsIgnoreCase(name)) return i; throw new IllegalArgumentException("PoliAn: no column " + name + ". The columns are " + String.join(", ", names) + "."); }
    /** A column as text. */
    public String[] str(String name) { int j = idx(name); String[] s = new String[n()]; for (int i = 0; i < n(); i++) { String v = rows.get(i)[j]; s[i] = v == null ? "" : v.strip(); } return s; }
    /** A column as numbers. Text such as City_21 gives its number (21); other text gives NaN. Empty cells are NaN. */
    public double[] num(String name) {
        String[] s = str(name); double[] x = new double[s.length];
        for (int i = 0; i < s.length; i++) x[i] = parse(s[i]);
        return x;
    }
    /** Same as num. */
    public double[] col(String name) { return num(name); }
    static double parse(String v) {
        if (v.isEmpty() || v.equalsIgnoreCase("NA") || v.equalsIgnoreCase("NaN")) return Double.NaN;
        try { return Double.parseDouble(v); } catch (NumberFormatException e) { }
        int k = v.length(); while (k > 0 && Character.isDigit(v.charAt(k - 1))) k--; if (k < v.length()) try { return Double.parseDouble(v.substring(k)); } catch (NumberFormatException e) { }
        return Double.NaN;
    }
    /** Several columns side by side: matrix("age education_level prior_income"). */
    public double[][] matrix(String cols) { String[] c = cols.trim().split("[\\s,]+"); double[][] X = new double[n()][c.length]; for (int j = 0; j < c.length; j++) { double[] v = num(c[j]); for (int i = 0; i < n(); i++) X[i][j] = v[i]; } return X; }
    /** Rows whose number is in k (from PoliAn.find). */
    public PData rows(int[] k) { List<String[]> R = new ArrayList<>(); for (int i : k) R.add(rows.get(i)); return new PData(file, names, R); }
    /** Rows where the column is a given text. */
    public int[] where(String name, String value) { String[] s = str(name); List<Integer> k = new ArrayList<>(); for (int i = 0; i < s.length; i++) if (s[i].equals(value)) k.add(i); return k.stream().mapToInt(Integer::intValue).toArray(); }

    /** Descriptive statistics of the numeric columns. */
    public String summary() {
        StringBuilder b = new StringBuilder(); b.append(String.format(Locale.ROOT, "%s: %d rows, %d columns%n", Path.of(file).getFileName(), n(), names.length));
        b.append(String.format(Locale.ROOT, "%-22s %8s %12s %12s %12s %12s%n", "Variable", "Obs.", "Mean", "Std. dev.", "Minimum", "Maximum")); b.append("-".repeat(84)).append('\n');
        for (String c : names) {
            double[] x = Arrays.stream(num(c)).filter(v -> !Double.isNaN(v)).toArray(); String[] s = str(c);
            if (x.length == 0) { long u = Arrays.stream(s).distinct().count(); b.append(String.format(Locale.ROOT, "%-22s %8d   text, %d different values%n", cut(c), s.length, u)); continue; }
            b.append(String.format(Locale.ROOT, "%-22s %8d %12s %12s %12s %12s%n", cut(c), x.length, Journal.f(M.mean(x)), Journal.f(M.stdev(x)), Journal.f(M.min(x)), Journal.f(M.max(x))));
        }
        return b.toString().stripTrailing();
    }
    static String cut(String s) { return s.length() > 22 ? s.substring(0, 21) + "~" : s; }
    /** The first k rows. */
    public String head(int k) {
        int[] w = new int[names.length]; for (int j = 0; j < names.length; j++) { w[j] = names[j].length(); for (int i = 0; i < Math.min(k, n()); i++) w[j] = Math.max(w[j], String.valueOf(rows.get(i)[j]).strip().length()); w[j] = Math.min(w[j], 18); }
        StringBuilder b = new StringBuilder(); for (int j = 0; j < names.length; j++) b.append(String.format("%" + (w[j] + 2) + "s", cut2(names[j], w[j]))); b.append('\n');
        for (int i = 0; i < Math.min(k, n()); i++) { for (int j = 0; j < names.length; j++) b.append(String.format("%" + (w[j] + 2) + "s", cut2(String.valueOf(rows.get(i)[j]).strip(), w[j]))); b.append('\n'); }
        return b.toString().stripTrailing();
    }
    static String cut2(String s, int w) { if (s.length() <= w) return s; try { return Journal.g(Double.parseDouble(s)).length() <= w ? Journal.g(Double.parseDouble(s)) : s.substring(0, w); } catch (NumberFormatException e) { return s.substring(0, w); } }
    public void show() { System.out.println(summary()); }
    @Override public String toString() { return summary(); }
    /** As a Tablesaw table. */
    public tech.tablesaw.api.Table table() { return tech.tablesaw.api.Table.read().csv(file); }
}
