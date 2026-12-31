package njava.polian;

import java.awt.*;
import java.awt.image.BufferedImage;
import java.io.*;
import java.nio.charset.StandardCharsets;
import java.nio.file.*;
import java.util.*;
import java.util.List;
import njava.Plot;

/**
 * The result of a PoliAn model for a student or a paper (Scipoly's res): the journal table with the tests of the
 * assumptions, the graphs, and the main estimates. show() prints the table, plot() draws the graphs,
 * publish() writes Word, latex() writes LaTeX and paper() the skeleton of a full paper.
 */
public final class Study {
    public final String cmd;
    /** The journal table. */
    public final Journal journal;
    /** The main model (for scm, null: see synth). */
    public final PResult res;
    public Scm synth;
    public Plot.Figure figure; public String caption = "";
    /** Descriptive statistics of the variables: name, n, mean, sd, min, max. */
    public final List<Object[]> stats = new ArrayList<>();
    public final Map<String, Object> extra = new LinkedHashMap<>();
    // the main estimates, as in Scipoly's res.names, res.b, ...
    public String[] names; public double[] b, se, t, p; public double[][] ci;
    public double[] fitted, residuals, score;
    /** The sampling weights, scaled to mean 1; null if there are none. The descriptive statistics use them. */
    public double[] wt;

    Study(String cmd, Journal j, PResult r) {
        this.cmd = cmd; journal = j; res = r;
        if (r != null) { names = r.names; b = r.b; se = r.se; t = r.t; p = r.p; ci = r.ci; fitted = r.yhat; residuals = r.e; }
    }

    public String summary() { return journal.text(); }
    @Override public String toString() { return summary(); }
    /** Prints the journal table. */
    public void show() { System.out.println(journal.text()); }
    /** Draws the graphs of the model. */
    public Plot.Figure plot() { if (figure == null) throw new IllegalStateException("PoliAn: this model has no graph."); return Plot.show(figure); }
    /** Draws the graphs with your title on top. */
    public Plot.Figure plot(String title) { if (figure == null) throw new IllegalStateException("PoliAn: this model has no graph."); figure = retitle(figure, title); return Plot.show(figure); }
    static Plot.Figure retitle(Plot.Figure f, String t) { Plot.Figure g = new Plot.Figure(t, f.rows, f.cols, f.charts); g.keys.addAll(f.keys); return g; }
    /** Saves the graphs as a PNG picture. */
    public void savePlot(String file) { png(figure, file); System.out.println("Saved " + new File(file).getAbsolutePath()); }
    public Object get(String k) { return extra.get(k); }
    public double coef(String name) { for (int i = 0; i < names.length; i++) if (names[i].equals(name)) return b[i]; return Double.NaN; }

    /** The estimates as a Tablesaw table (for writing a CSV for Excel). */
    public tech.tablesaw.api.Table table() {
        tech.tablesaw.api.Table T = tech.tablesaw.api.Table.create(journal.title);
        if (names == null) { T.addColumns(tech.tablesaw.api.StringColumn.create("Statistic"), tech.tablesaw.api.StringColumn.create("Value")); for (String[] r : journal.sec.get(0).cells) if (r != journal.sec.get(0).cells[0]) { T.stringColumn(0).append(r[0]); T.stringColumn(1).append(r[1]); } return T; }
        T.addColumns(tech.tablesaw.api.StringColumn.create("Variable", names), tech.tablesaw.api.DoubleColumn.create("Coefficient", b), tech.tablesaw.api.DoubleColumn.create("StdError", se),
            tech.tablesaw.api.DoubleColumn.create("t", t), tech.tablesaw.api.DoubleColumn.create("pValue", p), tech.tablesaw.api.DoubleColumn.create("Lower95", M.col(ci, 0)), tech.tablesaw.api.DoubleColumn.create("Upper95", M.col(ci, 1)));
        return T;
    }

    // ------------------------------------------------------------------ pictures
    static int[] size(Plot.Figure f) { int w = 1600; int h = f.rows == 1 ? (f.cols == 1 ? 900 : 700) : 1150; return new int[] {w, h + f.legendHeight()}; }
    static byte[] pngBytes(Plot.Figure f) {
        int[] s = size(f); BufferedImage img = new BufferedImage(s[0], s[1], BufferedImage.TYPE_INT_RGB); Graphics2D g = img.createGraphics();
        g.setRenderingHint(RenderingHints.KEY_ANTIALIASING, RenderingHints.VALUE_ANTIALIAS_ON); g.setColor(Color.WHITE); g.fillRect(0, 0, s[0], s[1]); f.paint(g, s[0], s[1]); g.dispose();
        try { ByteArrayOutputStream o = new ByteArrayOutputStream(); javax.imageio.ImageIO.write(img, "png", o); return o.toByteArray(); } catch (IOException e) { throw new UncheckedIOException(e); }
    }
    static void png(Plot.Figure f, String file) { try { Path p = Path.of(file).toAbsolutePath(); if (p.getParent() != null) Files.createDirectories(p.getParent()); Files.write(p, pngBytes(f)); } catch (IOException e) { throw new UncheckedIOException(e); } }
    /** A picture in RTF with its caption. */
    static List<String> rtpic(Plot.Figure f, String lab, String cap) {
        int[] s = size(f); byte[] b = pngBytes(f); int W = 9638, H = (int) Math.round(W * (double) s[1] / s[0]); StringBuilder h = new StringBuilder(b.length * 2 + b.length / 64);
        for (int i = 0; i < b.length; i++) { h.append(String.format("%02x", b[i] & 0xff)); if (i % 64 == 63) h.append('\n'); }
        List<String> R = new ArrayList<>(); R.add("{\\pard\\keepn\\qc{\\pict\\pngblip\\picw" + s[0] + "\\pich" + s[1] + "\\picwgoal" + W + "\\pichgoal" + H + "\n" + h + "}\\par}");
        R.add("{\\pard\\sb60\\sa240\\fs18 {\\b " + Journal.rt(lab) + "} " + Journal.rt(cap) + "\\par}"); return R;
    }

    // ------------------------------------------------------------------ Word and LaTeX
    static String base(String f, String def, String... ext) {
        if (f == null || f.isBlank()) f = def; String low = f.toLowerCase(Locale.ROOT);
        for (String e : ext) if (low.endsWith(e)) return f.substring(0, f.length() - e.length());
        return f;
    }
    static void write(String file, List<String> lines) {
        try { Path p = Path.of(file).toAbsolutePath(); if (p.getParent() != null) Files.createDirectories(p.getParent()); Files.write(p, lines, StandardCharsets.UTF_8); } catch (IOException e) { throw new UncheckedIOException("PoliAn: I could not write " + file + ". Does the folder exist?", e); }
    }
    static final String RTF_HEAD = "{\\rtf1\\ansi\\deff0{\\fonttbl{\\f0 Times New Roman;}}{\\colortbl;\\red0\\green80\\blue170;}\\paperw11906\\paperh16838\\margl1134\\margr1134\\margt1418\\margb1418\\f0\\fs22";

    /** The table and the graphs in a Word document, file.rtf. */
    public void publish(String file) { publish(file, (Plot.Figure) null); }
    /** The table with a graph that you drew yourself. */
    public void publish(String file, Plot.Figure own) {
        String f = base(file, cmd + "_results", ".rtf", ".doc", ".docx") + ".rtf"; List<String> R = new ArrayList<>(); R.add(RTF_HEAD);
        R.addAll(journal.rtf("Table 1. ")); Plot.Figure g = own != null ? own : figure;
        if (g != null) R.addAll(rtpic(g, "Figure 1.", own != null ? own.title : caption)); R.add("}"); write(f, R);
        String s = new File(f).getAbsolutePath(); System.out.println("Saved " + s.replace('\\', '/'));
    }
    /** The table in LaTeX (file.tex) and the graphs (file_graph.png). */
    public void latex(String file) {
        String b0 = base(file, cmd + "_results", ".tex"); List<String> R = new ArrayList<>();
        R.add("% Made by NJava PoliAn. Compile with pdflatex, or upload this file and its graph to Overleaf.");
        R.add("\\documentclass[11pt,a4paper]{article}"); R.add("\\usepackage[margin=2.2cm]{geometry}"); R.add("\\usepackage{booktabs,caption,graphicx}"); R.add("\\captionsetup{font=small,labelfont=bf}");
        R.add("\\begin{document}"); R.add("% ---------- copy from here into your thesis ----------"); R.addAll(journal.latex());
        if (figure != null) { String g = new File(b0).getName() + "_graph.png"; png(figure, b0 + "_graph.png"); R.addAll(List.of("\\begin{figure}[!htbp]", "\\centering", "\\includegraphics[width=\\textwidth]{" + g + "}", "\\caption{" + Journal.tx(caption) + "}", "\\end{figure}")); }
        R.add("% ---------- to here ----------"); R.add("\\end{document}"); write(b0 + ".tex", R);
        String s = new File(b0 + ".tex").getAbsolutePath(); System.out.println("Saved " + s.replace('\\', '/') + (figure != null ? " and " + new File(b0).getName() + "_graph.png" : ""));
    }
    /** The skeleton of a full paper in Word and LaTeX: paper("my_paper", "title", "...", "author", "..."). */
    public void paper(String file, String... opts) { Paper.write(List.of(this), file, opts); }
}
