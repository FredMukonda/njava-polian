package njava.polian;

import java.awt.*;
import java.util.*;
import java.util.List;
import njava.Plot;
import org.knowm.xchart.XYChart;
import org.knowm.xchart.XYSeries;
import org.knowm.xchart.style.Styler;
import org.knowm.xchart.style.markers.SeriesMarkers;

/** One small panel of a PoliAn figure, in the Scipoly colours: lines, dots, interval bars, bars and a key. */
public final class Fig {
    public static final Color BLUE = new Color(42, 77, 143), ORANGE = new Color(200, 100, 50), GREY = new Color(130, 130, 130),
            LIGHT = new Color(200, 200, 200), PALE = new Color(160, 180, 212);
    public final XYChart chart; private int k, ms = 0; private boolean key, labels; private double[] xl, yl; private String[] xn, yn; private double[] yc;
    private double x0 = Double.NaN, x1, y0 = Double.NaN, y1;

    public Fig(String title, String xTitle, String yTitle) {
        chart = Plot.small(title, xTitle == null ? "" : Journal.v(xTitle), yTitle == null ? "" : Journal.v(yTitle));
        var s = chart.getStyler(); s.setPlotGridLinesVisible(false); s.setPlotBorderVisible(true); s.setPlotBorderColor(Color.DARK_GRAY);
        s.setChartBackgroundColor(Color.WHITE); s.setPlotBackgroundColor(Color.WHITE); s.setAxisTitleFont(new Font(Font.SANS_SERIF, Font.PLAIN, 12));
        s.setChartTitleFont(new Font(Font.SANS_SERIF, Font.BOLD, 13)); s.setAxisTickLabelsFont(new Font(Font.SANS_SERIF, Font.PLAIN, 11)); s.setChartTitleBoxVisible(false); s.setXAxisDecimalPattern(null);
    }
    private String nm(String n) { if (n != null && !n.isEmpty()) { key = true; return n; } return "\u200b" + (k++); }
    static BasicStroke stroke(int style, float w) {
        return switch (style) {
            case 2 -> new BasicStroke(w, BasicStroke.CAP_BUTT, BasicStroke.JOIN_ROUND, 10f, new float[] {7f, 4f}, 0f);
            case 3 -> new BasicStroke(w, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND, 10f, new float[] {1.5f, 3.5f}, 0f);
            default -> new BasicStroke(w, BasicStroke.CAP_ROUND, BasicStroke.JOIN_ROUND);
        };
    }
    /** A line: style 1 solid, 2 dashed, 3 dotted. */
    public XYSeries line(String name, double[] x, double[] y, Color c, int style, float w) {
        XYSeries s = chart.addSeries(nm(name), x, y); s.setLineColor(c); s.setMarker(SeriesMarkers.NONE); s.setLineStyle(stroke(style, w)); s.setLineWidth(w);
        s.setShowInLegend(name != null && !name.isEmpty()); s.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Line); return s;
    }
    public XYSeries line(double[] x, double[] y, Color c, int style, float w) { return line(null, x, y, c, style, w); }
    /** Dots. */
    public XYSeries dots(String name, double[] x, double[] y, Color c, int size) {
        XYSeries s = chart.addSeries(nm(name), x, y); s.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Scatter); s.setMarker(SeriesMarkers.CIRCLE); s.setMarkerColor(c);
        s.setShowInLegend(name != null && !name.isEmpty()); ms = Math.max(ms, size); chart.getStyler().setMarkerSize(ms); return s;
    }
    public XYSeries dots(double[] x, double[] y, Color c, int size) { return dots(null, x, y, c, size); }
    /** Segments from (xa, ya) to (xb, yb), such as confidence intervals. */
    public void seg(double[] xa, double[] ya, double[] xb, double[] yb, Color c, float w) {
        for (int i = 0; i < xa.length; i++) if (!Double.isNaN(ya[i]) && !Double.isNaN(yb[i])) line(new double[] {xa[i], xb[i]}, new double[] {ya[i], yb[i]}, c, 1, w);
    }
    /** Filled rectangles from 0 to h of width w at x (a histogram). */
    public void bars(double[] x, double[] h, double w, Color c) {
        for (int i = 0; i < x.length; i++) {
            if (!(h[i] > 0)) continue; double a = x[i], b = x[i] + w;
            XYSeries s = chart.addSeries(nm(null), new double[] {a, a, b, b}, new double[] {0, h[i], h[i], 0});
            s.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.PolygonArea); s.setFillColor(c); s.setLineColor(c); s.setMarker(SeriesMarkers.NONE); s.setShowInLegend(false);
        }
    }
    public void vline(double x, double[] yr) { line(new double[] {x, x}, yr, GREY, 3, 1f); }
    public void hline(double y, double[] xr) { line(xr, new double[] {y, y}, GREY, 1, 1f); }
    /** Axis limits. */
    public Fig lim(double[] xr, double[] yr) {
        var s = chart.getStyler(); x0 = xr[0]; x1 = xr[1]; y0 = yr[0]; y1 = yr[1];
        s.setXAxisMin(x0); s.setXAxisMax(x1); s.setYAxisMin(y0); s.setYAxisMax(y1); return this;
    }
    /** A key inside the panel. */
    public Fig key(String where) {
        Styler.LegendPosition p = switch (where) { case "ne" -> Styler.LegendPosition.InsideNE; case "sw" -> Styler.LegendPosition.InsideSW; case "se" -> Styler.LegendPosition.InsideSE; default -> Styler.LegendPosition.InsideNW; };
        Plot.compactLegend(chart, p); return this;
    }
    /** Names at chosen places on the horizontal axis. */
    public Fig xlabels(double[] at, String[] lab) { labels = true; xl = at.clone(); xn = lab.clone(); return this; }
    /** Names of rows, written just above each row at the horizontal places xc (such as the middle of an interval). */
    public Fig ylabels(double[] at, String[] lab, double[] xc) { labels = true; yl = at.clone(); yn = lab.clone(); yc = xc.clone(); return this; }
    static String label(double v, double[] at, String[] lab) { for (int i = 0; i < at.length; i++) if (Math.abs(v - at[i]) < 1e-6) return lab[i]; return " "; }
    /** Whole-number years on the axis. */
    public Fig years() { chart.getStyler().setXAxisDecimalPattern("0"); return this; }

    /** Finishes the panel: XChart puts a tick at every point when all x are whole numbers; a hidden point avoids that. */
    XYChart done() {
        if (!Double.isNaN(x0) && !labels) {   // not with named ticks: XChart names only ticks at equally spaced data values
            XYSeries s = chart.addSeries(nm(null), new double[] {x0 + 0.1234567 * (x1 - x0)}, new double[] {y0 + 0.1234567 * (y1 - y0)});
            s.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Scatter); s.setMarker(SeriesMarkers.NONE); s.setShowInLegend(false);
        }
        double ya = y0, yb = y1;
        if (Double.isNaN(ya)) { ya = Double.POSITIVE_INFINITY; yb = Double.NEGATIVE_INFINITY; for (XYSeries q : chart.getSeriesCollection()) for (double v : q.getYData()) if (!Double.isNaN(v)) { ya = Math.min(ya, v); yb = Math.max(yb, v); } }
        if (ya < yb && chart.getStyler().getYAxisDecimalPattern() == null) {   // the same number of decimals on every tick
            double sp = Math.abs(yb - ya); String pt = sp >= 50 ? "#,##0" : sp >= 5 ? "0.#" : sp >= 0.5 ? "0.0#" : sp >= 0.05 ? "0.00#" : null;
            if (pt != null) chart.getStyler().setYAxisDecimalPattern(pt);
        }
        // named places on an axis: written as text in the panel (XChart cannot name ticks inside chosen limits)
        var st = chart.getStyler(); st.setAnnotationTextFont(new Font(Font.SANS_SERIF, Font.PLAIN, 12)); st.setAnnotationTextFontColor(Color.BLACK);
        if (xl != null && !Double.isNaN(y0)) { st.setXAxisTicksVisible(false); for (int i = 0; i < xl.length; i++) chart.addAnnotation(new org.knowm.xchart.AnnotationText(xn[i], xl[i], y0 + 0.035 * (y1 - y0), false)); }
        if (yl != null && !Double.isNaN(y0)) {
            st.setYAxisTicksVisible(false); double d = yl.length > 1 ? Math.abs(yl[1] - yl[0]) : 1;
            for (int i = 0; i < yl.length; i++) chart.addAnnotation(new org.knowm.xchart.AnnotationText(yn[i], yc[i], yl[i] + 0.2 * d, false));
        }
        if (!key) chart.getStyler().setLegendVisible(false);
        return chart;
    }

    private void hidden(double[] x, double[] y) { XYSeries s = chart.addSeries(nm(null), x, y); s.setXYSeriesRenderStyle(XYSeries.XYSeriesRenderStyle.Scatter); s.setMarker(SeriesMarkers.NONE); s.setShowInLegend(false); }

    // ------------------------------------------------------------------ helpers for ranges
    /** A range with a margin of 5% on each side. */
    public static double[] rng(double... v) {
        double a = Double.POSITIVE_INFINITY, b = Double.NEGATIVE_INFINITY; for (double x : v) if (!Double.isNaN(x) && !Double.isInfinite(x)) { a = Math.min(a, x); b = Math.max(b, x); }
        if (a == Double.POSITIVE_INFINITY) return new double[] {0, 1}; double d = b - a; if (d == 0) d = Math.max(Math.abs(a), 1) * 0.1; return new double[] {a - 0.05 * d, b + 0.05 * d};
    }
    public static double[] rng(double[]... v) { int n = 0; for (double[] a : v) n += a.length; double[] z = new double[n]; int i = 0; for (double[] a : v) for (double x : a) z[i++] = x; return rng(z); }
    static double[] up(double[] r, double f) { return new double[] {r[0], r[1] + f * (r[1] - r[0])}; }

    /** A figure of panels. */
    public static Plot.Figure figure(String title, int rows, int cols, Fig... f) {
        List<org.knowm.xchart.internal.chartpart.Chart<?, ?>> c = new ArrayList<>(); for (Fig x : f) c.add(x.done()); return new Plot.Figure(title, rows, cols, c);
    }
}
