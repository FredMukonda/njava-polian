package njava.polian;

import java.util.Locale;

/** Policy summary of an estimated effect: total impact, net benefit and benefit-cost ratio (sp_policy). */
public final class Policy {
    public double[] total, net, bcr, effect; public double breakeven, people, level;

    public static Policy of(PResult r, int k, double N, double value, double cost) {
        Policy p = new Policy(); double[] e = {r.b[k], r.ci[k][0], r.ci[k][1]}; double lo = Math.min(e[1] * value, e[2] * value), hi = Math.max(e[1] * value, e[2] * value);
        p.effect = e; p.total = new double[] {N * e[0], N * e[1], N * e[2]}; p.net = new double[] {N * (e[0] * value - cost), N * (lo - cost), N * (hi - cost)};
        p.bcr = new double[] {e[0] * value / cost, lo / cost, hi / cost}; p.breakeven = cost / value; p.people = N; p.level = r.level; return p;
    }
    public String summary() {
        StringBuilder s = new StringBuilder(njava.Out.title(String.format(Locale.ROOT, "Policy summary for %s people (%d%% interval)", Effects.g(people), Math.round(100 * level)))).append('\n');
        s.append(njava.Out.kv("Effect per person", String.format(Locale.ROOT, "%.4g  [%.4g, %.4g]", effect[0], effect[1], effect[2]))).append('\n');
        s.append(njava.Out.kv("Total impact", String.format(Locale.ROOT, "%.5g  [%.5g, %.5g]", total[0], total[1], total[2]))).append('\n');
        s.append(njava.Out.kv("Net benefit", String.format(Locale.ROOT, "%.5g  [%.5g, %.5g]", net[0], net[1], net[2]))).append('\n');
        s.append(njava.Out.kv("Benefit-cost ratio", String.format(Locale.ROOT, "%.4g  [%.4g, %.4g]", bcr[0], bcr[1], bcr[2]))).append('\n');
        s.append(njava.Out.kv("Break-even effect", String.format(Locale.ROOT, "%.4g", breakeven)));
        return njava.Out.fit(s);
    }
    public void show() { System.out.println(summary()); }
    @Override public String toString() { return summary(); }
}
