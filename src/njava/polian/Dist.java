package njava.polian;

import org.hipparchus.special.Beta;
import org.hipparchus.special.Erf;
import org.hipparchus.special.Gamma;
import org.hipparchus.distribution.continuous.NormalDistribution;
import org.hipparchus.distribution.continuous.TDistribution;
import org.hipparchus.distribution.continuous.ChiSquaredDistribution;

/** Distribution functions with accurate upper tails. */
public final class Dist {
    private Dist() {}
    private static final NormalDistribution N = new NormalDistribution(0, 1);

    public static double pnorm(double x) { return 0.5 * Erf.erfc(-x / Math.sqrt(2)); }
    /** Upper tail P(Z > x). */
    public static double qnormUpper(double x) { return 0.5 * Erf.erfc(x / Math.sqrt(2)); }
    public static double dnorm(double x) { return Math.exp(-0.5 * x * x) / Math.sqrt(2 * Math.PI); }
    public static double invnorm(double p) { return N.inverseCumulativeProbability(p); }
    public static double lnpnorm(double x) {
        if (x >= -30) return Math.log(pnorm(x));
        return -0.5 * x * x - Math.log(-x) - 0.5 * Math.log(2 * Math.PI) + Math.log(1 - 1 / (x * x));
    }
    /** Upper tail of Student t: P(T > t), t >= 0. */
    public static double tUpper(double t, double df) {
        if (Double.isInfinite(df)) return qnormUpper(t);
        if (t < 0) return 1 - tUpper(-t, df);
        return 0.5 * Beta.regularizedBeta(df / (df + t * t), df / 2, 0.5);
    }
    public static double tcrit(double level, double df) {
        double a = (1 - level) / 2;
        if (Double.isInfinite(df)) return N.inverseCumulativeProbability(1 - a);
        return new TDistribution(df).inverseCumulativeProbability(1 - a);
    }
    /** Two-sided p-value for t (normal when df is infinite); NaN stays NaN. */
    public static double pval(double t, double df) {
        if (Double.isNaN(t) || Double.isInfinite(t)) return Double.NaN;
        return 2 * tUpper(Math.abs(t), df);
    }
    public static double chi2Upper(double x, double k) { if (x <= 0) return 1; return Gamma.regularizedGammaQ(k / 2, x / 2); }
    public static double chi2Inv(double p, double k) { return new ChiSquaredDistribution(k).inverseCumulativeProbability(p); }
    public static double fUpper(double x, double d1, double d2) {
        if (x <= 0) return 1;
        if (Double.isInfinite(d2)) return chi2Upper(x * d1, d1);
        return Beta.regularizedBeta(d2 / (d2 + d1 * x), d2 / 2, d1 / 2);
    }
}
