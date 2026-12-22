package njava.polian;

import java.util.*;

/** Options for PoliAn estimators, like a Scilab struct: Opts.of("vce", "hc1", "lags", 4). */
public final class Opts {
    final Map<String, Object> map = new LinkedHashMap<>();

    public static Opts of(Object... kv) {
        Opts o = new Opts();
        if (kv.length % 2 != 0) throw new IllegalArgumentException("PoliAn: options come in pairs, name then value.");
        for (int i = 0; i < kv.length; i += 2) o.map.put(String.valueOf(kv[i]).toLowerCase(Locale.ROOT), kv[i + 1]);
        return o;
    }
    public static Opts none() { return new Opts(); }
    static Opts or(Opts o) { return o == null ? new Opts() : o; }

    public Opts set(String k, Object v) { map.put(k.toLowerCase(Locale.ROOT), v); return this; }
    public Opts copy() { Opts o = new Opts(); o.map.putAll(map); return o; }
    public Opts without(String k) { Opts o = copy(); o.map.remove(k.toLowerCase(Locale.ROOT)); return o; }
    public boolean has(String k) { return map.containsKey(k.toLowerCase(Locale.ROOT)) && map.get(k.toLowerCase(Locale.ROOT)) != null; }
    public Object get(String k) { return map.get(k.toLowerCase(Locale.ROOT)); }

    public String str(String k, String d) { Object v = get(k); return v == null ? d : String.valueOf(v).toLowerCase(Locale.ROOT); }
    public double dbl(String k, double d) { Object v = get(k); return v == null ? d : ((Number) v).doubleValue(); }
    public int integer(String k, int d) { Object v = get(k); return v == null ? d : ((Number) v).intValue(); }
    public boolean bool(String k, boolean d) { Object v = get(k); return v == null ? d : (Boolean) v; }
    public double[] vec(String k) {
        Object v = get(k); if (v == null) return null;
        if (v instanceof double[] a) return a;
        if (v instanceof int[] a) return Arrays.stream(a).asDoubleStream().toArray();
        if (v instanceof double[][] a) return M.col(a, 0);
        if (v instanceof Number x) return new double[] {x.doubleValue()};
        if (v instanceof boolean[] b) return M.b01(b);
        throw new IllegalArgumentException("PoliAn: option " + k + " must be numbers.");
    }
    public double[][] mat(String k) {
        Object v = get(k); if (v == null) return null;
        if (v instanceof double[][] a) return a;
        return M.column(vec(k));
    }
    public String[] names(String k) {
        Object v = get(k); if (v == null) return null;
        if (v instanceof String[] a) return a;
        if (v instanceof List<?> l) return l.stream().map(String::valueOf).toArray(String[]::new);
        return String.valueOf(v).trim().split("\\s+");
    }
    @Override public String toString() { return "Opts" + map.keySet(); }
}
