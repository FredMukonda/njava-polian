package njava.polian;

import java.util.*;

/** Path diagrams (directed acyclic graphs): d-separation, paths, adjustment sets, bias and instruments (sp_dag ...). */
public final class Dag {
    public final String[] names; public final int[][] A; public final boolean[] hidden;

    private Dag(String[] names, int[][] A, boolean[] hidden) { this.names = names; this.A = A; this.hidden = hidden; }

    /** Parse "IQ -> EDU; IQ -> INC; EDU -> INC"; hidden variables are unobserved. */
    public static Dag of(String spec, String... hidden) {
        if (hidden.length == 1 && hidden[0] != null && hidden[0].trim().contains(" ")) hidden = hidden[0].trim().split("\\s+");
        String s = spec.replace(",", ";").replace(" ", "").replace("\n", ";");
        if (s.contains("<->")) throw new IllegalArgumentException("PoliAn dag: two-way arrows are not allowed. Add an unobserved common cause instead.");
        List<String> nm = new ArrayList<>(); List<int[]> E = new ArrayList<>();
        for (String st : s.split(";")) {
            if (st.isEmpty()) continue;
            String[] t = st.replace("->", " > ").replace("<-", " < ").trim().split("\\s+");
            if (t.length % 2 == 0) throw new IllegalArgumentException("PoliAn dag: cannot read: " + st);
            for (int j = 0; j < t.length; j += 2) if (!nm.contains(t[j])) nm.add(t[j]);
            for (int j = 1; j < t.length - 1; j += 2) {
                int a = nm.indexOf(t[j - 1]), b = nm.indexOf(t[j + 1]);
                if (t[j].equals(">")) E.add(new int[] {a, b}); else if (t[j].equals("<")) E.add(new int[] {b, a}); else throw new IllegalArgumentException("PoliAn dag: cannot read: " + st);
            }
        }
        int n = nm.size(); int[][] A = new int[n][n]; for (int[] e : E) A[e[0]][e[1]] = 1;
        int[][] R = reach(A); for (int i = 0; i < n; i++) if (R[i][i] > 0) throw new IllegalArgumentException("PoliAn dag: the diagram contains a cycle.");
        boolean[] h = new boolean[n];
        for (String v : hidden) { if (v == null || v.isEmpty()) continue; int a = nm.indexOf(v); if (a < 0) throw new IllegalArgumentException("PoliAn dag: unknown variable " + v); h[a] = true; }
        return new Dag(nm.toArray(new String[0]), A, h);
    }

    static int[][] reach(int[][] A) {
        int n = A.length; int[][] R = new int[n][]; for (int i = 0; i < n; i++) R[i] = A[i].clone();
        for (int k = 0; k < n; k++) for (int i = 0; i < n; i++) if (R[i][k] > 0) for (int j = 0; j < n; j++) if (R[k][j] > 0) R[i][j] = 1;
        return R;
    }
    static List<int[]> paths(int[][] A, int x, int y) {
        int n = A.length; List<int[]> P = new ArrayList<>(); Deque<int[]> Q = new ArrayDeque<>(); Q.push(new int[] {x});
        while (!Q.isEmpty()) {
            int[] p = Q.pop(); int v = p[p.length - 1];
            if (v == y) P.add(p);
            else for (int j = n - 1; j >= 0; j--) if ((A[v][j] + A[j][v]) > 0) { boolean in = false; for (int q : p) if (q == j) { in = true; break; } if (!in) { int[] np = Arrays.copyOf(p, p.length + 1); np[p.length] = j; Q.push(np); } }
            if (P.size() > 5000) throw new IllegalArgumentException("PoliAn: too many paths in the diagram.");
        }
        // Scipoly explores the newest path first with neighbours pushed in reverse, so the lowest-numbered neighbour comes first
        return P;
    }
    /** {open (1/0), colliders...} */
    static boolean open(int[][] A, int[][] R, int[] p, Set<Integer> Z, List<Integer> col) {
        boolean o = true;
        for (int i = 1; i < p.length - 1; i++) {
            int v = p[i];
            if (A[p[i - 1]][v] > 0 && A[p[i + 1]][v] > 0) {
                col.add(v); boolean hit = Z.contains(v); for (int j = 0; j < A.length && !hit; j++) if (R[v][j] > 0 && Z.contains(j)) hit = true;
                if (!hit) o = false;
            } else if (Z.contains(v)) o = false;
        }
        return o;
    }
    static boolean dsep(int[][] A, int x, int y, Set<Integer> Z) {
        int[][] R = reach(A); for (int[] p : paths(A, x, y)) if (open(A, R, p, Z, new ArrayList<>())) return false; return true;
    }
    int idx(String v) { for (int i = 0; i < names.length; i++) if (names[i].equals(v)) return i; throw new IllegalArgumentException("PoliAn: unknown variable " + v); }
    Set<Integer> idx(String[] Z) { Set<Integer> s = new LinkedHashSet<>(); if (Z != null) for (String z : Z) if (z != null && !z.isEmpty()) s.add(idx(z)); return s; }
    static String[] split(String... Z) { if (Z == null) return new String[0]; List<String> o = new ArrayList<>(); for (String z : Z) if (z != null) for (String t : z.trim().split("[\\s,]+")) if (!t.isEmpty()) o.add(t); return o.toArray(new String[0]); }

    /** True when every path between x and y is blocked given Z. */
    public boolean dsep(String x, String y, String... Z) { return dsep(A, idx(x), idx(y), idx(split(Z))); }

    /** Paths between two variables with their type and whether they are open. */
    public static final class Paths {
        public String x, y, given; public List<String> path = new ArrayList<>(), type = new ArrayList<>(); public List<Boolean> open = new ArrayList<>();
        public String summary() {
            StringBuilder s = new StringBuilder("Paths from " + x + " to " + y + ", controlling for " + given + "\n");
            for (int i = 0; i < path.size(); i++) s.append(String.format(Locale.ROOT, "  %-12s %-8s %s%n", type.get(i), open.get(i) ? "OPEN" : "blocked", path.get(i)));
            if (path.isEmpty()) s.append("  none\n"); return s.toString().stripTrailing();
        }
        public void show() { System.out.println(summary()); }
        @Override public String toString() { return summary(); }
    }
    public Paths paths(String x, String y, String... Z) {
        String[] zz = split(Z); int ix = idx(x), iy = idx(y); Set<Integer> iz = idx(zz); int[][] R = reach(A); Paths P = new Paths(); P.x = x; P.y = y; P.given = zz.length == 0 ? "nothing" : String.join(", ", zz);
        for (int[] p : paths(A, ix, iy)) {
            StringBuilder s = new StringBuilder(names[p[0]]); int f = 0, b = 0;
            for (int j = 1; j < p.length; j++) { if (A[p[j - 1]][p[j]] > 0) { s.append(" -> "); f++; } else { s.append(" <- "); b++; } s.append(names[p[j]]); }
            List<Integer> col = new ArrayList<>(); boolean o = open(A, R, p, iz, col);
            String t = b == 0 ? "causal" : !col.isEmpty() ? "collider" : f == 0 ? "reverse" : "confounding";
            P.path.add(s.toString()); P.type.add(t); P.open.add(o);
        }
        return P;
    }

    /** Minimal back-door adjustment sets (observed variables not affected by x); empty list = no set works. */
    public List<String[]> adjust(String x, String y) {
        int ix = idx(x), iy = idx(y), n = A.length; int[][] R = reach(A); if (R[iy][ix] > 0) throw new IllegalArgumentException("PoliAn dag adjust: y causes x in this diagram.");
        int[][] B = new int[n][]; for (int i = 0; i < n; i++) B[i] = A[i].clone(); Arrays.fill(B[ix], 0);
        List<Integer> c = new ArrayList<>(); for (int j = 0; j < n; j++) if (!hidden[j] && R[ix][j] == 0 && j != ix && j != iy) c.add(j); int m = c.size();
        if (m > 15) throw new IllegalArgumentException("PoliAn dag adjust: more than 15 candidate controls.");
        List<String[]> S = new ArrayList<>(); List<int[]> F = new ArrayList<>();
        int N = 1 << m; int[][] bits = new int[N][m]; int[] sz = new int[N]; for (int q = 0; q < N; q++) for (int j = 0; j < m; j++) { bits[q][j] = (q >> j) & 1; sz[q] += bits[q][j]; }
        Integer[] ord = new Integer[N]; for (int i = 0; i < N; i++) ord[i] = i; Arrays.sort(ord, Comparator.comparingInt(i -> sz[i]));
        for (int i : ord) {
            int[] v = bits[i]; boolean sup = false; for (int[] f : F) { boolean ge = true; for (int j = 0; j < m; j++) if (v[j] < f[j]) ge = false; if (ge) sup = true; }
            if (m == 0 && !S.isEmpty()) sup = true;
            if (sup) continue;
            Set<Integer> Z = new LinkedHashSet<>(); for (int j = 0; j < m; j++) if (v[j] == 1) Z.add(c.get(j));
            if (dsep(B, ix, iy, Z)) { if (m > 0) F.add(v); S.add(Z.stream().map(j -> names[j]).toArray(String[]::new)); if (Z.isEmpty()) break; }
        }
        return S;
    }
    public String adjustText(String x, String y) {
        List<String[]> S = adjust(x, y); StringBuilder s = new StringBuilder("Effect of " + x + " on " + y + ": ");
        if (S.isEmpty()) s.append("no observed set of controls removes the bias.");
        else { s.append("control for one of these sets"); for (String[] z : S) s.append("\n  { ").append(z.length == 0 ? "(nothing)" : String.join(", ", z)).append(" }"); }
        return s.toString();
    }

    /** Bias diagnosis of a set of controls. */
    public static final class Bias {
        public boolean confounding, overcontrol, selection, ok; public String text;
        public String summary() { return text; } public void show() { System.out.println(text); } @Override public String toString() { return text; }
    }
    public Bias bias(String x, String y, String... Z) {
        String[] zz = split(Z); int ix = idx(x), iy = idx(y); Set<Integer> iz = idx(zz); int[][] R = reach(A); Bias b = new Bias(); List<Integer> med = new ArrayList<>();
        for (int[] p : paths(A, ix, iy)) {
            boolean fw = true; for (int j = 1; j < p.length; j++) if (A[p[j - 1]][p[j]] == 0) fw = false;
            List<Integer> col = new ArrayList<>(); boolean o = open(A, R, p, iz, col);
            if (fw) { for (int j = 1; j < p.length - 1; j++) med.add(p[j]); }
            else if (o) { if (!col.isEmpty()) b.selection = true; else b.confounding = true; }
        }
        for (int v : iz) { if (med.contains(v)) b.overcontrol = true; for (int m : med) if (R[m][v] > 0) b.overcontrol = true; if (R[iy][v] > 0 || v == iy) b.selection = true; }
        b.ok = !(b.confounding || b.overcontrol || b.selection);
        StringBuilder s = new StringBuilder(x + " -> " + y + ", controlling for " + (zz.length == 0 ? "nothing" : String.join(", ", zz)) + ":");
        if (b.confounding) s.append("\n  Confounding bias: a confounding path is still open.");
        if (b.overcontrol) s.append("\n  Overcontrol bias: a control lies on (or after) a causal path.");
        if (b.selection) s.append("\n  Endogenous selection bias: a control opens a collider path.");
        if (b.ok) s.append("\n  No bias according to this diagram.");
        b.text = s.toString(); return b;
    }

    /** Valid instruments: related to x and reaching y only through x. */
    public String[] instruments(String x, String y, String... Z) {
        String[] zz = split(Z); int ix = idx(x), iy = idx(y); Set<Integer> iz = idx(zz); int n = A.length; int[][] B = new int[n][]; for (int i = 0; i < n; i++) B[i] = A[i].clone(); Arrays.fill(B[ix], 0);
        int[][] R = reach(A); List<String> I = new ArrayList<>();
        for (int v = 0; v < n; v++) if (v != ix && v != iy && !iz.contains(v) && !hidden[v] && R[ix][v] == 0) if (!dsep(A, v, ix, iz) && dsep(B, v, iy, iz)) I.add(names[v]);
        return I.toArray(new String[0]);
    }

    public String summary() {
        StringBuilder s = new StringBuilder("Path diagram with " + names.length + " variables:");
        for (int i = 0; i < names.length; i++) for (int j = 0; j < names.length; j++) if (A[i][j] > 0) s.append("\n  ").append(names[i]).append(" -> ").append(names[j]);
        List<String> h = new ArrayList<>(); for (int i = 0; i < names.length; i++) if (hidden[i]) h.add(names[i]);
        if (!h.isEmpty()) s.append("\nUnobserved: ").append(String.join(", ", h)); return s.toString();
    }
    public void show() { System.out.println(summary()); }
    @Override public String toString() { return summary(); }
}
