package njava.polian;

import java.io.File;
import java.time.LocalDate;
import java.util.*;
import njava.Plot;

/** The skeleton of a full paper in Word (RTF) and LaTeX, with the tables, graphs, model, assumptions and references (Scipoly's paper). */
public final class Paper {
    private Paper() {}

    /** The textbook model: name, equations, meaning of the symbols, assumptions, references. */
    public record Method(String name, String[] eq, String tx, String[] as, String[] ref) {}

    static final String CI = "Conditional independence: given X, treatment does not depend on the potential outcomes.", CS = "Common support: units with the same X can be treated or untreated.",
        NA = "No anticipation: the policy had no effect before it started.", OT = "X is unrelated to omitted factors that affect the outcome.";
    static String[] a(String... s) { return s; }

    public static Method method(String cmd) {
        return switch (cmd) {
            case "did" -> new Method("Difference-in-differences", a("Y_{it} = \\beta_0 + \\beta_1 Treated_i + \\beta_2 Post_t + \\beta_3 (Treated_i \\times Post_t) + u_{it}"),
                "Y is the outcome, Treated equals 1 for units exposed to the policy and Post equals 1 from the start of the policy. The coefficient on the interaction is the difference-in-differences estimate of the effect.",
                a("Parallel trends: without the policy, the treated and control groups would have followed the same path.", NA, "No spillovers: the policy did not affect the control group.", "Stable composition: the units in each group did not change because of the policy."), a("angrist", "bertrand", "card"));
            case "ddd" -> new Method("Triple difference", a("Y_{it} = \\beta_0 + \\beta_1 D_i + \\beta_2 T_t + \\beta_3 G_i + \\beta_4 (D_i \\times T_t) + \\beta_5 (D_i \\times G_i) + \\beta_6 (T_t \\times G_i) + \\beta_7 (D_i \\times T_t \\times G_i) + u_{it}"),
                "D marks the treated area, T the period of the policy and G the eligible group. The coefficient on the triple interaction is the effect.", a("Any difference in trends between the areas is the same for the eligible and the other group.", NA, "No spillovers between the groups."), a("angrist", "wooldridge"));
            case "event" -> new Method("Event study", a("Y_{it} = \\alpha_i + \\lambda_t + \\Sigma_{k \\ne -1} \\delta_k D_{it}^{k} + u_{it}"),
                "The first two terms are unit and period effects, and D equals 1 when unit i is k periods from the start of its treatment. The period before the start is the reference.",
                a("Parallel trends: without the policy, treated and untreated units would have followed the same path.", NA, "The effect follows the same path in units treated at different times."), a("angrist", "bertrand"));
            case "psm" -> new Method("Propensity score matching", a("P(X_i) = Pr(D_i = 1 | X_i)", "ATT = E[Y_{1i} - Y_{0i} | D_i = 1]"),
                "D equals 1 for treated units, X contains the covariates measured before the treatment, and P(X) is the propensity score, estimated by logit. Each treated unit is compared with untreated units that have a similar score.", a(CI, CS, "No spillovers between units."), a("rosenbaum", "angrist"));
            case "nnmatch" -> new Method("Nearest-neighbour matching", a("ATT = E[Y_{1i} - Y_{0i} | D_i = 1]"), "D equals 1 for treated units. Each treated unit is compared with the untreated units that have the closest covariates X.", a(CI, CS), a("rosenbaum", "wooldridge"));
            case "ate" -> new Method("Average treatment effect", a("ATE = E[Y_{1i} - Y_{0i}]"), "The two terms are the potential outcomes with and without the treatment.", a(CI, CS), a("rosenbaum", "wooldridge"));
            case "stratify" -> new Method("Stratification", a("ATE = \\Sigma_g (N_g / N) (E[Y_i | D_i = 1, g] - E[Y_i | D_i = 0, g])"), "The effect is computed within each group g and weighted by the size of the group.", a("Within a group, treatment does not depend on the potential outcomes.", "Every group has treated and untreated units."), a("angrist"));
            case "iv" -> new Method("Instrumental variables", a("X_i = \\pi_0 + \\pi_1 Z_i + \\pi_2 W_i + v_i", "Y_i = \\beta_0 + \\beta_1 X_i + \\beta_2 W_i + u_i"),
                "Y is the outcome, X the endogenous variable, Z the instrument and W the control variables. The first equation is the first stage. The model is estimated by two-stage least squares.",
                a("Relevance: the instrument affects the endogenous variable.", "Exogeneity: the instrument is as good as randomly assigned, given the controls.", "Exclusion: the instrument affects the outcome only through the endogenous variable.", "Monotonicity: the instrument moves all units in the same direction (for a local average treatment effect)."), a("air", "stockyogo", "angrist"));
            case "rdd" -> new Method("Regression discontinuity", a("Y_i = \\alpha + \\tau D_i + \\beta_1 (X_i - c) + \\beta_2 D_i (X_i - c) + u_i"),
                "X is the running variable, c the cutoff and D the treatment, which changes at the cutoff. The coefficient on D is the effect at the cutoff.",
                a("Continuity: without the treatment, the mean outcome would be continuous at the cutoff.", "No manipulation: units cannot choose precisely on which side of the cutoff they are.", "No other policy changes at the same cutoff."), a("imbens", "mccrary"));
            case "scm" -> new Method("Synthetic control", a("\\tau_t = Y_{1t} - \\Sigma_j w_j Y_{jt}"),
                "Unit 1 is the treated unit, and the weights w of the donor units are not negative and sum to 1. They are chosen so that the synthetic unit resembles the treated unit before the policy.",
                a("The synthetic unit follows the treated unit closely before the policy.", "The policy did not affect the donor units.", NA, "No other event changed the outcome of the treated unit at the same time."), a("abadie"));
            case "its" -> new Method("Interrupted time series", a("Y_t = \\beta_0 + \\beta_1 Time_t + \\beta_2 Post_t + \\beta_3 TimeAfter_t + e_t"),
                "Time counts the periods, Post equals 1 from the start of the policy and TimeAfter counts the periods since the start. The last two coefficients are the change in level and the change in trend.",
                a("Without the policy, the earlier trend would have continued.", "No other event changed the outcome at the same time.", "The standard errors allow for autocorrelation where it is present."), a("bernal"));
            case "fe" -> new Method("Fixed effects", a("Y_{it} = \\alpha_i + \\beta X_{it} + u_{it}"), "The first term contains everything about unit i that does not change over time.", a("Strict exogeneity: the error term is unrelated to X in every period, given the unit effect.", "X varies over time within units."), a("wooldridge", "angrist"));
            case "re" -> new Method("Random effects", a("Y_{it} = \\beta_0 + \\beta X_{it} + a_i + u_{it}"), "The term a is the effect of unit i.", a("The unit effect is unrelated to X.", "Strict exogeneity: the error term is unrelated to X in every period."), a("wooldridge", "hausman"));
            case "fd" -> new Method("First differences", a("\\Delta Y_{it} = \\beta \\Delta X_{it} + \\Delta u_{it}"), "Differences between periods remove everything about unit i that does not change over time.", a("The change in the error term is unrelated to the change in X.", "X varies over time within units."), a("wooldridge"));
            case "logit" -> new Method("Logit model", a("Pr(Y_i = 1 | X_i) = exp(X_i \\beta) / (1 + exp(X_i \\beta))"), "Y equals 0 or 1 and X contains the explanatory variables. The model is estimated by maximum likelihood.", a("The probability has the logistic form.", OT, "The observations are independent."), a("wooldridge"));
            case "probit" -> new Method("Probit model", a("Pr(Y_i = 1 | X_i) = \\Phi(X_i \\beta)"), "Y equals 0 or 1, X contains the explanatory variables and the function is the standard normal distribution. The model is estimated by maximum likelihood.", a("The latent error term is normal.", OT, "The observations are independent."), a("wooldridge"));
            case "ttest" -> new Method("Comparison of two means", a("t = (m_1 - m_0) / (s_1^{2} / n_1 + s_0^{2} / n_0)^{1/2}"), "The symbols m, s and n are the mean, the standard deviation and the number of observations of each group.", a("The observations are independent.", "For a causal reading: the groups are comparable apart from the treatment."), a("angrist"));
            case "heckman" -> new Method("Sample selection model", a("Y_i = X_i \\beta + u_i,   observed if S_i = 1", "S_i = 1 if Z_i \\gamma + v_i > 0"), "The second equation describes which outcomes are observed.", a("The two error terms are jointly normal.", "At least one variable in Z affects selection but not the outcome."), a("heckman", "wooldridge"));
            case "etregress" -> new Method("Endogenous treatment model", a("Y_i = X_i \\beta + \\delta D_i + u_i", "D_i = 1 if Z_i \\gamma + v_i > 0"), "The second equation describes who receives the treatment D.", a("The two error terms are jointly normal.", "At least one variable in Z affects the treatment but not the outcome."), a("heckman", "wooldridge"));
            case "esr" -> new Method("Endogenous switching regression", a("Y_{1i} = X_i \\beta_1 + e_{1i}   if D_i = 1", "Y_{0i} = X_i \\beta_0 + e_{0i}   if D_i = 0", "D_i = 1 if Z_i \\gamma + u_i > 0", "ATT = E[Y_{1i} - Y_{0i} | D_i = 1]", "ATU = E[Y_{1i} - Y_{0i} | D_i = 0]"), "Each group has its own outcome equation, and the third equation describes who is in which group. The error terms of the outcome equations may be correlated with the error term u, which corrects for selection on unobserved factors.",
                a("The three error terms are jointly normal.", "At least one variable in Z affects the group but not the outcome.", "The outcome of one person does not depend on the group of another."), a("maddala", "lokshin", "heckman"));
            case "reg" -> new Method("Linear regression", a("Y_i = \\beta_0 + \\beta_1 X_i + u_i"), "Y is the outcome, X contains the explanatory variables and u is the error term.",
                a("Linearity: the model is linear in the parameters.", "Exogeneity: the error term has mean zero given X, so no omitted factor is related to X.", "No perfect collinearity between the variables in X.", "Constant error variance, or robust standard errors."), a("wooldridge", "angrist"));
            default -> new Method("Empirical model", a("Y_i = \\beta_0 + \\beta_1 X_i + u_i"), "Y is the outcome, X contains the explanatory variables and u is the error term.", a("The error term has mean zero given X.", "The observations are independent, or the standard errors allow for dependence."), a("wooldridge"));
        };
    }

    public static String ref(String k) {
        return switch (k) {
            case "abadie" -> "Abadie, A., Diamond, A. and Hainmueller, J. (2010). Synthetic control methods for comparative case studies: Estimating the effect of California's tobacco control program. Journal of the American Statistical Association, 105(490), 493-505.";
            case "air" -> "Angrist, J. D., Imbens, G. W. and Rubin, D. B. (1996). Identification of causal effects using instrumental variables. Journal of the American Statistical Association, 91(434), 444-455.";
            case "angrist" -> "Angrist, J. D. and Pischke, J.-S. (2009). Mostly Harmless Econometrics: An Empiricist's Companion. Princeton University Press.";
            case "bernal" -> "Bernal, J. L., Cummins, S. and Gasparrini, A. (2017). Interrupted time series regression for the evaluation of public health interventions: a tutorial. International Journal of Epidemiology, 46(1), 348-355.";
            case "bertrand" -> "Bertrand, M., Duflo, E. and Mullainathan, S. (2004). How much should we trust differences-in-differences estimates? Quarterly Journal of Economics, 119(1), 249-275.";
            case "card" -> "Card, D. and Krueger, A. B. (1994). Minimum wages and employment: A case study of the fast-food industry in New Jersey and Pennsylvania. American Economic Review, 84(4), 772-793.";
            case "hausman" -> "Hausman, J. A. (1978). Specification tests in econometrics. Econometrica, 46(6), 1251-1271.";
            case "heckman" -> "Heckman, J. J. (1979). Sample selection bias as a specification error. Econometrica, 47(1), 153-161.";
            case "imbens" -> "Imbens, G. W. and Lemieux, T. (2008). Regression discontinuity designs: A guide to practice. Journal of Econometrics, 142(2), 615-635.";
            case "lokshin" -> "Lokshin, M. and Sajaia, Z. (2004). Maximum likelihood estimation of endogenous switching regression models. Stata Journal, 4(3), 282-289.";
            case "maddala" -> "Maddala, G. S. (1983). Limited-Dependent and Qualitative Variables in Econometrics. Cambridge University Press.";
            case "mccrary" -> "McCrary, J. (2008). Manipulation of the running variable in the regression discontinuity design: A density test. Journal of Econometrics, 142(2), 698-714.";
            case "rosenbaum" -> "Rosenbaum, P. R. and Rubin, D. B. (1983). The central role of the propensity score in observational studies for causal effects. Biometrika, 70(1), 41-55.";
            case "stockyogo" -> "Stock, J. H. and Yogo, M. (2005). Testing for weak instruments in linear IV regression. In D. W. K. Andrews and J. H. Stock (Eds.), Identification and Inference for Econometric Models. Cambridge University Press.";
            case "wooldridge" -> "Wooldridge, J. M. (2010). Econometric Analysis of Cross Section and Panel Data (2nd ed.). MIT Press.";
            default -> "";
        };
    }

    // ------------------------------------------------------------------ equations
    static final String[][] G = {{"\\alpha", "945"}, {"\\beta", "946"}, {"\\gamma", "947"}, {"\\delta", "948"}, {"\\Delta", "916"}, {"\\lambda", "955"}, {"\\pi", "960"}, {"\\tau", "964"}, {"\\Phi", "934"}, {"\\Sigma", "8721"}, {"\\times", "215"}, {"\\ne", "8800"}};
    /** An equation for Word: Greek letters, subscripts and superscripts. */
    static String eqrt(String x) {
        StringBuilder s = new StringBuilder(); int n = x.length(), i = 0; String md = "";
        while (i < n) {
            char c = x.charAt(i); String t;
            if (c == '_' || c == '^') { md = c == '^' ? "{\\super " : "{\\sub "; i++; if (i < n && x.charAt(i) == '{') { s.append(md); md = ""; i++; } continue; }
            else if (c == '}') { s.append('}'); i++; continue; }
            else if (c == '\\') {
                int g = -1, L = 0; for (int j = 0; j < G.length; j++) if (x.startsWith(G[j][0], i) && G[j][0].length() > L && !(i + G[j][0].length() < n && Character.isLetter(x.charAt(i + G[j][0].length())))) { g = j; L = G[j][0].length(); }
                if (g < 0) { t = "\\\\"; i++; } else { t = "\\u" + G[g][1] + "?"; i += L; if (i + 1 < n && x.charAt(i) == ' ' && !G[g][0].equals("\\times") && !G[g][0].equals("\\ne") && "\\XYDuP".indexOf(x.charAt(i + 1)) >= 0) i++; }
            } else if (c == '-') { t = "\\u8722?"; i++; } else { t = String.valueOf(c); i++; }
            if (!md.isEmpty()) { t = md + t + "}"; md = ""; } s.append(t);
        }
        return s.toString();
    }
    /** An equation for LaTeX. */
    static String eqtx(String x) {
        String s = x.replace("   if ", ",\\quad \\text{if } ").replace("\\Sigma", "\\sum").replace("TimeAfter", "@@"); for (String c : new String[] {"Time", "Treated", "Post", "ATT", "ATU", "ATE", "Pr", "exp"}) s = s.replace(c, "\\mathrm{" + c + "}");
        s = s.replace("@@", "\\mathrm{TimeAfter}"); s = s.replace(",   observed if ", ",\\quad \\text{observed if } ").replace(" 1 if ", " 1 \\text{ if } ").replace(" | ", " \\mid "); return s;
    }
    static String low(String s) { return s.startsWith("IV") ? s : Character.toLowerCase(s.charAt(0)) + s.substring(1); }

    /** The descriptive statistics as a journal table. */
    static Journal statsTable(List<Object[]> S) {
        Journal P = new Journal("Descriptive statistics", ""); List<String[]> C = new ArrayList<>(); C.add(new String[] {"Variable", "Observations", "Mean", "Std. dev.", "Minimum", "Maximum"});
        for (Object[] r : S) {
            double[] q = new double[5]; for (int j = 0; j < 5; j++) q[j] = ((Number) r[j + 1]).doubleValue(); boolean yr = q[3] > 1800 && q[4] < 2200 && q[3] == Math.rint(q[3]) && q[4] == Math.rint(q[4]);
            String[] c = new String[6]; c[0] = Journal.nm((String) r[0]); c[1] = Journal.f(q[0], 1e6);
            for (int j = 1; j < 5; j++) { double x = q[j]; c[j + 1] = yr ? Journal.g(Math.round(10 * x) / 10.0) : j > 2 && x == Math.rint(x) && Math.abs(x) < 1e9 ? Journal.f(x, 1e6) : Journal.f(x, q[2]); }
            C.add(c);
        }
        P.add("", C, "l", "c", "c", "c", "c", "c"); return P;
    }

    /** Writes the paper; opts are "title", "...", "author", "...", "institution", "...". */
    public static String write(List<Study> M, String file, String... opts) {
        Map<String, String> o = new HashMap<>(); for (String k : new String[] {"title", "author", "institution"}) o.put(k, "");
        for (int i = 0; i + 1 < opts.length; i += 2) o.put(opts[i].toLowerCase(Locale.ROOT), opts[i + 1]);
        String f = file == null || file.isBlank() ? M.get(0).cmd + "_paper" : file; String e = f.toLowerCase(Locale.ROOT); boolean rtf = true, tex = true;
        if (e.endsWith(".tex")) { rtf = false; f = f.substring(0, f.length() - 4); } else for (String x : new String[] {".rtf", ".docx", ".doc"}) if (e.endsWith(x)) { tex = false; f = f.substring(0, f.length() - x.length()); break; }
        File ff = new File(f); f = new File(ff.getAbsoluteFile().getParentFile(), ff.getName().replace(' ', '_')).getPath();
        String g = f; int k = 1; while (new File(g + ".rtf").exists() || new File(g + ".tex").exists()) { k++; g = f + "_" + k; } f = g;   // a paper the student has edited is never overwritten
        List<String[]> B = new ArrayList<>(); List<Journal> T = new ArrayList<>(); List<Object[]> H = new ArrayList<>(); List<String> nm = new ArrayList<>(); List<String> rf = new ArrayList<>();
        for (Study s : M) { Method q = method(s.cmd); if (!nm.contains(low(q.name))) nm.add(low(q.name)); rf.addAll(List.of(q.ref)); }
        B.add(b("abs", "State the question in one sentence. Name the policy or the treatment, the country and the period. Describe the data and the method. Give the main result with its size and unit. End with the policy message. (150 to 250 words)"));
        B.add(b("key", String.join(", ", nm) + ", "));
        B.add(b("h1", "Introduction")); B.add(b("todo", "The problem: describe the policy issue and why it matters, with one or two facts and their sources.")); B.add(b("todo", "The question: state the research question and the objectives of the study."));
        B.add(b("todo", "What is known and what is missing: two or three sentences on earlier studies.")); B.add(b("todo", "The contribution: say what this paper adds."));
        B.add(b("p", "The rest of the paper is organised as follows. Section 2 reviews the literature, Section 3 describes the data, Section 4 sets out the method, Section 5 presents the results, Section 6 discusses them and Section 7 concludes."));
        B.add(b("h1", "Literature review")); B.add(b("todo", "Theory: explain how the policy or the treatment could affect the outcome.")); B.add(b("todo", "Evidence: summarise earlier studies by theme, with their data, methods and findings.")); B.add(b("todo", "Gap and hypotheses: state what remains unknown and the hypotheses that you test."));
        B.add(b("h1", "Data")); B.add(b("todo", "Source: name the data set, who collected it, when, and how the sample was drawn.")); B.add(b("todo", "Variables: define the outcome, the treatment and the control variables, with their units.")); B.add(b("todo", "Sample: explain which observations were dropped and why."));
        Set<String> seen = new HashSet<>();
        for (Study s : M) if (!s.stats.isEmpty()) { StringBuilder v = new StringBuilder(); for (Object[] r : s.stats) v.append(r[0]).append(';'); if (seen.add(v.toString())) { T.add(statsTable(s.stats)); B.add(b("p", "Table " + T.size() + " presents descriptive statistics of the variables.")); B.add(b("tab", String.valueOf(T.size()))); } }
        B.add(b("h1", "Method")); seen.clear();
        for (Study s : M) {
            Method q = method(s.cmd); if (!seen.add(q.name)) continue;
            B.add(b("h2", q.name)); B.add(b("todo", "Explain why this method suits the question and where the variation in the main variable comes from.")); B.add(b("p", q.eq.length > 1 ? "The following equations are used:" : "The following model is estimated:"));
            for (String x : q.eq) B.add(b("eq", x)); B.add(b("p", q.tx)); B.add(b("p", "The method rests on the following assumptions:")); for (String x : q.as) B.add(b("item", x)); B.add(b("todo", "Discuss whether each assumption is likely to hold in this setting."));
        }
        B.add(b("h1", "Results"));
        for (Study s : M) {
            T.add(s.journal); String t = String.valueOf(T.size()), v = ""; for (int j = 0; j < s.journal.sec.size(); j++) if (s.journal.sec.get(j).title.contains("Tests")) v = ", and Panel " + (char) ('A' + j) + " the tests of the assumptions";
            B.add(b("h2", s.journal.title)); B.add(b("p", "Table " + t + " presents the estimates" + v + ".")); B.add(b("todo", "Report the main coefficient: its sign, its size in the units of the outcome, its standard error or confidence interval, and what it means in practice.")); B.add(b("tab", t));
            if (!v.isEmpty()) B.add(b("todo", "Say what each test of the assumptions shows and what follows for the estimates."));
            if (s.figure != null) { H.add(new Object[] {s.figure, s.caption}); B.add(b("p", "Figure " + H.size() + " shows the graph of these estimates.")); B.add(b("todo", "Describe the pattern in the figure.")); B.add(b("fig", String.valueOf(H.size()))); }
        }
        B.add(b("h1", "Discussion")); B.add(b("todo", "Compare the results with theory and with earlier studies.")); B.add(b("todo", "Explain the possible mechanisms.")); B.add(b("todo", "State the limitations: data, assumptions, and how far the results apply elsewhere."));
        B.add(b("h1", "Conclusion and policy recommendations")); B.add(b("todo", "Answer the research question in two or three sentences.")); B.add(b("todo", "Give the policy recommendations that follow from the results, and say who should act.")); B.add(b("todo", "Suggest further research."));
        B.add(b("h0", "References")); TreeSet<String> rr = new TreeSet<>(String.CASE_INSENSITIVE_ORDER); for (String x : rf) rr.add(ref(x)); for (String x : rr) B.add(b("ref", x));
        B.add(b("todo", "Add the works that you cite and delete those that you do not cite.")); B.add(b("h0", "Appendix: NJava code")); B.add(b("todo", "Paste the NJava code that produces the tables and figures."));
        String out = "";
        if (rtf) { Study.write(f + ".rtf", rtfPaper(B, T, H, o)); out = new File(f + ".rtf").getAbsolutePath(); }
        if (tex) { Study.write(f + ".tex", texPaper(B, T, H, o, f)); out = out.isEmpty() ? new File(f + ".tex").getAbsolutePath() : out + " and " + new File(f).getName() + ".tex"; }
        System.out.println("Saved " + out.replace('\\', '/') + ".\nThe blue text in [brackets] says what to write in each part."); return out;
    }
    static String[] b(String k, String t) { return new String[] {k, t}; }

    static List<String> rtfPaper(List<String[]> B, List<Journal> T, List<Object[]> H, Map<String, String> o) {
        String bd = "\\pard\\plain\\f0\\fs24\\qj\\sl360\\slmult1\\sa160 ", td = "{\\cf1 [", gap = "\\pard\\plain\\f0\\fs12\\par";
        List<String> R = new ArrayList<>(List.of("{\\rtf1\\ansi\\deff0{\\fonttbl{\\f0 Times New Roman;}}{\\colortbl;\\red0\\green80\\blue170;}", "{\\stylesheet{\\s0\\f0\\fs24 Normal;}{\\s1\\outlinelevel0\\f0\\fs28\\b heading 1;}{\\s2\\outlinelevel1\\f0\\fs24\\b heading 2;}}", "\\paperw11906\\paperh16838\\margl1134\\margr1134\\margt1418\\margb1418{\\footer\\pard\\qc\\fs20\\chpgn\\par}"));
        String[] q = {"Title of the paper", "Name of the author", "Institution, e-mail address"}, z = {o.get("title"), o.get("author"), o.get("institution")}, kk = {"36\\b", "24", "24"};
        for (int i = 0; i < 3; i++) R.add("\\pard\\plain\\f0\\qc\\sa160\\fs" + kk[i] + " " + (z[i].isEmpty() ? td + q[i] + "]}" : Journal.rt(z[i])) + "\\par");
        LocalDate d = LocalDate.now(); R.add("\\pard\\plain\\f0\\qc\\sa300\\fs24 " + d.getMonth().getDisplayName(java.time.format.TextStyle.FULL, Locale.ENGLISH) + " " + d.getYear() + "\\par"); int n1 = 0, n2 = 0;
        for (int i = 0; i < B.size(); i++) {
            String x = B.get(i)[1], t = Journal.rt(x);
            switch (B.get(i)[0]) {
                case "abs" -> { R.add("\\pard\\plain\\f0\\qc\\fs24\\b\\keepn\\sa80 Abstract\\par"); R.add("\\pard\\plain\\f0\\fs22\\qj\\li567\\ri567\\sa120 " + td + t + "]}\\par"); }
                case "key" -> { R.add("\\pard\\plain\\f0\\fs22\\li567\\ri567\\sa80 {\\b Keywords:} " + t + td + "two or three more]}\\par"); R.add("\\pard\\plain\\f0\\fs22\\li567\\ri567\\sa300 {\\b JEL codes:} " + td + "for example C21, J31]}\\par"); }
                case "h1" -> { n1++; n2 = 0; R.add("\\pard\\plain\\s1\\outlinelevel0\\f0\\keepn\\sb320\\sa140\\fs28\\b " + n1 + ". " + t + "\\par"); }
                case "h0" -> R.add("\\pard\\plain\\s1\\outlinelevel0\\f0\\keepn\\sb320\\sa140\\fs28\\b " + t + "\\par");
                case "h2" -> { n2++; R.add("\\pard\\plain\\s2\\outlinelevel1\\f0\\keepn\\sb200\\sa120\\fs24\\b " + n1 + "." + n2 + " " + t + "\\par"); }
                case "p" -> R.add(bd + t + "\\par");
                case "todo" -> R.add(bd + td + t + "]}\\par");
                case "item" -> { R.add("\\pard\\plain\\f0\\fs24\\qj\\sl360\\slmult1\\fi-284\\li568\\sa60\\tx568 \\bullet\\tab " + t + "\\par"); if (i + 1 < B.size() && !B.get(i + 1)[0].equals("item")) R.add(gap); }
                case "eq" -> R.add("\\pard\\plain\\f0\\fs24\\qc\\sb60\\sa200\\i " + eqrt(x) + "\\par");
                case "ref" -> R.add("\\pard\\plain\\f0\\fs24\\qj\\fi-567\\li567\\sa120 " + t + "\\par");
                case "tab" -> { R.add("\\pard\\plain\\f0\\fs20"); R.addAll(T.get(Integer.parseInt(x) - 1).rtf("Table " + x + ". ")); R.add(gap); }
                case "fig" -> { Object[] h = H.get(Integer.parseInt(x) - 1); R.add("\\pard\\plain\\f0\\fs20"); R.addAll(Study.rtpic((Plot.Figure) h[0], "Figure " + x + ".", (String) h[1])); R.add(gap); }
                default -> {}
            }
        }
        R.add("}"); return R;
    }

    static List<String> texPaper(List<String[]> B, List<Journal> T, List<Object[]> H, Map<String, String> o, String f) {
        String[] q = {"Title of the paper", "Name of the author", "Institution, e-mail address"}, z = {o.get("title"), o.get("author"), o.get("institution")}, t = new String[3];
        for (int i = 0; i < 3; i++) t[i] = z[i].isEmpty() ? "\\here{" + q[i] + "}" : Journal.tx(z[i]);
        List<String> R = new ArrayList<>(List.of("% Made by NJava PoliAn. Compile with pdflatex, or upload this file and its graphs to Overleaf.", "\\documentclass[12pt,a4paper]{article}", "\\usepackage[margin=2.2cm]{geometry}", "\\usepackage[utf8]{inputenc}",
            "\\usepackage{amsmath,booktabs,caption,graphicx,setspace,xcolor}", "\\captionsetup{font=small,labelfont=bf}", "\\newcommand{\\here}[1]{\\textcolor{blue}{[#1]}}   % marks the text to replace",
            "\\title{" + t[0] + "}", "\\author{" + t[1] + " \\\\ " + t[2] + "}", "\\date{\\today}", "\\begin{document}", "\\maketitle"));
        boolean it = false; String bn = new File(f).getName();
        for (String[] e : B) {
            String k = e[0], x = e[1], s = Journal.tx(x); if (it && !k.equals("item")) { R.add("\\end{itemize}"); R.add(""); it = false; }
            switch (k) {
                case "abs" -> { R.add("\\begin{abstract}"); R.add("\\noindent\\here{" + s + "}"); R.add(""); }
                case "key" -> R.addAll(List.of("\\medskip\\noindent\\textbf{Keywords:} " + s + "\\here{two or three more}", "", "\\noindent\\textbf{JEL codes:} \\here{for example C21, J31}", "\\end{abstract}", "\\onehalfspacing", ""));
                case "h1" -> R.add("\\section{" + s + "}");
                case "h0" -> R.add("\\section*{" + s + "}");
                case "h2" -> R.add("\\subsection{" + s + "}");
                case "p" -> { R.add(s); R.add(""); }
                case "todo" -> { R.add("\\here{" + s + "}"); R.add(""); }
                case "item" -> { if (!it) { R.add("\\begin{itemize}"); it = true; } R.add("\\item " + s); }
                case "eq" -> {
                    String y = eqtx(x); if (!R.isEmpty() && R.get(R.size() - 1).isEmpty()) R.remove(R.size() - 1);
                    if (x.length() > 130) { y = y.replace("= \\beta_0", "={}& \\beta_0"); int j = y.indexOf(" + \\beta_5"); if (j > 0) { R.addAll(List.of("\\begin{equation}", "\\begin{split}", y.substring(0, j) + " \\\\", "&" + y.substring(j), "\\end{split}", "\\end{equation}")); break; } }
                    R.addAll(List.of("\\begin{equation}", y, "\\end{equation}"));
                }
                case "ref" -> { R.add("\\noindent\\hangindent=1cm " + s); R.add(""); R.add("\\medskip"); }
                case "tab" -> { R.add("\\begin{singlespace}"); R.addAll(T.get(Integer.parseInt(x) - 1).latex()); R.add("\\end{singlespace}"); R.add(""); }
                case "fig" -> {
                    Object[] h = H.get(Integer.parseInt(x) - 1); String g = bn + "_graph" + x + ".png"; Study.png((Plot.Figure) h[0], new File(new File(f).getAbsoluteFile().getParentFile(), g).getPath());
                    R.addAll(List.of("\\begin{figure}[!htbp]", "\\centering", "\\includegraphics[width=\\textwidth]{" + g + "}", "\\caption{" + Journal.tx((String) h[1]) + "}", "\\end{figure}", ""));
                }
                default -> {}
            }
        }
        R.add("\\end{document}"); return R;
    }
}
