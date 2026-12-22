// PoliAn (package njava.polian): propensity score matching and other ways to estimate a treatment effect.
// A port of SciPoly (student/codes/psm.sce, lessons lecture3_psm and lesson3_matching).
//
// Question: did a training programme raise income?  P(X) = Pr(Treated = 1 | X),  ATT = E[Y1 - Y0 | Treated = 1]

// ===== Step 1: the data =============================================================
PData D = read("psm_data.csv");
D.show();
double[]   Y       = D.num("income_after");
double[]   Treated = D.num("took_program");
double[][] X       = D.matrix("age education_level prior_income");
System.out.println(String.format("Treated %d, control %d", (int) Arrays.stream(Treated).sum(), Treated.length - (int) Arrays.stream(Treated).sum()));

// ===== Step 2: who takes part? the propensity score =================================
Study score = logit(Treated, X, "names", "took_program age education_level prior_income");
score.show();                                    // with marginal effects, link test, Hosmer-Lemeshow and ROC area
score.plot();

// ===== Step 3: matching with all its checks =========================================
// Columns: raw difference, regression, PSM (1 neighbour), PSM (5 neighbours), IPW. Then the logit,
// the covariate balance before and after matching and the tests (common support, joint balance,
// link test, Rosenbaum bounds for hidden bias).
Study res = psm(Y, Treated, X, "names", "income took_program age education_level prior_income");
res.show();
res.plot("Training programme and income");      // score densities before and after, and the bias of each covariate

// ===== Step 4: other matching estimators ============================================
Study kern = psm(Y, Treated, X, "method", "kernel", "names", "income took_program age education_level prior_income");
kern.show();                                     // kernel matching, bootstrap standard errors
Study nn = nnmatch(Y, Treated, X, "m", 1, "biasadj", true, "names", "income took_program");
nn.show();                                       // nearest neighbour on the covariates (Mahalanobis)
Study dr = ate(Y, Treated, X, "method", "aipw", "names", "income took_program");
dr.show();                                       // doubly robust (AIPW) ATE
System.out.println(compare(res, kern, nn));

// ===== Step 5: the score as numbers and your own graph ==============================
double[] s = res.score;
double[] s1 = pick(s, find(Treated)), s0 = pick(s, find(eq(Treated, 0)));
Plot.show("Propensity score by group", 1, 2, Plot.histogram("Treated", "Propensity score", s1, 20), Plot.histogram("Control", "Propensity score", s0, 20));

// ===== Step 6: Word and LaTeX =======================================================
res.publish("output/polian/psm_results");
res.latex("output/polian/psm_results");
