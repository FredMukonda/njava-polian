// PoliAn (package njava.polian): instrumental variables (2SLS) with the tests of the instruments.
// A port of SciPoly (student/codes/iv.sce, lessons lecture2_iv and lesson6_advanced).
//
// First stage:   education = p0 + p1*near_college + p2*experience + v
// Second stage:  wage_log  = b0 + b1*education    + b2*experience + u

// ===== Step 1: the data =============================================================
PData D = read("iv_data.csv");
D.show();
double[] Y = D.num("wage_log");
double[] X = D.num("education");                 // endogenous
double[] Z = D.num("near_college");              // instrument
double[] W = D.num("experience");                // control

// ===== Step 2: OLS, first stage, reduced form and 2SLS side by side ===============
// Tests: first-stage F, partial R-squared, Stock-Yogo, Anderson LM, Durbin-Wu-Hausman,
// Sargan-Hansen, Anderson-Rubin and heteroskedasticity of the 2SLS residuals.
Study res = iv(Y, X, Z, W, "names", "wage_log education near_college experience");
res.show();
res.plot("Education and wages");                 // first stage and reduced form at each value of the instrument

// ===== Step 3: robust errors =======================================================
Study rob = iv(Y, X, Z, W, "robust", "names", "wage_log education near_college experience");
System.out.println(String.format("2SLS return to a year of education: %.3f (robust se %.3f)", rob.coef("education"), rob.se[0]));

// ===== Step 4: two instruments: the test of overidentification =====================
PData S = read("student/schooling.csv");
Study two = iv(S.num("income"), bind(S.num("education")), S.matrix("near_school parents_education"), bind(S.num("experience")),
               "names", "income education near_school parents_education experience");
two.show();

// ===== Step 5: your own graph: education by distance to a college ==================
double[] near = pick(X, find(Z)), far = pick(X, find(eq(Z, 0)));
Plot.show("Education by distance to a college", 1, 2, Plot.histogram("Near a college", "Education", near, 20), Plot.histogram("Not near a college", "Education", far, 20));

// ===== Step 6: Word, LaTeX and a paper ============================================
res.publish("output/polian/iv_results");
res.latex("output/polian/iv_results");
paper("output/polian/iv_paper", res, two, "title", "The return to education in Zambia", "author", "My name");
