// PoliAn (package njava.polian): regression discontinuity, sharp and fuzzy, with the density test.
// A port of SciPoly (student/codes/rdd.sce, lessons lecture4_rdd and lesson6_advanced).
//
// Model: Y = a + t*Treated + b1*(X - C) + b2*Treated*(X - C) + e, local linear with a triangular kernel,
// bandwidth chosen by MSE (Calonico, Cattaneo and Titiunik), robust bias-corrected intervals.

// ===== Step 1: the data =============================================================
PData D = read("rdd_data.csv");
D.show();
double[] Y = D.num("gpa");
double[] X = D.num("exam_score");
double C = 80;                                    // the cutoff

// ===== Step 2: the main estimate and its checks =====================================
// Columns: main bandwidth, half, double, local quadratic. Tests: McCrary density test,
// placebo cutoffs at the median of each side, and a donut without the closest observations.
Study res = rdd(Y, X, C, "names", "gpa exam_score");
res.show();
res.plot("Scholarship and GPA");                  // binned means, density, estimate by bandwidth, placebo cutoffs

// ===== Step 3: your own bandwidth ===================================================
Study h3 = rdd(Y, X, C, "h", 3, "names", "gpa exam_score");
Study h10 = rdd(Y, X, C, "h", 10, "names", "gpa exam_score");
System.out.println(String.format("Bandwidth 3: %.3f (se %.3f);  bandwidth 10: %.3f (se %.3f)", h3.b[0], h3.se[0], h10.b[0], h10.se[0]));

// ===== Step 4: a placebo cutoff where nothing happens ==============================
int[] below = find(lt(X, 80));
Study fake = rdd(pick(Y, below), pick(X, below), 75, "names", "gpa exam_score");
System.out.println(String.format("Placebo cutoff 75: %.3f, robust p = %.3f", fake.b[0], fake.res.p[2]));

// ===== Step 5: fuzzy design: not everyone above 50 got the scholarship ==============
PData S = read("student/scholarship.csv");
Study fuzzy = rdd(S.num("later_score"), S.num("entry_mark"), 50, "fuzzy", S.num("scholarship"), "names", "later_score entry_mark scholarship");
fuzzy.show();
fuzzy.plot();

// ===== Step 6: Word and LaTeX =======================================================
res.publish("output/polian/rdd_results");
res.latex("output/polian/rdd_results");
