// PoliAn (package njava.polian): the first lessons of SciPoly: causal diagrams, potential outcomes,
// regression with its tests, two means, stratification, panel data and selection models.
// A port of SciPoly (lessons lesson1_diagrams, lesson2_regression, lesson3_matching, lesson4_panel_did, lesson6_advanced).

// ===== Step 1: causal diagrams ======================================================
Dag g = Dag.of("IQ -> EDU; IQ -> INC; EDU -> INC");
g.show();
g.paths("EDU", "INC").show();                    // open and blocked paths
System.out.println(g.adjustText("EDU", "INC"));  // what to control for
g.bias("EDU", "INC").show();                     // without controls: confounding by IQ

// ===== Step 2: potential outcomes: both worlds are known in this teaching data =====
PData T = read("student/twoworlds.csv");
Effects.potential(T.num("income_without"), T.num("income_with"), T.num("trained")).show();   // naive difference = ATE + selection bias

// ===== Step 3: regression with its tests ============================================
PData R = read("student/training.csv");
Study r1 = reg(R.num("income"), R.num("trained"), "names", "income trained");
Study r2 = reg(R.num("income"), R.matrix("trained schooling distance"), "robust", "names", "income trained schooling distance");
r2.show();                                       // Breusch-Pagan, White, RESET, VIF, Jarque-Bera
r2.plot();
System.out.println(compare(r1, r2));             // the effect of training shrinks once schooling is controlled

// ===== Step 4: two means and stratification =========================================
PData H = read("student/health.csv");
Study tt = ttest(H.num("health"), H.num("treated"), "names", "health treated");
tt.show();
tt.plot();
stratify(H.num("health"), H.num("treated"), H.num("age"), "names", "health treated").show();
Effects.simpson(H.num("health"), H.num("treated"), H.num("age")).show();

// ===== Step 5: panel data: fixed and random effects =================================
PData F = read("student/farms.csv");
Study fe1 = fe(F.num("harvest"), F.num("fertiliser"), F.num("farm"), F.num("year"), "names", "harvest fertiliser");
fe1.show();                                      // Hausman, period effects, Wooldridge, Breusch-Pagan, Pesaran CD
fe1.plot();
Study re1 = re(F.num("harvest"), F.num("fertiliser"), F.num("farm"), F.num("year"), "names", "harvest fertiliser");
System.out.println(compare(fe1, re1));

// ===== Step 6: selection models =====================================================
PData W = read("student/wages.csv");             // wage is missing for people who do not work
double[] wage = W.num("wage");
double[] works = new double[wage.length];
for (int i = 0; i < wage.length; i++) works[i] = Double.isNaN(wage[i]) ? 0 : 1;
Study hk = heckman(wage, bind(W.num("education")), W.matrix("education nearby_jobs"), works, "xnames", "education", "znames", "education nearby_jobs", "names", "wage");
hk.show();
PData J = read("student/jobs.csv");
etregress(J.num("income"), bind(J.num("schooling")), J.num("trained"), J.matrix("schooling near_centre"), "xnames", "schooling", "znames", "schooling near_centre", "names", "income trained").show();
