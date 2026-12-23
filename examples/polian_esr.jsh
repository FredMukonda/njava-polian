// PoliAn (package njava.polian): endogenous switching regression, with an equation for each group.
//
// Question: does training raise income, for those who trained and for those who did not?
//   income1 = a1 + b1*schooling + e1   if trained = 1
//   income0 = a0 + b0*schooling + e0   if trained = 0
//   trained = 1 if g0 + g1*schooling + g2*near_centre + u > 0
// People who train may differ in ways we do not see: e1 and e0 can be correlated with u.

// ===== Step 1: the data =============================================================
PData J = read("student/jobs.csv");
J.show();
double[] Income    = J.num("income");            // the outcome
double[] Trained   = J.num("trained");           // 1 = took the training, 0 = did not
double[] Schooling = J.num("schooling");         // explains income (and who trains)
double[] Near      = J.num("near_centre");       // the instrument: explains only who trains

// ===== Step 2: the model, by maximum likelihood =====================================
// esr(Y, X, D, Z): outcome, X variables, group, instruments. X enters the switch by itself.
Study res = esr(Income, Schooling, Trained, Near, "names", "income trained schooling near_centre");
res.show();
res.plot("Training and income");

// ===== Step 3: the main numbers =====================================================
System.out.println(String.format("Effect on those who trained (ATT)         %.3f", res.coef("ATT")));
System.out.println(String.format("Effect on those who did not (ATU)         %.3f", res.coef("ATU")));
System.out.println(String.format("Average effect for everyone (ATE)         %.3f", res.coef("ATE")));
double[] gain = (double[]) res.get("gain");      // the expected gain of each person
System.out.println(String.format("Smallest and largest expected gain        %.3f  %.3f", Arrays.stream(gain).min().getAsDouble(), Arrays.stream(gain).max().getAsDouble()));

// ===== Step 4: other ways to estimate it ============================================
Study two = esr(Income, Schooling, Trained, Near, "twostep", "names", "income trained schooling near_centre");
Study rob = esr(Income, Schooling, Trained, Near, "robust", "names", "income trained schooling near_centre");
System.out.println(compare(res, two, rob));      // (1) maximum likelihood (2) two steps (3) robust errors

// ===== Step 5: Word and LaTeX =======================================================
res.publish("output/polian/esr_results");
res.latex("output/polian/esr_results");
// Several X or instruments: esr(Y, bind(x1, x2), D, bind(z1, z2), "names", "y d x1 x2 z1 z2")
