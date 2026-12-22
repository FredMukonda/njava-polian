// PoliAn (package njava.polian): difference-in-differences, step by step. A port of SciPoly (student/codes/did.sce,
// lessons lecture1_did and lesson4_panel_did). No internet needed: the data ship in NJava\data\polian.
//
// Question: did a minimum wage, brought in from 2010 in cities 21 to 40, change employment?
// Model:    Employment = b0 + b1*Treated + b2*Post + b3*Treated*Post + u    (b3 is the effect)

// ===== Step 1: the data =============================================================
PData D = read("did_data.csv");                  // files(): all the PoliAn data sets
D.show();                                        // City_ID is text such as City_21: num() keeps its number
System.out.println(D.head(5));
double[] Y    = D.num("Employment");
double[] City = D.num("City_ID");                // City_21 becomes 21
double[] Year = D.num("Year");
double[] Treated = gt(City, 20);                 // 1 for cities 21 to 40
double[] Post    = ge(Year, 2010);               // 1 from 2010

// ===== Step 2: the model with its tests =============================================
// Columns: DID, DID with errors clustered by city, two-way fixed effects. Then the group means and
// the tests: parallel pre-trends, linear trends, a placebo policy, constant effect, serial correlation,
// heteroskedasticity, normality and randomisation inference (999 reshuffles of the treatment).
Study res = did(Y, Treated, Post, "time", Year, "unit", City, "names", "Employment Treated Post");
res.show();
res.plot("Minimum wage and employment");         // group means with the counterfactual, and the event study

// ===== Step 3: the numbers inside the result ========================================
System.out.println(String.format("Effect b3 = %.3f (se %.3f, p = %.4f)", res.coef("Treated*Post"), res.se[2], res.p[2]));
Data.show(res.table());                          // the estimates as a table (res.table() is a Tablesaw table)

// ===== Step 4: a clinic programme, two periods only (lesson4_panel_did) =============
// 200 villages, visits before and after; errors clustered by village.
PData C = read("student/clinic.csv");
Study clinic = did(C.num("visits"), C.num("treated"), C.num("after"), "cluster", C.num("village"), "names", "visits treated after");
clinic.show();
clinic.plot();

// ===== Step 5: triple difference and an event study =================================
// School fees: did enrolment of poor children rise more in the treated area after the reform?
PData F = read("student/fees.csv");
Study triple = ddd(F.num("enrolment"), F.num("treated"), F.num("after"), F.num("poor"), "names", "enrolment treated after poor");
triple.show();
// A reform that starts in 2020 in half of the districts (start = 0 for districts never treated)
PData R = read("student/reform.csv");
Study ev = event(R.num("attendance"), R.num("district"), R.num("year"), R.num("start"), "names", "attendance");
ev.show();
ev.plot();

// ===== Step 6: Word, LaTeX and a full paper =========================================
res.publish("output/polian/did_results");        // did_results.rtf: the table and the graphs, opens in Word
res.latex("output/polian/did_results");          // did_results.tex and did_results_graph.png
res.paper("output/polian/did_paper", "title", "Minimum wages and employment", "author", "My name");
