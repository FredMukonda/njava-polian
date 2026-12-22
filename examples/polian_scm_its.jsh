// PoliAn (package njava.polian): synthetic control and interrupted time series.
// A port of SciPoly (student/codes/scm.sce and its.sce, lecture5_its).

// ===== Step 1: synthetic control: City 21 from 2010, donors cities 1 to 20 ===========
PData D = read("did_data.csv");
double[] City = D.num("City_ID");
int[] k = find(le(City, 21));                    // the treated city and the 20 untreated ones
double[] Y = pick(D.num("Employment"), k), Unit = pick(City, k), Year = pick(D.num("Year"), k);

// ===== Step 2: the estimate, the weights, the balance and the placebo tests ========
// Tests: placebo treatment for every donor (rank of the RMSPE ratio), good-fit donors only,
// a placebo start, leave one donor out, and the fit before the start.
Study res = scm(Y, Unit, Year, 21, 2010, "names", "Employment City Year");
res.show();
res.plot("Minimum wage and employment in City 21");

// ===== Step 3: your own graph from the result =======================================
double[] t = (double[]) res.get("time"), y1 = (double[]) res.get("treated"), y0 = (double[]) res.get("synthetic");
Plot.show(Plot.lines("City 21 and synthetic City 21", "Year", "Employment", t, new String[] {"City 21", "Synthetic City 21"}, y1, y0));

// ===== Step 4: interrupted time series: a health campaign from 2 January 2022 ======
// Y_t = b0 + b1*Time_t + b2*Post_t + b3*TimeAfter_t + e_t   (b2 change in level, b3 change in trend)
PData E = read("its_data.csv");
double[] V = E.num("er_visits");
double[] Week = count(V.length);                  // 1, 2, 3, ...
int start = E.where("date", "2022-01-02")[0] + 1; // first week with the campaign
Study its = its(V, Week, start, "newey", 4, "names", "er_visits Week");
its.show();                                       // Newey-West errors, 4 lags; residual tests, placebo start
its.plot("Health campaign and emergency visits");

// ===== Step 5: the earlier trend continued, as numbers ==============================
double level = its.coef("Post"), trend = its.coef("TimeAfter");
System.out.println(String.format("At the start visits fell by %.1f a week, and then by %.2f more each week.", -level, -trend));

// ===== Step 6: one paper with both studies ==========================================
paper("output/polian/policy_paper", res, its, "title", "Two policy evaluations", "author", "My name");
