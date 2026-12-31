// PoliAn (package njava.polian): survey data with sampling weights and clusters.
// Most household surveys (labour force, living conditions, DHS) interview some groups more than others, and visit whole
// neighbourhoods. "weights" makes the results describe the population; "cluster" gives standard errors that allow for the visits.
// The data here are made up: a survey with as many town as village areas, although most people live in villages.

// ===== Step 1: the made-up survey ===================================================
int areas = 120, per = 15, n = areas * per;
double[] area = new double[n], town = new double[n], weight = new double[n], school = new double[n], trained = new double[n], pay = new double[n];
Random rnd = new Random(2023);
double[] local = rnd.doubles(areas, -0.5, 0.5).toArray();
for (int i = 0; i < n; i++) {
    int a = i / per;  area[i] = a + 1;  town[i] = a % 2;
    weight[i] = (town[i] == 1 ? 100 : 400) * (0.8 + 0.4 * rnd.nextDouble());          // how many people this person stands for
    school[i] = Math.round(6 + 3 * town[i] + 2.5 * rnd.nextGaussian());
    trained[i] = rnd.nextDouble() < 1 / (1 + Math.exp(2.5 - 0.2 * school[i] - 0.5 * town[i])) ? 1 : 0;
    pay[i] = 5 + 0.1 * school[i] + 0.3 * town[i] + trained[i] * (0.2 + 0.5 * town[i]) + local[a] + 0.6 * rnd.nextGaussian();
}
double[][] X = bind(school, town);               // put what the survey design uses (town or village, province) among the X

// ===== Step 2: a regression without and with the design =============================
Study r1 = reg(pay, bind(trained, school), "robust", "names", "pay trained school");
Study r2 = reg(pay, bind(trained, school), "weights", weight, "cluster", area, "names", "pay trained school");
r2.show();
System.out.println(compare(r1, r2));             // training pays more in towns, which are over-represented in the sample

// ===== Step 3: who is trained? a weighted logit =====================================
logit(trained, X, "weights", weight, "cluster", area, "names", "trained school town").show();

// ===== Step 4: the effect of training ===============================================
Study dr = ate(pay, trained, X, "weights", weight, "cluster", area, "names", "pay trained");
dr.show();                                       // doubly robust: about 0.3 in the population (0.2 in villages, 0.7 in towns)
Study nn = psm(pay, trained, X, "weights", weight, "names", "pay trained school town");
nn.show();                                       // nearest neighbour: weights, but no clusters
Study kern = psm(pay, trained, X, "weights", weight, "cluster", area, "method", "kernel", "names", "pay trained school town");
kern.show();                                     // kernel matching: weights, and a bootstrap of whole areas
kern.plot("Training and pay, weighted");

// ===== Step 5: a model that cannot use weights says so ==============================
try { nnmatch(pay, trained, X, "weights", weight, "cluster", area); } catch (IllegalArgumentException e) { System.out.println(e.getMessage()); }
