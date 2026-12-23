# njava-polian

**PoliAn: policy analysis and causal inference (SciPoly port)**, a package for [NJava](https://github.com/FredMukonda), the pure-Java econometrics platform.

Path diagrams, potential outcomes, regression with robust, clustered and Newey-West errors, difference-in-differences, event studies, matching and propensity scores, IPW and doubly robust effects, instrumental variables, regression discontinuity, synthetic control, interrupted time series, logit and probit, panel data, Heckman selection and endogenous switching regression, each with tests of its assumptions, graphs, and Word, LaTeX and full-paper output.

## Install

In the NJava Workbench (or the `njava` console), type:

```java
xenoInstall("polian");
```

NJava downloads this repository, puts it in `NJava\library\polian` and loads it.
Later: `update("polian")`, `uninstall("polian")`, `packageHelp("polian")`.

## Examples

- `polian_basics`: open it with `/open library/polian/examples/polian_basics.jsh`
- `polian_did`: open it with `/open library/polian/examples/polian_did.jsh`
- `polian_esr`: open it with `/open library/polian/examples/polian_esr.jsh`
- `polian_iv`: open it with `/open library/polian/examples/polian_iv.jsh`
- `polian_psm`: open it with `/open library/polian/examples/polian_psm.jsh`
- `polian_rdd`: open it with `/open library/polian/examples/polian_rdd.jsh`
- `polian_scm_its`: open it with `/open library/polian/examples/polian_scm_its.jsh`

## Policy analysis and causal inference: PoliAn (njava.polian)

The Java version of the Scilab package SciPoly. One line runs a model and gives a journal-style table with the
tests of its assumptions, a graph, a Word (.rtf) or LaTeX (.tex) file, or a whole paper. The lecture and student
data ship in data/polian (PoliAn.files() lists them), so everything works offline.

```java
PData D = read("did_data.csv");  D.show();                 // also student/clinic.csv, student/farms.csv ...
double[] Y = D.num("Employment"), City = D.num("City_ID"), Year = D.num("Year");
Study res = did(Y, gt(City, 20), ge(Year, 2010), "time", Year, "unit", City, "names", "Employment Treated Post");
res.show();  res.plot();  res.coef("Treated*Post");  Data.show(res.table());
res.publish("did_results");  res.latex("did_results");  res.paper("did_paper", "title", "...", "author", "...");
psm(Y, D, X)  iv(Y, X, Z, W)  rdd(Y, X, 80)  scm(Y, unit, year, 21, 2010)  its(Y, Time, 51, "newey", 4)
reg(Y, X, "robust")  logit(D, X)  probit  fe(Y, X, id, t)  re  fd  ttest(Y, G)  ate(Y, D, X, "method", "aipw")
nnmatch  stratify  event(Y, id, t, start)  ddd  heckman(Y, X, Z, S)  etregress(Y, X, D, Z)
esr(Y, X, D, Z, "names", "y d x z")                       // endogenous switching regression: ATT, ATU, ATE
compare(r1, r2)  paper("my_paper", r1, r2, "title", "...")  Dag.of("IQ -> EDU; IQ -> INC; EDU -> INC")  guide()
```

`esr` gives each group (D = 1, D = 0) its own equation and corrects for who chose the group, by full information maximum
likelihood (as Stata's `movestay`) or in two steps ("twostep"). Z holds the instruments; X enters the switch by itself.

Options are name-value pairs: "robust", "cluster", g, "newey", 4, "weights", w, "controls", W, "time", t,
"unit", id, "h", 3, "fuzzy", d, "method", "kernel", "names", "y x1 x2". Rows with missing values are dropped
with a note. The estimators match SciPoly's reference values (statsmodels, linearmodels, rdrobust formulas and
Stata-published examples): 109 of 109 checks.
Examples (examples/jshell): `polian_basics`, `polian_did`, `polian_psm`, `polian_iv`, `polian_esr`, `polian_rdd`, `polian_scm_its`.

## For the author: changing the package

1. Edit the sources in `src/njava/polian/`.
2. Build `jar/polian.jar`: `build.bat` (Windows; it finds NJava next to this folder or one level up, or set `NJAVA`), or in NJava: `njava.Pkg.build("C:/.../njava-polian")`.
3. Raise `Version` in `DESCRIPTION`, commit and push. To publish a release, create the tag `v<version>` on GitHub.
