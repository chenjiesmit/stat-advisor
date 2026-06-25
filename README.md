# Stat Advisor

**A browser-based statistical test advisor and calculator.**
Tell it about your data — it recommends the right statistical test, runs it, explains *why* (and why not the alternatives), checks assumptions, draws a publication-style figure, and writes a methods/results sentence you can paste into a paper. Everything runs locally in your browser; **no data is uploaded.**

🔗 **Live tool:** https://chenjiesmit.github.io/stat-advisor/ *(after you enable GitHub Pages — see below)*

## Features
- **Check normality** first (Shapiro–Wilk + Q–Q plot + histogram).
- **Compare groups** (t-test / Welch / paired / one-way & repeated-measures ANOVA; Mann–Whitney / Wilcoxon / Kruskal–Wallis / Friedman) with **post-hoc** comparisons (Holm-adjusted t / Dunn) and significance brackets on the plot.
- **Relationship** (Pearson / Spearman / Kendall + linear regression).
- **Proportions / counts** (chi-square / Fisher's exact / goodness-of-fit).
- Automatic **assumption checks** (normality, equal variance), **effect sizes**, **confidence intervals**, and **sample-size / power** guidance.
- Paste straight from **Excel** or drag a **CSV** into the editable grid.
- **Export** a publication figure (PNG) and a results CSV containing the full method details; one-click **methods/results sentences**.
- Built-in **“Run self-test”** that re-checks the engine against reference values live.

## Correctness / validation
The statistical engine was validated three ways (see `validation/`):
1. **NIST StRD certified datasets** (Norris regression, SiRstv ANOVA) — agreement to 12–14 significant figures.
2. **Cross-validation vs SciPy / statsmodels / scikit-posthocs** — 19 checks, all matching.
3. **Null p-value calibration** — 30,000 simulations per test; p-values uniform, false-positive rate ≈ 5%.

Reproduce locally: `cd validation && node validate.js`. Full details: `validation/Stat_Advisor_Validation_Report.docx`.

## Limitations
Test *selection* is rule-based guidance, not a substitute for a statistician on pivotal or unusual designs. The tool cannot detect experimental-design problems (pseudoreplication, wrong analysis unit, confounding). With small *n*, normality tests have low power. See the report for the full list.

## Cite as
Shen C. *Stat Advisor: a browser-based statistical test advisor*, v1.0.0 (2026). https://github.com/chenjiesmit/stat-advisor

## License
MIT © 2026 Chenjie Shen
