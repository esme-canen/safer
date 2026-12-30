"""Generate prevention_strategy_appendix.ipynb, the analysis behind prevention_strategy.ipynb.

    .venv/bin/python scripts/make_strategy_appendix.py              # write the notebook without outputs
    .venv/bin/python scripts/make_strategy_appendix.py --execute    # ... and execute it in place (~25 min with the others running)
    .venv/bin/python scripts/make_strategy_appendix.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_strategy_appendix.py --quick      # check a change: prevention_strategy_appendix.quick.ipynb, 300 draws

It runs the same model on the same draws as the main notebook (the SETUP, RUN, RISK and DECOMPOSE
cells are imported from make_strategy_notebook.py), so a number here and the same number there are
identical. Sections, tables and figures are numbered A1, A2, …; the main notebook's are 1, 2, ….
"""

from __future__ import annotations

from make_strategy_notebook import DECOMPOSE, RISK, RUN, SETUP
from nbgen import Notebook

nb = Notebook("prevention_strategy_appendix.ipynb")
md, code = nb.md, nb.code


md(r'''
# The prevention strategy model: appendix

*The analysis behind [prevention_strategy.ipynb](prevention_strategy.ipynb): the dataset, each infection in detail, every paired comparison, every strategy in every era, which inputs drive the answers, what changes under other assumptions, and the checks on the code.*

This notebook runs the same model on the same parameter draws as the main notebook, so the numbers match. Its sections, tables and figures are numbered A1, A2, …; references without an A are to the main notebook. The model itself is described in [docs/strategy_model.md](docs/strategy_model.md), with the full limitations and the open questions.

| Section | What it establishes |
|---|---|
| A1 | The dataset: how many inputs, of what quality |
| A2 | Each infection's risk under every decade's ideal, and each strategy's effect against no prevention |
| A3 | Every paired comparison: how often one strategy beats another, and by how much |
| A4 | Every strategy in every era's partner pool |
| A5 | Which inputs drive the answers |
| A6 | Other assumptions: how vaccines are modelled, strategy variants, structural choices, the acts in sex between women |
| A7 | The simple calculation, the check on the headline: how it differs from the one used, how both compare with cohorts and condom studies |
| A8 | Checks on the code: the reference model, and Monte Carlo error |
''')

code(SETUP)

code(RUN)

md(r'''
## A1. The dataset at a glance

Every input is a row of the dataset with a distribution, an evidence grade and a source. Grades: **A** randomised trial, national survey or regulatory fact; **B** surveillance, cohort or meta-analysis; **C** weak, old or extrapolated; **X** this project's assumption or a scenario choice.
''')

code(r'''
rows = pd.DataFrame(ds.rows)
display(pd.crosstab(rows["group"], rows["quality"], margins=True).style.set_caption("Table A1.1. Dataset rows by group and evidence grade."))
display(pd.crosstab([rows["group"]], rows["population"], margins=True).rename(columns={"all": "all pools"}).style.set_caption(
    "Table A1.2. Dataset rows by group and the partner pool they apply to."))

# Harm per infection, by the groups the main notebook uses
from safer import PATHOGEN_GROUPS, CondomStudies, failure_fit
GROUP_NAMES = {"p_bacterial": "curable", "p_trich": "curable", "p_herpes": "herpes", "p_hiv": "HIV and hepatitis B", "p_hbv": "HIV and hepatitis B", "p_hpv": "HPV"}
qpi = pd.DataFrame([{"group": GROUP_NAMES[g], "infection": PATHOGEN_LABELS[k],
                     **{who: plots.mi(model.qaly_per_infection("2026", h)[list(model.pathogens).index(k)], digits=1) for who, h in (("women", "f"), ("men", "m"))}}
                    for g, ks in PATHOGEN_GROUPS.items() for k in ks]).set_index(["group", "infection"])
display(qpi.style.set_caption(
    "Table A1.3. Lifetime QALYs lost per infection, 2026 inputs: median (90% interval) over the draws. For HIV this is the 2026 value; "
    "earlier eras' are higher. For hepatitis B it is per adult infection, most of which clear. "
    "For chlamydia and gonorrhea the harm in women is mostly pelvic inflammatory disease."))
''')

md(r'''
## A2. Each infection in detail

Figures A2.1–A2.6 give the chance of acquiring each infection in a year at 5 new partners, for each scenario. The strategies are each pool's decade ideals in their own era, next to the 2026 no-prevention baseline, at perfect adherence (filled dots) and realistic adherence (open dots, directly below). Dots are medians and lines are 90% intervals.

The axis is logarithmic and the same in all six figures, because the risks span about seven orders of magnitude: from below one in a million (heterosexual HIV under PrEP) to tens of percent (HPV). Trichomoniasis is transmitted only by genital contact in the model, so it is zero in the anal scenarios.

These are chances of acquiring an infection. They do not weigh how serious it is; §4 of the main notebook does that with QALYs. Figure 3.1 and Table 3.1 there summarise these figures.
''')

code(RISK)

code(r'''
# One x-range for every scenario, so the charts can be compared by eye
floor = 10 ** np.floor(np.log10(all_risk.p05[all_risk.p05 > 0].min()))
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    fig, ax = plt.subplots(figsize=(11, 17))
    plots.pathogen_risk(ax, risk[prof], plotted[prof], pathogen_order, floor=floor)
    ax.set_xlim(floor, 1)
    ax.set_xlabel(f"Probability of acquiring the pathogen in a year with {PARTNERS} new partners (log scale)")
    plots.legend_below(fig, ax, ncol=3)
    fig.suptitle(f"Figure A2.{i}. {PROFILE_LABELS[prof]}: annual risk by infection", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
The log axis hides how much each strategy does: a fivefold cut is a short hop. Figures A2.7–A2.12 show the same strategies as **remaining risk**: each strategy's risk as a share of no prevention in the same era and pool (paired ratio, median and 90% interval), on a linear axis. 0% means the infection is eliminated, 100% (the vertical line) means no effect, and values above 100% mean the strategy carries more risk than the baseline, which has age-cohort vaccination. Both sides of each ratio are in the same era, so changes in the partner pool do not enter.

Against no prevention in the same era, perfect condom use alone (the 1996 ideal) cuts HIV risk by about 80% and HSV-2 by about half to 60%. For heterosexual people it cuts trichomoniasis by about three quarters, HPV by a little over half and chlamydia by about half, but gonorrhea and syphilis by less than a third, because oral sex carries part of the risk; §A7c compares these figures with what condom studies measured. For MSM, condoms cut HPV and chlamydia by 70–80%. DoxyPEP does the most against chlamydia and syphilis, PrEP against HIV (and, for people the vaccine does not protect, hepatitis B), and the vaccines against hepatitis B and the vaccine types of HPV.
''')

code(r'''
# Remaining risk vs no prevention in the same era and pool, per pathogen (paired risk ratio over draws)
def risk_ratio_table(prof, pool, strategies):
    rows_ = []
    for s, e in strategies:
        m = run.metrics(run.cell(prof, e, s, pool), PARTNERS)
        b = run.metrics(run.cell(prof, e, "none", pool), PARTNERS)
        for k in run.pathogens:
            x, y = m[f"annual_{k}"], b[f"annual_{k}"]
            ok = y > 0
            if not ok.any():
                continue
            rr = x[ok] / y[ok]
            rows_.append(dict(strategy=s, era=e, pathogen=k, label=strategy_label(s, adherence=False),
                              median=np.median(rr), p05=np.quantile(rr, 0.05), p95=np.quantile(rr, 0.95)))
    return pd.DataFrame(rows_)

for i, (prof, pool) in enumerate(SCENARIOS, 7):
    strategies = [(s, e) for s, e in sorted(((s, e) for s, e in model.native_strategies(pool).items()),
                                            key=lambda x: (x[1], plots.strategy_base(x[0]), plots.is_realistic(x[0])))]
    rr = risk_ratio_table(prof, pool, strategies)
    fig, ax = plt.subplots(figsize=(11, 16))
    plots.pathogen_risk_ratio(ax, rr, [s for s, _ in strategies], pathogen_order)
    ax.set_xlabel(f"Risk as % of no prevention in the same era ({PARTNERS} new partners/yr; paired risk ratio; higher is worse)")
    plots.legend_below(fig, ax, ncol=3)
    fig.suptitle(f"Figure A2.{i}. {PROFILE_LABELS[prof]}: risk remaining, as a share of no prevention", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
Figures A2.13–A2.18 give the same strategies by group of infections, with the two measures of the outcome: QALYs lost, and expected days a year with an untreated curable infection. Figure 1.1 of the main notebook is a summary of them. The axes are logarithmic and differ between panels.
''')

code(r'''
# top row: each group of infections but HPV; bottom row: any infection except HPV and trichomoniasis, HPV, and the two outcome measures.
# Where the scenario's acts pass trichomoniasis on it has its own panel, and any infection at all fills the bottom row.
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    trich = int(passes_trich(prof, pool))
    specs = [[("p_bacterial", True)] + [("p_trich", True)] * trich + [("p_herpes", True), ("p_hiv", True), ("p_hbv", True)],
             [("p_any_ex_hpv_trich", True), ("p_hpv", True)] + [("p_any", True)] * trich + [("qaly", False), ("untreated_days", False)]]
    d = native_order(native[(native.profile == prof) & (native.partners == PARTNERS)])
    fig, axes = plt.subplots(2, len(specs[0]), figsize=(19 + 2 * trich, 2.4 + 0.62 * len(d)), sharey=True)
    for row_axes, row_specs in zip(axes, specs):
        for ax, (m, pct) in zip(row_axes, row_specs):
            plots.forest(ax, d, m, log=True, percent=pct, title=SHORT_LABELS[m])
    fig.suptitle(f"Figure A2.{i + 12}. {PROFILE_LABELS[prof]}: each decade's ideal in its own decade, {PARTNERS} new partners a year (log scales)",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(h_pad=2.0)
    plt.show()
''')

md(r'''
## A3. Paired comparisons: how often does one strategy beat another?

Every strategy uses the same parameter draws, so for each draw we can ask which strategy did better. Each cell shows the share of draws in which the **row** strategy had a *lower* value than the **column** strategy, each in its own era. Near 50% means the dataset cannot tell them apart. Near 0% or 100% means the ranking holds across the whole uncertainty range.
''')

code(r'''
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    cells = {s: run.cell(prof, e, s, pool) for s, e in model.native_strategies(pool).items()}
    fig, axes = plt.subplots(1, 2, figsize=(20, 7.5))
    for ax, m in zip(axes, ("qaly", "p_any_ex_hpv_trich")):
        plots.p_better(ax, analysis.p_better_matrix(run, cells, m, PARTNERS), title=SHORT_LABELS[m])
    fig.suptitle(f"Figure A3.{i}. P(row beats column): {PROFILE_LABELS[prof]}, {PARTNERS} new partners a year", x=0.01, ha="left",
                 fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
out = []
for prof, pool in SCENARIOS:
    i16r, bio_r = ideal(pool, "2016", "realistic"), "ideal_2026_biomedical_realistic"
    pairs = [(BIO, "2026", ideal(pool, "2016"), "2016", "2026 bio vs 2016 ideal (perfect)"),
             (bio_r, "2026", i16r, "2016", "2026 bio vs 2016 ideal (realistic)"),
             (BIO, "2026", ideal(pool, "1996"), "1996", "2026 bio vs 1996 ideal (perfect)"),
             (bio_r, "2026", ideal(pool, "1996", "realistic"), "1996", "2026 bio vs 1996 ideal (realistic)"),
             (BIOC, "2026", BIO, "2026", "2026 + condoms vs 2026 bio (perfect)"),
             ("ideal_2026_biomedical_condoms_realistic", "2026", bio_r, "2026", "2026 + condoms vs 2026 bio (realistic)"),
             (ideal(pool, "2016"), "2016", ideal(pool, "2006"), "2006", "2016 ideal vs 2006 ideal (perfect)"),
             (i16r, "2016", ideal(pool, "2016"), "2016", "2016 ideal: realistic vs perfect"),
             (bio_r, "2026", BIO, "2026", "2026 bio: realistic vs perfect")]
    if not has_condoms_2026(pool):
        pairs = [p for p in pairs if "condoms" not in p[4]]
    for a, ea, b, eb, name in pairs:
        for m in ("p_any_ex_hpv_trich", "p_any_ex_hpv", "qaly", "untreated_days"):
            r, c = (analysis.paired(h, h.cell(prof, ea, a, pool), h.cell(prof, eb, b, pool), m, PARTNERS) for h in (run, check))
            out.append(dict(profile=prof, comparison=name, **r,
                            simple=f"{c['ratio_median']:.2f} ({c['ratio_p05']:.2f}–{c['ratio_p95']:.2f})"))
cmp = pd.DataFrame(out)
display(cmp[["profile", "comparison", "metric", "ratio_median", "ratio_p05", "ratio_p95", "p_a_better", "tie_share", "simple"]]
        .set_index(["profile", "comparison", "metric"]).style.format({"ratio_median": "{:.2f}", "ratio_p05": "{:.2f}", "ratio_p95": "{:.2f}",
                                                                      "p_a_better": "{:.0%}", "tie_share": "{:.0%}"})
        .set_caption("Table A3.1. Paired ratios (row ÷ column strategy), 90% intervals and P(first strategy lower). "
                     "Last column: the same ratio under the simple calculation. Table 2.1 of the main notebook is a subset of this table."))
''')

md(r'''
## A4. Every strategy in every era's partner pool

The cross grid runs every strategy in every era and pool. Strategies used before they existed are counterfactual. Moving along a row changes the era: the partner pool **and** the era-keyed harm rows (QALYs lost per HIV infection fall from 13 in 1996 to 5 in 2026, grade X; test sensitivity rises). Moving down a column changes only the strategy. Each pool's own decade ideals are listed; the other pool's are left out for readability.

The decomposition in the main notebook (Figure 6.1, Table 6.2) separates the three: partner pool era, harm-row era, and strategy. Each factor's effect is averaged over all orderings of switching the factors (a Shapley split of the paired log-ratio), with 90% intervals; the factors multiply to the total. Table A4.1 gives each factor's share of the change.
''')

code(r'''
grid = [c for prof, pool in SCENARIOS for e in ds.eras for s in ["none", *model.native_strategies(pool)] for c in [run.cell(prof, e, s, pool)]]
s5 = PersonRun(nw, cells=grid).summary(partners=PARTNERS, metrics=("qaly", "p_any_ex_hpv_trich"))
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    strategies = ["none", *model.native_strategies(pool)]
    fig, axes = plt.subplots(1, 2, figsize=(15, 6.2))
    for ax, (m, fmt) in zip(axes, [("qaly", "{:.2g}"), ("p_any_ex_hpv_trich", "{:.3f}")]):
        t = s5[s5.profile == prof].pivot(index="strategy", columns="era", values=f"{m}_median").loc[strategies]
        t.index = t.index.map(strategy_label)
        plots.heatmap(ax, t, fmt=fmt, title=f"Median {SHORT_LABELS[m]}")
        ax.set_xticks(range(t.shape[1]), t.columns, rotation=0, ha="center")
    fig.suptitle(f"Figure A4.{i}. {PROFILE_LABELS[prof]}: every strategy in every era's pool, {PARTNERS} new partners a year",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(DECOMPOSE)

code(r'''
decomp_shares = decomp[decomp.factor != "total"].pivot_table(index=["profile", "from", "metric"], columns="factor", values="share_of_log_change", sort=False)
display(decomp_shares[["partner pool era", "harm rows era", "strategy"]].style.format("{:.0%}")
        .set_caption("Table A4.1. Median share of the total log-change attributed to each factor (the effects themselves are in Table 6.2 of the main notebook). "
                     "Shares can exceed 100% or go negative when factors pull in opposite directions (e.g. a rising MSM bacterial-STI pool against a falling strategy effect)."))
''')

md(r'''
## A5. What drives the answer: global sensitivity

The Spearman rank correlation between each sampled dataset row and an output, across all draws. Each row is labelled with what it is (parameter: pathogen, act or site, era, pool, host, where the row is keyed by them; no era means the row covers every era) and prefixed with its evidence grade. A high-|ρ| row graded **C** or **X** is where better research would most change the conclusions.

Two outputs per scenario:
1. the absolute QALY burden of the 2026 biomedical strategy;
2. the ratio of 2026 biomedical to the pool's 2016 ideal (each in its own era, both at perfect adherence). This identifies which inputs decide *which strategy wins*.

Spearman ρ is rank-based, so it captures monotone main effects only; interactions (PrEP efficacy × condom effectiveness) are not separated, and ρ² is a screening measure rather than a variance decomposition. Rows that differ only by era share a draw (comonotonic coupling) and are shown once. `acts_per_partnership` does not appear: it is treated as between-partner variability, not as an uncertain parameter; §A6c and §A7d vary the number of encounters instead.
''')

code(r'''
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    fig, axes = plt.subplots(1, 2, figsize=(17, 6.2))
    plots.tornado(axes[0], analysis.sensitivity(run, bio["qaly"], top=14), title="QALYs lost: 2026 biomedical")
    plots.tornado(axes[1], analysis.sensitivity(run, bio["qaly"] / i16["qaly"], top=14),
                  title="QALY ratio: 2026 biomedical ÷ 2016 ideal")
    fig.suptitle(f"Figure A5.{i}. {PROFILE_LABELS[prof]}: the inputs that drive the result, {PARTNERS} new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout()
    plt.show()
''')

code(r'''
# Top drivers of the comparison on any infection except HPV and trichomoniasis, per scenario
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    display(analysis.sensitivity(run, bio["p_any_ex_hpv_trich"] / i16["p_any_ex_hpv_trich"], top=8)
            [["input", "quality", "basis", "rho"]].style.format({"rho": "{:+.2f}"}).hide(axis="index").set_caption(
        f"Table A5.{i}. {PROFILE_LABELS[prof]}: the eight inputs with the largest rank correlation (rho) with the ratio of the chance of any infection "
        "except HPV and trichomoniasis, 2026 biomedical ÷ 2016 ideal, at perfect adherence."))
''')

md(r'''
## A6. Other assumptions

Each subsection changes one assumption and re-runs only the cells it affects.
''')

md(r'''
### A6a. How the vaccines are modelled

By default, vaccines protect **per person**: a share VE of vaccinees cannot be infected and the rest face the unvaccinated risk. This matches how trial efficacy is measured, as a per-person reduction in incidence. HPV VE is the efficacy in type-naive recipients (~89%) times the share of 9v-type risk the product covers. The outcome is a **new** vaccine-type infection, so risk acquired before vaccination is not counted.

Tables A6.1 and A6.2 use the simple calculation (§A7), where each variant needs no new populations. Two alternatives, which together are the reference model's treatment:

- **Per act**: VE multiplies each act's transmission probability, like a condom. For vaginal sex, where HPV passes in about 1.6% of acts and most partners are seen a few times, this protects nearly as well. For receptive anal sex, where it passes in about 22% of acts, it does not: without condoms the vaccine-type risk is twice the default's (6.9% against 3.4% a year under biomedical; Table A6.1).
- **Prior-exposure discount**: VE is multiplied by (1 − the share of 9v-type risk already acquired at vaccination age). This answers a different question: the protection of someone vaccinated at that age, counting types they may already have had. The prior-exposure fractions are grade X; the dataset's default age is 25.

**Infections the person already has (not modelled).** Results are for someone susceptible: new HPV infections are not discounted for types the person already carries, or has cleared with some natural immunity. A rough bound, from the literature rather than this notebook:

- About 10–15% of adults carry at least one 9v type at a time, usually one or two of the nine.
- Natural immunity after clearance is partial in women and weak or absent in men.
- Together these would block perhaps 10–20% of 9v-type risk in women, less in men, and more in people with many past partners.

The discount scales every strategy's HPV risk by about the same factor. Someone carrying a type can't newly acquire it, vaccinated or not. The vaccine still protects against types a person has cleared: trial efficacy in women seropositive but DNA-negative for a type was high. So the discount lowers absolute HPV risk and P(any), but moves strategy comparisons only by HPV's share of the burden times that factor (§4 of the main notebook). HPV is 15–35% of the insertive-vaginal QALYs and at most about 12% of the MSM QALYs (Table 4.1 of the main notebook), so comparisons move by at most a few percent.

Other pathogens need no discount:

- **HPV reinfection after clearance** barely matters within one year, since infections take one to two years to clear.
- **Curable STIs:** expected infections already count repeat infections. The model doesn't block a new infection while one is untreated, which overcounts by about the share of the year spent infected: a few percent.
- **HIV, HSV-2 and hepatitis B:** results are for someone not already infected.
''')

code(r'''
# HPV annual risk and P(any) under each vaccine treatment: 2016 ideal and 2026 biomedical
vaccine_variants = {
    "per person, new infections (default)": {},
    "per act": dict(vaccines="per_act"),
    **{f"per person, prior-exposure discount, age {a}": dict(
        hpv_prior_exposure=True, overrides={"focal_age_at_hpv_vaccination": a}) for a in (15, 25, 35)},
    "per act + prior-exposure discount, age 25 (reference model)": dict(vaccines="per_act", hpv_prior_exposure=True),
}
rows_ = []
for name, kw in vaccine_variants.items():
    r = check if not kw else Model(ds, Opts(**kw)).run(cells=HEADLINE)   # the simple calculation; same draw count and seed, so paired
    for prof, pool in SCENARIOS:
        for e, s in [("2016", ideal(pool, "2016")), ("2026", BIO)]:
            m = r.metrics(r.cell(prof, e, s, pool), PARTNERS)
            rows_.append(dict(variant=name, scenario=PROFILE_SHORT[prof],
                              strategy="2016 ideal" if e == "2016" else "2026 bio",
                              hpv=np.median(m["annual_hpv9v"]), p_any=np.median(m["p_any"])))
hpv = pd.DataFrame(rows_)
for no, (col, title) in enumerate([("hpv", "Median annual risk of a vaccine-type (9v) HPV infection"), ("p_any", "Median chance of any infection")], 1):
    display(hpv.pivot_table(index="variant", columns=["scenario", "strategy"], values=col, sort=False)
            .style.format(plots.pct).set_caption(f"Table A6.{no}. {title} under each way of modelling the vaccines, {PARTNERS} new partners a year."))
''')

md(r'''
### A6b. Strategy variants

These are what-if strategies added in memory; the dataset files are unchanged. Each inherits its base strategy's era and pool. Adherence is not a variant: every ideal runs at both levels (§1 and §2 of the main notebook, §A3 here). Table A6.3 has the numbers and Figure A6.1 draws them.

- **Lenacapavir in place of oral PrEP** matters most for MSM who would not take pills as prescribed: at realistic adherence it lowers biomedical's QALYs lost to 0.28–0.47 times, because the model has an injection working as well as in its trials, with no daily pill to miss. At perfect adherence the gain is smaller and less sure (0.80–0.93). It has no activity against hepatitis B, so it raises hepatitis B six- to sevenfold at perfect adherence, from a very low level. For heterosexual people and WSW it hardly changes QALYs lost.
- **Leaving doxyPEP out** of biomedical multiplies QALYs lost by 1.7–2.0 in most scenarios and 2.7 for insertive MSM.
- **Leaving PrEP out** of the 2016 MSM ideal multiplies them by 1.3–2.2.
- **How often trichomoniasis is tested for** (Table A6.3b). A routine test looks for trichomoniasis for only a share of the people who test (about a third of women and a fifth of men). Biomedical asks for it at every quarterly test, so a woman with male partners carries untreated trichomoniasis for about 10 days a year (5.7–18), out of 17 with any untreated curable infection, and an infection goes untreated for about 38 days. Two variants have the person ask less often:
  - *the routine panel alone*, as most people get it: about four times the days with untreated trichomoniasis (4.2 times, 2.9–6.0; 41 days a year), and an infection goes untreated for about 158 days;
  - *the routine panel and a test asked for once a year*: about twice the days (2.2 times, 1.9–2.4; 21 days a year).

  For men with female partners it matters less (1.5 and 1.4 times), because their infections mostly clear in a few weeks, tested or not. Nothing else the notebook reports changes: testing does not alter the chance of infection, or QALYs as counted here. If harm shrinks with time untreated, the upper bound of §A6c, the routine panel alone raises a woman's QALYs lost 1.14 times (1.02–1.39). The variants change one person's testing; everyone else tests as before.
''')

code(r'''
variants = {
    "msm_2016_no_prep": dict(base="ideal_msm_2016_perfect", prep="none"),
    "2026_bio_lenacapavir": dict(base=BIO, prep="lenacapavir"),
    "2026_bio_no_doxypep": dict(base=BIO, doxypep=False),
    "2026_bio_realistic_lenacapavir": dict(base="ideal_2026_biomedical_realistic", prep="lenacapavir"),
}
# the 2026 ideals ask for trichomoniasis at every routine test. Asking less: the routine panel as most people get it
# (a share of people have trichomoniasis on it, the rest never), and that panel plus asking once a year
asking = {"2026_bio_trich_panel_only": dict(base=BIO, trich_test_interval_days=None),
          "2026_bio_trich_yearly": dict(base=BIO, trich_test_interval_days=365)}
run.add_strategies({**variants, **asking})           # what one person does; the populations stay as they are
bases = {"msm_2016_no_prep": ("2016", "ideal_msm_2016_perfect"), "2026_bio_lenacapavir": ("2026", BIO),
         "2026_bio_no_doxypep": ("2026", BIO), "2026_bio_realistic_lenacapavir": ("2026", "ideal_2026_biomedical_realistic")}
# what each variant can move: how often the test is asked for changes how long an infection lasts, not the chance of catching one
ASKING_METRICS = ("untreated_days_trichomoniasis", "untreated_days", "qaly_duration_scaled")
rows_ = []
for prof, pool in SCENARIOS:
    for v, (e, base) in {**bases, **{v: ("2026", BIO) for v in asking}}.items():
        if not model.native(v, e, pool) or (v in asking and not passes_trich(prof, pool)):
            continue
        for m in (ASKING_METRICS if v in asking else ("qaly", "p_any_ex_hpv_trich", "annual_hiv", "annual_hbv")):
            r = analysis.paired(run, run.cell(prof, e, v, pool), run.cell(prof, e, base, pool), m, PARTNERS)
            rows_.append(dict(profile=prof, variant=v, vs=strategy_label(base), metric=m,
                              ratio=f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f})", p_variant_lower=r["p_a_better"]))
display(pd.DataFrame(rows_).set_index(["profile", "variant", "vs", "metric"]).style.format({"p_variant_lower": "{:.0%}"})
        .set_caption("Table A6.3. Variant ÷ its base strategy, paired (same draws): median ratio, 90% interval, P(variant lower). "
                     "For the two variants that ask for a trichomoniasis test less often than biomedical does: expected days a year with untreated trichomoniasis, with any "
                     "untreated curable infection, and QALYs lost if harm shrinks with time untreated (an upper bound on what testing is worth); "
                     "the chance of infection and the notebook's QALYs do not change. Scenarios whose acts do not pass it on are left out."))

# the same in days: what a year's trichomoniasis infections cost in untreated time, by how often the person is tested for it
days_ = []
days_text = lambda x: "{0:.{d}f} ({1:.{d}f}–{2:.{d}f})".format(np.median(x), np.quantile(x, 0.05), np.quantile(x, 0.95), d=0 if np.median(x) >= 10 else 1)
for prof, pool in SCENARIOS:
    if passes_trich(prof, pool):
        for label, s in [("asked for at every test (the ideal)", BIO), ("routine panel + asked for once a year", "2026_bio_trich_yearly"),
                         ("routine panel only", "2026_bio_trich_panel_only")]:
            m = run.metrics(run.cell(prof, "2026", s, pool), PARTNERS)
            days_.append({"scenario": PROFILE_SHORT[prof], "2026 biomedical": label,
                          "days with untreated trichomoniasis": days_text(m["untreated_days_trichomoniasis"]),
                          "days with any untreated curable infection": days_text(m["untreated_days"]),
                          "trichomoniasis: days untreated per infection": days_text(m["untreated_days_trichomoniasis"] / m["infections_trichomoniasis"])})
display(pd.DataFrame(days_).set_index(["scenario", "2026 biomedical"]).style.set_caption(
    f"Table A6.3b. How often trichomoniasis is tested for, 2026 biomedical at perfect adherence, {PARTNERS} new partners a year: expected days a year "
    "carrying an untreated infection, median (90% interval). The ideal asks for the test at every quarterly test. 'Routine panel only': the "
    "quarterly tests look for trichomoniasis for the share of people whose panel includes it (about a third of women and a fifth of men) and "
    "never for the rest."))
''')

code(r'''
# Figure A6.1: each variant against its base strategy (Table A6.3)
VARIANT_LABEL = {"msm_2016_no_prep": "2016 MSM ideal without PrEP", "2026_bio_lenacapavir": "2026 biomedical with lenacapavir",
                 "2026_bio_no_doxypep": "2026 biomedical without doxyPEP", "2026_bio_realistic_lenacapavir": "2026 biomedical, realistic, with lenacapavir"}
fig, axes = plt.subplots(1, 2, figsize=(14.5, 7.4), sharey=True)
for ax, (m, name) in zip(axes, [("qaly", "QALYs lost"), ("p_any_ex_hpv_trich", "Any infection except HPV and trichomoniasis")]):
    items = []
    for v, color in zip(bases, SLOTS):
        for prof, pool in SCENARIOS:
            if model.native(v, bases[v][0], pool):
                r = analysis.paired(run, run.cell(prof, bases[v][0], v, pool), run.cell(prof, bases[v][0], bases[v][1], pool), m, PARTNERS)
                items.append((PROFILE_SHORT[prof] + " " * list(bases).index(v), Interval(r["ratio_p05"], r["ratio_median"], r["ratio_p95"]), color, False))
    ci_rows(ax, items)
    ax.set_title(name, fontsize=10); ax.set_xlabel("variant ÷ its base strategy (log scale)")
dot_legend([(VARIANT_LABEL[v], color, False) for v, color in zip(bases, SLOTS)], fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.07))
fig.suptitle(f"Figure A6.1. Strategy variants against their base strategy, {PARTNERS} new partners a year: median and 90% interval",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
### A6c. Structural choices

Table A6.4 gives 2026 biomedical under each choice, and Figure A6.2 the headline QALY comparison at perfect adherence. Each variant that changes the populations solves them again and fits them to the surveys again.

- **Also the main or established partners usual at that count**: the person, and everyone else, has the relationships the surveys find alongside new partners. For MSM those are main partners (ARTnet); for heterosexual people, partners they first had sex with more than a year ago (NSFG), and the population is solved and fitted again with a γ of 0.75, the value that fits it best (network appendix Table A2.4).
- **No casual partners either (MSM)**: the person has one-time partners only.
- **Every new partnership a standard one**: every new partnership, MSM's one-time partners included, has the simple calculation's distribution of encounters, a median of about three and few long ones.
- **Half, or twice, the encounters with each new partner** (heterosexual people and WSW), against the number the survey gives.
- **Condoms fail in 24%, or 3.5%, of uses**: the two ends of the measured range, against 9% (§A7c).
- **Chlamydia passes 2.2 times less easily in oral sex**, in both directions. No study has measured this, and the model's value is an assumption. It was set beside a value for vaginal sex about 2.2 times the one the model uses, so the variant puts the two back in the same proportion. Whether the model should do that is an open question ([docs/strategy_model.md](docs/strategy_model.md)).
- **Nobody changes activity class**, and **every partner counts in full for herpes, HIV and hepatitis B**: two structural choices of the network model for heterosexual people and WSW (§A2 and §A5 of the network appendix).
- **No calibration multiplier on the person's risk**: the populations are fitted as usual, and the person's own risk is what the inputs give without the multiplier.
- **PrEP on HIV only**: oral PrEP does not act on hepatitis B. The variant shows how much of the headline rests on the evidence that it does (dataset row `prep_efficacy_oral_high_adherence`, hbv).
- **Independent eras**: the default couples rows that differ only by era (they share a quantile, as if era estimates share their systematic error, e.g. one survey method); this variant draws each era independently, which widens cross-era intervals and pulls P(beats) toward 50%.
- **Testing-linked QALYs** (*conjecture*): the burden of curable infections scales with expected time untreated, relative to symptom-driven care alone. This credits screening in health terms. The published QALYs per infection already reflect typical US care, so treat it as an upper bound on testing's health value.

**What moves the headline.** For men with female partners at perfect adherence the 2016 ideal is ahead in the model as used (1.21, in 89% of draws) and in every variant. For women with male partners the two are close to level in the model as used (1.07, with the 2016 ideal ahead in 61% of draws), and the variants move them both ways, from 0.59 to 1.32.

- *Encounters.* With twice as many the ratios are 0.99 for women and 1.15 for men, with half as many 1.16 and 1.27, and with the standard partnerships 1.19 and 1.42.
- *Condom failure* matters more for women: 0.90 at the top of its range, with biomedical ahead in 69% of draws, and 1.24 at the bottom, with the 2016 ideal ahead in 78%. For men the ratios are 1.06 and 1.32.
- *Chlamydia in oral sex* moves women furthest towards the 2016 ideal: if it passes 2.2 times less easily the ratio is 1.32, with the 2016 ideal ahead in 88% of draws. Condoms are not used for oral sex, so the less of the chlamydia passes that way, the more of it they stop. The chance of any infection except HPV and trichomoniasis moves too, from 1.03 to 1.18. So "close to level" depends on this assumed value. For men the QALY ratio is 1.27.
- *Credit for testing* is the one choice that puts biomedical clearly ahead for women, in 99% of draws (0.59); for men it does not (1.19). Part of that credit is biomedical's tests looking for trichomoniasis every time (§A6b).
- *Established partners, herpes counting in full and movement between classes* matter less (1.06–1.14 for women, 1.25–1.28 for men).

Table A6.4 changes only a few of the inputs. Among all of them, two move the women's ratio more than condom failure does: chlamydia's transmission per act in oral sex, and doxyPEP's efficacy against chlamydia at the cervix and vagina, which is extrapolated and has no variant here (Figure A5.1).

For MSM it is who comes with the one-time partners, how often condoms fail, and the credit given to testing. With nobody seen twice biomedical does better: level for receptive partners (0.95) and ahead for versatile ones (0.67). With main partners as well the 2016 ideal is more likely ahead for receptive partners (1.16) and the two are level for versatile ones (0.97). Condom failure moves receptive partners about as far: 0.88 at the top of its range and 1.16 at the bottom. With testing-linked QALYs the 2016 ideal, which tests as often, is ahead for both (1.74 and 1.37). Nothing changes the answer for sex between women (0.45–0.60).

**Known-positive partners.** The no-prevention baseline has no sexual-health conversation, so partners who know they have HSV-2 or hepatitis B are in its pool. Table A6.5 shows what they add. HPV partners are never excluded: most people don't know their HPV status, and knowing it rarely changes who people have sex with. Some people avoid partners with visible genital warts (HPV 6 and 11); that is not modelled.
''')

code(r'''
# Each variant solves the 2016 and 2026 populations again with one thing changed, then reads the person off them
def variant(**kw):
    return PersonRun(Network(ds, NetOptions(n_draws=N_DRAWS, **kw)))

def condoms_fail(share):
    """the dataset with a fixed share of condom uses leaving the partner exposed (every infection but HSV-2, which has its own row)"""
    row = dict(param_id="condom_effectiveness", pathogen=next(r["pathogen"] for r in ds.rows if r["param_id"] == "condom_effectiveness" and "hiv" in r["pathogen"]))
    return ds.with_rows([(row, dict(dist="point", low="", mode=1 - share, high=""))])

def encounters_times(x):
    """the dataset with x times the survey's encounters with each new partner (heterosexual people, WSW)"""
    rows = {p: next(r for r in ds.rows if r["param_id"] == p) for p in ("new_partner_encounters_per_year", "encounters_per_new_partner")}
    return ds.with_rows([(dict(param_id=p), {c: x * float(r[c]) for c in ("low", "mode", "high")}) for p, r in rows.items()])
# established partners as the survey finds them, for the populations and the person; γ refitted: network appendix, Table A2.4
with_settled = Network(ds, NetOptions(n_draws=N_DRAWS, overlap=True, elasticity={"het": 0.75, "wsw": 0.75}))

def oral_chlamydia_times(x):
    """the dataset with chlamydia's transmission per act in oral sex, which is assumed, x times as high in both directions"""
    rows = [r for r in ds.rows if r["param_id"] == "per_act" and r["pathogen"] == "chlamydia" and r["act"].startswith(("fellatio", "cunnilingus"))]
    assert len(rows) == 2
    return ds.with_rows([({c: r[c] for c in ("param_id", "pathogen", "act")}, {c: x * float(r[c]) for c in ("low", "mode", "high")}) for r in rows])
structural = {
    "the model as used": run,
    "also the main or established partners usual at that count": PersonRun(with_settled, ongoing="population"),
    "every new partnership a standard one": variant(budget=False),
    "half the encounters with each new partner": PersonRun(Network(encounters_times(0.5), NetOptions(n_draws=N_DRAWS))),
    "twice the encounters with each new partner": PersonRun(Network(encounters_times(2), NetOptions(n_draws=N_DRAWS))),
    "nobody changes activity class": variant(turnover=0),
    "every partner counts in full for herpes, HIV and hepatitis B": variant(caught_once=True),
    "no casual partners either (MSM)": PersonRun(nw, ongoing=0),
    "no calibration multiplier on the person's risk": PersonRun(nw, calibrated=False),
    "condoms fail in 3.5% of uses": PersonRun(Network(condoms_fail(0.035), NetOptions(n_draws=N_DRAWS))),
    "condoms fail in 24% of uses": PersonRun(Network(condoms_fail(0.24), NetOptions(n_draws=N_DRAWS))),
    "chlamydia passes 2.2 times less easily in oral sex": PersonRun(Network(oral_chlamydia_times(1 / 2.2), NetOptions(n_draws=N_DRAWS))),
    "PrEP on HIV only": variant(model={"prep_hbv": False}),
    "independent eras": variant(model={"era_coupling": "independent"}),
}
# The variants' populations are solved in parallel processes, two variants at a time (the same arrays as solving them one by
# one), and let go once the variant's rows are in: kept, they would take several GB. One needed again is solved again when asked.
VARIANT_NETWORKS = list({id(r.network): r.network for r in structural.values() if r.network is not nw}.values())
def populations_of(network):
    return [(network, run.place[pool][0], era) for pool in dict.fromkeys(pool for _, pool in SCENARIOS) for era in ("2016", "2026")]
rows_ = []
def compare(name, r, prof, pool, m_in, m_out=None):
    bio = r.metrics(r.cell(prof, "2026", BIO, pool), PARTNERS)[m_in]
    i16 = r.metrics(r.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)[m_in]
    rows_.append(dict(variant=name, profile=prof, metric=m_out or m_in,
                      bio_median=np.median(bio), bio_p05=np.quantile(bio, .05), bio_p95=np.quantile(bio, .95),
                      ratio_vs_2016=np.median(bio / i16), p_bio_better=analysis.p_lower(bio, i16)))
by_variant = {}
for i in range(0, len(VARIANT_NETWORKS), 2):
    pair_ = VARIANT_NETWORKS[i:i + 2]
    solve_many([job for network in pair_ for job in populations_of(network)])
    for name, r in structural.items():
        if r.network in pair_:
            start = len(rows_)
            for prof, pool in SCENARIOS:
                for m in ("qaly", "p_any_ex_hpv_trich"):
                    compare(name, r, prof, pool, m)
            by_variant[name] = rows_[start:]
    for network in pair_:
        network._solutions.clear()
for name, r in structural.items():
    if r.network is nw:
        start = len(rows_)
        for prof, pool in SCENARIOS:
            for m in ("qaly", "p_any_ex_hpv_trich"):
                compare(name, r, prof, pool, m)
        by_variant[name] = rows_[start:]
rows_ = [row for name in structural for row in by_variant[name]]            # in the order the variants are listed
for prof, pool in SCENARIOS:
    compare("testing-linked QALYs", run, prof, pool, "qaly_duration_scaled", "qaly")
display(pd.DataFrame(rows_).set_index(["profile", "metric", "variant"]).sort_index()
        .style.format({"bio_median": "{:.3g}", "bio_p05": "{:.3g}", "bio_p95": "{:.3g}", "ratio_vs_2016": "{:.2f}", "p_bio_better": "{:.0%}"})
        .set_caption("Table A6.4. 2026 biomedical (perfect) under each structural variant, and its paired ratio to the 2016 ideal."))

# What the baseline's known-positive partners add: default baseline ÷ baseline with them excluded
excl = PersonRun(nw, always_ask=True)
rows_ = []
for prof, pool in SCENARIOS:
    for k in ("annual_hsv2", "annual_hbv", "qaly", "p_any_ex_hpv_trich"):
        r = analysis.paired(run, run.cell(prof, "2026", "none", pool), excl.cell(prof, "2026", "none", pool), k, PARTNERS, run_b=excl)
        rows_.append(dict(profile=prof, metric=k, ratio=f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f})"))
display(pd.DataFrame(rows_).pivot(index="profile", columns="metric", values="ratio")
        .style.set_caption("Table A6.5. 2026 baseline with known-positive HSV-2/HBV partners in the pool ÷ without them (paired)."))
''')

code(r'''
# Figure A6.2: the headline QALY ratio under each structural variant (Table A6.4)
fig, axes = plt.subplots(2, 3, figsize=(15.5, 7.2), sharex=True, sharey=True)
for ax, (prof, pool) in zip(axes.flat, SCENARIOS):
    items = []
    for name, r in list(structural.items()) + [("testing-linked QALYs", run)]:
        metric = "qaly_duration_scaled" if name == "testing-linked QALYs" else "qaly"
        ratio = r.metrics(r.cell(prof, "2026", BIO, pool), PARTNERS)[metric] / r.metrics(r.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)[metric]
        items.append((name, ratio, INK if name == "the model as used" else SLOTS[0], False))
    ci_rows(ax, items)
    ax.set_title(PROFILE_SHORT[prof], loc="left", fontsize=10)
for ax in axes[-1]:
    ax.set_xlabel("QALYs lost: 2026 biomedical ÷ 2016 ideal (log scale)")
dot_legend([("the model as used", INK, False), ("one assumption changed", SLOTS[0], False)], fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.04))
fig.suptitle(f"Figure A6.2. The headline comparison at perfect adherence under each structural variant, {PARTNERS} new partners a year: median and 90% interval",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
### A6d. Sex between women: which act the result rests on

No study has measured how easily infections pass by fingers, vulva-to-vulva contact or a shared toy, so it matters which act the result rests on. Each column of Table A6.6 runs the same person again with one act left out of every partnership, and gives the share of expected infections, or QALYs, that disappears.

No act carries most of the harm. Oral sex carries the largest share, then vulva-to-vulva contact and fingers. The shares restate the assumed per-act values: they show which assumption matters, and are not evidence about the acts.
''')

code(r'''
WSW_ACTS = {"oral sex": "oral", "fingers": "main", "vulva to vulva": "genital", "shared toys": "toys"}     # act groups in strategies.yaml
WSW_CELLS = [("2026", "none"), ("2016", "ideal_wsw_2016_perfect"), ("2026", BIO)]
wsw_runs = {act: PersonRun(nw, drop=(group,)) for act, group in WSW_ACTS.items()}

def act_share(x, y):
    return np.nan if np.all(x == 0) else float(np.median(1 - y[x > 0] / x[x > 0]))

main_count = [k for k in pathogen_order if k not in COUNTED_APART]
rows_ = {}
for era, strat in WSW_CELLS:
    a = run.metrics(run.cell("wsw", era, strat, "wsw"), PARTNERS)
    for act, vr in wsw_runs.items():
        b = vr.metrics(vr.cell("wsw", era, strat, "wsw"), PARTNERS)
        col = {PATHOGEN_LABELS[k]: act_share(a[f"infections_{k}"], b[f"infections_{k}"]) for k in pathogen_order}
        col["All except HPV and trichomoniasis"] = act_share(sum(a[f"infections_{k}"] for k in main_count), sum(b[f"infections_{k}"] for k in main_count))
        col["QALYs lost"] = act_share(a["qaly"], b["qaly"])
        rows_[(f"{era} · {strategy_label(strat, adherence=False)}", act)] = col
t6a = pd.DataFrame(rows_)
t6a.columns = pd.MultiIndex.from_tuples(t6a.columns, names=["strategy", "act removed"])
display(t6a.style.format("{:.0%}", na_rep="–").set_caption(
    f"Table A6.6. Sex between women: median share of each risk removed when one act is left out of every partnership, "
    f"{PARTNERS} new partners/yr (paired with the main run). Columns: strategy, then the act removed."))
''')

md(r'''
## A7. The simple calculation

The simple calculation is the check on the headline in §7 of the main notebook. Every new partner is a draw from a pool with survey prevalence, has about three encounters with the person (the median; it varies between partners), and adds its own chance of infection. Nobody is seen outside that count and nothing is fitted. It shares every input and every draw with the network calculation, so it checks the calculation, not the data.

Figure A7.1 and Table A7.1 move from one to the other a step at a time, for the headline comparison at perfect adherence. Each step adds to the one above it.

1. **Encounters.** Heterosexual people and WSW get the encounters a US survey finds with each new partner, for someone with five a year: the same median of about three, but many seen once and a few seen often. MSM get one, because their new partners are one-time partners.
2. **Partners by activity class.** Partners have the prevalence of the people someone with that many partners meets, and exposure rises more slowly than partner count.
3. **Casual partners**, for MSM.
4. **Calibration.** The person's risk is multiplied by the factor that makes the model reproduce survey prevalence.

**For heterosexual people** the steps are small. For women the ratio goes from 1.2 in the simple calculation to 1.1 with the survey's encounters and stays there, and the share of draws with the 2016 ideal ahead falls from 75% to 61% over all the steps. For men the ratio goes from 1.4 to 1.2, and the 2016 ideal stays ahead throughout. What calibration changes most is the level: under the 2016 ideal the chance of any infection except HPV and trichomoniasis goes from about 3% a year to 18% for women and 13% for men, nearly all of it chlamydia and gonorrhea.

**For MSM** two steps pull in opposite directions. One encounter per partner favours biomedical (0.63 for receptive partners), because over one encounter there is little HIV and a lot of syphilis. Casual partners, with many encounters each, bring the HIV back (0.91, and 1.0 once calibrated).

''')

code(r'''
# From the simple calculation to the network one, a step at a time; each strategy in its own decade, perfect adherence
def survey_encounters(pool):
    st = nw.solve(run.place[pool][0], "2026").st
    return dict(acts_median=float(np.median(st.encounters(float(PARTNERS)))), acts_log_sd=float(np.median(st.enc_sd)))
spread = {pool: Model(ds, Opts(**(dict(acts_median=1e-3) if pool == "msm" else survey_encounters(pool)))) for _, pool in SCENARIOS}     # MSM: one-time partners, one encounter (the floor)
new_only, no_kappa = PersonRun(nw, ongoing=0, calibrated=False), PersonRun(nw, calibrated=False)
rows_, steps = [], {}
for prof, pool in SCENARIOS:
    cells = [Cell(prof, pool, "2026", BIO), Cell(prof, pool, "2016", ideal(pool, "2016"))]
    stages = [("simple calculation", check),
              ("one encounter with each partner" if pool == "msm" else "encounters as the survey finds them", spread[pool].run(cells=cells)),
              ("partners by activity class, uncalibrated", new_only)]
    stages += [("and casual partners", no_kappa)] if pool == "msm" else []
    for label, r in stages + [("calibrated: network calculation", run)]:
        bio, i16 = (r.metrics(c, PARTNERS) for c in cells)
        ratio = bio["qaly"] / i16["qaly"]
        steps.setdefault((prof, pool), []).append((label, ratio, SLOTS[0] if r is check else INK if r is run else MUTED, False))
        share = lambda k: f"{i16[f'qaly_{k}'].mean() / i16['qaly'].mean():.0%}"
        rows_.append({"scenario": PROFILE_SHORT[prof], "step": label, "QALYs lost: biomedical ÷ 2016 ideal": plots.mi(ratio, digits=1),
                      "biomedical lower in": f"{analysis.p_lower(bio['qaly'], i16['qaly']):.0%}", "any except HPV and trichomoniasis, 2016 ideal": f"{np.median(i16['p_any_ex_hpv_trich']):.1%}",
                      "curable": f"{(sum(i16[f'qaly_{k}'].mean() for k in ('chlamydia', 'gonorrhea', 'syphilis', 'trichomoniasis')) / i16['qaly'].mean()):.0%}",
                      "herpes": share("hsv2"), "HIV": share("hiv")})
fig, axes = plt.subplots(2, 3, figsize=(16, 6), sharex=True)
for ax, ((prof, pool), items) in zip(axes.flat, steps.items()):
    ci_rows(ax, items); ax.set_title(PROFILE_SHORT[prof], loc="left", fontsize=10)
for ax in axes[-1]:
    ax.set_xlabel("QALYs lost: 2026 biomedical ÷ 2016 ideal (log scale)")
fig.suptitle(f"Figure A7.1. From the simple calculation to the network one, a step at a time (each row adds to the one above), {PARTNERS} new partners a year: median and 90% interval",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout(); plt.show()
display(pd.DataFrame(rows_).set_index(["scenario", "step"]).style.set_caption(
    f"Table A7.1. From the simple calculation to the network one, {PARTNERS} new partners a year, perfect adherence, each strategy in its own decade. Each step adds to the one above. "
    "Median (90% interval) of the paired ratio, the share of draws in which biomedical is lower, the 2016 ideal's chance of any infection except HPV and trichomoniasis, and the shares of its mean QALYs lost."))
''')

md(r'''
### A7b. The simple calculation against cohorts

This is a check of order of magnitude. Each cohort reports diagnoses per 100 person-years and does not report how many new partners its members had, so Figure A7.2 gives the number of new partners a year at which the simple calculation would reproduce the observed rate. A value far above what such a cohort could plausibly have means the risk per partner is too low. For each cohort the calculation uses the closest strategy at realistic adherence and multiplies expected infections by the chance that an infection is diagnosed under the cohort's testing schedule.

For chlamydia, gonorrhea and HIV in cohorts of MSM on PrEP and in a trial's placebo arm it needs 31–69 new partners a year, so for people like them its risk is probably several-fold too low. Two comparisons come out near plausible rates, at about 7–9 partners a year: syphilis in the PrEP cohort and HSV-2 in a vaccine trial's control arm. Chlamydia needs about 15 in a cohort of young women, and 97 for CDC's modelled incidence among all US women aged 15–24, so its risk per partner is probably too low for women too.

The network calculation is compared with cohorts in §5 of the network notebook.
''')

code(r'''
val_ds = ds.with_strategies({"prep_quarterly_realistic": dict(base="ideal_2026_biomedical_realistic", doxypep=False)})
vm = Model(val_ds, Opts())
targets = [
    dict(cohort="PrEPX 2016-18: MSM on PrEP, quarterly testing", profile="versatile_anal", pool="msm", era="2016",
         strategy="ideal_msm_2016_realistic", interval=91, rows=[("observed_incidence", k) for k in ("chlamydia", "gonorrhea", "syphilis")]),
    dict(cohort="DoxyPEP trial 2020-22, standard-of-care arm: MSM/TGW on PrEP, quarterly testing", profile="versatile_anal", pool="msm",
         era="2026", strategy="prep_quarterly_realistic", interval=91,
         rows=[("observed_quarterly_incidence_any", "chlamydia;gonorrhea;syphilis"), ("observed_quarterly_incidence", "chlamydia")]),
    dict(cohort="iPrEx placebo arm 2007-09: MSM/TGW, condoms and counselling", profile="versatile_anal", pool="msm", era="2006",
         strategy="ideal_msm_2006_realistic", interval=182, rows=[("observed_incidence", "hiv")]),
    dict(cohort="iPrEx OLE 2011-13: no PrEP drug detected", profile="versatile_anal", pool="msm", era="2016",
         strategy="ideal_msm_2006_realistic", interval=91, rows=[("observed_incidence", "hiv")]),
    dict(cohort="Herpevac control arm 2002-08: HSV-seronegative women 18-30", profile="receptive_vaginal", pool="msw", era="2006",
         strategy="ideal_1996_realistic", interval=None, rows=[("observed_incidence", "hsv2")]),
    dict(cohort="POPI cohort 2004-06: sexually active women 16-27, UK, retested after a year", profile="receptive_vaginal", pool="msw",
         era="2006", strategy="ideal_2006_realistic", interval=365, rows=[("observed_incidence", "chlamydia")]),
    dict(cohort="US women 15-24, 2018 (modelled infections, all women)", profile="receptive_vaginal", pool="msw", era="2016",
         strategy="ideal_2016_realistic", interval=None, rows=[("observed_incidence", "chlamydia")]),
]
rows_, implied_draws = [], []
for t in targets:
    vr = vm.run(eras=[t["era"]], strategies=[t["strategy"]], scenarios=[(t["profile"], t["pool"])])
    c = vr.cell(t["profile"], t["era"], t["strategy"], t["pool"])
    res = vr.results[c]
    host = vm.cfg["act_profiles"][t["profile"]]["host"]
    for pid, paths in t["rows"]:
        ks = paths.split(";")
        i = val_ds.match(pid, ks[0], t["era"], t["pool"])
        obs = vm.draws.row(i)
        # expected *diagnosed* infections per partner, summed over the pathogens the target counts
        per_partner = sum(res.p_partner[vr.pathogens.index(k)] * (1 - res.immune[vr.pathogens.index(k)])
                          * vm.detection_probability(k, t["era"], host, t["interval"], res.site_share[k], t["pool"]) for k in ks)
        if pid.startswith("observed_quarterly"):
            # share of quarters with >=1 diagnosis = 1 - exp(-N * per_partner / 4)
            pred = {N: 1 - np.exp(-N * per_partner / 4) for N in (5, 15)}
            implied = -4 * np.log(1 - obs) / per_partner
            fmt = lambda x: f"{np.median(x):.0%} ({np.quantile(x, .05):.0%}–{np.quantile(x, .95):.0%})"
            unit = "share of quarters"
        else:
            pred = {N: 100 * N * per_partner for N in (5, 15)}
            implied = obs / 100 / per_partner
            fmt = lambda x: f"{np.median(x):.2g} ({np.quantile(x, .05):.2g}–{np.quantile(x, .95):.2g})"
            unit = "per 100 PY"
        implied_draws.append((t["cohort"].split(":")[0], ks, implied))
        rows_.append({"cohort": t["cohort"], "pathogen(s)": paths.replace(";", "+"), "unit": unit, "observed": fmt(obs),
                      "model @5 partners/yr": fmt(pred[5]), "model @15 partners/yr": fmt(pred[15]),
                      "implied partners/yr": f"{np.median(implied):.1f} ({np.quantile(implied, .05):.1f}–{np.quantile(implied, .95):.1f})",
                      "strategy": strategy_label(t["strategy"]) if t["strategy"] in STRATEGY_POS else "PrEP + quarterly testing, no doxyPEP · realistic"})
fig, ax = plt.subplots(figsize=(10.5, 0.45 * len(implied_draws) + 2.0))
ci_rows(ax, [(f"{cohort}: {', '.join(PATHOGEN_LABELS[k] for k in ks)}", implied, PATHOGEN_COLORS[ks[0]] if len(ks) == 1 else INK, False)
             for cohort, ks, implied in implied_draws], ref=None, band=(2, 15))
ax.set_xlabel("new partners a year at which the model reproduces the observed rate (log scale; grey: the 2–15 the notebooks report)")
shown_ = list(dict.fromkeys(ks[0] for _, ks, _ in implied_draws if len(ks) == 1))
dot_legend([(PATHOGEN_LABELS[k], PATHOGEN_COLORS[k], False) for k in shown_] + [("several infections counted together", INK, False)],
           ax=ax, loc="upper center", bbox_to_anchor=(0.3, -0.2), ncol=3, fontsize=8.5)
ax.set_xticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
fig.suptitle("Figure A7.2. New partners a year the simple calculation needs to match each cohort: median and 90% interval", x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()

display(pd.DataFrame(rows_).set_index(["cohort", "pathogen(s)"])
        .style.set_caption("Table A7.2. Observed cohort incidence vs the simple calculation (expected diagnosed infections at the cohort's screening interval), "
                           "and the new-partner rate at which the model matches the observation."))
''')

md(r'''
### A7c. Do the model's condoms reproduce the condom studies?

The model's condom input is a measurement of single uses: the share that leave the partner as exposed as if no condom had been worn, from semen found after use in a trial and from problems people report. Studies of *infection* among people who say they always use condoms are not inputs, so they can test it. A study should see less protection than one use gives, for three reasons the model can work out:

- **Repeated exposure.** Over many acts with an infected partner the few failures add up, most for infections that pass easily.
- **Over-reporting.** Among women who said they used a condom every time, semen markers show that 10–56% had had unprotected sex. The model takes 30% (12–55%), with about half of those people's sex unprotected (assumed).
- **The comparison group**, who in several studies used condoms some of the time.

Each study gets its own number of encounters with an infected partner and its own comparison group. Studies are graded on three questions about their design: were partners known to be infected, or each person compared with themselves; were the infections new; was condom use asked about for the same period. Three yeses are strong, two fair. The rest are shown and not counted, and the [log of references not used](safer-dataset/EXCLUDED_REFERENCES.md) says why for each. The questions were written after the model's misses were known.

**The model reproduces nine of the ten strong and fair studies** (Table A7.3, Figure A7.3), including all four strong ones, with nothing fitted to them. With every report taken at its word it reproduces five. Asked the other way round, the studies want 16% of uses to fail (6–27%), which covers the measured rate (Table A7.4).

**HPV has two studies, and the model is inside both intervals.** For university women (Winer 2006) it gives consistent users 0.34 of the comparison group's risk, where the study found 0.30 (0.10–0.60). For couples in which one partner was known to carry a type the other did not (Malagón 2021) it gives 0.44, where the study found 0.22 (0.05–0.61): less protection than observed, inside a wide interval. Both depend on HPV's transmission per act, because the more easily an infection passes, the less a condom that sometimes fails protects over many encounters. The value is about 1.6% (0.3–4.5%), worked out from how many infections those same couples shared. Their condom use entered that only as an average, so the comparison of couples who always and never used condoms is separate information: a test of the condom input, though not of the per-act value. An earlier guess of about 20% predicted 0.63 and 0.84 (Table A7.5).

**The one counted miss is Crosby 2003** (chlamydia, gonorrhea and trichomoniasis together in adolescent girls), which sits just outside its interval: the model predicts more protection than the study found. Its figures are quoted from another paper, not read in the original. Of the seven weak results the model agrees with five. The two it misses found less protection than it predicts: chlamydia in Paz-Bailey 2005 and trichomoniasis in Ahmed 2001, where infections may have been older than the condom use.

**Over a year with five new partners** (Table A7.6), a condom every time cuts a heterosexual person's HIV and trichomoniasis by about 80%, HPV by about 60%, chlamydia by about half and gonorrhea by about a third. Two things keep these below the 90% of a single act. Oral sex, which condoms do not cover, takes a share, most for syphilis, gonorrhea and chlamydia. And over the few partnerships that go on for many encounters the failures add up: with twice the encounters the figures fall by up to 6 points.

**Why it matters.** Condoms are the 2016 ideal's main tool, and at perfect adherence how often they fail can change which strategy is more likely ahead for women with male partners (Table A6.4).

''')

code(r'''
# Each study predicted from the model's own inputs, with the study's encounters and comparison group
studies = CondomStudies(model)
honest = CondomStudies(model, misreporting=False)
t73 = studies.table().assign(honest=honest.table().model)
GRADE_LABEL = {"strong": "strong: all three questions", "fair": "fair: two of the three", "weak": "weak: one or none (not counted)"}
counted = t73[t73.grade != "weak"]
tick = lambda yes: "yes" if yes else "no"
rr = lambda m, lo, hi: f"{m:.2f} ({lo:.2f}–{hi:.2f})"
display(pd.DataFrame([{"design": GRADE_LABEL[r.grade], "study": r.label, "partner known infected, or self-comparison": tick(r.known_exposure),
                       "infections new": tick(r.new_infections), "condom use asked for the same period": tick(r.same_period), "observed risk ratio (95% interval)": rr(r.observed, r.obs_low, r.obs_high),
                       "model (90% interval)": rr(r.model, r.model_p05, r.model_p95), "model, nobody misreporting": f"{r.honest:.2f}",
                       "model within the observed interval": "yes" if r.within else "no"} for g in GRADE_LABEL for r in t73[t73.grade == g].itertuples()]).set_index(["design", "study"])
        .style.set_caption("Table A7.3. Risk of infection among people who say they always use condoms ÷ the study's comparison group: observed, and predicted from the model's "
                           "inputs. Nothing is fitted to these studies. Odds ratios are converted to risk ratios. "
                           f"Within the observed interval: {int(counted.within.sum())} of the {len(counted)} strong and fair studies; with nobody misreporting, "
                           f"{int(honest.table().within[counted.index].sum())}. Of the {len(t73) - len(counted)} weak ones, {int(t73.within.sum() - counted.within.sum())}."))

fig, ax = plt.subplots(figsize=(10.5, 7.4))
y, ticks = 0, []
for g, label in GRADE_LABEL.items():
    ax.text(0.031, y, label, fontsize=9, fontweight="bold", va="center"); y += 1
    for r in t73[t73.grade == g].itertuples():
        ax.plot([r.obs_low, r.obs_high], [y - 0.16] * 2, color=INK, lw=1.4); ax.plot(r.observed, y - 0.16, "s", color=INK, ms=6, mec=SURFACE)
        ax.plot([r.model_p05, r.model_p95], [y + 0.16] * 2, color=SLOTS[0], lw=1.4); ax.plot(r.model, y + 0.16, "o", color=SLOTS[0], ms=7, mec=SURFACE)
        ticks.append((y, r.label)); y += 1
ax.axvline(1, color=MUTED, lw=1)
ax.set_xscale("log"); ax.set_xlim(0.03, 1.8); ax.set_xticks([0.05, 0.1, 0.2, 0.5, 1], ["0.05", "0.1", "0.2", "0.5", "1"]); ax.minorticks_off()
ax.set_yticks([t[0] for t in ticks], [t[1] for t in ticks], fontsize=8.5); ax.set_ylim(y - 0.4, -0.7)
ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
ax.set_xlabel("risk of infection, consistent condom users ÷ comparison group (log scale)")
dot_legend([("observed (95% interval)", INK, False), ("predicted from the model's inputs (90% interval)", SLOTS[0], False)], fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.03))
fig.suptitle("Figure A7.3. Condom studies: observed effect of consistent use, and what the model's inputs predict (Table A7.3)", x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout(); plt.show()

rows_ = [{"": "measured input (the dataset row)", "share of uses that fail": rr(*np.quantile(1 - model.condom_act_effectiveness("chlamydia", "vaginal_receptive"), [.5, .025, .975])), "fit": ""}]
for label, grades, mis in [("needed by the strong studies", ("strong",), True), ("needed by the strong and fair studies", ("strong", "fair"), True),
                           ("needed by the strong and fair studies, if nobody misreports", ("strong", "fair"), False)]:
    q = failure_fit(model, grades, mis)
    rows_.append({"": label, "share of uses that fail": rr(q["mean"], q["low"], q["high"]), "fit": f"{q['fit']:.1f}"})
display(pd.DataFrame(rows_).set_index("").style.set_caption(
    "Table A7.4. The share of condom uses that leave the partner exposed: as measured, and as the condom studies would have it, starting from no view about it "
    "(uniform between 1% and 50%). Medians for the input, means for the fits, 95% intervals. Fit: log-likelihood, comparable only between rows with the same studies."))

# the two HPV studies at other per-act values for HPV (oral sex kept at a quarter of the vaginal value, as in the dataset)
ORAL = "fellatio_giving;cunnilingus_giving;fellatio_receiving;cunnilingus_receiving"
HPV_STUDIES = {"winer2006": "Winer 2006 (observed 0.30, 0.10–0.60)", "malagon2021": "Malagón 2021 (observed 0.22, 0.05–0.61)"}
hpv = {}
for a, label in ((0.003, "0.3% per act (the low end)"), (0.016, "1.6% (the mode)"), (0.045, "4.5% (the high end)"), (0.2, "20% (the guess used before)")):
    edits = [(dict(param_id="per_act", pathogen=k, act=acts), dict(dist="point", low="", mode=a * f, high=""))
             for k in ("hpv9v", "hpv_other") for acts, f in (("vaginal_receptive;vaginal_insertive", 1.0), (ORAL, 0.25))]
    pred = CondomStudies(Model(ds.with_rows(edits), Opts())).predicted
    hpv[label] = {HPV_STUDIES[st]: rr(*np.quantile(pred[st], [.5, .05, .95])) for st in HPV_STUDIES}
hpv["the dataset's input"] = {HPV_STUDIES[st]: rr(*t73.set_index("study").loc[st, ["model", "model_p05", "model_p95"]]) for st in HPV_STUDIES}
display(pd.DataFrame(hpv).T.style.set_caption(
    "Table A7.5. The two HPV studies under other values for HPV transmission per act: predicted risk ratio, median and 90% interval."))
''')

code(r'''
# The same person with a condom on every vaginal and anal act (the 1996 ideal) and with none, everything else equal
NO_CONDOMS = "condoms never, otherwise the 1996 ideal"
never = {NO_CONDOMS: dict(base="ideal_1996_perfect", condoms={g: "none" for g in ("vaginal", "anal", "oral", "barrier")}, pools=["msw", "wsm", "msm"])}
run.add_strategies(never)
CONDOM_SCENARIOS = [(prof, pool) for prof, pool in SCENARIOS if pool in ("msw", "wsm")]
pair = lambda prof, pool: [Cell(prof, pool, "2016", s) for s in ("ideal_1996_perfect", NO_CONDOMS)]
no_oral = PersonRun(nw, cells=[], drop=("oral",))
no_oral.add_strategies(never)
with_never = run.simple([c for prof, pool in CONDOM_SCENARIOS for c in pair(prof, pool)])
twice = structural["twice the encounters with each new partner"]
twice.add_strategies(never)
rows_ = []
for prof, pool in CONDOM_SCENARIOS:
    act = "vaginal_receptive" if pool == "msw" else "vaginal_insertive"
    def cut(r, k):
        a, b = (r.metrics(c, PARTNERS)[f"infections_{k}"] for c in pair(prof, pool))
        return f"{np.median(1 - a / b):.0%}"
    for k in pathogen_order:
        rows_.append({"scenario": PROFILE_SHORT[prof], "infection": PATHOGEN_LABELS[k],
                      "one act": f"{np.median(model.condom_act_effectiveness(k, act)):.0%}",
                      "simple": cut(with_never, k), "network": cut(run, k), "network, no oral sex": cut(no_oral, k),
                      "network, twice the encounters": cut(twice, k)})
display(pd.DataFrame(rows_).set_index(["scenario", "infection"]).style.set_caption(
    f"Table A7.6. How much a condom on every vaginal and anal act lowers each infection in a year, {PARTNERS} new partners a year, heterosexual scenarios: the effect "
    "on one act (the dataset's input), and the median reduction over the year under each calculation."))
''')

md(r'''
### A7d. The simple calculation's own choices

Table A7.7 varies the simple calculation's own assumptions.

- **Acts as uncertainty**: the reference model's treatment of `acts_per_partnership`. All partners in a draw share one act count, and there is no one-act floor.
- **Acts median 2 / 5 / 40**: the between-partner distribution of encounters with its median moved from the assumed 3 (grade X).
- **PrEP on HIV only**, as in §A6c.

More encounters move the comparison for women with male partners towards biomedical, because condoms protect less over a year the more often two people have sex, and the MSM one towards the 2016 ideal, because HIV needs repeated exposure. For men with female partners they change little.
''')

code(r'''
simple_variants = {
    "the simple calculation": check,
    "acts as uncertainty": Model(ds, Opts(acts="uncertainty", min_acts=0)).run(cells=HEADLINE),
    "acts median 2": Model(ds, Opts(acts_median=2)).run(cells=HEADLINE),
    "acts median 5": Model(ds, Opts(acts_median=5)).run(cells=HEADLINE),
    "acts median 40": Model(ds, Opts(acts_median=40)).run(cells=HEADLINE),
    "PrEP on HIV only": Model(ds, Opts(prep_hbv=False)).run(cells=HEADLINE),
}
rows_ = {name: {PROFILE_SHORT[prof]: (lambda q: f"{q['ratio_median']:.2f} ({q['ratio_p05']:.2f}–{q['ratio_p95']:.2f})")(
    analysis.paired(r, r.cell(prof, "2026", BIO, pool), r.cell(prof, "2016", ideal(pool, "2016"), pool), "qaly", PARTNERS)) for prof, pool in SCENARIOS}
    for name, r in simple_variants.items()}
display(pd.DataFrame(rows_).T.style.set_caption(
    f"Table A7.7. QALYs lost, 2026 biomedical ÷ the 2016 ideal (perfect adherence, {PARTNERS} new partners a year), under variants of the simple calculation: paired ratio, median (90% interval)."))
''')

md(r'''
## A8. Model checks

1. **Reference reproduction.** In reference mode the simple calculation (acts as uncertainty with no floor, vaccines per act, HPV prior-exposure discount, only the reference model's eight pathogens, so without the non-vaccine HPV types, known-positive partners excluded in every strategy, including the baseline, and PrEP acting on HIV only) should match `safer-dataset/scripts/reference_output.csv` for the heterosexual scenarios, up to Monte Carlo noise. The draws differ, so the match is not exact. Two HSV-2 adjustments made after the reference model was written (assay correction, lower infectiousness of unaware partners) stay on in reference mode, which adds a small HSV-2 difference.
2. **The same person in both notebooks.** In each population's own role, this notebook's calculation should equal the network notebook's exactly.
3. **Monte Carlo error.** Bootstrap standard error of the headline medians at 4,000 draws, plus the medians under a different seed (Table A8.1).
''')

code(r'''
ref_path = ds.root / "scripts" / "reference_output.csv"
if ref_path.exists():
    ref = pd.read_csv(ref_path, dtype={"era": str})
    hetero = [sc for sc in SCENARIOS if sc[1] in ("msw", "wsm")]
    ref_pathogens = ("hiv", "hsv2", "gonorrhea", "chlamydia", "syphilis", "trichomoniasis", "hpv9v", "hbv")  # the reference model's list
    s_ref = Model(ds, Options(n_draws=2_000 if QUICK else 20_000, acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True,
                              pathogens=ref_pathogens, status_disclosure="always", prep_hbv=False)).run(scenarios=hetero).summary(
        metrics=("p_any", "p_any_ex_hpv", "qaly"))
    mm = s_ref.merge(ref, on=["profile", "era", "strategy", "partners"], suffixes=("", "_ref"))
    print(f"matched {len(mm)} of {len(ref)} reference rows")
    for col in ("p_any_median", "p_any_ex_hpv_median", "qaly_median"):
        rel = (mm[col] / mm[col + "_ref"] - 1).abs()
        print(f"  {col:<22} max |rel diff| {rel.max():.3%}   median {rel.median():.3%}")
''')

code(r'''
# The network calculation in each population's own role is the network model's own person
eq = nw.solve("msm", "2026")
a, b = eq.annual_risk("men", PARTNERS, BIO, ongoing="casual"), run.metrics(run.cell("versatile_anal", "2026", BIO, "msm"), PARTNERS)
print("same as Equilibrium.annual_risk:", np.allclose(a["qaly"], b["qaly"]) and np.allclose(a["any_ex_hpv_trich"], b["p_any_ex_hpv_trich"]))

alt = PersonRun(Network(ds, NetOptions(n_draws=N_DRAWS, seed=7)))
rows_ = []
for prof, pool in SCENARIOS:
    for e, s in [("2016", ideal(pool, "2016")), ("2026", BIO)]:
        for m in ("qaly", "p_any_ex_hpv_trich"):
            x = run.metrics(run.cell(prof, e, s, pool), PARTNERS)[m]
            y = alt.metrics(alt.cell(prof, e, s, pool), PARTNERS)[m]
            se = analysis.mc_error(x)
            rows_.append(dict(profile=prof, strategy=s, metric=m, median=np.median(x), mc_se=se,
                              rel_se=se / np.median(x), median_seed7=np.median(y)))
display(pd.DataFrame(rows_).set_index(["profile", "strategy", "metric"]).style.format("{:.4g}").set_caption(
    f"Table A8.1. Monte Carlo error at {N_DRAWS:,} draws: each headline median, its bootstrap standard error (absolute and relative), and the median under another seed."))
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
