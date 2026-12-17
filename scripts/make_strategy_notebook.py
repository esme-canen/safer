"""Generate prevention_strategy.ipynb, the prevention strategy model's results, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_strategy_notebook.py              # write prevention_strategy.ipynb without outputs
    .venv/bin/python scripts/make_strategy_notebook.py --execute    # ... and execute it in place (~15 min with the others running)
    .venv/bin/python scripts/make_strategy_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_strategy_notebook.py --quick      # check a change: prevention_strategy.quick.ipynb, 300 draws

This notebook holds the results a reader needs. The analysis that backs them (every paired
comparison, per-pathogen detail, sensitivity, the variants, the model checks) is in
prevention_strategy_appendix.ipynb (make_strategy_appendix.py), which reuses SETUP, RUN, RISK and
DECOMPOSE below so both run the same model on the same draws. The model description, the full
limitations and the open questions are prose: docs/strategy_model.md. The network model has its
own pair of notebooks; make_notebooks.py runs all four generators at once.

The "Summary" cell and each section's opening text are hand-written from the notebook's own
outputs: update them here when results move.
"""

from __future__ import annotations

from nbgen import Notebook

nb = Notebook("prevention_strategy.ipynb")
md, code = nb.md, nb.code


md(r'''
# The New Safer Sex: the prevention strategy model

*What you do when you have sex: how the risk of a sexually transmitted infection compares across safer-sex strategies, today and against what a careful person did in 1996, 2006 and 2016.*

The companion notebook, [network.ipynb](network.ipynb), asks how risk depends on how many partners you have and who they are. Both notebooks use the same calculation of one person's risk. The analysis behind this one is in [prevention_strategy_appendix.ipynb](prevention_strategy_appendix.ipynb) (tables and figures numbered A…). How the model works, every limitation and the open questions are in [docs/strategy_model.md](docs/strategy_model.md).

> **What this model can and cannot tell you**
>
> Use it for:
> - which prevention package leaves less risk and less harm for a given kind of sex (§1, §2);
> - how sure that ranking is, given how uncertain the inputs are (§1; appendix §A3) and which calculation is used (Figure 1.2);
> - what each component adds: condoms, PrEP, doxyPEP, vaccines, testing (§4; appendix §A6);
> - how much adherence matters (§1);
> - which uncertain inputs decide the answer (appendix §A5).
>
> Do not use it for:
> - your own chance of infection. The percentages describe people like those in the surveys and cohorts the model is fitted to or checked against, and two ways of calculating them differ several-fold (§8). Compare strategies;
> - a verdict on condoms against biomedical prevention for heterosexual people who would use either one perfectly. The two calculations disagree there (§1);
> - sex between women as anything but a what-if: no per-act transmission value for it has been measured.

**In brief.** One person has *N* new partners in a year. For each of nine infections the model works out the chance of acquiring it, act by act, with whatever the strategy uses. The partners come from the network model's populations: how common each infection is among them depends on how many partners *they* have, and is fitted to surveys. The population is held fixed. A **scenario** is a kind of sex with a partner pool: receptive or insertive vaginal sex, receptive, insertive or versatile anal sex between men, and sex between women.

**Two calculations.** This **network calculation** is used throughout. A **simple calculation**, in which every partner is a draw from a pool with survey prevalence and nothing is fitted, uses the same inputs and serves as a check. Figure 1.2 shows the headline under both.

**The strategies compared most.** The **2016 ideal** is condoms, the hepatitis B and HPV vaccines and yearly testing; for men who have sex with men (MSM) it adds oral PrEP and quarterly testing. **2026 biomedical** is PrEP, doxyPEP, the vaccines and quarterly testing, with no condoms. Each runs at **perfect** adherence (a condom on every vaginal and anal act, PrEP taken as prescribed) and **realistic** adherence (survey condom use, PrEP as taken in trials). §2 has every decade's ideal.

**Reading the numbers.** Everything is at 5 new partners a year unless stated. For MSM that means 5 one-time partners, plus the ongoing partners usual for men with that many. Values are medians with 90% intervals over 4,000 draws of the uncertain inputs. Every strategy uses the same draws, so comparisons are paired ratios, and "ahead in 85% of draws" means lower in that share of them. Harm is quality-adjusted life years (QALYs) lost.

**Four kinds of infection.** The charts group the nine infections the way people tend to think of them:

- **curable**: chlamydia, gonorrhea, syphilis, trichomoniasis. Found by a test or by symptoms, and treated with antibiotics;
- **herpes** (HSV-2): lifelong, and for most people mild;
- **HIV and hepatitis B**: serious. HIV is lifelong; most adults clear hepatitis B, and the harm comes from those who do not;
- **HPV**: usually clears on its own, and cervical screening catches what matters for people with a cervix. It is common enough to swamp everything else, so "any infection except HPV" is the first three kinds together.

The charts show HIV and hepatitis B separately. Hepatitis B is the commoner of the two for heterosexual people and far less harmful per infection, so a combined chance would mostly show hepatitis B. Oral PrEP acts on both: its two drugs, tenofovir and emtricitabine, are also hepatitis B drugs, and people taking them acquire it far less often. The groups say what happens, not how bad it is. Per infection, the dataset puts chlamydia in a woman at about the same lifetime harm as herpes, and syphilis above both (appendix Table A1.3). QALYs lost carry the severity.

## Summary (dataset v0.35, default seed)

1. **With adherence as it really is, 2026 biomedical does less harm than the 2016 ideal for everyone**: 0.61–0.73 times the QALYs lost, depending on the kind of sex, in every draw (Figure 1.1). The simple calculation agrees on the direction, though it has receptive and versatile MSM nearly level (Table 1.2).
2. **With perfect adherence the two are close for most people.** Biomedical is clearly ahead only for insertive MSM (0.61) and sex between women (0.62). For women with male partners it is ahead in 67% of draws (0.91). Versatile MSM (0.96) and men with female partners (1.01) are too close to call, and for receptive MSM the 2016 ideal is more likely ahead (1.13) (Table 1.1).
3. **The perfect-adherence result for heterosexual people is still open.** The simple calculation has the 2016 ideal ahead for both women (1.43) and men (1.48). The model now reproduces most of the condom studies; what is left to settle is how many times people have sex with each new partner (§1).
4. **Biomedical trades some infections for others.** It lowers chlamydia in every scenario, syphilis for MSM, and HIV and hepatitis B for heterosexual people, whose 2016 ideal had no PrEP. At perfect adherence it raises everything that condoms held back and doxyPEP does not cover: herpes and HPV, trichomoniasis for heterosexual people and, for MSM, whose 2016 ideal already had PrEP, HIV (Table 4.1).
5. **For receptive and versatile MSM, HIV is most of the harm wherever PrEP is missing or adherence slips** (65–80% of QALYs lost; Table 3.1). Taking PrEP as people did in trials rather than as prescribed multiplies biomedical's QALYs lost by 2.0–2.5 for MSM (Table 1.4).
6. **Adding condoms to biomedical** cuts its QALYs lost by 31–60% at perfect adherence and by 7–8% at realistic adherence (Figure 1.3). For MSM, most of the infections left after that come from oral sex, for which no strategy uses barriers (73–94% of infections other than HPV; Figure 4.2).
7. **QALYs lost have fallen to 0.18–0.56 of their 1996 level** for someone following each decade's ideal. Lower prevalence among partners and better strategies both contributed, and for MSM so did better HIV treatment (Figure 7.1).
''')

SETUP = r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display, Markdown

from safer import Dataset, Model, Options, Network, NetOptions, PersonRun, Cell, METRIC_LABELS, SHORT_LABELS
from safer import analysis, plots
from safer.plots import strategy_label, PROFILE_LABELS, PROFILE_SHORT, PATHOGEN_LABELS, PATHOGEN_COLORS, STRATEGY_COLORS, SLOTS, MUTED, INK, SURFACE, ci_rows, dot_legend, Interval

plots.style()
pd.set_option("display.width", 200, "display.max_columns", 40, "display.float_format", "{:.4g}".format)

PARTNERS = 5   # headline partner count; the grid also has 2 and 15
QUICK = os.environ.get("SAFER_QUICK") == "1"   # --quick: fewer draws; never committed
N_DRAWS = 300 if QUICK else 4_000              # as in the network notebook, so the two notebooks' numbers agree

def Opts(**kw):
    """Options for the simple calculation at this notebook's draw count. Every run uses the same count and seed, so runs are paired."""
    return Options(**{"n_draws": N_DRAWS, **kw})
ds = Dataset.load()
print(f"dataset: {ds.root.relative_to(pathlib.Path.cwd())}  ({len(ds.rows)} rows, {len(ds.sources)} sources) — validation passed")
'''
code(SETUP)

RUN = r'''
t = time.time()
nw = Network(ds, NetOptions(n_draws=N_DRAWS))            # the network notebook's populations, solved for each decade
eqs = [nw.solve(system, era) for system in nw.net["systems"] for era in nw.net["eras"]]
run = PersonRun(nw)                                       # one person in them, by strategy: the calculation used throughout
check = run.simple()                                      # the simple calculation, for the same cells and draws: the check
model = run.model
SCENARIOS = model.scenarios()
print(f"{len(eqs)} populations solved in {time.time() - t:.0f} s, all converged: {all(e.converged for e in eqs)}; "
      f"{N_DRAWS:,} draws of {len(model.draws.used)} dataset rows")

native = run.summary(partners=(2, 5, 15), native_only=True)
native["label"] = native.era + " · " + native.strategy.map(strategy_label)

BIO, BIOC = "ideal_2026_biomedical_perfect", "ideal_2026_biomedical_condoms_perfect"
STRATEGY_POS = {s: i for i, s in enumerate(model.cfg["strategies"])}   # config order: perfect before realistic

def has_condoms_2026(pool):
    # "2026 biomedical + condoms" is not an ideal in the WSW pool, where condoms play no part
    return model.native(BIOC, "2026", pool)

def ideal(pool, era, adherence="perfect"):
    # The decade ideal of `pool` native to `era`, at the given adherence level
    return next(s for s, e in model.native_strategies(pool, adherence).items() if e == era)

def decade_cells(prof, pool, adherence="perfect"):
    return {strategy_label(s): run.cell(prof, e, s, pool) for s, e in model.native_strategies(pool, adherence).items()}

def native_order(d):
    return d.sort_values(["era", "strategy"], key=lambda s: s if s.name == "era" else s.map(STRATEGY_POS))

def picks(*pairs, scenarios=None):
    # The cells a variant of the simple calculation needs: (era, strategy) pairs in every scenario, where the strategy
    # may be a function of the pool. The draws are the same, so a variant stays paired with `run` and `check`.
    return [Cell(prof, pool, e, s(pool) if callable(s) else s)
            for prof, pool in (scenarios or SCENARIOS) for e, s in pairs]

HEADLINE = picks(("2016", lambda pool: ideal(pool, "2016")), ("2026", BIO))   # what most variant runs compare
'''
code(RUN)

md(r'''
## 1. The headline: 2026 biomedical against the 2016 ideal

Figure 1.1 shows how many times higher or lower 2026 biomedical's risk is than each pool's 2016 ideal's, each in its own decade: "÷3" means a third of the risk and "×3" three times it. A dot in the orange half means biomedical is lower; in the green half, the 2016 ideal is. Each ratio is taken within one draw of the uncertain inputs, so its line (the 90% interval) shows how settled the answer is: a line that crosses "same" is not. Filled dots are perfect adherence and hollow dots realistic. Every panel has the same scale. Table 1.1 has the numbers, with the share of draws in which biomedical is lower.

**Realistic adherence.** Biomedical loses fewer QALYs in every scenario and every draw (0.61–0.73). Survey condom use leaves most acts unprotected, so dropping condoms costs little, while doxyPEP adds something new: curable infections fall to 0.50–0.87 times the 2016 ideal's. Herpes hardly changes, and HPV rises by at most an eighth.

**Perfect adherence.** Here dropping condoms has a price, and the result depends on what they were preventing.

- *MSM.* Biomedical is ahead for insertive partners (0.61), because doxyPEP prevents syphilis, most of the 2016 ideal's harm (§3). For versatile partners the two are level (0.96), and for receptive ones the 2016 ideal is more likely ahead (1.13, with biomedical lower in 28% of draws): it already had PrEP, so without condoms HIV rises about fourfold, and HPV two- to threefold.
- *Women with male partners.* Biomedical is ahead in 67% of draws (0.91). Chlamydia is most of their harm and doxyPEP lowers it by about a third compared with condoms; herpes rises by 1.8 times.
- *Men with female partners.* Level (1.01). Chlamydia does men little harm, so herpes and HPV, which biomedical raises, weigh more.
- *HIV and hepatitis B in heterosexual people.* PrEP leaves less than half the HIV, and about half to three quarters of the hepatitis B. Both are rare enough here to move the harm only a little.

**Sex between women.** Biomedical is ahead in every draw (0.62), mostly through doxyPEP's effect on chlamydia. Every per-act value behind this is an assumption.

**Counting infections instead of harm.** For any infection except HPV, biomedical is lower at realistic adherence everywhere (0.51–0.86). At perfect adherence it is lower for insertive MSM (0.66) and WSW (0.86), higher in most draws for women with male partners (1.17), and open for the rest. With HPV counted, the chance of any infection at perfect adherence is between 0.93 and 1.29 times the 2016 ideal's.

**Adherence itself** (Table 1.4, below Figure 1.3). Realistic adherence multiplies the 2016 ideal's QALYs lost by 1.4–1.5 for heterosexual people, 2.0 for insertive MSM and 3.7–4.3 for versatile and receptive MSM. It multiplies biomedical's by 2.0–2.5 for MSM, through PrEP, and hardly changes it for heterosexual people, whose HIV risk is very small either way.
''')

code(r'''
BIO_C, BIOC_C, IDEAL_C = (STRATEGY_COLORS[k] for k in ("ideal_2026_biomedical", "ideal_2026_biomedical_condoms", "ideal_2016"))
# the infection groups (curable; herpes; HIV; hepatitis B; HPV) and harm, as in §2
FIG_METRICS = [("p_curable", "Curable infection"), ("p_herpes", "Herpes (HSV-2)"), ("p_hiv", "HIV"), ("p_hbv", "Hepatitis B"),
               ("p_hpv", "HPV"), ("qaly", "QALYs lost")]
TABLE_METRICS = [("p_any", "any infection"), ("p_any_ex_hpv", "any except HPV"), ("p_curable", "curable infection"),
                 ("p_herpes", "herpes (HSV-2)"), ("p_hiv", "HIV"), ("p_hbv", "hepatitis B"), ("p_hpv", "HPV"), ("qaly", "QALYs lost")]
BIO_VS_2016, CONDOMS_VS_BIO, ADHERENCE = "2026 biomedical ÷ 2016 ideal", "2026 biomedical + condoms ÷ 2026 biomedical", "realistic ÷ perfect adherence"

def pair_cells(comp, prof, pool, adh):
    # (new, old) cells of a comparison: (era, strategy) each, or None where the comparison does not apply
    bio = f"ideal_2026_biomedical_{adh}"
    if comp == BIO_VS_2016:
        return ("2026", bio), ("2016", ideal(pool, "2016", adh))
    if comp == CONDOMS_VS_BIO and has_condoms_2026(pool):
        return ("2026", f"ideal_2026_biomedical_condoms_{adh}"), ("2026", bio)
    return None

head, head_check = {}, {}   # (profile, comparison, level, metric) -> analysis.paired(new, old); the check has the first comparison only
for prof, pool in SCENARIOS:
    for comp in (BIO_VS_2016, CONDOMS_VS_BIO):
        for adh in ("perfect", "realistic"):
            if (pc := pair_cells(comp, prof, pool, adh)):
                (ea, a), (eb, b) = pc
                for m, _ in TABLE_METRICS:
                    head[(prof, comp, adh, m)] = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, PARTNERS)
                    if comp == BIO_VS_2016:
                        head_check[(prof, comp, adh, m)] = analysis.paired(check, check.cell(prof, ea, a, pool), check.cell(prof, eb, b, pool), m, PARTNERS)
    for label, s, e in [("2016 ideal", ideal(pool, "2016", "realistic"), "2016"), ("2026 biomedical", "ideal_2026_biomedical_realistic", "2026")]:
        for m, _ in TABLE_METRICS:
            head[(prof, ADHERENCE, label, m)] = analysis.paired(run, run.cell(prof, e, s, pool), run.cell(prof, e, s.replace("_realistic", "_perfect"), pool), m, PARTNERS)

def comparison_figure(fig_no, comp, new_label, new_c, old_label, old_c, title):
    # One panel per measure, one row per scenario. Each dot is the new strategy's value divided by the old one's,
    # in the same parameter draw (median and 90% interval of the paired ratios); filled dots perfect adherence,
    # hollow realistic. The shaded half says which strategy is lower. Every panel has the same scale.
    scen = [(prof, pool) for prof, pool in SCENARIOS if pair_cells(comp, prof, pool, "perfect")]
    ratio = lambda prof, adh, m: head[(prof, comp, adh, m)]
    ends = [ratio(prof, adh, m)[q] for prof, _ in scen for adh in ("perfect", "realistic") for m, _ in FIG_METRICS for q in ("ratio_p05", "ratio_p95")]
    lo, hi = min(min(ends), 0.25) / 1.15, max(max(ends), 4.0) * 1.15     # always show some of both sides
    fig, axes = plt.subplots(1, len(FIG_METRICS), figsize=(19, 1.9 + 0.66 * len(scen)), sharey=True)
    for ax, (m, name) in zip(axes, FIG_METRICS):
        items = [(PROFILE_SHORT[prof], [(Interval(*(ratio(prof, adh, m)[q] for q in ("ratio_p05", "ratio_median", "ratio_p95"))), INK, adh == "realistic")
                                        for adh in ("realistic", "perfect")])          # perfect drawn above realistic
                 for prof, _ in scen]
        ci_rows(ax, items, ref=1.0)
        plots.ratio_axis(ax, lo, hi, len(items), new_c, f"{new_label}\nlower", old_c, f"{old_label}\nlower")
        ax.set_title(name, fontsize=10.5, loc="left")
    dot_legend([("perfect adherence", INK, False), ("realistic adherence", INK, True)],
               fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(f"Figure {fig_no}. {title}: {PARTNERS} new partners a year, paired ratio (median and 90% interval)",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=1.2)
    plt.show()

comparison_figure("1.1", BIO_VS_2016, "biomedical", BIO_C, "2016 ideal", IDEAL_C,
                  "How many times higher or lower 2026 biomedical is than each pool's 2016 ideal, each in its own decade")
''')

code(r'''
def ratio_table(comp, cols, col_name, metrics=TABLE_METRICS, lower="first lower", head=head):
    rows_ = [{"scenario": PROFILE_SHORT[prof], "measure": dict(metrics)[m], col_name: level,
              "ratio": f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f})", lower: f"{r['p_a_better']:.0%}"}
             for (prof, c, level, m), r in head.items() if c == comp and m in dict(metrics)]
    t = pd.DataFrame(rows_).pivot(index=["scenario", "measure"], columns=col_name, values=["ratio", lower])
    order = [(PROFILE_SHORT[p], name) for p, _ in SCENARIOS for _, name in metrics if (PROFILE_SHORT[p], name) in t.index]
    return t.reindex(index=pd.MultiIndex.from_tuples(order, names=t.index.names)).swaplevel(axis=1)[[(c, v) for c in cols for v in ("ratio", lower)]]

display(ratio_table(BIO_VS_2016, ("perfect", "realistic"), "adherence", lower="bio lower").style.set_caption(
    f"Table 1.1. 2026 biomedical ÷ the 2016 ideal, each in its own decade, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which biomedical is lower. Both strategies at the same adherence level. Appendix Table A3.1 has more comparisons and untreated days."))
''')

md(r'''
**The same comparison under two calculations.** The simple calculation uses the same inputs and the same draws. Every partner comes from a pool with survey prevalence, there are about three encounters with each, there are no ongoing partners, and nothing is fitted. Figure 1.2 and Table 1.2 set the two side by side.

*Where they agree.* Biomedical is ahead at realistic adherence, though for receptive and versatile MSM the simple calculation makes it close (0.94 and 0.88). It is ahead for insertive MSM and for sex between women at either level.

*Where they disagree: heterosexual people at perfect adherence.* The network calculation has biomedical slightly ahead or level (0.91 for women, 1.01 for men). The simple one has the 2016 ideal ahead for both (1.43 and 1.48). The inputs for each act are the same. Two things differ (appendix Table A7.1). The network calculation gives a heterosexual person with five new partners a year about 43 encounters with each, not three, so there are more chances for a condom to fail with an infected partner. It also has more of the curable infections, which biomedical is good against, and proportionately less herpes.

*Which to believe.* The simple calculation's risks are several-fold too low against cohorts (§8), so this notebook reports the network one. How well condoms work is no longer the reason for doubt: with nothing fitted to them, the model reproduces seven of the nine condom studies sound enough to count, and its interval overlaps all nine (appendix Table A7.3). The doubt is about encounters. The 43 come from dividing a year's sex among the partnerships the model counts. Divided among the five actual partners it would be about 20 each, and the 2016 ideal would be slightly ahead for both (1.10 and 1.11, appendix Table A6.4). The surveys cannot tell the two apart. For heterosexual people who would use either strategy perfectly, read the two as close, with the order open.
''')

code(r'''
# Figure 1.2: the headline under both calculations
fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.4), sharey=True)
for ax, (m, name) in zip(axes, [("qaly", "QALYs lost"), ("p_any_ex_hpv", "Any infection except HPV")]):
    items = [(f"{PROFILE_SHORT[prof]}, {adh}", [(Interval(*(h[(prof, BIO_VS_2016, adh, m)][q] for q in ("ratio_p05", "ratio_median", "ratio_p95"))), color, False)
                                                for h, color in ((head_check, SLOTS[0]), (head, INK))])
             for prof, _ in SCENARIOS for adh in ("perfect", "realistic")]
    ci_rows(ax, items)
    ax.set_title(name, fontsize=10.5, loc="left"); ax.set_xlabel("2026 biomedical ÷ 2016 ideal (log scale; < 1: biomedical lower)")
dot_legend([("network calculation (used in this notebook)", INK, False), ("simple calculation (the check)", SLOTS[0], False)],
           fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.02))
fig.suptitle(f"Figure 1.2. The headline under two calculations, {PARTNERS} new partners a year: paired ratio, median and 90% interval",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout(rect=(0, 0.04, 1, 1))
plt.show()

both = {}
for (prof, comp, adh, m), r in head_check.items():
    if m in ("qaly", "p_any_ex_hpv"):
        for name, h in (("network", head), ("simple", head_check)):
            q = h[(prof, comp, adh, m)]
            both.setdefault((PROFILE_SHORT[prof], adh), {})[(dict(TABLE_METRICS)[m], name)] = (
                f"{q['ratio_median']:.2f} ({q['ratio_p05']:.2f}–{q['ratio_p95']:.2f}), {q['p_a_better']:.0%}")
t = pd.DataFrame(both).T
t.index.names, t.columns.names = ["scenario", "adherence"], ["measure", "calculation"]
display(t[["QALYs lost", "any except HPV"]].style.set_caption(
    f"Table 1.2. 2026 biomedical ÷ the 2016 ideal, each in its own decade, {PARTNERS} new partners a year, under the network calculation and the simple one: "
    "paired ratio, median (90% interval), and the share of draws in which biomedical is lower."))
''')

md(r'''
**What condoms add to biomedical** (Figure 1.3, Table 1.3: the same layout as Figure 1.1, with condoms against without). They lower QALYs lost in every draw: by 31–60% at perfect adherence and 7–8% at realistic adherence. At perfect adherence they cut HIV and hepatitis B to 0.16–0.32 times biomedical's and herpes to 0.43–0.64. HPV falls to 0.33–0.38 for MSM but only to 0.89 for heterosexual people, whose many encounters with each partner, oral sex included, wear the protection down. Curable infections fall most for receptive MSM (0.48) and least for insertive MSM (0.78). With fewer encounters per partner, condoms would do more for heterosexual people than this (appendix Table A7.6). The WSW scenario has no condom strategy.
''')

code(r'''
comparison_figure("1.3", CONDOMS_VS_BIO, "with condoms", BIOC_C, "without", BIO_C,
                  "How many times higher or lower 2026 biomedical is with condoms than without")
display(ratio_table(CONDOMS_VS_BIO, ("perfect", "realistic"), "adherence", lower="+ condoms lower").style.set_caption(
    f"Table 1.3. 2026 biomedical with condoms ÷ without, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which the version with condoms is lower. Both at the same adherence level."))
display(ratio_table(ADHERENCE, ("2016 ideal", "2026 biomedical"), "strategy", metrics=[m for m in TABLE_METRICS if m[0] in ("p_any", "p_any_ex_hpv", "qaly")],
                    lower="realistic lower").style.set_caption(
    f"Table 1.4. Realistic ÷ perfect adherence, each strategy in its own decade, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which realistic adherence is lower. The WSW 2016 ideal has nothing that depends on adherence, so its two levels tie (ties count as one half)."))
''')

md(r'''
## 2. Each decade's ideal, in its own decade

**Scenarios.** Each pairs an act profile with a partner pool.

| Scenario | Main act | Other acts | Partner pool |
|---|---|---|---|
| receptive vaginal | vaginal, receptive | oral (often), anal (sometimes) | men who have sex with women (MSW) |
| insertive vaginal | vaginal, insertive | oral (often), anal (sometimes) | women who have sex with men (WSM) |
| receptive anal | anal, receptive | oral | MSM |
| insertive anal | anal, insertive | oral | MSM |
| versatile anal | anal, each role on half of encounters | oral | MSM |
| sex between women | a partner's fingers, on most encounters | oral (often), vulva-to-vulva contact (often), a shared toy (sometimes) | women who have sex with women (WSW) |

**Strategies** are each decade's "responsible" ideal for that pool.

| Decade | MSW / WSM pools | MSM pool | WSW pool |
|---|---|---|---|
| 1996 | condoms | condoms + hepatitis B vaccine | a sexual-health conversation only |
| 2006 | + hepatitis B vaccine, yearly testing | + testing every 6 months | + hepatitis B vaccine, yearly testing |
| 2016 | + HPV vaccine | + HPV vaccine, oral PrEP, quarterly testing | + HPV vaccine |
| 2026 | PrEP + doxyPEP + vaccines + quarterly testing, **no condoms** | same | same |
| 2026 | the same **+ condoms** | same | – |

Condoms cover vaginal and anal acts, never oral. The WSW ideals use no barriers, because surveys find few women ever used them, so their two adherence levels are the same. Every strategy includes a **sexual-health conversation**: a partner who knows they have an infection says so, and you do not have sex with them. The **no-prevention baseline** has no condoms, testing or conversation, but it does carry the vaccination a 25-year-old of that era had without choosing anything. In every strategy nobody has sex while they have symptoms, and infections with symptoms get treated.

**Figures 2.1–2.6** show each ideal against its own decade's partner pool, next to that decade's baseline. Filled dots are perfect adherence and hollow dots realistic. Every axis is a log scale.

- **Top row**: the chance in a year of a curable infection, of herpes, of HIV and of hepatitis B.
- **Bottom row**: the chance of any of those four ("any infection except HPV"); the chance of HPV; QALYs lost, which weight every infection by its lifetime harm; and untreated days, which is where testing shows up: expected days a year carrying an untreated curable infection. Testing does not change the chance of acquiring anything.

Table 2.1 has the medians, including the chance of any infection at all.
''')

code(r'''
# top row: the infections that make up "any infection except HPV"; bottom row: that combination, HPV and the two outcome measures
specs = [[("p_curable", True), ("p_herpes", True), ("p_hiv", True), ("p_hbv", True)],
         [("p_any_ex_hpv", True), ("p_hpv", True), ("qaly", False), ("untreated_days", False)]]
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    d = native_order(native[(native.profile == prof) & (native.partners == PARTNERS)])
    fig, axes = plt.subplots(2, 4, figsize=(19, 2.4 + 0.62 * len(d)), sharey=True)
    for row_axes, row_specs in zip(axes, specs):
        for ax, (m, pct) in zip(row_axes, row_specs):
            plots.forest(ax, d, m, log=True, percent=pct, title=SHORT_LABELS[m])
    fig.suptitle(f"Figure 2.{i}. {PROFILE_LABELS[prof]}: each decade's ideal in its own decade, {PARTNERS} new partners a year (log scales)",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(h_pad=2.0)
    plt.show()
''')

code(r'''
cols = ["profile", "era", "strategy", "p_any_median", "p_any_ex_hpv_median", "p_curable_median", "p_herpes_median", "p_hiv_median", "p_hbv_median",
        "p_hpv_median", "qaly_median", "qaly_p05", "qaly_p95", "untreated_days_median"]
display(native[native.partners == PARTNERS][cols].set_index(["profile", "era", "strategy"]).style.format("{:.4g}").set_caption(
    f"Table 2.1. Each decade's ideal in its own decade, {PARTNERS} new partners a year: medians, with the 90% interval for QALYs lost. "
    "Probabilities are per year; untreated days are expected days a year with an untreated curable infection."))
''')

md(r'''
## 3. Where the harm comes from

Figures 3.1–3.6 split each strategy's burden by infection. Bars are each infection's share of the *mean* (shares add to 100%); the number at the end of a bar is the *median* total, as in §2.

Table 3.1 gives the left-hand panels as numbers for the strategies discussed here.

- **MSM, receptive and versatile.** HIV is 65–70% of QALYs lost with no prevention. Under the 2016 ideal at perfect adherence, with condoms and PrEP both, syphilis is 67–74%. Under biomedical at perfect adherence the harm is mostly HIV (42–50%) and syphilis (29–37%). At realistic adherence HIV is again most of it (69–74% under the 2016 ideal, 77–80% under biomedical).
- **MSM, insertive.** HIV and syphilis are about level with no prevention (47% and 44%). Syphilis is 83% of the 2016 ideal's harm at perfect adherence and 64% of biomedical's; at realistic adherence HIV is 59% of biomedical's.
- **Women with male partners.** Chlamydia is 49–65% of the harm, through pelvic inflammatory disease. Gonorrhea (12–17%) and HSV-2 (9–17%) come next.
- **Men with female partners.** No single infection dominates. HSV-2 is 20–40% and HPV 21–37% (both kinds together); chlamydia matters less, because its serious consequences are in women.
- **Sex between women.** Chlamydia (35–54%) and HSV-2 (22–33%).
- **Non-vaccine HPV** is the commonest infection under biomedical for heterosexual people and WSW (Table 4.1), but a small share of the harm: at most 11%, and about 1% for MSM.
''')

code(r'''
ps = run.pathogen_summary(partners=PARTNERS, stat="mean", native_only=True)
med5 = native[native.partners == PARTNERS].set_index(["profile", "era", "strategy"])
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    d = ps[ps.profile == prof].copy()
    d["label"] = d.era + " · " + d.strategy.map(strategy_label)
    order = native_order(d.drop_duplicates("label")).label
    fig, axes = plt.subplots(1, 2, figsize=(16, 6.4), sharey=True)
    for ax, val, title in [(axes[0], "qaly", "Share of mean QALYs lost per year (label: median total)"),
                           (axes[1], "infections", "Share of mean infections per year (label: median total)")]:
        t = d.pivot(index="label", columns="pathogen", values=val).loc[order, run.pathogens]
        share = t.div(t.sum(axis=1), axis=0)
        plots.stacked_by_pathogen(ax, share, title=title)
        ax.xaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0, decimals=0))
        ax.set_xlim(0, 1.18)
        for yi, lab in zip(np.arange(len(share))[::-1], share.index):
            row = d[d.label == lab].iloc[0]
            tot = med5.loc[(prof, row.era, row.strategy), f"{val}_median"]
            ax.text(1.01, yi, f"{tot:.3g}", va="center", fontsize=8.5, color=plots.INK_2)
    plots.legend_below(fig, axes[0], ncol=5)
    fig.suptitle(f"Figure 3.{i}. {PROFILE_LABELS[prof]}: where the burden comes from, {PARTNERS} new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

code(r'''
# Table 3.1: the left-hand panels of Figures 3.1-3.6 as numbers, for the strategies the text discusses
harm_rows = []
for prof, pool in SCENARIOS:
    d = ps[ps.profile == prof]
    for era, s in [("2026", "none"), ("2016", ideal(pool, "2016")), ("2016", ideal(pool, "2016", "realistic")),
                   ("2026", BIO), ("2026", "ideal_2026_biomedical_realistic")]:
        q = d[(d.era == era) & (d.strategy == s)].set_index("pathogen").qaly
        harm_rows.append({"scenario": PROFILE_SHORT[prof], "strategy": f"{era} · {strategy_label(s)}",
                          **{PATHOGEN_LABELS[k]: 100 * q[k] / q.sum() for k in run.pathogens}})
display(pd.DataFrame(harm_rows).set_index(["scenario", "strategy"]).style.format("{:.0f}").set_caption(
     f"Table 3.1. Share of mean QALYs lost per year by infection (%), {PARTNERS} new partners a year: no prevention, "
     "the 2016 ideal and 2026 biomedical at both adherence levels, each in its own decade. Rows may not add to exactly 100 because of rounding."))
''')

md(r'''
## 4. Which infections

Figure 4.1 gives the median chance of acquiring each infection in a year, across scenarios, with no prevention and under the 2016 ideal and 2026 biomedical at both adherence levels. The colour scale is logarithmic: the risks span seven orders of magnitude. Blank cells are infections the scenario's acts cannot transmit in the model. Table 4.1 sets the 2016 ideal beside the two 2026 strategies at perfect adherence, with the share of draws in which biomedical is lower.

**What biomedical trades** (Table 4.1). Against the 2016 ideal it lowers chlamydia in every scenario (in 79–100% of draws), syphilis for MSM (4.2% a year down to about 2%), and HIV and hepatitis B for heterosexual people and WSW, whose 2016 ideals had no PrEP. Gonorrhea, against which doxyPEP works least well, falls for insertive MSM and heterosexual people, and is probably higher for receptive MSM (22% to 27%). Without condoms, biomedical raises what doxyPEP does not cover:

- HSV-2, most for receptive vaginal sex (1.3% to 2.4% a year);
- HPV of both groups, and for heterosexual people trichomoniasis (8.5–9% to 19–20%, the largest trade in the table);
- HIV and hepatitis B for anal sex, since the 2016 MSM ideal already had PrEP: for receptive partners HIV rises about fourfold (0.015% to 0.066% a year).

Syphilis in women rises from a very low level (0.08% to 0.17%) because it has become commoner among their partners, not because of the strategy.

**The largest risks left under the 2026 strategies** are non-vaccine HPV (11–27% a year without condoms), gonorrhea for MSM (13–27%) and trichomoniasis for heterosexual people (19–20%).

The appendix (§A2) has each infection's risk with intervals for every decade's ideal, and each strategy's risk as a share of no prevention in the same era.
''')

RISK = r'''
# Per-pathogen annual risk at PARTNERS new partners/yr: median and 90% interval over draws
def pathogen_risk_table(prof, pool, strategies):
    rows_ = []
    for s, e in strategies:
        m = run.metrics(run.cell(prof, e, s, pool), PARTNERS)
        for k in run.pathogens:
            x = m[f"annual_{k}"]
            rows_.append(dict(profile=prof, strategy=s, era=e, pathogen=k,
                              label=("No prevention (2026)" if s == "none" else strategy_label(s, adherence=False)),
                              median=np.median(x), p05=np.quantile(x, 0.05), p95=np.quantile(x, 0.95)))
    return pd.DataFrame(rows_)

pathogen_order = ["hiv", "syphilis", "gonorrhea", "chlamydia", "trichomoniasis", "hsv2", "hbv", "hpv9v", "hpv_other"]
risk, plotted = {}, {}
for prof, pool in SCENARIOS:
    # each decade ideal at perfect then realistic adherence, in era order
    native_ = sorted(((s, e) for s, e in model.native_strategies(pool).items() if s != "none"),
                     key=lambda x: (x[1], plots.strategy_base(x[0]), plots.is_realistic(x[0])))
    strategies = [("none", "2026"), *native_]
    plotted[prof] = [s for s, _ in strategies]
    risk[prof] = pathogen_risk_table(prof, pool, strategies)
all_risk = pd.concat(risk.values())
'''
code(RISK)

code(r'''
from matplotlib.colors import LogNorm

# Median annual risk per pathogen across the five scenarios: the baseline, then the 2016 ideal and 2026 biomedical
# at perfect (top row) and realistic (bottom row) adherence
cols = [PROFILE_SHORT[p] for p, _ in SCENARIOS]
med = all_risk["median"]
norm = LogNorm(10 ** np.floor(np.log10(med[med > 0].min())), 10 ** np.ceil(np.log10(med.max())))

def risk_table(select):
    t = {}
    for prof, pool in SCENARIOS:
        d = risk[prof]
        t[PROFILE_SHORT[prof]] = d[select(d)].set_index("pathogen")["median"]
    t = pd.DataFrame(t).loc[pathogen_order, cols]
    t.index = t.index.map(PATHOGEN_LABELS)
    return t

is_2016 = lambda d, adh: (d.era == "2016") & (d.strategy.map(plots.strategy_adherence) == adh)
panels = [
    (0, 0, "No prevention (2026)", lambda d: d.strategy == "none"),
    (0, 1, "Each pool's 2016 ideal · perfect adherence", lambda d: is_2016(d, "perfect")),
    (0, 2, "2026 biomedical (no condoms) · perfect adherence", lambda d: d.strategy == BIO),
    (1, 1, "Each pool's 2016 ideal · realistic adherence", lambda d: is_2016(d, "realistic")),
    (1, 2, "2026 biomedical (no condoms) · realistic adherence", lambda d: d.strategy == "ideal_2026_biomedical_realistic"),
]
fig, axes = plt.subplots(2, 3, figsize=(18, 11), sharey=True, gridspec_kw=dict(width_ratios=(1, 1, 1.12)))
axes[1, 0].axis("off")
axes[1, 0].text(0.5, 0.5, "The baseline has no condoms or PrEP,\nso it has only one adherence level.",
                ha="center", va="center", fontsize=10, color=plots.INK_2, transform=axes[1, 0].transAxes)
for r_, c_, title, select in panels:
    ax = axes[r_, c_]
    t = risk_table(select)
    plots.heatmap(ax, t.where(t > 0), fmt=plots.pct, norm=norm, title=title, colorbar=c_ == 2,
                  cbar_label="Median annual risk (log scale)", cbar_fmt=plots.pct)
    ax.set_xticks(range(t.shape[1]), [c.replace(" (", "\n(").replace(" ", "\n", 1) for c in t.columns], rotation=0,
                  ha="center", fontsize=8.5)
    ax.tick_params(axis="y", labelleft=(c_ == 0 or (r_ == 1 and c_ == 1)))
fig.suptitle(f"Figure 4.1. Median chance of acquiring each infection in a year, {PARTNERS} new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

code(r'''
# Median (90% interval) annual risk per pathogen, and paired P(lower risk) between strategies
rows_ = []
for prof, pool in SCENARIOS:
    i16 = run.metrics(run.cell(prof, "2016", ideal(pool, "2016"), pool), PARTNERS)
    bio = run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)
    bioc = run.metrics(run.cell(prof, "2026", BIOC, pool), PARTNERS) if has_condoms_2026(pool) else None
    for k in pathogen_order:
        a, b = i16[f"annual_{k}"], bio[f"annual_{k}"]
        c = bioc[f"annual_{k}"] if bioc is not None else None
        fmt = lambda x: "–" if x is None else f"{plots.pct(np.median(x))} ({plots.pct(np.quantile(x, .05))}–{plots.pct(np.quantile(x, .95))})"
        tie = np.all(a == b)
        rows_.append({"scenario": PROFILE_SHORT[prof], "pathogen": PATHOGEN_LABELS[k],
                      "2016 ideal": fmt(a), "2026 biomedical": fmt(b), "2026 biomedical + condoms": fmt(c),
                      "P(bio < 2016 ideal)": np.nan if tie else analysis.p_lower(b, a),
                      "condoms cut bio risk by": np.nan if (c is None or np.all(b == 0)) else 1 - np.median(c[b > 0] / b[b > 0])})
display(pd.DataFrame(rows_).set_index(["scenario", "pathogen"]).style
        .format({"P(bio < 2016 ideal)": "{:.0%}", "condoms cut bio risk by": "{:.0%}"}, na_rep="–")
        .set_caption(f"Table 4.1. Chance of acquiring each infection in a year at perfect adherence, {PARTNERS} new partners a year: median (90% interval). "
                     "The 2016 ideal runs in the 2016 partner pool and the 2026 strategies in the 2026 pool. P(bio < 2016 ideal): share of paired draws "
                     "in which 2026 biomedical gives the lower risk. Last column: median paired reduction from adding condoms to 2026 biomedical."))
''')

md(r'''
### 4a. How much of each risk comes from oral sex

No strategy, in any era, uses barriers for oral sex. PrEP, vaccines and doxyPEP still act on oral exposure. So as condoms and the biomedical tools cut the other routes, oral sex carries a growing share of what is left.

Figure 4.2 runs the same person with no oral sex in any of their partnerships and gives the share of expected infections, or QALYs, that disappears. Everyone else still has oral sex. For MSM it accounts for 26% (receptive), 35% (versatile) and 68% (insertive) of infections other than HPV under biomedical, and 73–94% once condoms are added; for gonorrhea alone, 76–98% with condoms. For heterosexual people the share of infections other than HPV is smaller (9–22%), because chlamydia and trichomoniasis dominate the count.

Two cautions. Per-act values for oral sex rest on old partner studies or are assumed. And with dozens of encounters per partner even a small per-act risk adds up: oral sex carries 29% of heterosexual people's HPV when condoms are used. Condoms do less against HPV here than the one good study found (appendix Table A7.3), which suggests that the model's values for HPV per act, oral sex included, are too high. In the other direction, the heterosexual pools have no separate throat prevalence, and kissing and oral–anal sex are not modelled.
''')

code(r'''
# The same person without oral sex in any of their partnerships; everyone else still has it
no_oral = PersonRun(nw, drop=("oral",))

def oral_shares(prof, pool, era, strategy):
    a = run.metrics(run.cell(prof, era, strategy, pool), PARTNERS)
    b = no_oral.metrics(no_oral.cell(prof, era, strategy, pool), PARTNERS)
    def share(x, y):
        # HPV among versatile MSM comes out 1-3% *higher* without oral sex, an artefact of averaging the sites' multipliers: shown as 0
        return np.nan if np.all(x == 0) else max(float(np.median(1 - y[x > 0] / x[x > 0])), 0.0)
    out = {PATHOGEN_LABELS[k]: share(a[f"infections_{k}"], b[f"infections_{k}"]) for k in pathogen_order}
    ex = [k for k in pathogen_order if not k.startswith("hpv")]
    out["All infections excl. HPV"] = share(sum(a[f"infections_{k}"] for k in ex), sum(b[f"infections_{k}"] for k in ex))
    out["QALYs lost"] = share(a["qaly"], b["qaly"])
    return out

panels = {"No prevention (2026)": lambda pool: ("2026", "none"),
          "Each pool's 2016 ideal (2016)": lambda pool: ("2016", ideal(pool, "2016")),
          "2026 biomedical (no condoms)": lambda pool: ("2026", BIO),
          "2026 biomedical + condoms": lambda pool: ("2026", BIOC) if has_condoms_2026(pool) else None}
oral = {title: pd.DataFrame({PROFILE_SHORT[prof]: oral_shares(prof, pool, *pick(pool))
                             for prof, pool in SCENARIOS if pick(pool)}) for title, pick in panels.items()}

fig, axes = plt.subplots(2, 2, figsize=(17, 11.5), sharey=True)
for i, (ax, (title, t)) in enumerate(zip(axes.flat, oral.items())):
    plots.heatmap(ax, t, fmt="{:.0%}", norm=plt.Normalize(0, 1), title=title, colorbar=i % 2 == 1,
                  cbar_label="Share from oral sex", cbar_fmt=lambda v: f"{v:.0%}")
    ax.set_xticks(range(t.shape[1]), [c.replace(" (", "\n(") for c in t.columns], rotation=0, ha="center",
                  fontsize=8.5)
    ax.axhline(len(pathogen_order) - 0.5, color="#ffffff", lw=3)
fig.suptitle(f"Figure 4.2. Share of each risk that comes from oral sex, {PARTNERS} new partners a year", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
## 5. Roles and pools side by side

Figure 5.1 puts the 2016 ideal and the two 2026 strategies side by side for every scenario. The act and role set the risk per act; the pool sets how common each infection is among partners. Under these strategies receptive MSM have 4–7 times the HIV risk of insertive MSM (Table 4.1), and under biomedical about twice the chance of a curable infection.

**Sex between women** (Table 5.1). No study has measured transmission by fingers, vulva-to-vulva contact or a shared toy, so it matters which act the result rests on. Each column re-runs the WSW scenario with one act removed from every partnership and gives the share of expected infections, or QALYs, that disappears. No act carries most of the risk: with many encounters per partner, the remaining acts make up for much of what one would have passed on. The shares restate the assumed per-act values: they show which assumption matters and are not evidence about the acts.
''')

code(r'''
rows_ = []
for prof, pool in SCENARIOS:
    for s in (ideal(pool, "2016"), BIO) + ((BIOC,) if has_condoms_2026(pool) else ()):
        e = "2016" if s == ideal(pool, "2016") else "2026"
        r = native[(native.profile == prof) & (native.strategy == s) & (native.era == e) & (native.partners == PARTNERS)].iloc[0]
        rows_.append(r)
side = pd.DataFrame(rows_)
side["label"] = side.profile.map(PROFILE_SHORT) + " · " + side.strategy.map(
    lambda s: "2016 ideal" if "2016" in s else strategy_label(s, adherence=False).replace("2026 ", ""))
fig, axes = plt.subplots(1, 3, figsize=(17, 7), sharey=True)
for ax, (m, log, pct) in zip(axes, [("p_any_ex_hpv", False, True), ("qaly", True, False), ("untreated_days", True, False)]):
    plots.forest(ax, side, m, log=log, percent=pct, title=SHORT_LABELS[m])
fig.suptitle(f"Figure 5.1. The 2016 ideal and the 2026 strategies in every scenario, {PARTNERS} new partners a year: median and 90% interval", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

code(r'''
WSW_ACTS = {"oral sex": "oral", "fingers": "main", "vulva to vulva": "genital", "shared toys": "toys"}     # act groups in strategies.yaml
WSW_CELLS = [("2026", "none"), ("2016", "ideal_wsw_2016_perfect"), ("2026", BIO)]
wsw_runs = {act: PersonRun(nw, drop=(group,)) for act, group in WSW_ACTS.items()}

def act_share(x, y):
    return np.nan if np.all(x == 0) else float(np.median(1 - y[x > 0] / x[x > 0]))

ex_hpv = [k for k in pathogen_order if not k.startswith("hpv")]
rows_ = {}
for era, strat in WSW_CELLS:
    a = run.metrics(run.cell("wsw", era, strat, "wsw"), PARTNERS)
    for act, vr in wsw_runs.items():
        b = vr.metrics(vr.cell("wsw", era, strat, "wsw"), PARTNERS)
        col = {PATHOGEN_LABELS[k]: act_share(a[f"infections_{k}"], b[f"infections_{k}"]) for k in pathogen_order}
        col["All infections excl. HPV"] = act_share(sum(a[f"infections_{k}"] for k in ex_hpv), sum(b[f"infections_{k}"] for k in ex_hpv))
        col["QALYs lost"] = act_share(a["qaly"], b["qaly"])
        rows_[(f"{era} · {strategy_label(strat, adherence=False)}", act)] = col
t6a = pd.DataFrame(rows_)
t6a.columns = pd.MultiIndex.from_tuples(t6a.columns, names=["strategy", "act removed"])
display(t6a.style.format("{:.0%}", na_rep="–").set_caption(
    f"Table 5.1. Sex between women: median share of each risk removed when one act is left out of every partnership, "
    f"{PARTNERS} new partners/yr (paired with the main run). Columns: strategy, then the act removed."))
''')

md(r'''
## 6. Risk against number of partners

Figures 6.1–6.6 run each decade's ideal in its own era from 1 to 30 new partners a year. Bands are 90% intervals, drawn for the 2016 ideal and 2026 biomedical only.

Risk rises much more slowly than partner count, as it does in the surveys and cohorts the model is fitted to. §1 and §4 of the network notebook say how much of that is understood. The curves compare people who have different numbers of partners. They do not say what one more partner would add to your own risk.
''')

code(r'''
COUNTS = np.array([1, 2, 3, 5, 7, 10, 15, 20, 30])
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    cells = decade_cells(prof, pool)
    cells["No prevention (2026)"] = run.cell(prof, "2026", "none", pool)
    bands = [strategy_label(ideal(pool, "2016")), strategy_label(BIO)]
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.4))
    for ax, m, pct in [(axes[0], "p_any_ex_hpv", True), (axes[1], "qaly", False), (axes[2], "untreated_days", False)]:
        plots.curves(ax, run, cells, m, partners=COUNTS, percent=pct, label_ends=False, band_for=bands)
        ax.set_title(SHORT_LABELS[m])
    plots.legend_below(fig, axes[0], ncol=6)
    fig.suptitle(f"Figure 6.{i}. {PROFILE_LABELS[prof]}: risk against number of new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    plt.show()
''')

md(r'''
## 7. Strategy or partner pool?

Between 1996 and 2026 three things changed: the strategy, how common each infection is among partners, and how much harm an infection does (HIV above all, as treatment improved). Figure 7.1 separates them for the move from an earlier ideal in its own decade to biomedical in 2026. Each factor's effect is averaged over every order in which the factors could be switched; the three multiply to the total (Table 7.1).

- **Heterosexual pools.** From the 1996 ideal to biomedical in 2026, QALYs lost fall to 0.56 (receptive) and 0.30 (insertive) of their 1996 value. The partner pool accounts for most of it (×0.64 and ×0.48). The strategy adds little for women (×0.91, with an interval that includes no change) and more for men (×0.64). The pool effect includes other people's uptake of condoms, vaccines and treatment.
- **MSM pool.** QALYs lost fall to 0.18–0.27. For receptive anal sex the pool (×0.55) and the assumed fall in QALYs lost per HIV infection from 13 to 5 (×0.50) do most, and the strategy somewhat less (×0.64, with an interval that just includes no change). For insertive anal sex the strategy is the largest part (×0.44). Curable infections among MSM became *commoner* between 1996 and 2026, so the pool factor for infections other than HPV is above 1 (1.5–1.8).
- **Since 2016** the pool has changed little for heterosexual people, so the difference is the strategy. For receptive and versatile MSM the pool has improved (×0.86 and ×0.89), which helps biomedical: in the same decade it would be further behind the 2016 ideal (×1.37 and ×1.12, with wide intervals).

The appendix (§A4) has every strategy in every era's pool.
''')

DECOMPOSE = r'''
# Three-factor decomposition of (ideal, era) -> (2026 biomedical, 2026): partner pool era, harm-row era, strategy
rows_ = []
for prof, pool in SCENARIOS:
    for start_era in ("1996", "2016"):
        for m in ("qaly", "p_any_ex_hpv"):
            d = analysis.decompose(run, prof, pool, (ideal(pool, start_era), start_era), (BIO, "2026"), m, PARTNERS)
            d.insert(0, "from", f"{start_era} ideal"); d.insert(0, "metric", m); d.insert(0, "profile", prof)
            rows_.append(d)
decomp = pd.concat(rows_, ignore_index=True)
decomp["effect"] = decomp.apply(lambda r: f"{r.effect_median:.2f} ({r.effect_p05:.2f}–{r.effect_p95:.2f})", axis=1)
'''
code(DECOMPOSE)

code(r'''
FACTORS = [("partner pool era", "partner pool", SLOTS[0]), ("harm rows era", "harm per infection", SLOTS[1]), ("strategy", "strategy", SLOTS[2]), ("total", "total", INK)]
fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.6), sharey=True)
for ax, (m, name) in zip(axes, [("qaly", "QALYs lost"), ("p_any_ex_hpv", "Any infection except HPV")]):
    items = []
    for prof, pool in SCENARIOS:
        for start in ("1996 ideal", "2016 ideal"):
            d = decomp[(decomp.profile == prof) & (decomp["from"] == start) & (decomp.metric == m)].set_index("factor")
            dots = [(Interval(d.effect_p05[f], d.effect_median[f], d.effect_p95[f]), color, False) for f, _, color in FACTORS
                    if f in d.index and np.isfinite(d.effect_median[f]) and not (f == "harm rows era" and m != "qaly")]
            items.append((f"{PROFILE_SHORT[prof]}: from the {start}", dots))
    ci_rows(ax, items)
    ax.set_title(name, fontsize=10); ax.set_xlabel("multiplicative effect (log scale; < 1: lower)")
dot_legend([(label, color, False) for _, label, color in FACTORS], fig=fig, ncol=4, loc="lower center", bbox_to_anchor=(0.5, -0.05))
fig.suptitle(f"Figure 7.1. From an earlier ideal in its own decade to 2026 biomedical: what each factor contributes, {PARTNERS} new partners a year",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()

display(decomp.pivot_table(index=["profile", "from", "metric"], columns="factor", values="effect", aggfunc="first", sort=False)
        [["partner pool era", "harm rows era", "strategy", "total"]]
        .style.set_caption("Table 7.1. Multiplicative effect of each factor (median and 90% interval of the paired ratio; <1 = lower risk). "
                           "The three factors multiply to the total. The chance of infection has no harm factor."))
''')

md(r'''
## 8. How far to trust the levels

Table 8.1 gives the chance of infection under the two calculations. They use the same inputs and differ several-fold in level: for heterosexual people about 20–39% a year against 2–8% for any infection except HPV, and for MSM 18–64% against 7–20%.

**The network calculation's levels.** It is fitted to how common each infection is in surveys, so its levels are right on average by construction. Its checks are cohorts and surveys that were not fitted: it comes within a factor of two on 53 of 58 (network notebook Table 5.1), after its inputs were corrected in the light of earlier misses. What that does not cover:

- the level for heterosexual people, which no cohort checks: the surveys and cohorts test only how risk changes with partner count;
- HIV among MSM, where the one cohort that checks it had nearly twice the incidence the model gives. HIV is where dropping condoms costs MSM most, so a higher level would move the perfect-adherence comparisons towards the 2016 ideal.

**The simple calculation's levels** are too low for people with many partners. To match the chlamydia, gonorrhea and HIV incidence of PrEP cohorts and trial control arms it needs 31–69 new partners a year (appendix Figure A7.2). It comes near the observed rate for syphilis, for herpes in a vaccine trial and for chlamydia in one cohort of young women.

**What to take from this.** Comparisons between strategies are ratios on the same inputs and are steadier than levels, but they are not immune: Figure 1.2 shows where the choice of calculation changes the answer.
''')

code(r'''
rows_ = []
for prof, pool in SCENARIOS:
    for e, s in [("2026", "none"), ("2016", ideal(pool, "2016")), ("2026", BIO)]:
        a, b = (r.metrics(r.cell(prof, e, s, pool), PARTNERS) for r in (run, check))
        rows_.append({"scenario": PROFILE_SHORT[prof], "strategy": f"{e} · {strategy_label(s, adherence=False)}",
                      **{f"{name}: {calc}": plots.mi(m[key], pct=True, digits=0) for key, name in (("p_any_ex_hpv", "any except HPV"), ("p_curable", "curable"))
                         for calc, m in (("network", a), ("simple", b))},
                      "QALYs lost, network ÷ simple": plots.mi(a["qaly"] / b["qaly"], digits=1)})
display(pd.DataFrame(rows_).set_index(["scenario", "strategy"]).style.set_caption(
    f"Table 8.1. Levels under the two calculations, {PARTNERS} new partners a year, perfect adherence: chance in a year, median (90% interval), "
    "and the paired ratio of QALYs lost."))
''')

md(r'''
## 9. Limitations that matter most

The full list is in [docs/strategy_model.md](docs/strategy_model.md), with the open questions.

- **Condoms among heterosexual people.** How much good perfect condom use does over a year depends on how many encounters there are with each partner (§1). The model's number comes from a year's sex divided among a year's partners, not from a measurement of new partnerships. It affects every heterosexual comparison at perfect adherence.
- **The MSM comparison rests on syphilis inputs that are partly assumed**: the diagnosis rate is self-reported, and infections per diagnosis, untreated duration and QALYs lost per infection are uncertain. With testing credited in QALYs, the receptive and versatile comparisons move clearly towards the 2016 ideal (appendix Table A6.4).
- **Ongoing partners matter for MSM.** More than half of an MSM person's risk comes from them (network notebook §1), and how many there are comes from one study. Without them biomedical looks better (appendix Table A6.4).
- **HSV-2 and HPV are poorly known.** HSV-2 transmission per act has two measurements thirty-fold apart, condoms' effect on it ranges from 30% to 90% per act, and the HPV values are assumptions that look too high. They weigh most for men with female partners.
- **DoxyPEP at the cervix and vagina is extrapolated** from trials in men and transgender women, and biomedical's advantage for women with male partners depends on it (appendix Figure A5.1).
- **Testing changes only untreated days**, not harm. QALYs also leave out the burdens of the strategies themselves: side effects, antimicrobial resistance, cost and hassle.
- **The population is fixed.** Partner count does not change with strategy, and one person's choices do not affect anyone else.
''')


def main():
    nb.main(__doc__, timeout=1200)


if __name__ == "__main__":
    main()
