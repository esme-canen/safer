"""Generate prevention_strategy.ipynb, the prevention strategy model's results, from the cell sources below.

The notebook is generated: edit this file, not the .ipynb, then regenerate and execute:

    .venv/bin/python scripts/make_strategy_notebook.py              # write prevention_strategy.ipynb without outputs
    .venv/bin/python scripts/make_strategy_notebook.py --execute    # ... and execute it in place (~4 min)
    .venv/bin/python scripts/make_strategy_notebook.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_strategy_notebook.py --quick      # check a change: prevention_strategy.quick.ipynb, 2,000 draws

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

The companion notebook, [network.ipynb](network.ipynb), asks how risk depends on how many partners you have and who they are. The analysis behind this notebook is in [prevention_strategy_appendix.ipynb](prevention_strategy_appendix.ipynb) (tables and figures numbered A…). How the model works, every limitation and the open questions are in [docs/strategy_model.md](docs/strategy_model.md).

> **What this model can and cannot tell you**
>
> Use it for:
> - which prevention package leaves less risk and less harm for a given kind of sex (§1, §2);
> - how sure that ranking is, given how uncertain the inputs are (§1; appendix §A3);
> - what each component adds: condoms, PrEP, doxyPEP, vaccines, testing (§4; appendix §A6);
> - how much adherence matters (§1);
> - which uncertain inputs decide the answer (appendix §A5).
>
> Do not use it for:
> - absolute risk for someone with many partners. Against cohorts of such people the model is several-fold too low for chlamydia, gonorrhea and HIV (§8). Compare strategies; do not quote the percentages;
> - absolute levels set beside the network notebook's, which are several times higher by construction;
> - the last word on heterosexual people at perfect adherence. The network notebook ranks the two main strategies the other way round there (§8);
> - sex between women as anything but a what-if: no per-act transmission value for it has been measured.

**In brief.** One person has *N* new partners in a year, each drawn from a partner pool with survey prevalence. For each of nine infections the model works out the chance of acquiring it over a partnership's encounters, act by act, with whatever the strategy uses. The population is held fixed. A **scenario** is a kind of sex with a partner pool: receptive or insertive vaginal sex, receptive, insertive or versatile anal sex between men, and sex between women.

**The strategies compared most.** The **2016 ideal** is condoms, the hepatitis B and HPV vaccines and yearly testing; for men who have sex with men (MSM) it adds oral PrEP and quarterly testing. **2026 biomedical** is PrEP, doxyPEP, the vaccines and quarterly testing, with no condoms. Each runs at **perfect** adherence (a condom on every vaginal and anal act, PrEP taken as prescribed) and **realistic** adherence (survey condom use, PrEP as taken in trials). §2 has every decade's ideal.

**Reading the numbers.** Everything is at 5 new partners a year unless stated. Values are medians with 90% intervals over 20,000 draws of the uncertain inputs. Every strategy uses the same draws, so comparisons are paired ratios, and "ahead in 85% of draws" means lower in that share of them. Harm is quality-adjusted life years (QALYs) lost.

**Four kinds of infection.** The charts group the nine infections the way people tend to think of them:

- **curable**: chlamydia, gonorrhea, syphilis, trichomoniasis. Found by a test or by symptoms, and treated with antibiotics;
- **herpes** (HSV-2): lifelong, and for most people mild;
- **HIV and hepatitis B**: serious. HIV is lifelong; most adults clear hepatitis B, and the harm comes from those who do not;
- **HPV**: usually clears on its own, and cervical screening catches what matters for people with a cervix. It is common enough to swamp everything else, so "any infection except HPV" is the first three kinds together.

The charts show HIV and hepatitis B separately. Hepatitis B is the commoner of the two for heterosexual people and far less harmful per infection, so a combined chance would mostly show hepatitis B. Oral PrEP acts on both: its two drugs, tenofovir and emtricitabine, are also hepatitis B drugs, and people taking them acquire it far less often. The groups say what happens, not how bad it is. Per infection, the dataset puts chlamydia in a woman at about the same lifetime harm as herpes, and syphilis above both (appendix Table A1.3). QALYs lost carry the severity.

## Summary (dataset v0.32, default seed)

1. **For heterosexual people, adherence decides the ranking.** At realistic adherence 2026 biomedical loses fewer QALYs than the 2016 ideal (0.65 times as many for receptive vaginal sex, 0.86 for insertive). At perfect adherence the condom-based ideal is ahead for insertive (1.46) and the two are too close to call for receptive (1.10) (Figure 1.1). The network notebook puts biomedical ahead at both levels, so the perfect-adherence result is not settled (§8).
2. **For MSM, biomedical has about half the infections at either adherence level**, and is level or ahead on harm: 0.4–0.9 times the QALYs of the 2016 MSM ideal, depending on role (Figure 1.1).
3. **Adding condoms to biomedical** cuts its QALYs lost by 38–58% at perfect adherence and by 10–18% at realistic adherence (Figure 1.2).
4. **Biomedical trades some infections for others.** It lowers chlamydia and, for MSM, gonorrhea and syphilis. For heterosexual people, whose 2016 ideal had no PrEP, it also lowers HIV (to a quarter) and hepatitis B (to under half at perfect adherence; Table 1.1). Without condoms it about doubles herpes for receptive partners, and raises HPV, trichomoniasis and, for MSM, whose 2016 ideal already had PrEP, HIV and hepatitis B (Table 4.1).
5. **For receptive and versatile MSM, HIV is most of the harm wherever PrEP is missing or adherence slips.** With condoms and PrEP both used as prescribed, syphilis is most of it in every role (73–90% of the 2016 MSM ideal's QALYs lost; Table 3.1). Realistic PrEP adherence multiplies biomedical's QALYs lost more than fivefold for receptive anal sex, so PrEP adherence is the largest lever (Table 1.3).
6. **Oral sex carries much of what is left**, because no strategy uses barriers for it: about half of infections other than HPV under biomedical for MSM (Figure 4.2).
7. **For heterosexual people, the gain since 1996 is the partner pool, not the strategy**: lower prevalence among partners accounts for all of the fall in QALYs lost (Figure 7.1).
''')

SETUP = r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display, Markdown

from safer import Dataset, Model, Options, Cell, METRIC_LABELS, SHORT_LABELS
from safer import analysis, plots
from safer.plots import strategy_label, PROFILE_LABELS, PROFILE_SHORT, PATHOGEN_LABELS, PATHOGEN_COLORS, STRATEGY_COLORS, SLOTS, MUTED, INK, SURFACE, ci_rows, dot_legend, Interval

plots.style()
pd.set_option("display.width", 200, "display.max_columns", 40, "display.float_format", "{:.4g}".format)

PARTNERS = 5   # headline partner count; the grid also has 2 and 15
QUICK = os.environ.get("SAFER_QUICK") == "1"   # --quick: fewer draws; never committed
N_DRAWS = 2_000 if QUICK else 20_000

def Opts(**kw):
    """Model options at this notebook's draw count. Every run uses the same count and seed, so runs are paired."""
    return Options(**{"n_draws": N_DRAWS, **kw})
ds = Dataset.load()
print(f"dataset: {ds.root.relative_to(pathlib.Path.cwd())}  ({len(ds.rows)} rows, {len(ds.sources)} sources) — validation passed")
'''
code(SETUP)

RUN = r'''
t = time.time()
model = Model(ds, Opts())
run = model.run()
SCENARIOS = model.scenarios()
print(f"{len(run.results)} cells in {time.time() - t:.1f}s; {len(model.draws.used)} dataset rows sampled")

summary = run.summary(partners=(2, 5, 15))
native = summary[summary.native].copy()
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
    # The cells a variant run needs: (era, strategy) pairs in every scenario, where the strategy may be
    # a function of the pool. A variant computes only these; the draws are the same, so it stays paired with `run`.
    return [Cell(prof, pool, e, s(pool) if callable(s) else s)
            for prof, pool in (scenarios or SCENARIOS) for e, s in pairs]

HEADLINE = picks(("2016", lambda pool: ideal(pool, "2016")), ("2026", BIO))   # what most variant runs compare
'''
code(RUN)

md(r'''
## 1. The headline: 2026 biomedical against the 2016 ideal

Figure 1.1 shows how many times higher or lower 2026 biomedical's risk is than each pool's 2016 ideal's, each in its own decade: "÷3" means a third of the risk and "×3" three times it. A dot in the orange half means biomedical is lower; in the green half, the 2016 ideal is. Each ratio is taken within one draw of the uncertain inputs, so its line (the 90% interval) shows how settled the answer is: a line that crosses "same" is not. Filled dots are perfect adherence and hollow dots realistic. Every panel has the same scale. Table 1.1 has the numbers, with the share of draws in which biomedical is lower.

**Biomedical trades herpes and HPV for curable infections and, for heterosexual people, HIV and hepatitis B.**

- *Curable infections.* Biomedical lowers them for MSM at both adherence levels (0.34–0.45 times the 2016 ideal's) and for heterosexual people at realistic adherence (0.69–0.78). At perfect adherence the heterosexual answer is open for receptive vaginal sex (1.18) and favours condoms for insertive (1.45), mostly through trichomoniasis, which doxyPEP does not touch.
- *HIV and hepatitis B.* The heterosexual 2016 ideal had no PrEP, so biomedical cuts HIV to a quarter at perfect adherence and about a third at realistic (0.31–0.39). PrEP's drugs also act on hepatitis B, which falls to 0.36–0.48 times the 2016 ideal's. Hepatitis B is at most 1% of either strategy's QALYs lost for heterosexual people (Table 3.1), so this barely moves the harm. The MSM 2016 ideal already had PrEP as well as condoms, so for MSM dropping condoms raises both (2.0–3.2 and 1.9–3.0 times at perfect adherence).
- *Herpes and HPV.* At perfect adherence dropping condoms raises both in every pool except WSW: herpes 1.6–2.2 times, HPV 2.0–3.3 times. At realistic adherence, against a 2016 ideal whose condoms were often skipped anyway, the increases are small (herpes 1.00–1.18, HPV 1.13–1.24).

**Heterosexual scenarios.** On QALYs the answer turns on adherence. At realistic adherence biomedical is ahead in at least 97% of draws (0.65 for receptive vaginal sex, 0.86 for insertive). At perfect adherence the 2016 ideal is ahead for insertive (1.46, biomedical ahead in 1% of draws), and receptive is too close to call (1.10, ahead in 38%): dropping condoms brings back herpes, non-vaccine HPV and trichomoniasis. The network notebook runs the same strategies and puts biomedical probably ahead at perfect adherence too; §8 says why.

**MSM scenarios.** Biomedical has fewer infections other than HPV at both levels (0.36–0.56), because doxyPEP cuts the bacterial infections. On QALYs at perfect adherence it is ahead for insertive partners (0.43), usually ahead for versatile (0.73, ahead in 85% of draws) and level for receptive (0.90, ahead in 62%). Syphilis is the reason: doxyPEP prevents it, and it is most of the 2016 ideal's harm at perfect adherence (§3). Dropping condoms gives back some HIV and herpes protection for receptive partners, which is why receptive is level. This rests on syphilis inputs that are partly assumed (§9).

**Sex between women.** Biomedical is ahead in every draw (0.58 for QALYs), through doxyPEP; PrEP also lowers hepatitis B (0.14), which is rare here. Every per-act value behind this is an assumption.

**Adherence itself** (Table 1.3, below Figure 1.2). Realistic adherence multiplies the 2016 ideal's QALYs lost by 1.7 for heterosexual scenarios and insertive anal sex, and by 4–5 for versatile and receptive anal sex. It multiplies biomedical's by 2–6 for MSM, through PrEP, and leaves it unchanged for heterosexual people, whose HIV risk is negligible either way.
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

head = {}   # (profile, comparison, level, metric) -> analysis.paired(new, old)
for prof, pool in SCENARIOS:
    for comp in (BIO_VS_2016, CONDOMS_VS_BIO):
        for adh in ("perfect", "realistic"):
            if (pc := pair_cells(comp, prof, pool, adh)):
                (ea, a), (eb, b) = pc
                for m, _ in TABLE_METRICS:
                    head[(prof, comp, adh, m)] = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, PARTNERS)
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
def ratio_table(comp, cols, col_name, metrics=TABLE_METRICS, lower="first lower"):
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
**What condoms add to biomedical** (Figure 1.2, Table 1.2: the same layout, with condoms against without). They lower QALYs lost in every draw: by 38–58% at perfect adherence and 10–18% at realistic adherence. At perfect adherence they cut HIV and hepatitis B to 0.25–0.42 times biomedical's, HPV to 0.30–0.48 and herpes to 0.39–0.51: the infections doxyPEP does not prevent. They also cut curable infections for heterosexual people (0.36–0.42) and do much less for MSM (0.77–0.82), for whom oral sex, which condoms do not cover, carries about half of what is left (§4a). The WSW scenario has no condom strategy.
''')

code(r'''
comparison_figure("1.2", CONDOMS_VS_BIO, "with condoms", BIOC_C, "without", BIO_C,
                  "How many times higher or lower 2026 biomedical is with condoms than without")
display(ratio_table(CONDOMS_VS_BIO, ("perfect", "realistic"), "adherence", lower="+ condoms lower").style.set_caption(
    f"Table 1.2. 2026 biomedical with condoms ÷ without, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which the version with condoms is lower. Both at the same adherence level."))
display(ratio_table(ADHERENCE, ("2016 ideal", "2026 biomedical"), "strategy", metrics=[m for m in TABLE_METRICS if m[0] in ("p_any", "p_any_ex_hpv", "qaly")],
                    lower="realistic lower").style.set_caption(
    f"Table 1.3. Realistic ÷ perfect adherence, each strategy in its own decade, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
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

- **MSM, receptive and versatile.** HIV is 79–87% of QALYs lost with no prevention. Under the 2016 ideal at perfect adherence, with condoms and PrEP both, syphilis is 73–80%. Under biomedical at perfect adherence the harm is spread over HIV (37–48%), syphilis (26–35%) and HSV-2 (17–22%). At realistic PrEP adherence HIV is again most of it (71–81% under the 2016 ideal, 86–91% under biomedical).
- **MSM, insertive.** HIV and syphilis are level with no prevention (43% each). Syphilis is 90% of the 2016 ideal's harm at perfect adherence and still 60% at realistic adherence. Under biomedical it is 56% at perfect adherence; at realistic adherence HIV is 61%.
- **Women with male partners.** Chlamydia is 50–71% of the harm, through pelvic inflammatory disease, and HSV-2 is next (13–15%, and 25% under biomedical).
- **Men with female partners.** HPV is over half the harm with no prevention or under biomedical (55% and 52%, both kinds) and HSV-2 a fifth to a third; chlamydia matters less (2–14%), because its serious consequences are in women.
- **Sex between women.** Chlamydia (28–52%) and HSV-2 (19–30%).
- **Non-vaccine HPV** is the commonest infection under the 2026 strategies in every scenario (Table 4.1). Its share of the harm is small for MSM (at most 7%) and larger without condoms in the heterosexual and WSW scenarios (10–30% under biomedical).
''')

code(r'''
ps = run.pathogen_summary(partners=PARTNERS, stat="mean")
ps = ps[ps.native]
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

**What biomedical trades** (Table 4.1). Against the 2016 ideal it lowers chlamydia in every scenario (least surely for receptive vaginal sex: in 75% of draws), gonorrhea for MSM, syphilis for MSM (4.8% a year down to 1.2–1.5%), and HIV and hepatitis B for the heterosexual and WSW pools, whose 2016 ideals had no PrEP. Without condoms it raises what doxyPEP does not cover:

- HSV-2, about twofold for receptive partners (0.29% to 0.62% a year for receptive vaginal sex, 0.82% to 1.9% for receptive anal);
- HPV of both groups, and for the heterosexual pools trichomoniasis;
- HIV and hepatitis B for anal sex, about threefold for receptive partners (HIV 0.015% to 0.052% a year), since the 2016 MSM ideal already had PrEP.

**The largest risks left under the 2026 strategies** are non-vaccine HPV (30–54% a year without condoms, 13–16% with), trichomoniasis for insertive vaginal sex without condoms (5%), gonorrhea for MSM (about 4%: doxyPEP works least well against it and oral sex is unprotected) and syphilis for MSM.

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

Figure 4.2 re-runs the 2016 and 2026 strategies with no oral sex in any partnership and gives the share of expected infections, or QALYs, that disappears. For MSM, oral sex accounts for 46–58% of infections other than HPV under biomedical and 75–78% once condoms are added; for gonorrhea alone, 65–91%. In the heterosexual scenarios the share of all infections is smaller (4% under biomedical, 15–29% where condoms are used), because chlamydia and trichomoniasis dominate the count. For syphilis it is over 70% wherever condoms are used.

The heterosexual shares are probably too low: those pools have no separate throat prevalence, and kissing and oral–anal sex are not modelled. Per-act values for oral sex rest on old partner studies.
''')

code(r'''
# Re-run the 2016 and 2026 native cells without oral sex; paired with `run` (same seed, same row streams)
no_oral = Model(ds, Opts(overrides={"p_partnership_includes_oral": 0.0})).run(cells=picks(
    ("2026", "none"), ("2016", lambda pool: ideal(pool, "2016")), ("2026", BIO), ("2026", BIOC)))

def oral_shares(prof, pool, era, strategy):
    a = run.metrics(run.cell(prof, era, strategy, pool), PARTNERS)
    b = no_oral.metrics(no_oral.cell(prof, era, strategy, pool), PARTNERS)
    def share(x, y):
        return np.nan if np.all(x == 0) else float(np.median(1 - y[x > 0] / x[x > 0]))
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

Figure 5.1 puts the 2016 ideal and the two 2026 strategies side by side for every scenario. The act and role set the risk per act; the pool sets how common each infection is among partners. Receptive anal sex carries about ten times the HIV risk of insertive anal sex. Insertive anal sex carries more chlamydia and HPV, because the partner's rectum is the site most often infected.

**Sex between women** (Table 5.1). No study has measured transmission by fingers, vulva-to-vulva contact or a shared toy, so it matters which act the result rests on. Each column re-runs the WSW scenario with one act removed from every partnership and gives the share of expected infections, or QALYs, that disappears. The shares restate the assumed per-act values: they show which assumption matters and are not evidence about the acts.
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
WSW_ACTS = {"oral sex": {"p_partnership_includes_oral": 0.0}, "fingers": {"digital_acts_fraction": 0.0},
            "vulva to vulva": {"p_partnership_includes_genital_contact": 0.0}, "shared toys": {"p_partnership_includes_shared_toys": 0.0}}
WSW_CELLS = [("2026", "none"), ("2016", "ideal_wsw_2016_perfect"), ("2026", BIO)]
wsw_runs = {act: Model(ds, Opts(overrides=ov)).run(cells=picks(*WSW_CELLS, scenarios=[("wsw", "wsw")])) for act, ov in WSW_ACTS.items()}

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

Risk here rises almost in proportion to partner count until it saturates, because every partner is a separate draw from the same pool. Real people with many partners do not have proportionally more infections: see §1 and §4 of the network notebook. Use these curves to compare strategies at a given partner count, not to compare partner counts.
''')

code(r'''
for i, (prof, pool) in enumerate(SCENARIOS, 1):
    cells = decade_cells(prof, pool)
    cells["No prevention (2026)"] = run.cell(prof, "2026", "none", pool)
    bands = [strategy_label(ideal(pool, "2016")), strategy_label(BIO)]
    fig, axes = plt.subplots(1, 3, figsize=(17, 4.4))
    for ax, m, pct in [(axes[0], "p_any_ex_hpv", True), (axes[1], "qaly", False), (axes[2], "untreated_days", False)]:
        plots.curves(ax, run, cells, m, percent=pct, label_ends=False, band_for=bands)
        ax.set_title(SHORT_LABELS[m])
    plots.legend_below(fig, axes[0], ncol=6)
    fig.suptitle(f"Figure 6.{i}. {PROFILE_LABELS[prof]}: risk against number of new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.07, 1, 1))
    plt.show()
''')

md(r'''
## 7. Strategy or partner pool?

Between 1996 and 2026 three things changed: the strategy, how common each infection is among partners, and how much harm an infection does (HIV above all, as treatment improved). Figure 7.1 separates them for the move from an earlier ideal in its own decade to biomedical in 2026. Each factor's effect is averaged over every order in which the factors could be switched; the three multiply to the total (Table 7.1).

- **Heterosexual pools.** From the 1996 ideal to biomedical in 2026, QALYs lost fall to 0.56 (receptive) and 0.34 (insertive) of their 1996 value. The partner pool accounts for all of it (×0.52 and ×0.32); the strategy itself contributes nothing (×1.12 and ×1.10, with intervals that include no change). The pool effect includes other people's uptake of condoms, vaccines and treatment.
- **MSM pool.** For receptive anal sex the fall is to 0.08, shared between the pool (×0.55), the assumed fall in QALYs lost per HIV infection from 13 to 5 (×0.49) and the strategy (×0.28). Bacterial infections among MSM *rose* between 1996 and 2026, so from the 1996 ideal the pool factor for infections other than HPV is above 1 (1.5–1.8).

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

This is a check of order of magnitude, not a calibration. Each cohort in Figure 8.1 reports diagnoses per 100 person-years. The cohorts do not report how many new partners their members had, so the figure gives the number of new partners a year at which the model would reproduce the observed rate. A value far above what such a cohort could plausibly have means the model's risk per partner is too low.

**What it shows.** For chlamydia, gonorrhea and HIV in cohorts of MSM on PrEP and in a trial's placebo arm, the model needs 32–65 new partners a year. Those cohorts have many partners, but not that many: for people like them the model's absolute risk is probably several-fold too low. Three comparisons come out near plausible rates, at about 7–9 partners a year: syphilis in the PrEP cohort, chlamydia in a general-population cohort of young women, and HSV-2 in a vaccine trial's control arm. A fourth general-population figure does not: CDC's modelled chlamydia incidence among all US women aged 15–24 needs 56.

**Why.** A riskier partner pool is not the main reason. In the network notebook the partners of the most active people carry 1.2–1.6 times the average prevalence among MSM, and up to about 4 times for curable infections among heterosexual people (its appendix Table A3.3). The likelier reasons are per-act values measured in long-term couples, too few encounters per new partner, and no ongoing or repeat partners.

**What survives.** Comparisons between strategies are ratios on the same inputs and may hold. The network notebook runs these strategies through a model that does reach cohort levels (its Figure 1.4). For MSM and for everyone at realistic adherence the direction of the main comparison is the same.

**Where the two notebooks disagree.** For heterosexual people at perfect adherence the network notebook has biomedical probably ahead on QALYs (0.81 for women and 0.86 for men, with intervals that reach 1.1), where this one has the two level or the 2016 ideal ahead (1.10 and 1.46). The network appendix's Table A8.1 moves from one to the other a step at a time. Both use the same inputs for what each strategy does per act. They differ mostly in how common each infection is: the network model has more of the curable infections and less herpes, and biomedical is better against the first and worse against the second. For women, more encounters per partner also matter. Cohorts favour the network model on chlamydia, which is several-fold too low here, but its herpes was made to fit the one survey that checks it and its level there is low, so neither answer is settled.

For each cohort the model uses the closest strategy at realistic adherence and multiplies expected infections by the chance that an infection is diagnosed under the cohort's testing schedule.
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
            model = {N: 1 - np.exp(-N * per_partner / 4) for N in (5, 15)}
            implied = -4 * np.log(1 - obs) / per_partner
            fmt = lambda x: f"{np.median(x):.0%} ({np.quantile(x, .05):.0%}–{np.quantile(x, .95):.0%})"
            unit = "share of quarters"
        else:
            model = {N: 100 * N * per_partner for N in (5, 15)}
            implied = obs / 100 / per_partner
            fmt = lambda x: f"{np.median(x):.2g} ({np.quantile(x, .05):.2g}–{np.quantile(x, .95):.2g})"
            unit = "per 100 PY"
        implied_draws.append((t["cohort"].split(":")[0], ks, implied))
        rows_.append({"cohort": t["cohort"], "pathogen(s)": paths.replace(";", "+"), "unit": unit, "observed": fmt(obs),
                      "model @5 partners/yr": fmt(model[5]), "model @15 partners/yr": fmt(model[15]),
                      "implied partners/yr": f"{np.median(implied):.1f} ({np.quantile(implied, .05):.1f}–{np.quantile(implied, .95):.1f})",
                      "strategy": strategy_label(t["strategy"]) if t["strategy"] in STRATEGY_POS else "PrEP + quarterly testing, no doxyPEP · realistic"})
fig, ax = plt.subplots(figsize=(10.5, 0.45 * len(implied_draws) + 2.0))
ci_rows(ax, [(f"{cohort}: {', '.join(PATHOGEN_LABELS[k] for k in ks)}", implied, PATHOGEN_COLORS[ks[0]] if len(ks) == 1 else INK, False)
             for cohort, ks, implied in implied_draws], ref=None, band=(2, 15))
ax.set_xlabel("new partners a year at which the model reproduces the observed rate (log scale; grey: the 2–15 this notebook reports)")
shown_ = list(dict.fromkeys(ks[0] for _, ks, _ in implied_draws if len(ks) == 1))
dot_legend([(PATHOGEN_LABELS[k], PATHOGEN_COLORS[k], False) for k in shown_] + [("several infections counted together", INK, False)],
           ax=ax, loc="upper center", bbox_to_anchor=(0.3, -0.2), ncol=3, fontsize=8.5)
ax.set_xticks([2, 5, 10, 20, 50, 100], ["2", "5", "10", "20", "50", "100"])
fig.suptitle("Figure 8.1. New partners a year the model needs to match each cohort: median and 90% interval", x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()

display(pd.DataFrame(rows_).set_index(["cohort", "pathogen(s)"])
        .style.set_caption("Table 8.1. Observed cohort incidence vs the model (expected diagnosed infections at the cohort's screening interval), "
                           "and the new-partner rate at which the model matches the observation."))
''')

md(r'''
## 9. Limitations that matter most

The full list is in [docs/strategy_model.md](docs/strategy_model.md), with the open questions.

- **Absolute levels are too low for people with many partners** (§8).
- **The MSM comparison rests on syphilis inputs that are partly assumed**: the diagnosis rate is self-reported, and infections per diagnosis, untreated duration and QALYs lost per infection are uncertain. With more encounters per partner, or with testing credited in QALYs, the receptive and versatile comparisons move towards the 2016 ideal (appendix Table A6.4).
- **HSV-2 and HPV are poorly known.** HSV-2 transmission per act has two measurements thirty-fold apart, condoms' effect on it ranges from 30% to 90% per act, and the HPV values are assumptions. They drive the perfect-adherence comparison for men with female partners (appendix Figure A5.2).
- **DoxyPEP at the cervix and vagina is extrapolated** from trials in men and transgender women, and is the input that matters most to the comparison for women with male partners (appendix Figure A5.1).
- **Oral sex.** No barriers in any strategy, no separate throat prevalence for heterosexual partners, and no kissing or oral–anal sex.
- **Testing changes only untreated days**, not harm. QALYs also leave out the burdens of the strategies themselves: side effects, antimicrobial resistance, cost and hassle.
- **Every partner is new, and the population is fixed.** No ongoing partners, no change in partner count with strategy, no effect of one person's choices on anyone else.
''')


def main():
    nb.main(__doc__, timeout=1200)


if __name__ == "__main__":
    main()
