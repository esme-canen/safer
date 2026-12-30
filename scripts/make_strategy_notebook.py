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

*What you do when you have sex: how the risk of a sexually transmitted infection compares across safer-sex strategies, from 1996 to today.*

Take one person with five new partners in a year. For each of nine infections, the model works out the chance of catching it under different ways of having safer sex, and how much health it costs over a lifetime. The main question is how two strategies compare:

- **The 2016 ideal**: condoms, the hepatitis B and HPV vaccines, and yearly testing. For men who have sex with men (MSM) it also has PrEP pills, and testing every three months.
- **2026 biomedical**: PrEP, doxyPEP (an antibiotic taken after sex), the same vaccines and testing every three months. No condoms.

Each is run two ways. At **perfect** adherence people use a condom every time and take PrEP as prescribed. At **realistic** adherence they use both as often as people in surveys and trials did.

> **What this model can and cannot tell you**
>
> Use it for:
> - which strategy leaves less risk and less harm for a given kind of sex, and how sure that is;
> - what condoms and adherence add, and which infections each strategy leaves.
>
> Do not use it for:
> - your own chance of infection. Compare strategies; the percentages are much less certain (§7);
> - anyone in a settled couple, exclusive or not. The people here are dating or have casual partners;
> - sex between women as anything but a what-if. Nobody has measured how easily infections pass between women.

> **Two infections are counted separately: HPV and trichomoniasis**
>
> When this notebook gives one chance of catching something, it leaves these two out and shows each on its own. Both are common, usually cause no symptoms and are rarely looked for, so many people who have one never find out. Health services mostly step in later. For HPV that means screening for precancer, though there is also a vaccine. For trichomoniasis it means treating people who have symptoms, and their partners: US guidelines recommend no general screening, and it isn't a reportable disease ([Workowski 2021](https://doi.org/10.15585/mmwr.rr7004a1)).
>
> That describes how these infections are treated today. It doesn't mean they don't matter. Trichomoniasis is easily cured, and is linked to preterm birth and a higher risk of catching HIV. It is also becoming more a part of the conversation, so the 2026 strategies ask for a test for it every time, though most routine tests leave it out. The two count in full wherever this notebook adds up harm or days untreated.

*Elsewhere:* the [appendix](prevention_strategy_appendix.ipynb) has the analysis behind this notebook (its sections, tables and figures are numbered A…). [docs/strategy_model.md](docs/strategy_model.md) describes the model, every limitation and the open questions. The [network notebook](network.ipynb) asks how risk depends on how many partners you have and who they are.

## Summary (dataset v0.53, default seed)

1. **As people really use them, biomedical does less harm than the 2016 ideal for everyone**: about a quarter to a half less, depending on the kind of sex (Figure 2.1).
2. **Used perfectly, it depends on who you are.** Biomedical is clearly ahead for insertive MSM and for sex between women, and probably for versatile MSM. For receptive MSM the two are level. For men with female partners the 2016 ideal, with a condom every time, is probably ahead. For women with male partners the two are close to level, with the 2016 ideal ahead in 61% of draws of the uncertain inputs (Table 2.1). That depends on an assumed value, how easily chlamydia passes in oral sex: if it passes 2.2 times less easily, the 2016 ideal is ahead in 88% (appendix Table A6.4).
3. **Biomedical trades some infections for others.** Where the 2016 ideal relied on condoms used every time, doxyPEP does about as well or better against chlamydia, gonorrhea and syphilis. It does not cover herpes, HPV or trichomoniasis, so those rise. HIV rises for MSM, whose 2016 ideal already had PrEP, and falls for heterosexual people, whose ideal did not (Table 2.1). For heterosexual people the biggest rise is trichomoniasis, about fourfold.
4. **For receptive and versatile MSM, HIV is most of the harm whenever PrEP is missing or doses are skipped** (Table 4.1). For women with male partners most of it is chlamydia.
5. **Adding condoms to biomedical helps, as far as they are used**: about a third to two thirds less harm if they are used every time, and about a tenth to a seventh less if they are used as often as people really do (Figure 5.1, Table 5.1).
6. **Following each decade's ideal costs far less health than it did in 1996**: less than half as much for everyone except women with male partners, for whom the gain is smaller and less certain (Figure 6.1).
7. **The ranking is steadier than the percentages.** A simpler calculation never points to the opposite strategy, though it leans further towards the 2016 ideal for women with male partners at perfect adherence. It puts the chance of infection several times lower for heterosexual people (Figure 7.1, Table 7.2).
''')

SETUP = r'''
import os, sys, pathlib, time
sys.path.insert(0, str(pathlib.Path.cwd() / "lib"))

import numpy as np
import pandas as pd
import matplotlib as mpl
import matplotlib.pyplot as plt
from IPython.display import display, Markdown

from safer import Dataset, Model, Options, Network, NetOptions, PersonRun, Cell, METRIC_LABELS, SHORT_LABELS, COUNTED_APART
from safer import analysis, plots
from safer.network import solve_many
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
# solved in parallel processes (the same arrays as nw.solve one by one); a run of all four notebooks solves them once and shares them
eqs = solve_many([(nw, system, era) for system in nw.net["systems"] for era in nw.net["eras"]], shared=True)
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

def passes_trich(prof, pool):
    # anal and oral sex do not pass trichomoniasis on in the model, so the MSM scenarios have no value for it
    return bool(np.any(run.metrics(run.cell(prof, "2026", BIO, pool), PARTNERS)["p_trich"] > 0))
'''
code(RUN)

md(r'''
## 1. What is being compared

**The strategies** are what a careful person did in each decade.

| Decade | Heterosexual people | MSM | Women who have sex with women (WSW) |
|---|---|---|---|
| 1996 | condoms | condoms, hepatitis B vaccine | conversation only |
| 2006 | + hepatitis B vaccine, yearly testing | + testing every 6 months | + hepatitis B vaccine, yearly testing |
| 2016 | + HPV vaccine | + HPV vaccine, PrEP, testing every 3 months | + HPV vaccine |
| 2026 biomedical | PrEP, doxyPEP, both vaccines, testing every 3 months, **no condoms** | the same | the same |
| 2026 + condoms | the same **with condoms** | the same **with condoms** | – |

- Every strategy includes a **conversation about sexual health**: a partner who knows they have an infection says so, and you don't have sex with them.
- Condoms are for vaginal and anal sex, never oral. The WSW strategies have no barriers, because surveys find few women ever used them.
- **No prevention**, the baseline, has no conversation, condoms or testing. It does have the vaccinations a 25-year-old of that decade typically had.
- In every strategy, including the baseline, nobody has sex while they have symptoms, and symptoms get treated.

**The kinds of sex.** Each scenario is a set of acts with a pool of partners.

| Scenario | Main act | Other acts | Partners |
|---|---|---|---|
| receptive vaginal | vaginal, receptive | oral (often), anal (sometimes) | men who have sex with women (MSW) |
| insertive vaginal | vaginal, insertive | oral (often), anal (sometimes) | women who have sex with men (WSM) |
| receptive anal | anal, receptive | oral | MSM |
| insertive anal | anal, insertive | oral | MSM |
| versatile anal | anal, each role half the time | oral | MSM |
| sex between women | a partner's fingers | oral (often), vulva-to-vulva contact (often), a shared toy (sometimes) | WSW |

**Figure 1.1** puts every decade's strategy side by side, each with that decade's partners. A dot is the middle estimate, and its line is the range the uncertain inputs allow (a 90% interval). Filled dots are perfect adherence, hollow dots realistic, and the grey line is no prevention. The rows are:

- the chance in a year of **any infection except HPV and trichomoniasis**, then of each of those two on its own;
- the **health lost**, in quality-adjusted life years (QALYs, explained below), which counts a serious infection for more than a mild one;
- the days a year spent with a **curable infection nobody has treated**, which is where testing shows. Testing doesn't change the chance of catching anything.

> **What is a QALY?** One [quality-adjusted life year](https://en.wikipedia.org/wiki/Quality-adjusted_life_year) is a year of life in full health. A year lived with an illness counts for less than one, and a year lost to early death counts for nothing, so QALYs put a mild infection and a deadly one on the same scale. A loss of 0.01 QALYs is about four days of full health. The figures here are the expected loss, over the rest of a lifetime, from the infections caught in one year. They are averages: most people lose little or nothing, and a few lose a lot. Health lost far in the future is counted for less, as is usual in health economics.
''')

code(r'''
# Figure 1.1: every decade's ideal beside no prevention, one column per scenario
OVERVIEW = [("p_any_ex_hpv_trich", "Chance in a year of any\ninfection except HPV\nand trichomoniasis"), ("p_hpv", "Chance of HPV"), ("p_trich", "Chance of\ntrichomoniasis"), ("qaly", "QALYs lost\n(log scale)"),
            ("untreated_days", "Days a year with an untreated\ncurable infection (log scale)")]
POSITIONS = ["1996", "2006", "2016", "2026\nbiomed.", "2026\n+condoms"]

def position(strategy, era):
    return {"1996": 0, "2006": 1, "2016": 2}.get(era, 4 if "condoms" in strategy else 3)

fig, axes = plt.subplots(len(OVERVIEW), len(SCENARIOS), figsize=(19, 16), sharex=True, sharey="row")
for col, (prof, pool) in enumerate(SCENARIOS):
    d = native[(native.profile == prof) & (native.partners == PARTNERS)]
    base = d[d.strategy == "none"].sort_values("era")
    for ax, (m, name) in zip(axes[:, col], OVERVIEW):
        if m == "p_trich" and not passes_trich(prof, pool):
            ax.text(0.5, 0.5, "not passed on by anal\nor oral sex (in the model)", ha="center", va="center", fontsize=9, color=plots.INK_2, transform=ax.transAxes)
            ax.grid(visible=False)
            continue
        y = base[f"{m}_median"].to_numpy()
        ax.plot([0, 1, 2, 3, 4.35], np.r_[y, y[-1]], color=MUTED, lw=2, zorder=1)      # one 2026 baseline for both 2026 strategies
        for _, r in d[d.strategy != "none"].iterrows():
            hollow, color = plots.is_realistic(r.strategy), plots.strategy_color(r.strategy)
            x = position(r.strategy, r.era) + (0.16 if hollow else -0.16)
            ax.plot([x, x], [r[f"{m}_p05"], r[f"{m}_p95"]], color=color, lw=2, alpha=0.55, solid_capstyle="butt")
            ax.plot(x, r[f"{m}_median"], "o", ms=7 if hollow else 8, color=SURFACE if hollow else color, mec=color if hollow else SURFACE,
                    mew=1.8 if hollow else 1.0, zorder=3)
        if m.startswith("p_"):
            ax.set_ylim(0, 1 if m == "p_hpv" else 0.6); ax.yaxis.set_major_formatter(mpl.ticker.PercentFormatter(1.0))
        else:
            ax.set_yscale("log"); ax.yaxis.set_major_formatter(mpl.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
        ax.grid(axis="x", visible=False); ax.set_xlim(-0.5, 4.5)
        if col == 0:
            ax.set_ylabel(name, fontsize=10)
    axes[0, col].set_title(PROFILE_SHORT[prof], loc="left", fontsize=10.5)
    axes[-1, col].set_xticks(range(5), POSITIONS, fontsize=8.5)
handles = [plt.Line2D([], [], color=INK, marker="o", ms=7, lw=2, mfc=SURFACE if hollow else INK, mew=1.8, label=label)
           for label, hollow in (("perfect adherence", False), ("realistic adherence", True))]
handles.append(plt.Line2D([], [], color=MUTED, lw=2, label="no prevention, same decade (median)"))
fig.legend(handles=handles, frameon=False, ncol=3, loc="lower center", bbox_to_anchor=(0.5, -0.02))
fig.suptitle(f"Figure 1.1. Each decade's ideal strategy, with that decade's partners: {PARTNERS} new partners a year, median and 90% interval",
             x=0.01, y=0.995, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout(rect=(0, 0.02, 1, 1))
plt.show()
''')

md(r'''
**What it shows.**

- **From 1996 to 2016, each decade's ideal cost less health than the last**, for every kind of sex and at both adherence levels. That is partly the strategies, and partly healthier partners and better treatment for HIV (§6).
- **From 2016 to 2026 the picture splits.** Dropping condoms for doxyPEP and PrEP helps some people and not others, and adherence decides much of it. That is the subject of §2.
- **Condoms used every time do far more than condoms used the way people use them.** Biomedical has no such gap, except in health lost for MSM, where skipping PrEP matters.
- **HPV falls from 2016**, when the vaccine arrives. **Trichomoniasis follows condoms**: for heterosexual people it is low only where condoms are used every time.
- **More infections is not the same as more harm.** For MSM the chance of catching something rose from 1996 to 2016, as curable infections became commoner, while the harm fell, because HIV was better prevented and treated.

Table 6.1 has the numbers. Appendix Figures A2.13–A2.18 show every infection group separately.

**Who the partners are.** They come from the network model's populations, fitted to surveys of how common each infection is.

- *Heterosexual people and WSW* are dating. They typically see a new partner about three times: many only once, a few very often.
- *MSM* have five one-time partners, and also the casual partners, seen more than once, that men with that many usually have.

**Four kinds of infection.** The charts group infections by what happens after you catch one:

- **curable** (chlamydia, gonorrhea, syphilis, trichomoniasis): treated with antibiotics once found. Trichomoniasis is drawn separately, because doxyPEP does not act on it and most routine tests don't look for it;
- **herpes** (HSV-2): lifelong, and mild for most people;
- **HIV and hepatitis B**: serious. HIV is lifelong; most adults clear hepatitis B, and the harm comes from those who do not. PrEP protects against both;
- **HPV**: usually clears on its own, but some types can cause cancer years later.
''')

md(r'''
## 2. Biomedical against the 2016 ideal

Figure 2.1 shows how many times higher or lower each risk is under 2026 biomedical: "÷3" is a third of the 2016 ideal's risk, and "×3" three times it. In the orange half biomedical is lower, and in the green half the 2016 ideal is. Both strategies are always compared on the same draw of the uncertain inputs, so a line that crosses "same" means the inputs don't settle which is lower. "Ahead in 80% of draws" means lower in that share of them.
''')

code(r'''
BIO_C, BIOC_C, IDEAL_C = (STRATEGY_COLORS[k] for k in ("ideal_2026_biomedical", "ideal_2026_biomedical_condoms", "ideal_2016"))
# the infection groups (the curable ones in two panels: bacterial, which doxyPEP acts on, and trichomoniasis; herpes; HIV;
# hepatitis B; HPV) and harm, as in the text of §1
FIG_METRICS = [("p_bacterial", "Chlamydia, gonorrhea, syphilis"), ("p_trich", "Trichomoniasis"), ("p_herpes", "Herpes (HSV-2)"), ("p_hiv", "HIV"),
               ("p_hbv", "Hepatitis B"), ("p_hpv", "HPV"), ("qaly", "QALYs lost")]
TABLE_METRICS = [("p_any", "any infection"), ("p_any_ex_hpv_trich", "any except HPV and trichomoniasis"), ("p_curable", "curable infection"),
                 ("p_bacterial", "chlamydia, gonorrhea, syphilis"), ("p_trich", "trichomoniasis"),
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
    measures = [m for m, _ in TABLE_METRICS if m != "p_trich" or passes_trich(prof, pool)]   # no trichomoniasis ratio where there is none
    for comp in (BIO_VS_2016, CONDOMS_VS_BIO):
        for adh in ("perfect", "realistic"):
            if (pc := pair_cells(comp, prof, pool, adh)):
                (ea, a), (eb, b) = pc
                for m in measures:
                    head[(prof, comp, adh, m)] = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, PARTNERS)
                    if comp == BIO_VS_2016:
                        head_check[(prof, comp, adh, m)] = analysis.paired(check, check.cell(prof, ea, a, pool), check.cell(prof, eb, b, pool), m, PARTNERS)
    for label, s, e in [("2016 ideal", ideal(pool, "2016", "realistic"), "2016"), ("2026 biomedical", "ideal_2026_biomedical_realistic", "2026")]:
        for m in measures:
            head[(prof, ADHERENCE, label, m)] = analysis.paired(run, run.cell(prof, e, s, pool), run.cell(prof, e, s.replace("_realistic", "_perfect"), pool), m, PARTNERS)

def comparison_figure(fig_no, comp, new_label, new_c, old_label, old_c, title):
    # One panel per measure, one row per scenario. Each dot is the new strategy's value divided by the old one's,
    # in the same parameter draw (median and 90% interval of the paired ratios); filled dots perfect adherence,
    # hollow realistic. The shaded half says which strategy is lower. Every panel has the same scale. A scenario
    # whose acts do not pass an infection on has no ratio for it, and its rows say so.
    scen = [(prof, pool) for prof, pool in SCENARIOS if pair_cells(comp, prof, pool, "perfect")]
    ratio = lambda prof, adh, m: head.get((prof, comp, adh, m))
    ends = [r[q] for prof, _ in scen for adh in ("perfect", "realistic") for m, _ in FIG_METRICS if (r := ratio(prof, adh, m))
            for q in ("ratio_p05", "ratio_p95")]
    lo, hi = min(min(ends), 0.25) / 1.15, max(max(ends), 4.0) * 1.15     # always show some of both sides
    fig, axes = plt.subplots(1, len(FIG_METRICS), figsize=(21, 1.9 + 0.66 * len(scen)), sharey=True)
    for ax, (m, name) in zip(axes, FIG_METRICS):
        items = [(PROFILE_SHORT[prof], [(Interval(*(ratio(prof, adh, m)[q] for q in ("ratio_p05", "ratio_median", "ratio_p95"))), INK, adh == "realistic")
                                        for adh in ("realistic", "perfect") if ratio(prof, adh, m)])   # perfect drawn above realistic
                 for prof, _ in scen]
        ci_rows(ax, items, ref=1.0)
        plots.ratio_axis(ax, lo, hi, len(items), new_c, f"{new_label}\nlower", old_c, f"{old_label}\nlower")
        absent = [i for i, (_, ser) in enumerate(items) if not ser]
        if absent:
            ax.text(1.0, len(items) - 1 - np.mean(absent), "not passed on by\nanal or oral sex\n(in the model)", ha="center", va="center",
                    fontsize=8.5, color=plots.INK_2, linespacing=1.4, bbox=dict(facecolor=SURFACE, edgecolor="none", alpha=0.75, pad=3))
        ax.set_title(name, fontsize=10.5, loc="left")
    dot_legend([("perfect adherence", INK, False), ("realistic adherence", INK, True)],
               fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.01))
    fig.suptitle(f"Figure {fig_no}. {title}: {PARTNERS} new partners a year, paired ratio (median and 90% interval)",
                 x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.06, 1, 1), w_pad=1.2)
    plt.show()

comparison_figure("2.1", BIO_VS_2016, "biomedical", BIO_C, "2016 ideal", IDEAL_C,
                  "How many times higher or lower 2026 biomedical is than each pool's 2016 ideal, each in its own decade")
''')

md(r'''
**With realistic adherence, biomedical does less harm for everyone.** People who mean to use condoms leave many acts unprotected, so dropping condoms costs little, while doxyPEP adds something new. Chlamydia, gonorrhea and syphilis together fall by about a third for women with male partners and by about half or more for everyone else. In exchange, trichomoniasis and HPV rise a little.

**With perfect adherence, dropping condoms has a price**, and the answer depends on what they were preventing.

- *Insertive MSM and sex between women: biomedical is ahead.* DoxyPEP prevents syphilis, which is most of the harm for insertive MSM, and chlamydia, which is most of it between women.
- *Versatile MSM: biomedical is probably ahead. Receptive MSM: level.* The 2016 ideal already had PrEP, so without condoms HIV and HPV rise several-fold. That offsets the gain on syphilis.
- *Women with male partners: close to level.* The 2016 ideal is ahead in 61% of draws, and the interval runs from about a third less harm under biomedical to two thirds more. Most of their harm is chlamydia, and there doxyPEP does about as well as a condom every time, or a little better. Against that, trichomoniasis, herpes and HPV all rise without condoms. The simple calculation, the check in §7, leans further towards the 2016 ideal, which is ahead in 75% of its draws (Table 7.1). "Close to level" also depends on an assumed value, how easily chlamydia passes in oral sex (§7).
- *Men with female partners: the 2016 ideal is probably ahead*, in 89% of draws. Biomedical leaves them much less chlamydia, but chlamydia does men little harm, so herpes and HPV weigh more.

PrEP also cuts HIV and hepatitis B for heterosexual people. Both are so rare for them that it hardly changes the total.

**Counting infections can give a different answer from counting harm.** At perfect adherence men with female partners have a much lower chance of catching something under biomedical, leaving out HPV and trichomoniasis, because doxyPEP prevents most of their chlamydia. The harm still points the other way, because herpes and HPV cost them more health than chlamydia does.

**For heterosexual people, trichomoniasis is what dropping condoms raises most.** With condoms used every time, about 6% of heterosexual people with five new partners catch it in a year; under biomedical about a quarter do (Table 3.1). The main count of infections leaves it out, and that favours biomedical: counting it would turn men's lower chance at perfect adherence into a higher one, and women's roughly level one into a clearly higher one (appendix Table A3.1). The QALYs do count it, and there it is less than a tenth of the harm (Table 4.1).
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
    f"Table 2.1. 2026 biomedical ÷ the 2016 ideal, each in its own decade, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which biomedical is lower. Both strategies at the same adherence level. Appendix Table A3.1 has more comparisons and untreated days."))
''')

md(r'''
**With more or fewer partners** the comparison comes out much the same (Table 2.2). The one that moves is women with male partners at perfect adherence: with two new partners a year the strategies are level, and with fifteen the 2016 ideal is more likely ahead, in 76% of draws. How risk itself rises with partners is the network notebook's subject (its §1 and §4).
''')

code(r'''
# Table 2.2: the headline at the grid's other partner counts
by_count = {}
for prof, pool in SCENARIOS:
    for adh in ("perfect", "realistic"):
        (ea, a), (eb, b) = pair_cells(BIO_VS_2016, prof, pool, adh)
        for m in ("qaly", "p_any_ex_hpv_trich"):
            for n in (2, 5, 15):
                r = analysis.paired(run, run.cell(prof, ea, a, pool), run.cell(prof, eb, b, pool), m, n)
                by_count.setdefault((PROFILE_SHORT[prof], adh), {})[(dict(TABLE_METRICS)[m], n)] = (
                    f"{r['ratio_median']:.2f} ({r['ratio_p05']:.2f}–{r['ratio_p95']:.2f}), {r['p_a_better']:.0%}")
t = pd.DataFrame(by_count).T
t.index.names, t.columns.names = ["scenario", "adherence"], ["measure", "new partners a year"]
display(t[["QALYs lost", "any except HPV and trichomoniasis"]].style.set_caption(
    "Table 2.2. 2026 biomedical ÷ the 2016 ideal, each in its own decade, at 2, 5 and 15 new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which biomedical is lower. Both strategies at the same adherence level."))
''')

md(r'''
## 3. Which infections go up and which go down

Figure 3.1 gives the chance of catching each infection in a year. The colour scale is logarithmic, because the risks run from below one in a million to tens of percent. Blank cells are infections the scenario's acts cannot pass on in the model.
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
fig.suptitle(f"Figure 3.1. Median chance of acquiring each infection in a year, {PARTNERS} new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
Moving from the 2016 ideal to biomedical, both used perfectly (Table 3.1):

- **Down:** syphilis for MSM; chlamydia for everyone, least surely for women with male partners (in 72% of draws); HIV and hepatitis B for heterosexual people and WSW.
- **Up:** trichomoniasis for heterosexual people, about fourfold, the largest rise they have. Herpes and HPV rise wherever the 2016 ideal had condoms. HIV and hepatitis B rise for MSM, from a very low level. Syphilis rises for women, also from a very low level, mainly because it has become commoner among their partners.
- **Mixed:** gonorrhea, against which doxyPEP works least well. It falls for insertive MSM and, a little, between women, and probably for men with female partners. It probably rises for receptive MSM and for women with male partners.

**The commonest infections left under biomedical** are the HPV types no vaccine covers, trichomoniasis for heterosexual people, and gonorrhea for MSM.

**Role matters as much as strategy.** Under each of these strategies receptive MSM have at least four times the HIV risk of insertive MSM.

**Testing for trichomoniasis has to be asked for.** Most routine tests leave it out: in the US about a third of women who test, and a fifth of men, are tested for it. The 2026 strategies ask for it every time. That is mainly why heterosexual people spend about 40% fewer days with an untreated infection under biomedical than under the 2016 ideal, despite catching more (appendix Table A3.1). A woman on the same schedule who didn't ask would carry untreated trichomoniasis for about four times as long (appendix Table A6.3b).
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
        .set_caption(f"Table 3.1. Chance of acquiring each infection in a year at perfect adherence, {PARTNERS} new partners a year: median (90% interval). "
                     "The 2016 ideal runs in the 2016 partner pool and the 2026 strategies in the 2026 pool. P(bio < 2016 ideal): share of paired draws "
                     "in which 2026 biomedical gives the lower risk. Last column: median paired reduction from adding condoms to 2026 biomedical."))
''')

md(r'''
## 4. Where the harm comes from

An infection adds to the harm by being common, by being serious, or both. Figures 4.1–4.6 split each strategy's harm (left) and infections (right) by infection. The bars are shares of the average, and the number at the end of each is the median total.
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
    fig.suptitle(f"Figure 4.{i}. {PROFILE_LABELS[prof]}: where the burden comes from, {PARTNERS} new partners a year", x=0.01, ha="left", fontsize=12, fontweight="bold")
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    plt.show()
''')

md(r'''
- **Receptive and versatile MSM: HIV or syphilis.** HIV is most of the harm with no prevention, and whenever condoms and PrEP are used only as often as people really use them. With the 2016 ideal used perfectly, most of it is syphilis. With biomedical used perfectly, the two share it.
- **Insertive MSM: mostly syphilis**, until PrEP doses are skipped under biomedical, when HIV overtakes it.
- **Women with male partners: chlamydia**, which is over half the harm under both strategies and with no prevention, because it can cause pelvic inflammatory disease.
- **Men with female partners: no single infection.** Herpes and HPV together are from about two fifths to two thirds, and more under biomedical than under the 2016 ideal.
- **Sex between women: chlamydia, then herpes.**

The HPV types no vaccine covers are the commonest infection under biomedical for everyone but insertive MSM, and a small share of the harm for all of them. Table 4.1 has the shares.
''')

code(r'''
# Table 4.1: the left-hand panels of Figures 4.1-4.6 as numbers, for the strategies the text discusses
harm_rows = []
for prof, pool in SCENARIOS:
    d = ps[ps.profile == prof]
    for era, s in [("2026", "none"), ("2016", ideal(pool, "2016")), ("2016", ideal(pool, "2016", "realistic")),
                   ("2026", BIO), ("2026", "ideal_2026_biomedical_realistic")]:
        q = d[(d.era == era) & (d.strategy == s)].set_index("pathogen").qaly
        harm_rows.append({"scenario": PROFILE_SHORT[prof], "strategy": f"{era} · {strategy_label(s)}",
                          **{PATHOGEN_LABELS[k]: 100 * q[k] / q.sum() for k in run.pathogens}})
display(pd.DataFrame(harm_rows).set_index(["scenario", "strategy"]).style.format("{:.0f}").set_caption(
     f"Table 4.1. Share of mean QALYs lost per year by infection (%), {PARTNERS} new partners a year: no prevention, "
     "the 2016 ideal and 2026 biomedical at both adherence levels, each in its own decade. Rows may not add to exactly 100 because of rounding."))
''')

md(r'''
## 5. What condoms, adherence and oral sex change

**Condoms on top of biomedical.** Figure 5.1 has the same layout as Figure 2.1, and compares biomedical with condoms to biomedical without. The sex-between-women scenario has no condom strategy.
''')

code(r'''
comparison_figure("5.1", CONDOMS_VS_BIO, "with condoms", BIOC_C, "without", BIO_C,
                  "How many times higher or lower 2026 biomedical is with condoms than without")
''')

md(r'''
**Adding condoms lowers the harm for everyone who can use them.** Used every time, they take off a third to nearly two thirds; used as often as people really use them, about a tenth to a seventh. They do most against HIV, hepatitis B, trichomoniasis and, for MSM, HPV, and least against the infections oral sex passes on. That is why insertive MSM gain little against chlamydia, gonorrhea and syphilis (Table 5.1).
''')

code(r'''
display(ratio_table(CONDOMS_VS_BIO, ("perfect", "realistic"), "adherence", lower="+ condoms lower").style.set_caption(
    f"Table 5.1. 2026 biomedical with condoms ÷ without, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which the version with condoms is lower. Both at the same adherence level."))
''')

md(r'''
**Adherence** (Table 5.2). Going from perfect to realistic use multiplies the 2016 ideal's harm by about 1.7 to 1.8 for heterosexual people and insertive MSM, and by three and a half or more for versatile and receptive MSM. Biomedical's harm rises two- to threefold for MSM, all of it through PrEP, and hardly at all for heterosexual people, whose HIV risk is very small either way.

This flatters biomedical somewhat. DoxyPEP and testing are assumed to be used just as well at both levels, because nobody has measured how people really use them.
''')

code(r'''
display(ratio_table(ADHERENCE, ("2016 ideal", "2026 biomedical"), "strategy", metrics=[m for m in TABLE_METRICS if m[0] in ("p_any", "p_any_ex_hpv_trich", "qaly")],
                    lower="realistic lower").style.set_caption(
    f"Table 5.2. Realistic ÷ perfect adherence, each strategy in its own decade, at {PARTNERS} new partners a year: paired ratio, median (90% interval), "
    "and the share of draws in which realistic adherence is lower. The WSW 2016 ideal has nothing that depends on adherence, so its two levels tie (ties count as one half)."))
''')

md(r'''
**Oral sex.** No strategy uses barriers for oral sex, so the more the other routes are closed, the larger its share of what is left. Figure 5.2 gives the share of each risk that would disappear if the same person had no oral sex.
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
    ex = [k for k in pathogen_order if k not in COUNTED_APART]
    out["All except HPV and trichomoniasis"] = share(sum(a[f"infections_{k}"] for k in ex), sum(b[f"infections_{k}"] for k in ex))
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
fig.suptitle(f"Figure 5.2. Share of each risk that comes from oral sex, {PARTNERS} new partners a year", x=0.01, ha="left",
             fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
With condoms added to biomedical, most of the infections left come from oral sex for MSM and for men with female partners, and about half for women with male partners. That leaves out HPV and trichomoniasis; oral sex does not pass trichomoniasis on in the model.

These shares are rough. The chance of passing an infection on through oral sex comes from old studies or is assumed, and kissing and oral–anal sex are not in the model.
''')

md(r'''
## 6. How much has improved since 1996, and why

Three things have changed since 1996: the strategy, how common each infection is among partners, and how much harm an infection does (above all HIV, as treatment improved). Figure 6.1 separates them, for a person who moves from an earlier decade's ideal to biomedical in 2026. Below 1 is an improvement, and the three effects multiply to the total (numbers in Table 6.2).
''')

DECOMPOSE = r'''
# Three-factor decomposition of (ideal, era) -> (2026 biomedical, 2026): partner pool era, harm-row era, strategy
rows_ = []
for prof, pool in SCENARIOS:
    for start_era in ("1996", "2016"):
        for m in ("qaly", "p_any_ex_hpv_trich"):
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
for ax, (m, name) in zip(axes, [("qaly", "QALYs lost"), ("p_any_ex_hpv_trich", "Any infection except HPV and trichomoniasis")]):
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
fig.suptitle(f"Figure 6.1. From an earlier ideal in its own decade to 2026 biomedical: what each factor contributes, {PARTNERS} new partners a year",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout()
plt.show()
''')

md(r'''
- **Heterosexual people: mostly healthier partners.** Harm is down by more than half for men. For women it is down less, and the interval includes no change at all. Swapping condoms for biomedical changed little for either: the middle estimate is a small gain for men and a small loss for women, and both intervals include no change. Part of the reason partners are healthier is what everyone else did: condoms, vaccines and treatment.
- **MSM: several things helped.** Harm is down by about 70–80%. For receptive and versatile MSM healthier partners, better HIV treatment and the strategy did roughly equal parts. For insertive MSM the strategy did most and better treatment the rest; the change in partners made no clear difference. The curable infections went the other way, and became commoner.
- **Sex between women:** harm is down by about two thirds, through healthier partners and doxyPEP in about equal parts.
- **Since 2016** partners have changed little, so the comparison in §2 is mostly one of strategies.

The fall in harm per HIV infection is an assumption. The appendix (§A4) has every strategy with every decade's partners.
''')

code(r'''
cols = ["profile", "era", "strategy", "p_any_median", "p_any_ex_hpv_trich_median", "p_curable_median", "p_bacterial_median", "p_trich_median",
        "p_herpes_median", "p_hiv_median", "p_hbv_median",
        "p_hpv_median", "qaly_median", "qaly_p05", "qaly_p95", "untreated_days_median"]
# + 0.0: an infection the acts cannot pass on comes out as -0.0, which would print as "-0"
display(native[native.partners == PARTNERS][cols].set_index(["profile", "era", "strategy"]).style.format(lambda v: f"{v + 0.0:.4g}").set_caption(
    f"Table 6.1. Each decade's ideal in its own decade, {PARTNERS} new partners a year: medians, with the 90% interval for QALYs lost. "
    "Probabilities are per year; untreated days are expected days a year with an untreated curable infection."))
''')

code(r'''
display(decomp.pivot_table(index=["profile", "from", "metric"], columns="factor", values="effect", aggfunc="first", sort=False)
        [["partner pool era", "harm rows era", "strategy", "total"]]
        .style.set_caption("Table 6.2. Multiplicative effect of each factor (median and 90% interval of the paired ratio; <1 = lower risk). "
                           "The three factors multiply to the total. The chance of infection has no harm factor."))
''')

md(r'''
## 7. How far to trust this

**Trust the comparisons more than the percentages.** To check the headline, Figure 7.1 repeats it with a **simple calculation**. It uses the same inputs, but every partner is a random draw from a pool with survey prevalence, nobody is seen outside the count of new partners, and nothing is fitted. The one used everywhere else here is the **network calculation**.
''')

code(r'''
# Figure 7.1: the headline under both calculations
fig, axes = plt.subplots(1, 2, figsize=(14.5, 6.4), sharey=True)
for ax, (m, name) in zip(axes, [("qaly", "QALYs lost"), ("p_any_ex_hpv_trich", "Any infection except HPV and trichomoniasis")]):
    items = [(f"{PROFILE_SHORT[prof]}, {adh}", [(Interval(*(h[(prof, BIO_VS_2016, adh, m)][q] for q in ("ratio_p05", "ratio_median", "ratio_p95"))), color, False)
                                                for h, color in ((head_check, SLOTS[0]), (head, INK))])
             for prof, _ in SCENARIOS for adh in ("perfect", "realistic")]
    ci_rows(ax, items)
    ax.set_title(name, fontsize=10.5, loc="left"); ax.set_xlabel("2026 biomedical ÷ 2016 ideal (log scale; < 1: biomedical lower)")
dot_legend([("network calculation (used in this notebook)", INK, False), ("simple calculation (the check)", SLOTS[0], False)],
           fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.02))
fig.suptitle(f"Figure 7.1. The headline under two calculations, {PARTNERS} new partners a year: paired ratio, median and 90% interval",
             x=0.01, ha="left", fontsize=12, fontweight="bold")
fig.tight_layout(rect=(0, 0.04, 1, 1))
plt.show()
''')

md(r'''
**On harm, the two never point to opposite strategies**: for every kind of sex at both adherence levels they agree on which is ahead, or at least one of them finds the two close. They differ in how far, most of all for receptive and versatile MSM at realistic adherence, where the simple one has the strategies closer to level (Table 7.1). For women with male partners at perfect adherence the simple one leans further towards the 2016 ideal, which is ahead in 75% of its draws against the network one's 61%. On the chance of catching something they part in one place: for receptive and versatile MSM at perfect adherence the simple one puts biomedical clearly ahead, and the network one has it level or only probably ahead. They share their inputs, so agreement means the answer does not hang on how the model is built. It is not a second source of evidence.
''')

code(r'''
both = {}
for (prof, comp, adh, m), r in head_check.items():
    if m in ("qaly", "p_any_ex_hpv_trich"):
        for name, h in (("network", head), ("simple", head_check)):
            q = h[(prof, comp, adh, m)]
            both.setdefault((PROFILE_SHORT[prof], adh), {})[(dict(TABLE_METRICS)[m], name)] = (
                f"{q['ratio_median']:.2f} ({q['ratio_p05']:.2f}–{q['ratio_p95']:.2f}), {q['p_a_better']:.0%}")
t = pd.DataFrame(both).T
t.index.names, t.columns.names = ["scenario", "adherence"], ["measure", "calculation"]
display(t[["QALYs lost", "any except HPV and trichomoniasis"]].style.set_caption(
    f"Table 7.1. 2026 biomedical ÷ the 2016 ideal, each in its own decade, {PARTNERS} new partners a year, under the network calculation and the simple one: "
    "paired ratio, median (90% interval), and the share of draws in which biomedical is lower."))
''')

md(r'''
**The percentages are another matter** (Table 7.2). For heterosexual people the network calculation's chance of infection is several times the simple one's.

- *The network calculation* is fitted to how common infections are in surveys. Compared with cohorts and surveys it was not fitted to, it comes within a factor of two on 52 of 58 figures (network notebook Table 5.1), though its inputs were revised with some of those misses in view. No cohort checks the level for heterosexual people. Among MSM it gives too little HIV, and more would move the perfect-adherence comparisons towards the 2016 ideal.
- *The simple calculation* gives too few infections for people with many partners (appendix Figure A7.2).
''')

code(r'''
rows_ = []
for prof, pool in SCENARIOS:
    for e, s in [("2026", "none"), ("2016", ideal(pool, "2016")), ("2026", BIO)]:
        a, b = (r.metrics(r.cell(prof, e, s, pool), PARTNERS) for r in (run, check))
        rows_.append({"scenario": PROFILE_SHORT[prof], "strategy": f"{e} · {strategy_label(s, adherence=False)}",
                      **{f"{name}: {calc}": plots.mi(m[key], pct=True, digits=0) if key != "p_trich" or passes_trich(prof, pool) else "–" for key, name in (("p_any_ex_hpv_trich", "any except HPV and trichomoniasis"), ("p_trich", "trichomoniasis"))
                         for calc, m in (("network", a), ("simple", b))},
                      "QALYs lost, network ÷ simple": plots.mi(a["qaly"] / b["qaly"], digits=1)})
display(pd.DataFrame(rows_).set_index(["scenario", "strategy"]).style.set_caption(
    f"Table 7.2. Levels under the two calculations, {PARTNERS} new partners a year, perfect adherence: chance in a year, median (90% interval), "
    "and the paired ratio of QALYs lost."))
''')

md(r'''
**What could change the answers**

- **Women with male partners at perfect adherence.** The strategies are close enough that a few inputs decide which is ahead. Two matter most, and neither is well known: how well doxyPEP prevents chlamydia in the cervix and vagina, and how easily chlamydia passes in oral sex (appendix Figure A5.1). The second is an assumption. If chlamydia passes 2.2 times less easily that way, the 2016 ideal is ahead in 88% of draws, with biomedical doing 1.32 times the harm (appendix Table A6.4). Whether the lower value would be the better assumption is an open question. How often condoms fail matters too (same table): at the top of the measured range biomedical is more likely ahead (69% of draws), and at the bottom the 2016 ideal is (78%). With twice as much sex with each new partner the two are level, and with half as much the 2016 ideal is more likely ahead (71%). Giving testing credit for less harm, which this notebook does not do, would put biomedical clearly ahead.
- **Men with female partners at perfect adherence** (appendix Table A6.4). The 2016 ideal stays ahead under every change in that table. Its lead is smallest if condoms fail as often as the top of the range (ahead in 67% of draws).
- **MSM at perfect adherence** (appendix Table A6.4). The comparison turns on syphilis, where several inputs are partly assumed, and on which partners come along with the one-time ones. With no casual partners biomedical looks better, and with a main partner who also has others it looks worse. For receptive MSM, how often condoms fail matters about as much. Giving testing credit for less harm would put the 2016 ideal, which tests as often, ahead for receptive and versatile MSM.
- **Herpes and HPV are poorly measured.** The two measurements of how easily herpes passes differ thirty-fold, and how easily HPV passes rests on one study for vaginal sex, one for anal sex and an assumption for oral sex. They matter most for men with female partners.
- **DoxyPEP has not been shown to work in the cervix and vagina.** The model extrapolates from trials in men and transgender women (appendix Figure A5.1).
- **The harm measure leaves things out**: side effects, antibiotic resistance, cost, hassle, and any benefit of finding an infection sooner.
- **Everyone else stays the same.** People don't change how many partners they have when they change strategy, and one person's choices don't affect anyone else's risk.

The full list, with the open questions, is in [docs/strategy_model.md](docs/strategy_model.md).
''')


def main():
    nb.main(__doc__, timeout=1200)


if __name__ == "__main__":
    main()
