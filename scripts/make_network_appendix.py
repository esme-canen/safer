"""Generate network_appendix.ipynb, the analysis behind network.ipynb, from the cell sources below.

    .venv/bin/python scripts/make_network_appendix.py              # write network_appendix.ipynb without outputs
    .venv/bin/python scripts/make_network_appendix.py --execute    # ... and execute it in place (~5 min, most of it the agent-based check)
    .venv/bin/python scripts/make_network_appendix.py --text-only  # markdown changes only: keep the outputs (seconds)
    .venv/bin/python scripts/make_network_appendix.py --quick      # check a change: network_appendix.quick.ipynb, 300 draws, 1/4-size simulations

It runs the same model on the same draws as the main notebook (the SETUP and VALIDATION cells are
imported from make_network_notebook.py), so a number here and the same number there are identical.
Sections, tables and figures are numbered A1, A2, …; the main notebook's are 1, 2, ….
"""

from __future__ import annotations

from make_network_notebook import SETUP, VALIDATION
from nbgen import Notebook

nb = Notebook("network_appendix.ipynb")
md, code = nb.md, nb.code


md(r'''
# The network model: appendix

*The analysis behind [network.ipynb](network.ipynb): what the model's population looks like, how its one fitted parameter was set, how it is calibrated, every validation target, what made the levels fit, which inputs drive the answers, and a check by simulation.*

This notebook runs the same model on the same parameter draws as the main notebook, so the numbers match. Its sections, tables and figures are numbered A1, A2, …; references without an A are to the main notebook. The model itself is described in [docs/network_model.md](docs/network_model.md), with the full limitations and the open questions.

| Section | What it establishes |
|---|---|
| A1 | The activity classes: who has how many partners, and what they do |
| A2 | The exposure elasticity γ: the fit, the data sets that were not fitted, and the alternative curve |
| A3 | Calibration: the multiplier κ, by infection and body site; the solved population |
| A4 | Validation: every published figure beside the model's |
| A5 | What made the levels fit, what still does not, and what was tried |
| A6 | Which inputs drive the answers |
| A7 | The agent-based check |
''')

code(SETUP)

code(r'''
from safer.abm import simulate, refit, run_parallel, AbmOptions

ABM_SCALE = 0.25 if QUICK else 1.0                         # people simulated, as a share of the committed run's
# The same model with one multiplier per infection and system instead of one per surveyed site and sex (§A3, §A5, §A7)
nw_one = Network(ds, NetOptions(n_draws=N_DRAWS, calibrate="total"))
eqs_one = {(system, ERA): nw_one.solve(system, ERA) for system in net["systems"]}
''')

md(r'''
## A1. The activity classes

Figure 4.1 of the main notebook draws these shares; Table A1.1 has the numbers and each class's behaviour.

Each system is split into activity classes. For MSM the classes are new partners per year, from the ARTnet study (one-time partners: a quarter of men have none, half have two or fewer, a quarter have eight or more, and the mean is 8.5). For heterosexual men and women they are the survey categories of the National Survey of Family Growth, partners in the last 12 months, with an assumed number of *new* partners for each. Men report more partners than women, so both are scaled to meet in the middle. For WSW the classes count female partners in the last 12 months; their shares are assumed (a UK survey of lesbian and bisexual women found a median of one female partner a year), and the new-partner rates are the heterosexual ones.

**Exposure** is the column to watch. It is the class's partner count raised to the power γ (§A2), in units of one standard partnership (the strategy model's partnership: a median of three encounters). It is what drives both how fast a class acquires infections and how much of everyone's partner pool that class makes up.

Screening rises with activity (Natsal-3: the odds of a chlamydia test in the past year roughly double from one partner to two, and rise again for three or more). Most behaviour shares are assumptions (grade X); §A6 shows which ones matter.
''')

code(r'''
rows = []
for system in net["systems"]:
    st = eqs[(system, ERA)].st
    for s in st.sides:
        offered = st.share[s] * st.rate[s] / (st.share[s] * st.rate[s]).sum(0)
        for i, c in enumerate(st.classes):
            row = {"who": SIDE[(system, s)], "partners (class)": CLASS[system][c], "share of people": f"{np.median(st.share[s][i]):.1%}",
                   "new partners / yr": f"{np.median(st.partners[s][i]):.2g}", "exposure / yr": f"{np.median(st.rate[s][i]):.2f}",
                   "share of exposure offered": f"{np.median(offered[i]):.0%}"}
            for j, b in enumerate(st.behaviours[s]):
                row[BEH[b]] = f"{np.median(st.beh[s][i, j]):.0%}"
            rows.append(row)
display(pd.DataFrame(rows).fillna("–").set_index(["who", "partners (class)"]).style.set_caption(
    f"Table A1.1. Activity classes in {ERA} (medians over draws). MSM classes are new partners a year; heterosexual classes are partners in the "
    "last 12 months. Exposure = (new partners)^γ, balanced between men and women. The last columns are the share of each class in each behaviour."))
''')

md(r'''
## A2. The exposure elasticity γ

Figure 4.2 of the main notebook shows the PrEPX hazard ratios against the model. This section has the scan behind it (Table A2.1), the value each data set prefers (Table A2.2, Figure A2.1) and the alternative curve (Table A2.3).

The first version of this model had every partner add the same exposure. It failed against cohort data, badly, and in a consistent direction.

In **PrEPX** (2,981 MSM on PrEP in Melbourne, tested about quarterly), men who reported more than 50 casual anal partners in six months had 2.5 times the STI rate of men who reported 1–5. Proportional exposure predicts about 37 times. The **Health in Men** cohort (Sydney) shows the same flat gradient, and so does chlamydia prevalence by number of partners in **NHANES** (US) and **Natsal-3** (Britain).

So the model has an **exposure elasticity γ**: someone with *N* new partners a year has the exposure of *N*^γ standard partnerships. γ = 1 is proportional. The cell below fits γ to the four PrEPX hazard ratios and then asks the other data sets, which were not used in the fit, what γ they prefer. For the surveys the comparison is the *ratio* of prevalence between partner bands (each band against the lowest), because the surveys' overall level belongs to their own country and years (§A4). The last of them is high-risk HPV among women in Natsal-3: the only check on whether a γ fitted to curable infections also suits one that lasts. (Natsal-3's HPV figures for men are left out of this check: they come from urine, which finds little of men's HPV. They are in §A4.)

**Is a power of the partner count the right curve?** The obvious alternative is one that is proportional for the first few partners and then levels off: exposure = *N* / (*N* + *h*), where *h* is the partner count at which exposure reaches half its ceiling. Table A2.3 scans it the same way. It matches the PrEPX hazard ratios about as well as the power curve, because those flatten at the top. It fails the surveys: among people with one to five partners a year it is nearly proportional, and prevalence there rises much more slowly than that. The power curve is kept.

Why would exposure rise so slowly? The data cannot say. Likely reasons: people with many partners have fewer encounters with each, and less of the riskiest sex with each; people with few *new* partners still have ongoing partners; and partner counts are reported with error. All of these are differences *between people*. If you add partners without changing what you do with each one, your own risk may rise faster than this.
''')

code(r'''
def loglik(table, measure, pathogen=None, sex=None):
    """log of the draw-averaged likelihood of a cohort's targets: each observed value is taken as
    log-normal around the model's, with the standard error implied by its 95% interval"""
    rows_ = table[(table.measure == measure) & table.obs_low.notna() & table.draws.notna()]
    if pathogen is not None:
        rows_ = rows_[rows_.pathogen == pathogen]
    if sex is not None:
        rows_ = rows_[rows_.sex == sex]
    ll = sum(-0.5 * ((np.log(r.observed) - np.log(r.draws)) / ((np.log(r.obs_high) - np.log(r.obs_low)) / 3.92)) ** 2 for r in rows_.itertuples())
    return float(np.log(np.mean(np.exp(ll))))

def him_slope(table, col):
    """mean slope of log incidence on log partners across the Health in Men bands (2-5 and up)"""
    b = table[(table.measure == "incidence_per_100py") & (table.band != "all") & (table.band != "1–1")]
    return float(np.mean([np.polyfit(np.log(g.partners_per_year.values), np.log(g[col].values), 1)[0] for _, g in b.groupby(["pathogen", "site"])]))

def scan_curve(**curve):
    """One exposure curve against every gradient data set: (the PrEPX hazard-ratio rows, a row of Table A2.1 or A2.3)"""
    n2 = Network(ds, NetOptions(n_draws=min(N_DRAWS, 300), **curve))
    prepx = n2.solve("msm", "2016").validate("prepx")
    het = n2.solve("het", "2016")
    natsal = het.validate("natsal3")
    him = n2.solve("msm", "2006").validate("him")
    hr = prepx[prepx.measure == "hazard_ratio"]
    return hr, him, {"PrEPX: model hazard ratio, >50 vs 1–5 partners": hr.model.iloc[-1],
                     "PrEPX hazard ratios (fitted)": loglik(prepx, "hazard_ratio"),
                     "NHANES prevalence ratio, 2+ partners vs 1": loglik(het.validate("nhanes_2007_2012"), "prevalence_ratio"),
                     "Natsal-3 chlamydia prevalence ratios": loglik(natsal, "prevalence_ratio", "chlamydia"),
                     "Natsal-3 HPV prevalence ratios, women": loglik(natsal, "prevalence_ratio", "hpv9v+hpv_other", "f"),
                     "Health in Men: model slope": him_slope(him, "model")}

GRID = np.round(np.arange(0.10, 0.5001, 0.025), 3)
scan, hr_at = [], {}
for gam in list(GRID) + [0.7, 1.0]:
    hr_at[gam], him, row = scan_curve(elasticity=float(gam))
    scan.append({"γ": gam, **row})
scan = pd.DataFrame(scan).set_index("γ")
obs_slope = him_slope(him, "observed")
display(scan.loc[[0.1, 0.2, 0.25, 0.275, 0.3, 0.35, 0.4, 0.5, 0.7, 1.0]].style.format("{:.3g}").format_index("{:.3g}").set_caption(
    "Table A2.1. Scanning the exposure elasticity γ. Column 1: the model's hazard ratio for the top PrEPX band (observed: 2.47). "
    "Columns 2–5: log-likelihood of each data set (higher is better; only column 2 is used to set γ). The survey columns compare "
    "the ratio of prevalence in each partner band to the lowest band. "
    f"Column 6: the model's slope of log incidence on log partners in Health in Men (observed: {obs_slope:.2f})."))

fit = []
for col in ["PrEPX hazard ratios (fitted)", "NHANES prevalence ratio, 2+ partners vs 1", "Natsal-3 chlamydia prevalence ratios",
            "Natsal-3 HPV prevalence ratios, women"]:
    w = np.exp(scan.loc[GRID, col] - scan.loc[GRID, col].max()); w = w / w.sum(); cdf = np.cumsum(w.values)
    fit.append({"data set": col, "γ (posterior mean)": float((w * GRID).sum()),
                "95% range": f"{GRID[np.searchsorted(cdf, 0.025)]:.3g}–{GRID[min(len(GRID) - 1, np.searchsorted(cdf, 0.975))]:.3g}"})
fit.append({"data set": "Health in Men incidence gradient", "γ (posterior mean)": float(np.interp(obs_slope, scan.loc[GRID, "Health in Men: model slope"], GRID)),
            "95% range": "slope match; no interval"})
g_row = ds.rows[ds.match("partner_exposure_elasticity")]
fit.append({"data set": "dataset row used in every other section", "γ (posterior mean)": float(g_row["mode"]), "95% range": f"{g_row['low']}–{g_row['high']} (PERT)"})
display(pd.DataFrame(fit).set_index("data set").style.format({"γ (posterior mean)": "{:.2f}"}).set_caption(
    "Table A2.2. The exposure elasticity each data set prefers (uniform prior on 0.10–0.50). Only the first row was used to set the dataset value."))

# The alternative curve: proportional at first, then levelling off
best = float(scan.loc[GRID, "PrEPX hazard ratios (fitted)"].idxmax())
sat = [{"curve": f"power, γ = {best:g} (best fit to PrEPX)", **scan.loc[best].to_dict()}]
for h in [2, 4, 6, 8, 12, 20]:
    sat.append({"curve": f"levelling off, half of the ceiling at {h} partners a year", **scan_curve(saturation=float(h))[2]})
sat = pd.DataFrame(sat).set_index("curve")
display(sat.style.format("{:.3g}").set_caption(
    "Table A2.3. The same comparison for a curve that levels off: exposure = N / (N + h). Columns as in Table A2.1 "
    f"(log-likelihoods: higher is better; observed top-band hazard ratio 2.47 and Health in Men slope {obs_slope:.2f})."))
''')

code(r'''
# Figure A2.1: the γ each data set prefers (Table A2.2)
fig, ax = plt.subplots(figsize=(8.6, 3.2))
shown = [r for r in fit if "dataset row" not in r["data set"]]
for y, r in zip(range(len(shown))[::-1], shown):
    fitted = "fitted" in r["data set"]
    color = SLOTS[0] if fitted else SLOTS[1]
    if "–" in r["95% range"] and "no interval" not in r["95% range"]:
        lo, hi = (float(v) for v in r["95% range"].split("–"))
        ax.plot([lo, hi], [y, y], color=color, lw=2, alpha=0.55, solid_capstyle="butt")
    ax.plot(r["γ (posterior mean)"], y, "o", ms=8, color=color, mec=SURFACE, zorder=3)
ax.axvspan(float(g_row["low"]), float(g_row["high"]), color=MUTED, alpha=0.12, lw=0)
ax.axvline(float(g_row["mode"]), color=MUTED, lw=1)
ax.set_yticks(range(len(shown))[::-1], [r["data set"].replace(" (fitted)", "") for r in shown], fontsize=8.5)
ax.set_ylim(-0.6, len(shown) - 0.4); ax.grid(axis="y", visible=False); ax.tick_params(axis="y", length=0)
ax.set_xlim(0.08, 0.52); ax.set_xlabel("exposure elasticity γ (dot: posterior mean; line: 95% range; grey: the range used in the model)")
dot_legend([("used to set γ", SLOTS[0], False), ("not used in the fit", SLOTS[1], False)], ax=ax, loc="lower right", fontsize=8.5)
ax.set_title("Figure A2.1. The exposure elasticity each data set prefers", loc="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A3. Calibration: what the population looks like once the model is solved

**The multiplier κ** (Table A3.1, and by site in Figure A3.2; where an infection has several, Table A3.1 gives their geometric mean) is whatever it takes to reproduce survey prevalence. For the curable infections it is between about 4 and 17 (heterosexual system 5.7–13; MSM about 15–17 for chlamydia and gonorrhea and 3.9 for syphilis): with γ well below 1, the inputs alone produce too little transmission to sustain the prevalence the surveys find. Do not read its size as a measurement. A man with 80 partners a year counts as fewer than four standard partnerships, so κ has to scale that back up; it also stands in for everything the model leaves out (ongoing partners, partnerships that take time). And §A7 shows that near these prevalence levels a 1% change in transmission moves prevalence by more than 10%, so κ is pinned down tightly by the surveys while saying little about any one input. For HIV and HSV-2 among MSM and for HPV, κ is between about 0.7 and 2: those inputs come near to reproducing prevalence unaided. HSV-2 among heterosexual people needs about 7. The rows for HIV among heterosexual people and for hepatitis B are not fitted: those infections are imported (see docs/network_model.md), and the row shows the average of the system's other multipliers, which is what a person's risk calculation uses.

**One κ per site and sex** (Table A3.2, Figure A3.3). With a single κ per infection, only the total was fitted, and how it divided between sites and sexes was a check. That check failed in one consistent direction among MSM: too little rectal infection and too much urethral, for chlamydia, gonorrhea and both HPV groups, and far too much oral HPV. The last two columns of Table A3.2 keep that comparison. The model now gives each surveyed site its own κ, so it reproduces every survey value. The price is that the κ values differ widely between sites (MSM chlamydia: about 4 at the urethra, 46 at the rectum, 25 at the throat), which says the inputs for acquiring infection at each site (per-act transmission by act and role) are off by different amounts. The rectal and pharyngeal values are the largest partly because those infections are short: a shorter infection needs more acquisition to hold the same prevalence. Urethral prevalence among MSM was not in the survey: those rows are measurements from a Sydney cohort and San Francisco clinics.

**Lasting infections** (Table A3.4) lists the three additions for HPV, HSV-2, HIV and hepatitis B: the share protected by vaccination, the share of carriers who do not know, and the years an infection stays in prevalence.

**Average person against average partner** (Table A3.3, Figure A3.4) is the point the strategy model missed. With γ near 0.28 the gap is modest: the strategy model's too-low risks for people with many partners were not mainly a partner-prevalence problem.
''')

code(r'''
rows = []
for (system, era), eq in eqs.items():
    for k in eq.pathogens:
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k], "era": era, "κ": mi(eq.kappa[k])})
display(pd.DataFrame(rows).pivot(index=["system", "infection"], columns="era", values="κ").style.set_caption(
    "Table A3.1. Calibration multiplier κ on the acquisition rate, median (90% interval). 1 = the inputs reproduce survey prevalence unaided."))

rows = []
for system in net["systems"]:
    eq, one = eqs[(system, ERA)], eqs_one[(system, ERA)]
    for k in eq.pathogens:
        survey = nw.survey_prevalence(k, system, ERA)
        for s in eq.st.sides:
            for xi, x in enumerate(eq.comps[k][s]):
                has = x in survey[s]
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": x,
                             "survey": mi(survey[s][x], pct=True) if has else "no survey value",
                             "model": mi(eq.population_prevalence(k, s, x), pct=True),
                             "multiplier κ for this site": "survey value used as is" if nw.imported(k, system) else mi(eq.kap[k][s][xi]) if has else "mean of the others",
                             "model with a single κ": "–" if nw.imported(k, system) else mi(one.population_prevalence(k, s, x), pct=True),
                             "single κ: model ÷ survey": mi(one.population_prevalence(k, s, x) / survey[s][x]) if has and not nw.imported(k, system) else "–"})
            inc = nw.survey_incidence(k, system, ERA)
            if inc is not None:                     # calibrated to new infections a year; the prevalence row above is then an output
                rows[-1]["survey"] = mi(survey[s]["any"], pct=True) + " (derived, not fitted)"
                rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "site": "new infections per 100 people a year",
                             "survey": mi(100 * inc[s]["any"]), "model": mi(100 * eq.population_incidence(k, s)),
                             "multiplier κ for this site": mi(eq.kap[k][s][0]), "model with a single κ": mi(100 * one.population_incidence(k, s)),
                             "single κ: model ÷ survey": mi(one.population_incidence(k, s) / inc[s]["any"])})
display(pd.DataFrame(rows).set_index(["who", "infection", "site"]).style.set_caption(
    f"Table A3.2. Population prevalence by site, {ERA}, median (90% interval). The model reproduces every survey value, with one multiplier per "
    "surveyed site and sex. Syphilis has no prevalence survey: it is calibrated to new infections a year (its second row), and its prevalence "
    "is then an output, lower than the strategy notebook's figure (new infections × time untreated without testing) because people who test are treated sooner. "
    "Last two columns: what the model gives when a single multiplier per infection is fitted to the total "
    "(MSM: the sum over sites; heterosexual: the sum over women and men), which makes the split an unfitted check. "
    "For lasting infections prevalence counts everyone carrying the infection, aware of it or not."))

rows = []
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    for k in eq.pathogens:
        for s in eq.st.sides:
            s2 = eq.st.partner[s]
            person = eq.population_prevalence(k, s2)
            partner = eq.partner_prevalence(k, s)
            rows.append({"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k], "an average potential partner": mi(person, pct=True),
                         f"a partner of someone in the lowest class": mi(partner[0] / person), "a partner of someone in the highest class": mi(partner[-1] / person)})
display(pd.DataFrame(rows).set_index(["who", "infection"]).style.set_caption(
    f"Table A3.3. Any-site prevalence in {ERA}: an average person on the partner side, and how many times higher prevalence is among the "
    "actual partners of people in the lowest and highest activity class (paired ratio, median and 90% interval)."))

rows = []
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    for s in eq.st.sides:
        pop = nw.side_cfg(system, s)["population"]
        for k in eq.pathogens:
            if k in CURABLE:
                continue
            unaware, aware = eq.w[k][s]
            by_beh = eq.undiagnosed_fraction(k, s)
            row = {"who": SIDE[(system, s)], "infection": PATHOGEN_LABELS[k],
                   "protected by vaccination": mi(eq.immune[k][s], pct=True, digits=0) if np.any(eq.immune[k][s]) else "–",
                   "unaware of it (all carriers)": mi((eq.st.weight(s) * eq.prev[k][s][:, :, 0] * by_beh[None]).sum((0, 1)) / (eq.st.weight(s) * eq.prev[k][s][:, :, 0]).sum((0, 1)), pct=True, digits=0)}
            if k == "hiv":
                for j, b in enumerate(eq.st.behaviours[s]):
                    row[f"unaware: {low1(BEH[b])}"] = mi(by_beh[j], pct=True, digits=0)
            row["years counted in prevalence"] = "survey prevalence used as is" if nw.imported(k, system) else mi(nw.g("prevalent_years_per_infection", k, ERA))
            rows.append(row)
display(pd.DataFrame(rows).fillna("–").set_index(["who", "infection"]).style.set_caption(
    f"Table A3.4. Lasting infections, {ERA}: share of each side protected by vaccination, share of carriers who do not know (HIV: by testing "
    "behaviour, spread in proportion to time from infection to diagnosis), and the years an infection stays counted in prevalence. Median (90% interval)."))
''')

code(r'''
# Any-site prevalence by activity class
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 4.2))
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    xs = np.arange(len(eq.st.classes))
    for k in eq.pathogens:
        p = 100 * eq.class_prevalence(k, s)
        ax.fill_between(xs, np.quantile(p, 0.05, axis=1), np.quantile(p, 0.95, axis=1), color=PATHOGEN_COLORS[k], alpha=0.13, lw=0)
        ax.plot(xs, np.median(p, axis=1), color=PATHOGEN_COLORS[k], marker="o", ms=4, lw=1.8, label=PATHOGEN_LABELS[k])
    ax.set_yscale("log"); ax.set_xticks(xs, [CLASS[system][c] for c in eq.st.classes])
    ax.set_xlabel(CLASS_UNIT[system])
    ax.set_title(SIDE[(system, s)], loc="left")
axes[0].set_ylabel("prevalence at any site, % (log scale)")
axes[1].legend(frameon=False, fontsize=7, loc="lower right", ncol=2)      # the heterosexual panels have every infection
fig.suptitle(f"Figure A3.1. Prevalence by activity class, {ERA}: median and 90% interval", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

code(r'''
# Figures A3.2 and A3.3: the multiplier for every surveyed site and sex, and what a single multiplier per infection got wrong
surveyed = {}
for system in net["systems"]:
    eq = eqs[(system, ERA)]
    surveyed[system] = []
    for k in eq.pathogens:
        if nw.imported(k, system):
            continue
        survey = nw.survey_prevalence(k, system, ERA)
        for s in eq.st.sides:
            for xi, x in enumerate(eq.comps[k][s]):
                if x in survey[s]:
                    where = x if system == "msm" else s if len(survey[s]) == 1 else f"{s}, {x}"
                    surveyed[system].append((k, s, xi, x, f"{PATHOGEN_LABELS[k]}: {where}", survey[s][x]))
for fig_no, title, xlabel, value, band in [
        ("A3.2", "the multiplier κ for each surveyed site and sex", "κ (log scale; 1 = the inputs reproduce the survey unaided)",
         lambda system, k, s, xi, x, sv: eqs[(system, ERA)].kap[k][s][xi], None),
        ("A3.3", "with a single multiplier per infection, how far the split between sites and sexes misses the survey",
         "model ÷ survey (log scale; grey band: within 2×)",
         lambda system, k, s, xi, x, sv: eqs_one[(system, ERA)].population_prevalence(k, s, x) / sv, (0.5, 2))]:
    # Figure A3.3 leaves out a system with one survey value per infection (WSW), where a single multiplier fits it exactly
    systems = [sy for sy in net["systems"] if fig_no == "A3.2" or len(surveyed[sy]) > len({k for k, *_ in surveyed[sy]})]
    fig, axes = plt.subplots(1, len(systems), figsize=(6.8 * len(systems), 6.2))
    for ax, system in zip(axes, systems):
        items = [(label, value(system, k, s, xi, x, sv), PATHOGEN_COLORS[k], False) for k, s, xi, x, label, sv in surveyed[system]]
        ci_rows(ax, items, band=band)
        ax.set_title(net["systems"][system]["label"]); ax.set_xlabel(xlabel)
    fig.suptitle(f"Figure {fig_no}. {title[0].upper() + title[1:]}, {ERA}: median and 90% interval", x=0.01, ha="left")
    plt.tight_layout(); plt.show()
''')

code(r'''
# Figure A3.4: prevalence among the actual partners of the least and most active, relative to an average person
fig, axes = plt.subplots(1, NP, figsize=(4.5 * NP, 4.8), sharex=True)
for ax, (system, s) in zip(axes, panels):
    eq = eqs[(system, ERA)]
    person = lambda k: eq.population_prevalence(k, eq.st.partner[s])
    items = [(PATHOGEN_LABELS[k], [(eq.partner_prevalence(k, s)[0] / person(k), PATHOGEN_COLORS[k], True),
                                   (eq.partner_prevalence(k, s)[-1] / person(k), PATHOGEN_COLORS[k], False)])
             for k in eq.pathogens if not nw.imported(k, system)]
    ci_rows(ax, items)
    ax.set_title(SIDE[(system, s)]); ax.set_xlabel("partners' prevalence ÷ an average person's (log scale)")
dot_legend([("partners of people in the lowest activity class", INK_2, True), ("partners of people in the highest class", INK_2, False)],
    fig=fig, ncol=2, loc="lower center", bbox_to_anchor=(0.5, -0.06))
fig.suptitle(f"Figure A3.4. How much riskier partners are than average people, {ERA}: median and 90% interval (Table A3.3)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A4. Validation against cohorts and surveys

Figure 5.1 and Table 5.1 of the main notebook summarise this section; Table A4.1 has every row.

Each row below is a published number set beside the model's. Five kinds of row are **not** tests:

- the four PrEPX hazard ratios, which set γ;
- the prevalence a cohort found in its own setting (Health in Men). Sydney in 2001–07 had far less gonorrhea than US venue surveys of 2017, so for that cohort the model is calibrated to the cohort's own baseline prevalence and the test is the incidence that follows. A site the cohort did not measure is scaled by the same factor as the sites it did;
- prevalence *levels* in surveys from another country or period (NHANES 2007–12, Natsal-3). They are shown, but the test is the ratio of each partner band to the lowest;
- CDC's estimates of new chlamydia and gonorrhea infections among everyone aged 15–39 in 2018. They are a model's output, and for gonorrhea that model supplied this one's prevalence and clearance times, so agreement there is built in. They are the only figures to set beside the heterosexual system's level, and they show that chlamydia among women comes out lower here than in CDC's model;
- prevalence among PrEPX's members on the day they enrolled. The model's figure is what they would carry under the study's quarterly tests; before enrolling they were tested less often, so the observed value should be the higher one. It is context for Table A5.4.

Everything else is a test, and the model was not fitted to any of it.

How each comparison is made:

- **Cohort incidence** counts *diagnoses*. The model's new infections are multiplied by the chance an infection is diagnosed before it clears under the cohort's own testing schedule. Cohort members are modelled as people with the reported number of partners (six-month or three-month counts are annualised), behaving like the type named in `network.yaml`.
- **Whole-cohort** rows average over the cohort's reported spread of partner counts. Health in Men did not report that spread, so only its bands are compared.
- **ExGen** (Seattle) had men swab themselves every week and tested the swabs afterwards, so it counted every infection, diagnosed or not. The model's figure there is new infections, with no detection step.
- **NHBS 2014** asked a venue sample of US MSM whether they had been diagnosed in the past year. The model's figure is the share of the whole MSM population diagnosed at least once, each type under its own testing. Only some of those tests include rectal and throat swabs (§A5). The answers are self-reported: when men's answers were checked against health-department records, about half of past-year infections were reported as such, and about as many older ones were wrongly placed in the past year, so the two errors roughly cancel.
- **NHBS 2017** swabbed men's rectums and throats in five cities and reported prevalence separately for men who had and had not been tested in the past year. The row is the ratio of the two; the model's is prevalence among its testing types over prevalence among the type with no routine testing.
- **Survey prevalence** rows compare the model's genital prevalence in the matching activity classes. The Natsal-3 HPV rows are high-risk HPV in urine; the model's figure is either HPV group. The type lists differ a little and urine finds less HPV than a swab, most of all in men.
- There are no cohort targets yet for HIV, HSV-2 or hepatitis B, and none at all for WSW.

Caveats: PrEPX and Health in Men are Australian and Natsal-3 is British, while the model's populations are calibrated to US surveys. PrEP cohorts, and ExGen and the DoxyPEP trial more so, select for people at high risk in ways partner counts do not capture (ExGen required a recent rectal infection, syphilis or many partners).
''')

code(VALIDATION)

code(r'''
def show(v):
    obs = [f"{r.observed:.3g}" + (f" ({r.obs_low:.3g}–{r.obs_high:.3g})" if np.isfinite(r.obs_low) else "") for r in v.itertuples()]
    mod = ["partner spread not reported" if not np.isfinite(r.model) else f"{r.model:.3g} ({r.model_p05:.3g}–{r.model_p95:.3g})" for r in v.itertuples()]
    who = v.sex.map({"f": "women", "m": "men", "both": "both sexes", "": ""})
    return pd.DataFrame({"cohort": v.cohort_label.values, "measure": v.measure.map(UNIT).values, "role": v.role.values, "infection": v.pathogen.replace({"hpv9v+hpv_other": "HPV, either group", "chlamydia+gonorrhea+syphilis": "chlamydia, gonorrhea or syphilis"}).values,
                         "site": (v.site + np.where(who != "", ", " + who, "")).values, "partners (band)": v.band.values,
                         "observed": obs, "model": mod, "model ÷ observed": [f"{x:.2f}" if np.isfinite(x) else "–" for x in v.ratio]})

display(show(val).set_index(["cohort", "measure", "role", "infection", "site", "partners (band)"]).style.set_caption(
    "Table A4.1. Observed (95% interval where reported) vs modelled (median and 90% interval over draws). "
    "Partner bands are counts over the cohort's recall period (PrEPX and Health in Men: 6 months; surveys: 12 months)."))
''')

md(r'''
## A5. What made the levels fit: inputs, not structure

With the inputs of dataset v0.21 this model was about five times too low for syphilis in PrEP cohorts, and off by a factor of two or more for half its level targets. Four structural additions had been tried (below), and none closed the gap. The reason is simple once seen. A cohort's predicted incidence is, roughly,

> (prevalence the model is calibrated to ÷ how long an infection lasts) × (the cohort's exposure relative to the average person) × (share of infections diagnosed).

The network sets only the middle factor, and §A2 already fits it. A misfit that differs by infection and by site therefore comes from the first factor: the calibration targets and durations taken from the dataset. Dataset v0.22 corrected four of them and v0.23 two more, each from a published measurement. Table A5.1 and Figure A5.1 add them one at a time.

1. **Syphilis among MSM is calibrated to diagnoses in the population the other MSM targets come from.** Chlamydia, gonorrhea and HIV among MSM are calibrated to NHBS, a venue survey of sexually active men. Syphilis was calibrated to reported primary and secondary cases divided by *all* MSM (about 0.3% a year), a much less active population. NHBS asks about syphilis diagnoses too: 5.2% of men in 2014 and 2.4% in 2008 reported one in the past year. The model now uses those, and calibrates syphilis to new infections a year, not to a prevalence built from an assumed duration. For heterosexual people it still uses reported cases, now multiplied by the 4.2 infections per reported case that CDC's own estimates imply (it was an assumed 1.3).
2. **Durations are the measured ones.** Rectal chlamydia: 0.36 years (ExGen's weekly swabs), not an assumed 1.0. Genital gonorrhea: the clearance times in CDC's incidence estimates (about 46 days in men and 91 in women), not an assumed half-year. Urethral chlamydia in men: CDC's 361 days, where the dataset had a 2.8-year estimate from an evidence synthesis whose range ran to 19 years. Because gonorrhea now clears faster in men than in women, its heterosexual prevalence is taken by sex from the same CDC estimates (0.29% of women, 0.09% of men, where one figure served both); no test target involves it, and the comparison with CDC's incidence (Table A4.1) is what it was chosen to satisfy.
3. **Urethral prevalence among MSM is measured**, in Health in Men and in San Francisco clinics: about 0.5% for gonorrhea and 1.8% for chlamydia, where the dataset assumed 1.5% and 2.5%.
4. **Health in Men is compared with a model calibrated to its own prevalence**, as described above.
5. **The share of infections with symptoms is a share of new infections** (dataset v0.23). The source reports what share of the infections *diagnosed* in two San Francisco clinics had symptoms. People with symptoms come in; a symptomless infection is diagnosed only if a screen finds it before it clears. So diagnoses over-represent infections with symptoms. Allowing for that takes the rectal share from 15% to about 4%. For urethral chlamydia among MSM the same clinics (58% of diagnoses) give about 44% of new infections; the model had 16%, a general-population figure.
6. **Only some routine tests include rectal and throat swabs** (dataset v0.23). The model had every test cover three sites. In a 2017 survey of US MSM, about 30% of men who tested outside PrEP care, and 57% of those in it, had a given site swabbed. At the rectum and throat, each testing type is now a mix of men tested there and men who never are. A cohort's own protocol, and a person's own tests in §1–§3 of the main notebook, still cover every site.

**The structural additions** (Table A5.2, Figure A5.2) were re-run with the corrected inputs. Each is a `NetOptions` setting; only the first is switched on in the model as used.

- **One multiplier per surveyed site and sex** (the default), instead of one per infection.
- **Sorting by behaviour.** Half of all partnerships form within one's own group: people in quarterly PrEP-style care with each other, everyone else with each other.
- **Venue-survey weighting.** The MSM prevalence surveys sample at venues and probably over-sample men with many partners. Here the survey is matched with classes weighted by (new partners)^0.3 instead of equally.
- **An exposure curve that levels off** (§A2, Table A2.3), at the half-point that best fits PrEPX.

**What still does not fit.** Eight of the 47 tests are outside a factor of two, and some that are inside lean one way.

- **Urethral chlamydia in Health in Men** (0.26–0.37 of observed; Table A5.3, Figure A5.3). The cohort's own figures leave little room: 0.92% of men had it at baseline and 7.4 per 100 were diagnosed each year, so an infection can have lasted no more than about six weeks on average. In the model it lasts about three months for a man tested yearly. Nine in ten of those diagnoses were reported by the men between the study's yearly tests: 7.0 per 100 person-years, against 0.83 found by the study's own urine tests. For anal chlamydia the two routes found about the same (2.2 and 2.75). Either urethral chlamydia in these men was found and treated within weeks, which a mostly symptomless infection is not, or many of the reported diagnoses were urethritis treated as chlamydia without a positive test. PrEPX, where every diagnosis is a laboratory result, does not show the same thing: prevalence at enrolment ÷ diagnoses is 0.18 years for urethral chlamydia, as for rectal (Table A5.4), and the model gives 0.57 of its urethral diagnoses. No measurement of how long urethral chlamydia lasts among MSM was found. A study that retested people between screening and treatment (van Liere 2019) cannot supply one: its ten-day clearance rate would mean five months for vaginal infections, which longer follow-up puts at over a year.
- **Rectal gonorrhea in Health in Men** (two of five bands under half). Two thirds of its anal gonorrhea diagnoses were made between study visits. The model can find an infection only through symptoms (about 4% of rectal infections) or the cohort's yearly test. Men also tested elsewhere and were treated as contacts of partners with gonorrhea, and neither is modelled. Halving the cohort's testing interval was tried: rectal gonorrhea fits and rectal chlamydia then overshoots by as much.
- **Tested against untested men** (NHBS 2017; all four within a factor of two, all four on the same side). In the model, men who test carry 1.2–1.4 times the rectal and throat infection of men who do not, because testing goes with having more partners and most tests do not sample those sites. The survey found slightly less in tested men (0.71–0.96, each interval including 1). With every test covering every site the model matched this ratio and gave 1.6–1.7 times the survey's diagnoses; with measured swab coverage it matches the diagnoses and overshoots the ratio (Table A5.1). Both cannot be right at once in this model, so something about who tests is wrong: probably testing is less concentrated among the most active men than the assumed behaviour shares make it.
- **ExGen rectal gonorrhea** (1.88) rests on 20 infections, and the cohort's partner counts are two-month counts multiplied by six, which overstates distinct partners in a year.
- **CDC's chlamydia estimate for women** (0.63; a consistency check, not a test). CDC's model has chlamydia lasting 398 days in women and this one 1.35 years, so the same prevalence implies fewer new infections here.
- **One Natsal-3 ratio** (men's chlamydia, 3 or more partners against 0–1: 0.42). The lowest band's prevalence is 0.6% with a wide interval.

Two alternatives were tried and not adopted, because no measurement supports them: giving urethral chlamydia among MSM the rectal duration (0.36 years) brings PrEPX to 1.1 and Health in Men to 0.5 but puts NHBS diagnoses back at 1.5 times the survey's; and the shorter testing interval for Health in Men, above.
''')

code(r'''
V_DRAWS = min(N_DRAWS, 1000)
TESTED = sorted(set(val.measure[val.role == "test"]))

def against_tests(variants, table_no, caption):
    """Median model ÷ observed for each group of test targets under several versions of the model,
    given as {name: (dataset, NetOptions arguments)}. Returns the numbers and the within-2× counts."""
    vv = []
    for vname, (data, kw) in variants.items():
        n3 = Network(data, NetOptions(n_draws=V_DRAWS, **kw))
        t = pd.concat([n3.solve(c["system"], c["era"]).validate(name) for name, c in net["cohorts"].items()], ignore_index=True)
        t = t[np.isfinite(t.model) & (t.observed > 0) & t.measure.isin(TESTED)]
        vv.append(t.assign(variant=vname, ratio=t.model / t.observed))
    vv = pd.concat(vv, ignore_index=True)
    vv["group"] = vv.cohort.map(lambda c: net["cohorts"][c]["label"].split(":")[0].split(",")[0]) + ": " + vv.pathogen.map(lambda k: "HPV" if "hpv" in k else k) \
        + np.where(vv.site.isin(["any", "genital"]), "", ", " + vv.site) + np.where(vv.measure == "prevalence_ratio", ", ratio between partner bands", "")
    num = vv.groupby(["group", "variant"], sort=False).ratio.median().unstack("variant")[list(variants)]
    total = vv.groupby("variant").ratio.agg(lambda r: f"{int(((r > 0.5) & (r < 2)).sum())} of {len(r)}")[list(variants)]
    out = pd.concat([num.map(lambda x: f"{x:.2f}"), pd.DataFrame([total.values], index=["test targets within 2× of observed"], columns=list(variants))])
    display(out.style.set_caption(f"Table {table_no}. {caption} Median model ÷ observed for each group of test targets ({V_DRAWS} draws each); 1 is a perfect match."))
    return num, total

def variants_figure(num, total, title):
    fig, ax = plt.subplots(figsize=(10.5, 0.34 * len(num) + 1.6))
    col = dict(zip(num.columns, SLOTS))
    ci_rows(ax, [(g, [([num.loc[g, v]], col[v], False) for v in num.columns]) for g in num.index], band=(0.5, 2))
    ax.set_xlabel("median model ÷ observed for the group (log scale; grey band: within 2×)")
    dot_legend([(f"{v} ({total[v]} within 2×)", col[v], False) for v in num.columns], ax=ax, loc="upper left", bbox_to_anchor=(1.01, 1), fontsize=8.5)
    ax.set_title(title, loc="left")
    plt.tight_layout(); plt.show()

# The inputs as they were in dataset v0.21, to be restored one group at a time (Dataset.with_rows leaves the files alone)
row = lambda lo, mode, hi, **more: dict(low=lo, mode=mode, high=hi, **more)
MSM_URETHRA = "vaginal_receptive;anal_receptive;fellatio_giving"       # the acts whose source is the partner's urethra
# reported P&S cases per 100,000 of all MSM; with 2.6 infections per case the new formula gives the v0.21 prevalence
# (v0.21: cases × 1.3 × the whole untreated duration, about twice the time untreated once symptoms are allowed for)
OLD_SYPHILIS = [({"param_id": "syphilis_diagnosis_rate_per_100k", "population": "msm", "era": era}, row(*v))
                for era, v in {"1996": (3, 10, 30), "2006": (90, 140, 200), "2016": (250, 330, 420), "2026": (200, 320, 450)}.items()] \
    + [({"param_id": "syphilis_infections_per_diagnosis"}, row(2.0, 2.6, 4.0))]
D = {"param_id": "untreated_duration_years"}
OLD_DURATIONS = [({**D, "pathogen": "chlamydia", "act": "anal_receptive;fellatio_giving;cunnilingus_giving"}, row(0.3, 1.0, 2.0)),
                 ({**D, "pathogen": "chlamydia", "host": "m"}, row(0.87, 2.84, 18.79, dist="inverse_gamma")),
                 ({**D, "pathogen": "gonorrhea", "act": "vaginal_insertive;anal_insertive;fellatio_receiving"}, row(0.17, 0.5, 1.0)),
                 ({**D, "pathogen": "gonorrhea", "act": "vaginal_receptive;cunnilingus_receiving"}, row(0.17, 0.5, 1.0))]
OLD_URETHRAL = [({"param_id": "prevalence", "population": "msm", "pathogen": k, "era": era, "act": MSM_URETHRA}, row(*v))
                for (k, era), v in {("chlamydia", "1996"): (0.0036, 0.015, 0.042), ("chlamydia", "2006"): (0.0045, 0.01875, 0.0525),
                                    ("chlamydia", "2016"): (0.01, 0.025, 0.05), ("chlamydia", "2026"): (0.0054, 0.0225, 0.063),
                                    ("gonorrhea", "1996"): (0.0018, 0.009, 0.0336), ("gonorrhea", "2006"): (0.00225, 0.01125, 0.042),
                                    ("gonorrhea", "2016"): (0.005, 0.015, 0.04), ("gonorrhea", "2026"): (0.0027, 0.0135, 0.0504)}.items()]
# the two corrections of dataset v0.23: the share with symptoms as it was (clinic diagnoses taken as new infections; MSM
# urethral chlamydia at the general-population value), and every routine test covering every site
OLD_SYMPTOMS = [({"param_id": "p_symptomatic", "pathogen": "chlamydia", "population": "msm"}, row(0.082, 0.158, 0.262)),
                ({"param_id": "p_symptomatic", "pathogen": "chlamydia;gonorrhea", "act": "anal_receptive"}, row(0.08, 0.15, 0.25))]
v22 = dict(partial_swabs=False)
INPUTS = {"inputs as in dataset v0.21": (ds.with_rows(OLD_SYPHILIS + OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(incidence_targets=False, local_calibration=False, **v22)),
          "+ syphilis from NHBS diagnoses": (ds.with_rows(OLD_DURATIONS + OLD_URETHRAL + OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ measured durations": (ds.with_rows(OLD_URETHRAL + OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ measured urethral prevalence, MSM": (ds.with_rows(OLD_SYMPTOMS), dict(local_calibration=False, **v22)),
          "+ Health in Men's own prevalence (dataset v0.22)": (ds.with_rows(OLD_SYMPTOMS), v22),
          "+ share with symptoms among new infections": (ds, v22),
          "+ swabs at only some tests (the model as used)": (ds, dict())}
t53, total53 = against_tests(INPUTS, "A5.1", "The input corrections of datasets v0.22 and v0.23, added one at a time from left to right.")
variants_figure(t53, total53, "Figure A5.1. The input corrections against the test targets (Table A5.1)")

best_h = float(sat.index[1:][np.argmax(sat["PrEPX hazard ratios (fitted)"].values[1:])].split(" at ")[1].split()[0])
STRUCTURE = {"one multiplier per infection": (ds, dict(calibrate="total")),
             "one per surveyed site and sex (the model as used)": (ds, dict()),
             "… and sorting by behaviour (0.5)": (ds, dict(sorting=0.5)),
             "… and venue-survey weighting (0.3)": (ds, dict(survey_elasticity=0.3)),
             f"… and an exposure curve levelling off (half at {best_h:g})": (ds, dict(saturation=best_h))}
t54, total54 = against_tests(STRUCTURE, "A5.2", "Structural versions of the model, all with the corrected inputs.")
variants_figure(t54, total54, "Figure A5.2. Structural versions of the model against the test targets (Table A5.2)")

# What Health in Men's own figures imply about how long an infection lasts there
him_t = val[val.cohort == "him"]
him_eq = nw.solve("msm", "2006", local="him")
rows = []
for r in him_t[him_t.measure == "local_prevalence_pct"].itertuples():
    inc = him_t[(him_t.measure == "incidence_per_100py") & (him_t.band == "all") & (him_t.pathogen == r.pathogen) & (him_t.site == r.site)].observed.iloc[0]
    bands = him_t[(him_t.measure == "incidence_per_100py") & (him_t.band != "all") & (him_t.pathogen == r.pathogen) & (him_t.site == r.site) & (him_t.observed > 0)]
    rows.append({"infection": PATHOGEN_LABELS[r.pathogen], "site": r.site, "prevalence at baseline, %": r.observed, "diagnoses per 100 person-years": inc,
                 "prevalence ÷ diagnoses, years (the longest an infection can last on average)": r.observed / inc,
                 "model: years an infection lasts, tested yearly": mi(nw.duration_years(r.pathogen, "msm", "men", r.site, "2006", 365)),
                 "model ÷ observed incidence (range over partner bands)": f"{(bands.model / bands.observed).min():.2f}–{(bands.model / bands.observed).max():.2f}"})
display(pd.DataFrame(rows).set_index(["infection", "site"]).style.format(precision=2).set_caption(
    "Table A5.3. Health in Men: what its own prevalence and incidence imply. Prevalence = new infections × duration, and diagnoses cannot exceed "
    "new infections, so prevalence ÷ diagnoses is an upper limit on the average duration. Where the model's duration is above that limit, "
    "a model calibrated to the cohort's prevalence must give too few diagnoses (urethral chlamydia)."))

# The same arithmetic for PrEPX: prevalence on the day of enrolment against diagnoses during the study
px = val[val.cohort == "prepx"]
rows = []
for r in px[px.measure == "enrolment_prevalence_pct"].itertuples():
    inc = px[(px.measure == "incidence_per_100py") & (px.band == "all") & (px.pathogen == r.pathogen) & (px.site == r.site)].iloc[0]
    dur = lambda interval: mi(nw.duration_years(r.pathogen, "msm", "men", r.site, "2016", interval))
    rows.append({"infection": PATHOGEN_LABELS[r.pathogen], "site": r.site, "prevalence at enrolment, %": r.observed, "diagnoses per 100 person-years in the study": inc.observed,
                 "prevalence ÷ diagnoses, years": r.observed / inc.observed,
                 "model: years an infection lasts, never tested there": dur(None), "tested yearly": dur(365), "tested quarterly": dur(91),
                 "model ÷ observed diagnoses": f"{inc.model / inc.observed:.2f}"})
display(pd.DataFrame(rows).set_index(["infection", "site"]).style.format(precision=2).set_caption(
    "Table A5.4. PrEPX: prevalence at enrolment ÷ diagnoses during the study. If men were acquiring infections at the same rate before they "
    "enrolled, this is roughly how long an infection had lasted under the testing they had before (an upper limit, as in Table A5.3). "
    "The model's durations are for a man whose tests always sample the site."))
''')

code(r'''
# Figure A5.3: how long an infection can have lasted, from each cohort's own figures, against the model's duration (Tables A5.3, A5.4)
dur_rows = []
for cohort, era, prev_measure, label in [("him", "2006", "local_prevalence_pct", "Health in Men"), ("prepx", "2016", "enrolment_prevalence_pct", "PrEPX")]:
    t = val[val.cohort == cohort]
    for r in t[t.measure == prev_measure].itertuples():
        inc = t[(t.measure == "incidence_per_100py") & (t.band == "all") & (t.pathogen == r.pathogen) & (t.site == r.site)].observed.iloc[0]
        dur_rows.append((f"{label}: {PATHOGEN_LABELS[r.pathogen].lower()}, {r.site}", r.observed / inc,
                         nw.duration_years(r.pathogen, "msm", "men", r.site, era, 365), nw.duration_years(r.pathogen, "msm", "men", r.site, era, 91)))
fig, ax = plt.subplots(figsize=(9.5, 0.42 * len(dur_rows) + 1.6))
ci_rows(ax, [(label, [(yearly, SLOTS[0], False), (quarterly, SLOTS[1], False)]) for label, _, yearly, quarterly in dur_rows], ref=None)
for y, (_, implied, _, _) in zip(range(len(dur_rows))[::-1], dur_rows):
    ax.plot(implied, y, "D", ms=7, color=INK, zorder=4)
ax.set_xlabel("years an infection lasts (log scale)")
h = [plt.Line2D([], [], color=INK, marker="D", ms=7, lw=0, label="cohort: prevalence ÷ diagnoses a year (the longest an infection can last on average)"),
     plt.Line2D([], [], color=SLOTS[0], marker="o", ms=7, lw=2, mfc=SLOTS[0], mec=SLOTS[0], label="model, tested yearly (median and 90% interval)"),
     plt.Line2D([], [], color=SLOTS[1], marker="o", ms=7, lw=2, mfc=SLOTS[1], mec=SLOTS[1], label="model, tested quarterly")]
ax.legend(handles=h, frameon=False, fontsize=8.5, loc="upper center", bbox_to_anchor=(0.4, -0.22), ncol=1)
ax.set_title("Figure A5.3. How long infections last: what two cohorts' own figures allow, against the model", loc="left")
plt.tight_layout(); plt.show()
''')

md(r'''
## A6. What drives the answers

Rank correlation between each sampled input and eight outputs, over the parameter draws. A large value means the output's uncertainty comes mostly from that input. Grade-X inputs near the top are research priorities, not findings.
''')

code(r'''
m = eqs[("msm", ERA)]; h = eqs[("het", ERA)]; w = eqs[("wsw", ERA)]
outputs = {
    "MSM: expected infections except HPV at 5 partners (quarterly testing, no condoms)": m.annual_risk("men", 5, "quarterly")["infections_ex_hpv"],
    "MSM: risk at 20 partners ÷ risk at 2": m.annual_risk("men", 20, "quarterly")["infections_ex_hpv"] / m.annual_risk("men", 2, "quarterly")["infections_ex_hpv"],
    "MSM: partners with 50+ partners ÷ partners with 0–1": m.annual_risk("men", 5, "quarterly", partner_class="p50plus")["infections_ex_hpv"] / m.annual_risk("men", 5, "quarterly", partner_class="p0_1")["infections_ex_hpv"],
    "MSM: QALYs lost at 5 partners (no routine testing, no PrEP)": m.annual_risk("men", 5, "unscreened")["qaly"],
    "Women: expected infections except HPV at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["infections_ex_hpv"],
    "Women: QALYs lost at 5 partners (no routine testing)": h.annual_risk("women", 5, "unscreened")["qaly"],
    "WSW: expected infections except HPV at 5 partners (no routine testing)": w.annual_risk("women", 5, "unscreened")["infections_ex_hpv"],
    "WSW: QALYs lost at 5 partners (no routine testing)": w.annual_risk("women", 5, "unscreened")["qaly"],
}
tables = []
fig, axes = plt.subplots(4, 2, figsize=(15, 15.3))
for ax, (name, out) in zip(axes.flat, outputs.items()):
    sens = analysis.sensitivity(nw, out, top=7)
    tables.append(sens.assign(output=name)[["output", "input", "quality", "basis", "rho"]])
    plots.tornado(ax, sens, title="\n".join(textwrap.wrap(name, 60)))
    ax.set_xlim(-1, 1); ax.title.set_fontsize(10)
fig.suptitle(f"Figure A6.1. The inputs that drive eight outputs, {ERA}: rank correlation over draws; [grade] before each input (X = assumption)", x=0.01, ha="left")
plt.tight_layout(); plt.show()
display(pd.concat(tables).set_index(["output", "input"]).style.format({"rho": "{:+.2f}"}).set_caption(
    f"Table A6.1. The seven inputs with the largest rank correlation (rho) with each output, {ERA}. Quality: A–C evidence grades, X = assumption."))
''')

md(r'''
## A7. Agent-based check

A simulation of individual people (`lib/safer/abm.py`). It covers the curable infections only, is not calibrated separately and produces no headline numbers. It scales the partnership rate by a single multiplier, so it is run against the single-κ version of the model (the last columns of Table A3.2), not the per-site one. It takes one parameter draw from that solved model, with the same types, mixing, exposure rates, κ, per-encounter transmission and natural history, and plays it forward week by week.

**First, the maths (Table A7.1).** Far from the epidemic threshold, the simulation should reproduce the solved prevalence. The check uses γ = 1, no calibration and an untreated duration of one year for every infection. That setting is chosen only to put gonorrhea far from the threshold: it is then several times as common as it really is. This also tests two shortcuts in the equilibrium: body sites within a person are independent, and a partner's infected sites combine independently.

**Then, structure (Table A7.2).** At the calibrated values, three variants:

- **As the model assumes:** all of a partnership's encounters at one instant; each site treated on its own.
- **Encounters a week apart:** partnerships now last for weeks, overlap with others, and a partner can be infected or cured partway through.
- **Whole-person treatment:** a diagnosis at one site clears every site, as in real care.

Calibrated prevalence sits close to the threshold where an infection can only just sustain itself, so prevalence at fixed inputs swings widely with small changes (the table gives the steepness). The fair comparison is therefore at equal population prevalence: for each variant, the factor on κ that restores the model's prevalence, and then whether the pattern of prevalence across activity classes still matches the model's.
''')

code(r'''
t0 = time.time()
# the simulations run in parallel, one per process (abm.run_parallel); each seeds its own random
# stream, so the results are the same as running them in turn
far = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False, overrides={"untreated_duration_years": 1.0}))
FAR = [("msm", "gonorrhea"), ("het", "gonorrhea")]
far_calls = [(simulate, (far.solve(system, ERA), k, 0, AbmOptions(population=int(20000 * ABM_SCALE), years=20, burn_in=8, dt_days=3.5)), {}) for system, k in FAR]

eq, k = eqs_one[("msm", ERA)], "gonorrhea"      # the simulation scales partnership rates by one multiplier, so it checks the single-κ model
d = int(np.argsort(eq.kappa[k])[len(eq.kappa[k]) // 2])          # the draw with the median κ
base = dict(population=int(30000 * ABM_SCALE), years=40, burn_in=15)
VARIANTS = [("as the model assumes", AbmOptions(**base)),
            ("encounters a week apart", AbmOptions(**base, spacing_days=7)),
            ("whole-person treatment", AbmOptions(**base, treat_all_sites=True))]
# the re-fits go first: each is a chain of simulations, the longest path through this cell
calls = [(refit, (eq, k, d, opt), {}) for _, opt in VARIANTS] + far_calls + [(simulate, (eq, k, d, opt), {}) for _, opt in VARIANTS]
results = run_parallel(calls)
refit_res, far_res, same_res = results[:len(VARIANTS)], results[len(VARIANTS):len(VARIANTS) + len(FAR)], results[len(VARIANTS) + len(FAR):]

rows = []
for (system, k_far), r in zip(FAR, far_res):
    for row in r[r.cls == "all"].itertuples():
        rows.append({"system": net["systems"][system]["label"], "infection": PATHOGEN_LABELS[k_far], "who": SIDE[(system, row.side)], "site": row.site,
                     "solved": f"{row.equilibrium:.2%}", "simulated": f"{row.simulated:.2%}", "simulated ÷ solved": row.simulated / row.equilibrium})
display(pd.DataFrame(rows).set_index(["system", "infection", "who", "site"]).style.format({"simulated ÷ solved": "{:.2f}"}).set_caption(
    "Table A7.1. Verification far from threshold (γ = 1, κ = 1, every infection lasting a year if untreated, one parameter draw): population prevalence, solved vs simulated "
    "(20,000 people per side, 12 years after an 8-year run-in)."))

rows = []
for (label, opt), same, (factor, r, slope) in zip(VARIANTS, same_res, refit_res):
    tot = same[same.cls == "all"]
    rtot = r[r.cls == "all"]
    pop = rtot.simulated.sum() / rtot.equilibrium.sum()
    g = r[r.cls != "all"].groupby("cls", sort=False)[["simulated", "equilibrium"]].sum()
    rows.append({"variant": label, "prevalence at the model's inputs ÷ model": tot.simulated.sum() / tot.equilibrium.sum(),
                 "factor on κ that restores it": factor, "% change in prevalence per 1% change in κ": slope,
                 **{f"class {CLASS['msm'][c]}": g.simulated[c] / g.equilibrium[c] / pop for c in eq.st.classes}})
t102 = pd.DataFrame(rows).set_index("variant")
display(t102.style.format({c: "{:.0f}" if c.startswith("%") else "{:.2f}" for c in t102.columns}).set_caption(
    f"Table A7.2. Gonorrhea among MSM, {ERA}, at the draw with the median κ (30,000 people, 25 years after a 15-year run-in). "
    "Column 1: simulated ÷ solved population prevalence with the model's inputs unchanged. Column 2: the factor on κ that brings the simulation "
    "back to the model's prevalence. Column 3: how steeply simulated prevalence responds to κ. Class columns: after that re-fit, each class's "
    "prevalence relative to the model's, divided by the same ratio for the whole population. Values near 1 mean the pattern across partner counts survives."))

fig, ax = plt.subplots(figsize=(8, 4.2))
cls_cols = [c for c in t102.columns if c.startswith("class ")]
for (label, row), color in zip(t102.iterrows(), SLOTS):
    ax.plot(range(len(cls_cols)), row[cls_cols].values, marker="o", ms=7, color=color, label=label)
ax.axhline(1, color=MUTED, lw=1, zorder=1)
ax.set_xticks(range(len(cls_cols)), [c.removeprefix("class ") for c in cls_cols])
ax.set_xlabel("activity class (new partners a year)"); ax.set_ylabel("simulated ÷ model, relative to the population")
lo_, hi_ = ax.get_ylim(); ax.set_ylim(min(lo_, 0.8), max(hi_, 1.2)); ax.legend(frameon=False, fontsize=8.5, loc="upper left")
ax.set_title("Figure A7.1. Prevalence by activity class after re-fitting κ,\nrelative to the model's pattern (Table A7.2, class columns)", loc="left")
plt.tight_layout(); plt.show()
print(f"simulations: {time.time() - t0:.0f} s")
''')


def main():
    nb.main(__doc__, timeout=3600)


if __name__ == "__main__":
    main()
