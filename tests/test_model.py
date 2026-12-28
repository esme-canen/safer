import importlib.util
import re
import subprocess
import sys
from collections import Counter

import numpy as np
import pandas as pd
import pytest
import yaml

from safer import DEFAULT_DATASET, Cell, CondomStudies, failure_fit, Dataset, Draws, Model, Options, expected_untreated_days

from safer import analysis
from safer.condoms import _pert, grade
from safer.data import lognormal_params
from safer.network import NetOptions, Network
from safer.scenario import Notification, Partnership, Person, Prevention, Scenario, ScenarioRun, Status, notices_for, sim
from safer.scenario.targets import load_targets

# The reference model (safer-dataset/scripts/reference_model.py) has a fixed list of eight pathogens
REFERENCE_PATHOGENS = ("hiv", "hsv2", "gonorrhea", "chlamydia", "syphilis", "trichomoniasis", "hpv9v", "hbv")


@pytest.fixture(scope="module")
def ds():
    return Dataset.load()


def test_dataset_validates(ds):
    assert ds.validate() == []
    assert set(ds.eras) == {"1996", "2006", "2016", "2026"}


def test_draws_are_stable_per_row(ds):
    """A row's draws depend only on (seed, row key), not on lookup order."""
    a = Draws(ds, n=500, seed=1)
    b = Draws(ds, n=500, seed=1)
    b.get("per_act", "hiv", act="vaginal_insertive")
    x = a.get("per_act", "hiv", act="vaginal_receptive")
    y = b.get("per_act", "hiv", act="vaginal_receptive")
    assert np.array_equal(x, y)


def test_cell_runs_and_shared_caches(ds):
    """A run of a few cells equals those cells of a full run; the caches shared between models
    separate seeds and encounter distributions; shared arrays are read-only."""
    full = Model(ds, Options(n_draws=500)).run(eras=["2026"])
    some = [c for c in full.results if c.strategy.startswith("ideal_2026_biomedical_condoms")]
    part = Model(ds, Options(n_draws=500)).run(cells=some)
    assert set(part.results) == set(some)
    for c in some:
        for k in ("qaly", "p_any", "untreated_days"):
            assert np.array_equal(full.metrics(c, 5)[k], part.metrics(c, 5)[k])
    other = Model(ds, Options(n_draws=500, seed=2)).run(cells=some[:1])
    assert not np.array_equal(other.metrics(some[0], 5)["qaly"], full.metrics(some[0], 5)["qaly"])
    with pytest.raises(ValueError):
        Draws(ds, n=500).get("per_act", "hiv", act="vaginal_receptive")[0] = 0
    with pytest.raises(ValueError):
        Model(ds, Options(n_draws=500)).run(cells=some, eras=["2026"])


def test_lhs_covers_strata(ds):
    d = Draws(ds, n=1000, seed=3, lhs=True)
    u = d._uniform(0)
    assert np.array_equal(np.sort(np.floor(u * 1000)), np.arange(1000))


def test_pert_draws_match_bounds(ds):
    d = Draws(ds, n=5000)
    i = ds.match("per_act", "gonorrhea", act="vaginal_receptive")
    r = ds.rows[i]
    x = d.row(i)
    assert float(r["low"]) <= x.min() and x.max() <= float(r["high"])
    lo, mo, hi = float(r["low"]), float(r["mode"]), float(r["high"])
    assert abs(x.mean() - (lo + 4 * mo + hi) / 6) < 0.01


def test_untreated_days_closed_form_matches_simulation():
    rng = np.random.default_rng(0)
    n = 400_000
    D, ps, tsym, sens, I = 300.0, 0.3, 10.0, 0.85, 90.0
    clear = rng.exponential(D, n)
    sym = rng.random(n) < ps
    misses = rng.geometric(sens, n) - 1
    screen = rng.uniform(0, I, n) + I * misses
    sim = np.minimum(clear, np.where(sym, tsym, screen)).mean()
    exact = expected_untreated_days(D, ps, tsym, sens, I)
    assert abs(sim / exact - 1) < 0.01
    sim_none = np.minimum(clear, np.where(sym, tsym, np.inf)).mean()
    assert abs(sim_none / expected_untreated_days(D, ps, tsym, sens, None) - 1) < 0.01


def test_matches_reference_model(ds):
    """In reference mode (acts as parameter uncertainty, no floor) the medians should match
    safer-dataset/scripts/reference_output.csv up to Monte Carlo noise."""
    ref_path = DEFAULT_DATASET / "scripts" / "reference_output.csv"
    if not ref_path.exists():
        pytest.skip("no reference output in this dataset version")
    ref = pd.read_csv(ref_path, dtype={"era": str})
    run = Model(ds, Options(acts="uncertainty", min_acts=0, vaccines="per_act", hpv_prior_exposure=True,
                            pathogens=REFERENCE_PATHOGENS, status_disclosure="always", prep_hbv=False,
                            n_draws=20000)).run()
    per = {k: f"annual_{k}" for k in REFERENCE_PATHOGENS}
    m = run.summary(metrics=("p_any", "p_any_ex_hpv", "qaly", *per.values())).merge(
        ref, on=["profile", "era", "strategy", "partners"], suffixes=("", "_ref"))
    assert len(m) == len(ref)
    # infection by infection, wherever the risk is large enough to matter (HIV on PrEP is one in a million)
    for k, col in per.items():
        shown = m[m[f"p_{k}_median"] > 1e-4]
        rel = shown[f"{col}_median"] / shown[f"p_{k}_median"] - 1
        # two HSV-2 refinements the reference model lacks (assay correction, less infectious unaware partners) stay on here
        assert rel.between(-0.25, 0).all() if k == "hsv2" else rel.abs().max() < 0.05, k
    # the totals carry the HSV-2 difference, more so where condoms and doxyPEP remove most of the rest. The QALY tolerance
    # was 0.10 until v0.39, when HPV transmission per act fell and HSV-2 became a larger share of QALYs (largest gap 0.107).
    for col, tol in (("p_any_median", 0.05), ("p_any_ex_hpv_median", 0.10), ("qaly_median", 0.12)):
        assert (m[col] / m[col + "_ref"] - 1).abs().max() < tol, col


def test_monotone_in_partners_and_condoms(ds):
    run = Model(ds, Options(n_draws=2000)).run(eras=["2026"], strategies=["ideal_2026_biomedical_perfect",
                                                                          "ideal_2026_biomedical_condoms_perfect"])
    for prof in ("receptive_vaginal", "insertive_vaginal"):
        bio = run.cell(prof, "2026", "ideal_2026_biomedical_perfect")
        both = run.cell(prof, "2026", "ideal_2026_biomedical_condoms_perfect")
        assert np.all(run.metrics(bio, 5)["p_any"] <= run.metrics(bio, 15)["p_any"])
        assert np.all(run.metrics(both, 5)["p_any"] <= run.metrics(bio, 5)["p_any"] + 1e-12)


@pytest.fixture(scope="module")
def msm_run(ds):
    return Model(ds, Options(n_draws=3000)).run(
        eras=["2026"], strategies=["none", "ideal_2026_biomedical_perfect"],
        scenarios=[("receptive_anal", "msm"), ("insertive_anal", "msm"), ("versatile_anal", "msm")])


def test_native_strategies_by_pool(ds):
    m = Model(ds, Options(n_draws=10))
    assert m.native_strategies("msm", "perfect") == {
        "ideal_msm_1996_perfect": "1996", "ideal_msm_2006_perfect": "2006", "ideal_msm_2016_perfect": "2016",
        "ideal_2026_biomedical_perfect": "2026", "ideal_2026_biomedical_condoms_perfect": "2026"}
    assert len(m.native_strategies("msm")) == 10 and "ideal_msm_2016_realistic" in m.native_strategies("msm")
    assert "ideal_msm_2016_perfect" not in m.native_strategies("wsm")
    assert m.native("none", "1996", "msm") and not m.native("ideal_2016_perfect", "2016", "msm")
    assert m.strategy_base("ideal_msm_2016_realistic") == "ideal_msm_2016"
    assert m.strategy_adherence("none") == "perfect"   # single-level strategies keep their name


def test_msm_roles(msm_run):
    """Receptive anal carries most HIV risk; insertive anal is exposed to the partner's rectum,
    where chlamydia is most prevalent. Versatile sits between."""
    m = {p: msm_run.metrics(msm_run.cell(p, "2026", "none", "msm"), 5) for p in
         ("receptive_anal", "insertive_anal", "versatile_anal")}
    mean = lambda p, k: m[p][k].mean()
    assert mean("receptive_anal", "annual_hiv") > 3 * mean("insertive_anal", "annual_hiv")
    assert mean("insertive_anal", "annual_chlamydia") > mean("receptive_anal", "annual_chlamydia")
    for k in ("annual_hiv", "annual_chlamydia"):
        lo, hi = sorted([mean("receptive_anal", k), mean("insertive_anal", k)])
        assert lo < mean("versatile_anal", k) < hi


def test_site_prevalence_is_used(ds):
    """In site mode, receptive anal gonorrhea risk scales with the partner's urethral
    prevalence and ignores rectal prevalence."""
    m = Model(ds, Options(n_draws=2000))
    base = m.per_partner_risk("gonorrhea", "2026", "receptive_anal", "msm", "none")
    sites = m.source_sites("gonorrhea", "2026", "msm", ["anal_receptive", "fellatio_giving", "fellatio_receiving"])
    assert set(sites) == {"urethral", "pharyngeal"}
    i = ds.match("prevalence", "gonorrhea", "2026", "msm", act="anal_insertive")
    m.draws.used[i] = m.draws.row(i) * 10          # rectal prevalence must not matter here
    assert np.allclose(m.per_partner_risk("gonorrhea", "2026", "receptive_anal", "msm", "none"), base)


def test_prep_acts_on_hbv_only_for_tenofovir(ds):
    """Oral PrEP cuts HBV per act by its HBV efficacy; lenacapavir does not; prep_hbv=False is HIV only."""
    var = ds.with_strategies({"lena": dict(base="ideal_2026_biomedical_perfect", prep="lenacapavir"),
                              "noprep": dict(base="ideal_2026_biomedical_perfect", prep="none")})
    m, off = Model(var, Options(n_draws=500)), Model(var, Options(n_draws=500, prep_hbv=False))
    args = ("hbv", "2026", "msm", "anal_receptive", 1.0)
    base = m.per_act_prob(*args[:2], args[2], "noprep", *args[3:])
    ve = m.draws.get("prep_efficacy_oral_high_adherence", "hbv", "2026", act="anal_receptive")
    np.testing.assert_allclose(m.per_act_prob(*args[:2], args[2], "ideal_2026_biomedical_perfect", *args[3:]), base * (1 - ve))
    np.testing.assert_allclose(m.per_act_prob(*args[:2], args[2], "lena", *args[3:]), base)
    np.testing.assert_allclose(off.per_act_prob(*args[:2], args[2], "ideal_2026_biomedical_perfect", *args[3:]), base)
    assert m.prep_pathogens == ("hiv", "hbv") and off.prep_pathogens == ("hiv",)
    hiv_on = m.per_act_prob("hiv", "2026", "msm", "ideal_2026_biomedical_perfect", "anal_receptive", 1.0)
    hiv_off = off.per_act_prob("hiv", "2026", "msm", "ideal_2026_biomedical_perfect", "anal_receptive", 1.0)
    np.testing.assert_array_equal(hiv_on, hiv_off)


def test_prep_efficacy_is_route_specific(ds):
    d = Draws(ds, n=100)
    anal = d.get("prep_efficacy_oral_high_adherence", "hiv", "2026", act="anal_receptive")
    vag = d.get("prep_efficacy_oral_high_adherence", "hiv", "2026", act="vaginal_receptive")
    assert anal.mean() > vag.mean()


def test_vaccines_act_per_person(ds):
    """Per-person vaccine protection scales annual risk and expected infections by (1 - VE),
    whatever the number of partners; per-act protection is weaker for high per-act risks."""
    kw = dict(eras=["2026"], strategies=["ideal_2026_biomedical_perfect"], scenarios=[("receptive_vaginal", "msw")])
    bare = _bare(ds)      # an unvaccinated, disclosing, no-intervention strategy
    pp = Model(bare, Options(n_draws=2000)).run(**kw)
    pa = Model(bare, Options(n_draws=2000, vaccines="per_act")).run(**kw)
    c = Cell("receptive_vaginal", "msw", "2026", "ideal_2026_biomedical_perfect")
    ve = pp.model.hpv_vaccine_effect("2026", "f")[0]
    unvacc = pa.model.per_partner_risk("hpv9v", "2026", "receptive_vaginal", "msw", "bare")
    for N in (2, 15):
        m = pp.metrics(c, N)
        np.testing.assert_allclose(m["annual_hpv9v"], (1 - ve) * -np.expm1(N * np.log1p(-unvacc)), rtol=1e-6)
        assert np.median(m["annual_hpv9v"]) < np.median(pa.metrics(c, N)["annual_hpv9v"])
    # without the prior-exposure discount, VE is efficacy x type coverage
    g = pp.model.draws.get
    np.testing.assert_allclose(ve, g("hpv_vaccine_efficacy_naive", "hpv9v") * g("hpv_vaccine_type_coverage", "hpv9v", "2026"))


def test_other_hpv_types(ds):
    """Non-9v high-risk HPV: unaffected by the vaccine, and excluded from P(any) excl. HPV."""
    run = Model(ds, Options(n_draws=2000)).run(eras=["2026"], scenarios=[("receptive_vaginal", "msw")],
                                               strategies=["none", "ideal_2026_biomedical_perfect"])
    none = run.metrics(Cell("receptive_vaginal", "msw", "2026", "none"), 5)
    bio = run.metrics(Cell("receptive_vaginal", "msw", "2026", "ideal_2026_biomedical_perfect"), 5)
    assert np.median(none["annual_hpv_other"]) > 0.01
    # bio uses no condoms and doxyPEP/PrEP don't touch HPV, so only the vaccine could change it
    np.testing.assert_allclose(bio["annual_hpv_other"], none["annual_hpv_other"])
    assert np.median(bio["annual_hpv9v"]) < 0.5 * np.median(none["annual_hpv9v"])
    ex = [k for k in run.pathogens if not k.startswith("hpv")]
    np.testing.assert_allclose(bio["p_any_ex_hpv"], -np.expm1(sum(np.log1p(-bio[f"annual_{k}"]) for k in ex)))


def test_pathogen_groups_partition_the_infections(ds):
    """The groups (bacterial, trichomoniasis, herpes, HIV, hepatitis B, HPV) cover every pathogen once; P(any) and
    P(any except HPV) are the groups combined, with infections independent as elsewhere, and the curable
    infections are the bacterial ones and trichomoniasis together (v0.44: two groups, because doxyPEP acts on one only)."""
    from safer import BACTERIAL, CURABLE, PATHOGEN_GROUPS, TRICH
    scenarios = [("receptive_anal", "msm"), ("receptive_vaginal", "msw")]
    run = Model(ds, Options(n_draws=500)).run(eras=["2026"], scenarios=scenarios, strategies=["none", "ideal_2026_biomedical_realistic"])
    members = [k for g in PATHOGEN_GROUPS.values() for k in g]
    assert sorted(members) == sorted(run.pathogens)
    assert sorted(BACTERIAL + (TRICH,)) == sorted(CURABLE) and PATHOGEN_GROUPS["p_bacterial"] == BACTERIAL
    for prof, pool in scenarios:
        for s in ("none", "ideal_2026_biomedical_realistic"):
            m = run.metrics(Cell(prof, pool, "2026", s), 5)
            escape = {g: 1 - m[g] for g in PATHOGEN_GROUPS}
            np.testing.assert_allclose(1 - m["p_any"], np.prod([escape[g] for g in PATHOGEN_GROUPS], axis=0))
            np.testing.assert_allclose(1 - m["p_any_ex_hpv"], np.prod([escape[g] for g in PATHOGEN_GROUPS if g != "p_hpv"], axis=0))
            np.testing.assert_allclose(1 - m["p_any_ex_hpv_trich"], np.prod([escape[g] for g in PATHOGEN_GROUPS if g not in ("p_hpv", "p_trich")], axis=0))
            np.testing.assert_allclose(1 - m["p_curable"], escape["p_bacterial"] * escape["p_trich"])
            np.testing.assert_allclose(m["p_herpes"], m["annual_hsv2"])
            np.testing.assert_allclose(m["p_trich"], m["annual_trichomoniasis"])
            assert (m["p_trich"] > 0).all() == (pool == "msw")       # anal and oral sex do not pass it on
            np.testing.assert_allclose(m["untreated_days"], sum(m[f"untreated_days_{k}"] for k in CURABLE))


def test_baseline_includes_known_positive_partners(ds):
    """The no-prevention baseline has no status conversation, so diagnosed partners with HSV-2 or
    HBV count: HSV-2 risk is higher than under 2026 bio (which only drops condoms, absent in both).
    Curable infections and HIV (always disclosed) are unaffected."""
    sc = [("receptive_vaginal", "msw")]
    kw = dict(eras=["2026"], scenarios=sc, strategies=["none", "ideal_2026_biomedical_perfect"])
    run = Model(ds, Options(n_draws=2000)).run(**kw)
    ref = Model(ds, Options(n_draws=2000, status_disclosure="always")).run(**kw)
    c = Cell("receptive_vaginal", "msw", "2026", "none")
    none, none_ref = run.metrics(c, 5), ref.metrics(c, 5)
    bio = run.metrics(Cell("receptive_vaginal", "msw", "2026", "ideal_2026_biomedical_perfect"), 5)
    assert np.median(none["annual_hsv2"] / bio["annual_hsv2"]) > 1.05
    assert np.median(none["annual_hbv"] / none_ref["annual_hbv"]) > 1.05
    for k in ("chlamydia", "hiv"):
        np.testing.assert_allclose(none[f"annual_{k}"], none_ref[f"annual_{k}"])


def test_hsv2_serology_correction(ds):
    """HSV-2 seroprevalence is corrected for assay error within the never-diagnosed group, and
    unaware partners get the HSV-2 infectivity multiplier (< 1)."""
    m = Model(ds, Options(n_draws=4000))
    g = m.draws.get
    obs = g("prevalence", "hsv2", "2016", "wsm")
    undx = g("undiagnosed_fraction", "hsv2", "2016", "wsm")
    fp = 1 - g("serology_specificity", "hsv2", "2016", "wsm")
    sens = g("serology_sensitivity", "hsv2", "2016", "wsm")
    expected = (obs - fp) / (sens - fp) - obs * (1 - undx)
    np.testing.assert_allclose(m.partner_prevalence("hsv2", "2016", "wsm"), expected)
    np.testing.assert_allclose(m.diagnosed_partner_prevalence("hsv2", "2016", "wsm"),
                               obs * (1 - undx) * g("diagnosed_relative_transmission", "hsv2"))
    assert np.median(g("undiagnosed_infectivity_multiplier", "hsv2")) < 1
    # other pathogens are uncorrected
    np.testing.assert_allclose(m.partner_prevalence("chlamydia", "2016", "wsm"),
                               g("prevalence", "chlamydia", "2016", "wsm") * g("undiagnosed_fraction", "chlamydia", "2016", "wsm"))


def _bare(ds):
    """A disclosing strategy with no interventions at all."""
    return ds.with_strategies({"bare": dict(base="ideal_1996_perfect", condoms={"vaginal": "none", "anal": "none", "oral": "none", "barrier": "none"})})


def test_fractional_acts_are_per_encounter(ds):
    """An act on a fraction r of encounters contributes escape 1 - r*a per encounter, not (1-a)^r.
    With exactly one encounter per partnership the per-partner risk has a closed form."""
    m = Model(_bare(ds), Options(n_draws=500, acts="uncertainty", overrides={"acts_per_partnership": 1.0}))
    g = m.draws.get
    pi = m.partner_prevalence("chlamydia", "2016", "msw")
    main, groups = m.profile_acts("receptive_vaginal", "msw")
    a = {act: g("per_act", "chlamydia", act=act) for act in list(main) + [x for _, acts in groups for x in acts]}
    expected = np.zeros(500)
    import itertools
    for mask in itertools.product((0, 1), repeat=len(groups)):
        w, escape = np.ones(500), np.ones(500)
        for act, r in main.items():
            escape = escape * (1 - r * a[act])
        for on, (p_inc, acts) in zip(mask, groups):
            w = w * (p_inc if on else 1 - p_inc)
            if on:
                for act, r in acts.items():
                    escape = escape * (1 - r * a[act])
        expected += w * (1 - escape)
    np.testing.assert_allclose(m.per_partner_risk("chlamydia", "2016", "receptive_vaginal", "msw", "bare"),
                               pi * expected, rtol=1e-9)


def test_untreated_days_follow_the_exposure_site(ds):
    """Untreated days are the site-share-weighted average of each exposure site's own value, and the
    sites differ (pharyngeal gonorrhea is mostly asymptomatic and lasts longest; urethral is mostly
    symptomatic), so the weighting matters. Site shares sum to 1."""
    model = Model(ds, Options(n_draws=1000))
    run = model.run(eras=["2026"], strategies=["none"], scenarios=[("receptive_anal", "msm"), ("insertive_anal", "msm")])
    k = run.pathogens.index("gonorrhea")
    by_site = {s: model.untreated_days("gonorrhea", "2026", "m", None, {s: np.ones(1000)}) for s in ("urethral", "rectal", "pharyngeal")}
    assert np.median(by_site["pharyngeal"]) > 1.5 * np.median(by_site["urethral"])
    for profile in ("receptive_anal", "insertive_anal"):
        res = run.results[Cell(profile, "msm", "2026", "none")]
        shares = res.site_share["gonorrhea"]
        np.testing.assert_allclose(sum(shares.values()), 1.0)
        np.testing.assert_allclose(res.days[k], sum(sh * by_site[site] for site, sh in shares.items()), rtol=1e-9)


def test_ties_count_as_half():
    x = np.array([1.0, 2.0, 3.0])
    assert analysis.p_lower(x, x) == 0.5
    assert analysis.tie_share(x, x) == 1.0
    assert analysis.p_lower(x, x + 1) == 1.0


def test_options_rejects_unknown_values():
    with pytest.raises(ValueError):
        Options(vaccines="per-act")
    with pytest.raises(ValueError):
        Options(status_disclosure="never")


def test_validate_rejects_inconsistent_lognormal(ds):
    import copy
    bad = copy.deepcopy(ds)
    i = bad.match("acts_per_partnership")
    bad.rows[i] = dict(bad.rows[i], low="1")
    assert any("inconsistent" in e for e in bad.validate())
    assert ds.validate() == []


def test_inverse_gamma_rows(ds):
    """A duration whose clearance rate is Gamma: the sampled quantiles match the row (median,
    2.5th and 97.5th percentiles), and an inconsistent `low` is rejected."""
    import copy
    from safer.data import _inverse_cdf
    # No dataset row uses the distribution since v0.22 (men's chlamydia duration moved to CDC's value),
    # so test it on Lewis 2017's estimate, the row that used to: median 2.84 y (95% CrI 0.87-18.79).
    i = next(j for j, r in enumerate(ds.rows) if r["param_id"] == "untreated_duration_years" and r["pathogen"] == "chlamydia" and r["host"] == "m")
    row = dict(ds.rows[i], dist="inverse_gamma", low="0.87", mode="2.84", high="18.79")
    q = _inverse_cdf(row, np.array([0.025, 0.5, 0.975]))
    assert np.allclose(q, [0.87, 2.84, 18.79], rtol=0.1)
    good, bad = copy.deepcopy(ds), copy.deepcopy(ds)
    good.rows[i] = row
    bad.rows[i] = dict(row, low=str(0.87 / 3))
    assert not any("inverse_gamma low" in e for e in good.validate())
    assert any("inverse_gamma low" in e for e in bad.validate())


def test_every_dataset_row_is_consulted(ds):
    """No row is dead: every dataset row is reached by some supported configuration. A row that
    only an omitted lookup key could reach would show up here."""
    variants = {"lena": dict(base="ideal_2026_biomedical_perfect", prep="lenacapavir")}
    used = set()
    models = [Model(ds, Options(n_draws=4)), Model(ds.with_strategies(variants), Options(n_draws=4)),
              Model(ds, Options(n_draws=4, vaccines="per_act", hpv_prior_exposure=True)),
              *[Model(ds, Options(n_draws=4, hpv_prior_exposure=True, overrides={"focal_age_at_hpv_vaccination": a}))
                for a in (15, 35)]]
    for m in models:
        m.run()
        used |= set(m.draws.used)
        used |= {m.ds.match("acts_per_partnership")}
    # rows in group "network" are read by the network model: every system and era, plus the ongoing-partner calculation
    net = Network(ds, NetOptions(n_draws=4))
    for system in net.net["systems"]:
        for era in net.net["eras"]:
            eq = net.solve(system, era)
    eq.ongoing_partner("chlamydia", "women", "annual", "p2", "annual")
    # the scenario model, on the same network: a named partner known to have herpes, on therapy, and HIV, on treatment; what a
    # suppressed partner passes on has a row for men with male partners and one for everyone else
    partner = Person("partner", Prevention(condoms="realistic"), side="men", status=Status(hsv2="positive_suppressive", hiv="on_treatment"))
    for system, side, often in (("het", "women", "established"), ("msm", "men", "main")):
        ScenarioRun(net).risk(Scenario(f"rows {system}", "", system, (Person("you", "unscreened", side=side), partner),
                                       (Partnership("you", "partner", often, "none", "years"),), tell=False))
    # people who notify each other: the chances, for a main and a casual partner, and the delays, which the simulation alone reads and doesn't draw
    notifying = ScenarioRun(net)
    notices_for(notifying, Scenario("rows notifying", "", "msm", (Person("you", "unscreened"), Person("main", "unscreened"), Person("casual", "unscreened")),
                                   (Partnership("you", "main", "main"), Partnership("you", "casual", "casual")), tell=Notification("usual")))
    delays = [tuple(float(ds.rows[ds.match(name)][x]) for x in ("low", "mode", "high")) for name in ("days_to_notice", "days_notice_to_seen", "days_test_to_treatment")]
    assert [tuple(x) for x in sim.notification_delays(notifying)] == delays
    used |= set(net.model.draws.used)
    # established partners alongside new ones (v0.36, off by default)
    net = Network(ds, NetOptions(n_draws=4, overlap=True))
    for system in ("het", "wsw"):
        net.solve(system, "2026")
    used |= set(net.model.draws.used)
    # without the encounter rules (the model before v0.28) every new partnership draws on acts_per_partnership
    net = Network(ds, NetOptions(n_draws=4, budget=False, ongoing=False))
    for system in net.net["systems"]:
        net.solve(system, "2026")
    used |= set(net.model.draws.used)
    # validation targets (group "validation") are read by the notebook, not the model
    unused = sorted(ds.row_label(i) for i in range(len(ds.rows)) if i not in used and ds.rows[i]["group"] != "validation")
    assert unused == [], unused


def test_adherence_levels(ds):
    """Each ideal expands into perfect and realistic strategies; realistic has at least the risk of
    perfect for every pathogen, strictly more where condoms or PrEP matter; msm realistic condoms
    use the msm rows."""
    st = ds.config["strategies"]
    assert st["ideal_2016_perfect"]["condoms"] == {"vaginal": "always", "anal": "always", "oral": "none", "barrier": "none"}
    assert st["ideal_2016_realistic"]["condoms"]["vaginal"] == "realistic"
    assert st["ideal_2026_biomedical_perfect"]["prep"] == "oral_high_adherence"
    assert st["ideal_2026_biomedical_realistic"]["prep"] == "oral_typical"
    assert st["none"]["vaccines"] == "cohort" and "adherence" in st["none"]
    m = Model(ds, Options(n_draws=500))
    for k in m.pathogens:
        p = m.per_partner_risk(k, "2016", "receptive_anal", "msm", "ideal_msm_2016_perfect")
        r = m.per_partner_risk(k, "2016", "receptive_anal", "msm", "ideal_msm_2016_realistic")
        assert np.all(r >= p - 1e-12), k
    assert np.median(m.per_partner_risk("hiv", "2016", "receptive_anal", "msm", "ideal_msm_2016_realistic")) > \
        2 * np.median(m.per_partner_risk("hiv", "2016", "receptive_anal", "msm", "ideal_msm_2016_perfect"))
    g = m.draws.get
    assert np.median(g("condom_use_prob_realistic", "all", "2016", "msm", act="anal")) != \
        np.median(g("condom_use_prob_realistic", "all", "2016", "msw", act="anal"))


def test_cohort_vaccination_in_baseline(ds):
    """The baseline's vaccine protection is coverage x efficacy; chosen vaccines give full efficacy."""
    m = Model(ds, Options(n_draws=300))
    g = m.draws.get
    cov = g("vaccination_coverage", "hbv", "2026")
    ve = g("vaccine_efficacy", "hbv", "2026")
    np.testing.assert_allclose(m.vaccine_effect("hbv", "2026", "m", "none"), cov * ve)
    np.testing.assert_allclose(m.vaccine_effect("hbv", "2026", "m", "ideal_2016_perfect"), ve)
    assert np.all(m.vaccine_effect("hbv", "1996", "m", "ideal_1996_perfect") == 0)
    assert np.all(m.vaccine_effect("hbv", "2006", "f", "ideal_2006_perfect") > 0)


def test_syphilis_prevalence_is_incidence_times_untreated_time(ds):
    """Infectious prevalence = diagnoses x infections per diagnosis x expected untreated time, with the
    untreated-duration draw that also sets untreated days; MSM use their own rows."""
    m = Model(ds, Options(n_draws=300))
    g = m.draws.get
    d, p, t = g("untreated_duration_years", "syphilis") * 365, g("p_symptomatic", "syphilis"), g("days_to_treatment_if_symptomatic")
    untreated = d * (1 - p * np.exp(-t / d)) / 365
    for pool in ("msm", "wsm"):
        inc = g("syphilis_diagnosis_rate_per_100k", "syphilis", "2026", pool) / 1e5 * g("syphilis_infections_per_diagnosis", "syphilis", "2026", pool)
        np.testing.assert_allclose(m.syphilis_incidence("2026", pool), inc)
        np.testing.assert_allclose(m.partner_prevalence("syphilis", "2026", pool), inc * untreated)
    assert np.median(g("syphilis_infections_per_diagnosis", "syphilis", "2026", "msm")) < np.median(g("syphilis_infections_per_diagnosis", "syphilis", "2026", "wsm"))


def test_decompose_factors_multiply_to_total(ds):
    run = Model(ds, Options(n_draws=400)).run(eras=["1996", "2026"], strategies=["ideal_msm_1996_perfect", "ideal_2026_biomedical_perfect"],
                                              scenarios=[("receptive_anal", "msm")])
    d = analysis.decompose(run, "receptive_anal", "msm", ("ideal_msm_1996_perfect", "1996"), ("ideal_2026_biomedical_perfect", "2026"), "qaly", 5)
    f = d.set_index("factor")
    # the three factors' per-draw contributions sum exactly to the total; medians of exp() are only approximately multiplicative
    assert set(f.index) == {"partner pool era", "harm rows era", "strategy", "total"}
    assert abs(sum(f.loc[k, "share_of_log_change"] for k in ("partner pool era", "harm rows era", "strategy")) - 1) < 0.15
    # the harm-row factor is the era change in HIV QALYs per infection (and test sensitivity), ~0.4 for MSM
    assert 0.3 < f.loc["harm rows era", "effect_median"] < 0.55


def test_metrics_cache_and_qaly_era(ds):
    run = Model(ds, Options(n_draws=200)).run(eras=["1996", "2026"], strategies=["none"], scenarios=[("receptive_anal", "msm")])
    c = run.cell("receptive_anal", "1996", "none", "msm")
    a = run.metrics(c, 5)
    assert run.metrics(c, 5) is a
    b = run.metrics(c, 5, qaly_era="2026")
    assert np.median(b["qaly"]) < np.median(a["qaly"])          # 2026 HIV QALYs per infection are lower
    np.testing.assert_allclose(b["infections"], a["infections"])


def test_sensitivity_constant_output(ds):
    run = Model(ds, Options(n_draws=100)).run(eras=["2026"], strategies=["none"], scenarios=[("receptive_vaginal", "msw")])
    assert analysis.sensitivity(run, np.ones(100)).empty


def test_comonotonic_eras_share_rank_order(ds):
    m = Model(ds, Options(n_draws=300))
    a = m.draws.get("prevalence", "hiv", "2016", "msm")
    b = m.draws.get("prevalence", "hiv", "2026", "msm")
    assert np.array_equal(np.argsort(a), np.argsort(b))
    mi = Model(ds, Options(n_draws=300, era_coupling="independent"))
    assert not np.array_equal(np.argsort(mi.draws.get("prevalence", "hiv", "2016", "msm")),
                              np.argsort(mi.draws.get("prevalence", "hiv", "2026", "msm")))


def test_regression_against_pre_refactor_fixture(ds):
    """per_partner_risk and untreated days match a stored fixture (seed 11, 64 draws), so a refactor
    cannot silently move them. The fixture was regenerated at v0.14 (re-sourced chlamydia and
    gonorrhea durations moved untreated days) and at v0.16 (syphilis per-act transmission derived
    from per-partnership data, and receptive anal chlamydia extrapolated from vaginal transmission,
    moved those two pathogens' per-partner risk; nothing else), and at v0.18 (HSV-2 per-act
    transmission, the gonorrhea male-to-female range, condom effectiveness against chlamydia and
    gonorrhea, MSM anal 9v HPV prevalence and MSM realistic condom use, which moves every pathogen
    in the MSM realistic-adherence cells), and at v0.22 (syphilis prevalence from incidence, with
    NHBS diagnoses for MSM; measured durations for genital gonorrhea, men's chlamydia and rectal
    chlamydia; measured MSM urethral prevalence; gonorrhea prevalence by sex for heterosexual
    partners: these move syphilis, chlamydia and gonorrhea risk and untreated days, nothing else),
    and at v0.23 (the share of rectal chlamydia and gonorrhea, and of urethral chlamydia among MSM,
    that is symptomatic: untreated days for those two infections move, per-partner risk does not),
    and at v0.25 (oral PrEP acts on hepatitis B: HBV per-partner risk moves in the six strategies with
    oral PrEP, nothing else), and at v0.30 (urethral chlamydia among MSM takes the duration measured
    at their other sites: untreated days for chlamydia move in the MSM pool, nothing else), and at v0.31
    (condom effectiveness: HSV-2 revised to one value for both sexes, and the other infections converted to per
    act over the encounters of the studies that measured it: per-partner risk moves in the strategies with condoms, and untreated days
    there by a little, because condoms change the share of infections acquired by oral sex), and at v0.32 (how long trichomoniasis
    lasts untreated: its untreated days move, per-partner risk does not), and at v0.35 (trichomoniasis transmission per act,
    derived from two studies of couples: its per-partner risk moves in all 16 heterosexual and WSW cells, by up to 55%
    downward, and untreated days do not move), and at v0.39 (HPV transmission per act, derived from couples in the
    HITCH cohort in place of a guess: per-partner risk of both HPV pathogens falls to 9-17% of its earlier value in all
    40 cells, and nothing else moves), and at v0.40 (HPV transmission per act of anal sex, derived from a cohort of
    young men in place of the vaginal value: per-partner risk of both HPV pathogens moves in all 40 cells, 4.3-6.5 times
    up for receptive anal sex and to 0.73-0.89 for insertive, and nothing else moves), and at v0.44 (only a share of
    people's routine tests look for trichomoniasis: its untreated days per infection rise in the 30 cells with routine
    testing, 1.1-4.2 times, and nothing else moves), and at v0.45 (the 2026 ideals ask for the trichomoniasis test at every
    routine test: its untreated days go back to their v0.43 values in the 2026 ideals' cells, and nothing else moves),
    and at v0.52 (chlamydia transmission per act of vaginal sex, derived from the fit that also gives this dataset's
    number of acts: its per-partner risk falls to 0.59-0.86 of its earlier value in the 16 heterosexual cells, untreated
    days do not move, and nothing else moves, the 24 MSM cells included, because the anal rows were left alone).
    Regenerate it only for a deliberate model or data change, and say so in the commit."""
    import json, pathlib
    fx = json.load(open(pathlib.Path(__file__).parent / "fixtures" / "risk_regression_v0.25.json"))
    run = Model(ds, Options(n_draws=fx["n_draws"], seed=fx["seed"])).run(eras=["2016", "2026"], native_only=True)
    assert run.pathogens == fx["pathogens"]
    for key, vals in fx["cells"].items():
        c = Cell(*key.split("|"))
        r = run.results[c]
        np.testing.assert_allclose(r.p_partner, np.array(vals["p_partner"]), rtol=1e-6, atol=1e-12, err_msg=key)
        np.testing.assert_allclose(r.days, np.array(vals["days"]), rtol=1e-6, atol=1e-6, err_msg=key)


def test_only_some_routine_tests_look_for_trichomoniasis(ds):
    """A routine test looks for trichomoniasis only for a share of the people who test (v0.44, `trich_test_share`,
    a fixed trait of the person): untreated days are that share tested on schedule and the rest never tested for
    it, unless they ask (`asked`, a strategy's `trich_test_interval_days`). Other infections are untouched."""
    m, k, site = Model(ds, Options(n_draws=400)), "trichomoniasis", "cervicovaginal"
    nh = m._natural_history_at(k, "2026", "f", site)
    quarterly, yearly, never = (expected_untreated_days(*nh, i) for i in (91, 365, None))
    c = m.test_share(k, "2026", "f")
    assert ((0 < c) & (c < 1)).all() and np.median(c) > np.median(m.test_share(k, "2026", "m")) > np.median(m.test_share(k, "1996", "m"))
    np.testing.assert_allclose(m.untreated_days(k, "2026", "f", 91), c * quarterly + (1 - c) * never)
    np.testing.assert_allclose(m.untreated_days(k, "2026", "f", None), never)
    np.testing.assert_allclose(m.untreated_days(k, "2026", "f", 91, asked=365), c * quarterly + (1 - c) * yearly)
    np.testing.assert_allclose(m.untreated_days(k, "2026", "f", 91, asked=91), quarterly)
    np.testing.assert_allclose(m.untreated_days(k, "2026", "f", None, asked=365), yearly)
    for share, want in ((1.0, quarterly), (0.0, never)):          # every routine test, and none
        fixed = Model(ds, Options(n_draws=400, overrides={"trich_test_share": share}))
        np.testing.assert_allclose(fixed.untreated_days(k, "2026", "f", 91), want)
    for other in ("chlamydia", "gonorrhea", "syphilis"):
        assert m.test_share(other, "2026", "f") is None
        np.testing.assert_allclose(m.untreated_days(other, "2026", "f", 91, asked=365),
                                   expected_untreated_days(*m._natural_history_at(other, "2026", "f", site), 91))
    # the 2026 ideals ask for the test at every routine test (v0.45); no earlier ideal asks. Asking less often, or not at
    # all, means more days with untreated trichomoniasis and the same risk of everything
    bio = "ideal_2026_biomedical_perfect"
    assert all(m.asked_interval(s) == (st["testing_interval_days"] if s.startswith("ideal_2026") else None)
               for s, st in m.cfg["strategies"].items())
    var = ds.with_strategies({"bio_tv": dict(base=bio, trich_test_interval_days=365), "bio_panel": dict(base=bio, trich_test_interval_days=None)})
    assert var.validate() == []
    mv = Model(var, Options(n_draws=400))
    assert mv.asked_interval("bio_tv") == 365 and mv.asked_interval("bio_panel") is None
    cells = [Cell("receptive_vaginal", "msw", "2026", s) for s in (bio, "bio_tv", "bio_panel")]
    run = mv.run(cells=cells)
    base, yearly_, panel = (run.metrics(cell, 5) for cell in cells)
    for more, fewer in ((yearly_, base), (panel, yearly_)):
        assert np.all(more["untreated_days_trichomoniasis"] > fewer["untreated_days_trichomoniasis"])
        assert np.all(more["qaly_duration_scaled"] > fewer["qaly_duration_scaled"])
        for same in ("p_any", "p_trich", "qaly", "untreated_days_chlamydia"):
            np.testing.assert_allclose(more[same], fewer[same])
    bad = ds.with_strategies({"bio_tv": dict(base=bio, trich_test_interval_days=-1)})
    assert any("trich_test_interval_days" in e for e in bad.validate())


def test_detection_probability_matches_untreated_days():
    """E[untreated days] = D (1 - P(detected)) for the same inputs, and detection rises with screening."""
    from safer.model import detection_probability
    D, psym, t, sens = np.array([200.0, 60.0]), np.array([0.2, 0.6]), 10.0, np.array([0.9, 0.9])
    for I in (None, 90.0, 365.0):
        days = expected_untreated_days(D, psym, t, sens, I)
        det = detection_probability(D, psym, t, sens, I)
        np.testing.assert_allclose(days, D * (1 - det))
    assert np.all(detection_probability(D, psym, t, sens, 90.0) > detection_probability(D, psym, t, sens, 365.0))
    assert np.all(detection_probability(D, psym, t, sens, 365.0) > detection_probability(D, psym, t, sens, None))


def test_match_specificity_and_ties(ds):
    """The most specific row wins; a query that two equally specific rows cover raises."""
    i = ds.match("prevalence", "gonorrhea", "2026", "msm", act="anal_insertive")
    assert ds.rows[i]["population"] == "msm" and "anal_insertive" in ds.rows[i]["act"]
    j = ds.match("prevalence", "chlamydia", "2026", "msw")
    assert ds.rows[j]["population"] == "all"
    j = ds.match("prevalence", "gonorrhea", "2026", "msw")           # by sex since v0.22
    assert ds.rows[j]["population"] == "msw"
    import copy
    bad = copy.deepcopy(ds)
    k = bad.match("prep_efficacy_oral_typical", "hiv", act="anal_receptive")
    bad.rows.append(dict(bad.rows[k], act="all", era="2026"))       # era-specific vs act-specific: equally specific
    bad._by_param["prep_efficacy_oral_typical"].append(len(bad.rows) - 1)
    with pytest.raises(LookupError):
        bad.match("prep_efficacy_oral_typical", "hiv", "2026", act="anal_receptive")


def test_validate_rejects_bad_config(ds):
    import copy
    bad = copy.deepcopy(ds)
    bad.config["strategies"]["ideal_2016_perfect"]["prep"] = "oral_magic"
    bad.config["strategies"]["ideal_2016_perfect"]["condoms"]["oral"] = "sometimes"
    bad.config["strategies"]["none"]["vaccines"] = "all"
    bad.config["exposure_sites"]["rectal"] = []
    errs = bad.validate()
    assert any("oral_magic" in e for e in errs) and any("sometimes" in e for e in errs)
    assert any("vaccines" in e for e in errs) and any("exposure_sites" in e for e in errs)
    bad2 = copy.deepcopy(ds)
    i = bad2.match("per_act", "hiv", act="anal_receptive")
    bad2.rows[i] = dict(bad2.rows[i], sources="", basis="measured")
    assert any("needs a source" in e for e in bad2.validate())
    bad3 = copy.deepcopy(ds)
    i = bad3.match("prep_efficacy_lenacapavir", "hbv", "2026")
    bad3.rows[i] = dict(bad3.rows[i], pathogen="hcv")
    assert any("prep_efficacy_lenacapavir: no hbv row" in e for e in bad3.validate())


def test_subgroup_pool(ds):
    """The wsw pool takes wsm's prevalence rows times its ratio row, and may not carry rows of
    its own for an inherited parameter."""
    import copy
    m = Model(ds, Options(n_draws=200))
    for k in ("chlamydia", "hpv9v", "syphilis", "hsv2"):
        ratio = m.draws.get("subgroup_prevalence_ratio", k, "2016", "wsw")
        np.testing.assert_allclose(m.observed_prevalence(k, "2016", "wsw"),
                                   np.clip(m.observed_prevalence(k, "2016", "wsm") * ratio, 0, 1))
    assert ds.match("screened_share", era="2016", population="wsw") == ds.match("screened_share", era="2016", population="wsm")
    bad = copy.deepcopy(ds)
    i = bad.match("prevalence", "hpv9v", "2016", "wsm")
    bad.rows.append(dict(bad.rows[i], population="wsw"))
    bad._by_param["prevalence"].append(len(bad.rows) - 1)
    assert any("wsw" in e and "prevalence" in e for e in bad.validate())


def test_overrides_replace_every_row(ds):
    m = Model(ds, Options(n_draws=50, overrides={"p_partnership_includes_oral": 0.0}))
    for pool in ("msw", "msm"):
        np.testing.assert_array_equal(m.draws.get("p_partnership_includes_oral", population=pool), 0.0)
    assert "p_partnership_includes_oral" not in {ds.rows[i]["param_id"] for i in m.draws.used}


def test_min_acts_floor_and_quadrature_vs_brute_force(ds):
    """The quadrature over encounters per partnership matches a brute-force lognormal sample with
    the same floor, and raising the floor raises risk."""
    from scipy import stats
    m = Model(ds, Options(n_draws=300))
    i = ds.match("acts_per_partnership")
    from safer.data import lognormal_params
    mu, sigma = lognormal_params(ds.rows[i])
    rng = np.random.default_rng(0)
    n = np.maximum(np.exp(mu + sigma * rng.standard_normal(200_000)), 1.0)
    for a in (0.001, 0.05, 0.5):
        quad = float((-np.expm1(np.log1p(-a) * m.n_nodes) @ m.n_weights)[0])
        brute = float(np.mean(-np.expm1(np.log1p(-a) * n)))
        assert abs(quad - brute) / brute < 0.01, (a, quad, brute)
    m2 = Model(ds, Options(n_draws=300, min_acts=2.0))
    r1 = m.per_partner_risk("chlamydia", "2026", "receptive_vaginal", "msw", "none")
    r2 = m2.per_partner_risk("chlamydia", "2026", "receptive_vaginal", "msw", "none")
    assert np.all(r2 >= r1) and np.median(r2) > np.median(r1)


def test_doxypep_acts_only_at_exposed_site(ds):
    """DoxyPEP lowers bacterial-STI risk, including at the cervicovaginal site (extrapolated row),
    and leaves viral STIs untouched. Removing doxyPEP from bio restores the no-doxy risk."""
    var = ds.with_strategies({"nodoxy": dict(base="ideal_2026_biomedical_perfect", doxypep=False)})
    m = Model(var, Options(n_draws=400))
    for prof, pool in (("receptive_vaginal", "msw"), ("receptive_anal", "msm")):
        for k in ("chlamydia", "gonorrhea", "syphilis"):
            with_ = m.per_partner_risk(k, "2026", prof, pool, "ideal_2026_biomedical_perfect")
            without = m.per_partner_risk(k, "2026", prof, pool, "nodoxy")
            assert np.all(with_ <= without + 1e-15) and np.median(with_) < np.median(without), (prof, k)
        for k in ("hsv2", "hpv9v", "hbv", "hiv"):
            np.testing.assert_allclose(m.per_partner_risk(k, "2026", prof, pool, "ideal_2026_biomedical_perfect"),
                                       m.per_partner_risk(k, "2026", prof, pool, "nodoxy"))


def test_lenacapavir_and_with_strategies(ds):
    var = ds.with_strategies({"lena": dict(base="ideal_2026_biomedical_perfect", prep="lenacapavir")})
    assert var.config["strategies"]["lena"]["base"] == "ideal_2026_biomedical"
    m = Model(var, Options(n_draws=400))
    lena = m.per_partner_risk("hiv", "2026", "receptive_anal", "msm", "lena")
    oral = m.per_partner_risk("hiv", "2026", "receptive_anal", "msm", "ideal_2026_biomedical_perfect")
    assert np.median(lena) < np.median(oral)
    assert "lenacapavir" in m.anachronisms("lena", "2016")


def test_mc_error_and_plots_smoke(ds):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from safer import plots
    x = np.random.default_rng(1).lognormal(size=5000)
    se = analysis.mc_error(x)
    assert 0 < se < 0.1
    run = Model(ds, Options(n_draws=200)).run(eras=["2026"], scenarios=[("receptive_vaginal", "msw")])
    summ = run.summary(partners=[5])
    summ["label"] = summ.strategy
    fig, ax = plt.subplots()
    plots.forest(ax, summ, "qaly", log=True)
    plots.forest(ax, summ, "untreated_days", log=True)        # has zeros for untested strategies
    cells = {s: run.cell("receptive_vaginal", "2026", s, "msw") for s in ("none", "ideal_2026_biomedical_perfect")}
    fig, ax = plt.subplots()
    plots.curves(ax, run, cells, "qaly", partners=np.array([1, 5]))
    fig, ax = plt.subplots()
    plots.p_better(ax, analysis.p_better_matrix(run, cells, "qaly", 5))
    fig, ax = plt.subplots()
    plots.tornado(ax, analysis.sensitivity(run, run.metrics(cells["none"], 5)["qaly"], top=5))
    plt.close("all")


def test_interval_rows_plot():
    """`plots.ci_rows` draws a median and 90% interval per row from draws or from a ready-made
    `Interval`, several dots to a row, and marks a zero on a log axis; `plots.mi` formats the same summary."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from safer import plots

    draws = np.linspace(0.5, 2.0, 101)
    assert plots.mi(draws) == "1.25 (0.575–1.93)"
    assert plots.mi(draws / 10, pct=True, digits=0) == "12% (6%–19%)"
    assert tuple(plots.Interval(1, 2, 3)) == (1.0, 2.0, 3.0)
    fig, ax = plt.subplots()
    plots.ci_rows(ax, [("from draws", draws, plots.SLOTS[0], False),
                       ("two dots", [(plots.Interval(0.4, 0.8, 1.6), plots.SLOTS[1], True), (draws, plots.SLOTS[1], False)]),
                       ("zero", np.zeros(5), plots.SLOTS[2], False)], band=(0.5, 2))
    assert [t.get_text() for t in ax.get_yticklabels()] == ["from draws", "two dots", "zero"]   # first item on the top row
    assert list(ax.get_yticks()) == [2, 1, 0]
    assert ax.get_xscale() == "log"
    legend = plots.dot_legend([("a", plots.SLOTS[0], False), ("b", plots.SLOTS[0], True)], ax=ax)
    assert [t.get_text() for t in legend.get_texts()] == ["a", "b"]
    fig, ax = plt.subplots()
    plots.ratio_axis(ax, 10 ** -1.2, 10 ** 1.2, 3, plots.SLOTS[3], "new\nlower", plots.SLOTS[2], "old\nlower")
    assert np.allclose(ax.get_xlim(), (10 ** -1.2, 10 ** 1.2))
    assert [t.get_text() for t in ax.get_xticklabels()] == ["÷10", "÷3", "same", "×3", "×10"]
    assert [t.get_text() for t in ax.texts] == ["new\nlower", "old\nlower"]
    plt.close("all")


def test_condom_effectiveness_is_per_act(ds):
    """One measured per-use failure rate serves every infection but HSV-2, and is applied to each act as it stands."""
    m = Model(ds, Options(n_draws=400))
    assert all("per act" in r["units"] for r in ds.rows if r["param_id"] == "condom_effectiveness")
    e = m.condom_act_effectiveness("gonorrhea", "vaginal_receptive")
    for k, act in (("hiv", "anal_receptive"), ("hpv9v", "vaginal_insertive"), ("syphilis", "vaginal_receptive"), ("hbv", "anal_insertive")):
        np.testing.assert_array_equal(e, m.condom_act_effectiveness(k, act))
    assert not np.array_equal(e, m.condom_act_effectiveness("hsv2", "vaginal_receptive"))
    use, none = (m.per_act_prob("chlamydia", "2016", "msw", s, "vaginal_receptive", 1.0) for s in ("ideal_1996_perfect", "none"))
    np.testing.assert_allclose(use, none * (1 - e))


def test_condom_study_prediction_matches_brute_force(ds):
    """A study's predicted risk ratio against a simulation of the people in it: always-users, some of whom
    misreport, against a comparison group, each with their own number of acts with an infected partner."""
    m = Model(ds, Options(n_draws=1))
    cs = CondomStudies(m)
    st = ds.config["condom_studies"]["studies"]["pazbailey2005_gonorrhea"]
    spec = lambda key, r: _pert(m, f"pazbailey2005_gonorrhea|{key}", r)[0]
    n1, n0, u_c = spec("encounters", st["encounters"]), spec("comparison_encounters", st["comparison_encounters"]), spec("comparison_unprotected", st["comparison_unprotected"])
    a, f = m.draws.get("per_act", "gonorrhea", act="vaginal_receptive")[0], 1 - m.condom_act_effectiveness("gonorrhea", "vaginal_receptive")[0]
    rng, N = np.random.default_rng(0), 400_000
    _, sigma = lognormal_params(ds.rows[ds.match("acts_per_partnership")])
    def infected(median, unprotected):
        n = np.maximum(median * np.exp(sigma * rng.standard_normal(N)), 1.0)
        return np.mean(rng.random(N) < 1 - (1 - a * (unprotected + (1 - unprotected) * f)) ** n)
    lying = rng.random(N) < cs.s[0]
    ratio = infected(n1, np.where(lying, cs.u_s[0], 0.0)) / infected(n0, u_c)
    np.testing.assert_allclose(cs.predicted["pazbailey2005_gonorrhea"][0], ratio, rtol=0.02)


def test_condom_inputs_reproduce_the_condom_studies(ds):
    """Nothing is fitted to these studies. The prediction should fall inside the observed 95% interval for every strong or fair
    study but one: Crosby 2003, a composite of three infections that has sat just at the edge of its interval since v0.35
    lowered trichomoniasis transmission per act (0.40 against a lower bound of 0.41; it was 0.43). Every interval still
    overlaps. Until v0.38 the study of HPV (Winer 2006) was a second miss: HPV transmission per act was a guess, and too high
    for it. v0.39 derives that input from couples in the HITCH cohort and adds the same cohort's condom result (Malagon 2021)."""
    m = Model(ds, Options(n_draws=2000))
    t = CondomStudies(m).table().set_index("study")
    assert set(t.index[t.grade == "strong"]) == {"warner2005", "weller2002", "smith2015", "malagon2021"}
    t = t[t.grade != "weak"]
    assert set(t.index[~t.within]) == {"crosby2003"} and t.overlap.all()
    # taking everyone's report at face value overstates what condoms should have done in the studies
    honest = CondomStudies(m, misreporting=False).table().set_index("study").loc[t.index]
    assert (honest.model < t.model).all() and honest.within.sum() < t.within.sum()
    # the failure rate the studies would need, starting from no view about it, includes the measured one
    q = failure_fit(m)
    assert q["low"] < np.mean(1 - m.condom_act_effectiveness("hiv", "vaginal_receptive")) < q["high"]


def test_row_descriptions_are_short_and_readable(ds):
    """Plain-language labels used on the sensitivity (tornado) charts fit without truncation and carry
    no raw identifiers."""
    for r in ds.rows:
        text = ds.describe(r)
        assert len(text) <= 80, text
        assert "_" not in text and ";" not in text, text


def test_condom_studies_left_out_are_in_the_log(ds):
    """Every study that is shown but not counted has an entry in EXCLUDED_REFERENCES.md saying why (the project owner's decision)."""
    log = (ds.root / "EXCLUDED_REFERENCES.md").read_text()
    weak = [st for st in ds.config["condom_studies"]["studies"].values() if grade(st) == "weak"]
    assert weak and all(f"`{st['source'].rstrip('+')}`" in log for st in weak)
    cited = set(re.findall(r"`([a-z]+[a-z0-9_]*[0-9][a-z0-9_]*)`", log))
    assert cited and cited <= set(ds.sources), cited - set(ds.sources)


def test_the_couple_studies_have_sources_roles_and_log_entries(ds):
    """couple_targets.yaml against the rules of docs/scenario_tests.md. It is only read: nothing here may compute a value of the model for a study."""
    targets = {t.id: t for t in load_targets(ds)}
    assert not any(t.provisional for t in targets.values())
    candidates = yaml.safe_load((ds.root / "data" / "couple_targets.yaml").read_text())["candidates"]
    log = (ds.root / "EXCLUDED_REFERENCES.md").read_text().split("\n## 8. ")[1]
    rows_rest_on = {s.rstrip("+") for r in ds.rows for s in r["sources"].split(";")}
    for c in candidates:
        read_from = {c["quotes_from"]} if "quotes_from" in c else set()
        assert read_from | {k.removeprefix("quotes_") for k in c if k.startswith("quotes_") and k != "quotes_from"} <= set(ds.sources), c["id"]
        roles = {k["role"] for k in c.get("comparisons", [])}
        assert read_from or not roles, c["id"]                                     # a study with a figure is a source
        if "test" in roles:                                                        # rule 8: a study that a row cites is no test
            assert not read_from & rows_rest_on, c["id"]
        if "listed" in roles:                                                      # rule 4
            assert f"`{c['quotes_from']}`" in log, c["id"]
        elif not roles and read_from:
            assert f"`{c['quotes_from']}`" in log, c["id"]
        elif not roles:
            names = re.findall(r"([A-Z][A-Za-z-]+) (?:19|20)\d\d", c["study"])
            assert names and all(name in log for name in names), c["id"]
        for k in c.get("comparisons", []):                                         # the figure is what its counts say
            n = (k["observed"].get("counts") or {})
            if k["kind"] == "B" and "infected" in n:
                assert k["observed"]["value"] == pytest.approx(n["infected"] / n.get("found_first", n.get("partners")), abs=6e-5), k["id"]
            if k["kind"] == "C" and "fewer_treated" in n:
                (a, m), (b, q) = n["fewer_treated"], n["more_treated"]
                assert k["observed"]["value"] == pytest.approx(a / m - b / q, abs=6e-5), k["id"]
            if "first_visit" in n:                                                 # chained: women leave when they are found infected
                missed = {who: np.prod([1 - n[v][who][0] / n[v][who][1] for v in ("first_visit", "second_visit")]) for who in ("fewer", "more")}
                assert k["observed"]["value"] == pytest.approx(missed["more"] - missed["fewer"], abs=6e-5), k["id"]
    # the number of comparisons by kind and role, as the document has them
    counts = Counter((t.kind, t.role) for t in targets.values())
    roles, studies = ("test", "consistency check", "listed"), len({t.study for t in targets.values() if t.role == "test"})
    text = (ds.root.parent / "docs" / "scenario_tests.md").read_text()
    for kind in "ABCDEF":
        row = re.search(rf"\n\| {kind}\. [^|]*\| (\d+) \| (\d+) \| (\d+) \|\n", text)
        assert row and tuple(map(int, row.groups())) == tuple(counts[kind, role] for role in roles), kind
    tests, checks, listed = (sum(counts[kind, role] for kind in "ABCDEF") for role in roles)
    assert f"There are {len(targets)} comparisons" in text and f"| All | {tests} | {checks} | {listed} |" in text and f"The {tests} tests come from {studies} studies" in text


def test_the_couple_studies_have_the_testing_and_notification_the_document_gives_them(ds):
    """The table "What each study gets" of docs/scenario_tests.md, cell by cell, against couple_targets.yaml: routine tests, notification before and during the study, and the repeats.
    And the figures of five studies' own papers, worked out again from the counts printed there. The file is only read."""
    text = (ds.root.parent / "docs" / "scenario_tests.md").read_text()
    situations = {c["id"]: c["situations"] for c in yaml.safe_load((ds.root / "data" / "couple_targets.yaml").read_text())["candidates"] if c.get("situations")}
    number, checked = lambda x: None if x.lower() in ("none", "no") else int(x.replace(",", "")), set()
    NOTIFIED = {"Tracing by law": dict(told=0.95, care=0.9), "African clinics": dict(told=0.53, care=0.25)}
    rows = [[cell.strip() for cell in line.strip("| ").split(" | ")] for line in text.split("**What each study gets.**")[1].split("\n\n")[1].splitlines()[2:]]
    for name, tests, before, during, again, _ in rows:
        ids = [next(i for i in situations if i.startswith(x)) for x in (f"{who.lower()}{year}" for who, year in re.findall(r"(\w+) ((?:19|20)\d\d)", name))]
        ids += [i for i, word in (("partner1", "PARTNER,"), ("partner2", "PARTNER2,")) if word in name]
        chances = {key: float(x) for key, x in re.findall(r"(notified|goes for care) (0\.\d+)", before)}
        want = next((dict(setting="usual", **x) for words, x in NOTIFIED.items() if words in before), None)
        want = want or (dict(setting="usual", **{dict(notified="told").get(key, "care"): x for key, x in chances.items()}) if chances else re.fullmatch(r"`(\w+)`", before)[1])
        repeats = repeats if again.startswith("the same") else again               # "the same": as in the row before
        settings, _, retested = repeats.partition(";")
        given = {who.lower(): number(x) for who, x in re.findall(r"(?i)(man without hiv|man with hiv|woman|man)? ?\b(none|\d,\d{3}|\d+)\b", tests)}
        for i in ids:
            for which, s in situations[i].items():
                if i == "schober1983" and which != ("msm" if "male couples" in name else "het"):
                    continue
                at, tell = (name, i, which), s["tell"]
                called = lambda who: {"hiv_negative": "man without hiv", "hiv_positive": "man with hiv"}.get(who, who)
                for who, person in s["people"].items():
                    x = person["testing_interval_days"]["value"]
                    assert x in map(number, re.findall(r"\d+", tests)) if " or " in tests else x == given.get(called(who), given.get("", "not given")), at
                assert (tell["by_infection"]["gonorrhea"] if "gonorrhea" in name else tell)["before"] == want, at
                assert tell.get("during") == {"–": None, "`none`": "none", "Later": {"later_diagnoses": "usual"}, "Later, the same": {"later_diagnoses": want}, "`usual`, after every finding": "usual"}[during], at
                if "chlamydia" not in name:                                        # one list for the two rows of Lycke 1980
                    assert s.get("repeats", {}).get("tell", []) == re.findall(r"`(\w+)`", settings), at
                    tested = {who: list(map(number, re.findall(r"\b(none|no|\d+)\b", retested))) for who in s["people"] if retested and ("her" not in retested or who == "woman")}
                    assert s.get("repeats", {}).get("testing_interval_days", {}) == tested, at
                checked.add((i, which))
    assert checked == {(i, which) for i, s in situations.items() for which in s}   # every situation of the file is in the table
    # (told, care) from the papers' counts; 0.808 is the mean of the usual chance of being notified
    own = dict(golden2005=(1098 / 1403, (732 / 1354) / (1098 / 1403)), kissinger2006=(0.877, 0.704 / 0.877), whittington2001=(638 / 757, 476 / 638), schillinger2003=(431 / 576, None), schwebke2010=(None, 45 / 179 / 0.808))
    for i, (told, care) in own.items():
        before = situations[i]["main"]["tell"]["before"]
        assert before == {"setting": "usual", **{key: pytest.approx(x, abs=0.0015) for key, x in (("told", told), ("care", care)) if x}}, i


def test_every_row_of_the_log_has_the_cells_of_its_table(ds):
    """A row of EXCLUDED_REFERENCES.md with a cell too many is shown without its last one, which is where the reason stands."""
    head = None
    for line in (ds.root / "EXCLUDED_REFERENCES.md").read_text().splitlines():
        cells = line.count(" | ") + 1 if line.startswith("| ") else None
        if line.startswith("|---"):
            continue
        head = cells if head is None else head
        assert cells is None or cells == head, line[:80]
        head = head if cells else None


def test_the_share_suppressed_on_treatment_is_worked_out_from_the_mirrored_tables(ds):
    """The five percentages and counts behind `hiv_on_treatment_suppressed_share`, read from CDC's two workbooks as mirrored."""
    spec = importlib.util.spec_from_file_location("fetch_sources", ds.root / "scripts" / "fetch_sources.py")
    fetch = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(fetch)
    mmp, nhss = (fetch.xlsx_text(ds.root / "mirror" / f"{name}_2024_tables.xlsx").split("\n[sheet ") for name in ("cdc_mmp", "cdc_nhss_care"))

    def percent(table, under, row):
        """The percentage in the first line that starts with `row`, below the line that starts with `under`."""
        (lines,) = [x.splitlines() for x in mmp if x.startswith(f"{table}]")]
        start = next(i for i, x in enumerate(lines) if x.startswith(under))
        return float(next(x for x in lines[start:] if x.startswith(row)).split(" | ")[2])

    latest = percent("Table 3", "Viral suppression", "Most recent viral load documented undetectable")
    sustained = percent("Table 3", "Sustained viral suppression", "All viral load measurements")
    prescribed, taking = percent("Table 4", "Prescribed ART", "Yes"), percent("Table 8a", "Currently taking ART", "Yes")
    (total,) = [x.split(" | ") for sheet in nhss if sheet.startswith("Table 4a]") for x in sheet.splitlines() if x.startswith("Total")]
    any_test, viral_load, suppressed = (float(total[i]) for i in (3, 5, 7))
    row = ds.rows[ds.match("hiv_on_treatment_suppressed_share", "hiv", "2026")]
    assert (float(row["low"]), float(row["high"])) == (round(sustained / taking, 2), round(suppressed / viral_load, 2))
    assert float(row["mode"]) == round((latest / prescribed + suppressed / any_test) / 2, 2)


def test_health_in_men_band_intervals_reproduce_the_published_hazard_ratios():
    """The partner bands' intervals are derived (build_dataset.py): the cases they imply must reproduce every hazard-ratio
    interval the paper prints, and cannot exceed the cases in the whole cohort."""
    import ast                                             # the script writes files when imported, so only read its constants
    tree = ast.parse((DEFAULT_DATASET / "scripts" / "build_dataset.py").read_text())
    const = {n.targets[0].id: ast.literal_eval(n.value) for n in tree.body if isinstance(n, ast.Assign)
             and getattr(n.targets[0], "id", "") in ("HIM_PERSON_YEARS", "HIM_HAZARD_RATIOS")}
    targets = [t for t in Dataset.load().targets if t["cohort"] == "him" and t["measure"] == "incidence_per_100py" and t["partners_low"] != ""]
    assert all(float(t["low"]) <= float(t["value"]) <= float(t["high"]) for t in targets)
    whole = {("gonorrhea", "urethral"): 105, ("chlamydia", "urethral"): 223, ("gonorrhea", "rectal"): 89, ("chlamydia", "rectal"): 150}
    for key, (ref, others) in const["HIM_HAZARD_RATIOS"].items():
        rate = [float(t["value"]) for t in targets if (t["pathogen"], t["site"]) == key]
        cases = np.array(rate) * np.array(const["HIM_PERSON_YEARS"]) / 100
        assert cases.sum() < whole[key]
        for band, (lo, hi) in others.items():
            assert np.sqrt(1 / cases[band] + 1 / cases[ref]) == pytest.approx(np.log(hi / lo) / (2 * 1.96), rel=0.015)


def test_nsfg_partner_counts_have_the_expected_shape():
    """nsfg_partner_counts.csv (derive_nsfg.py): for each role a person can have, women's and men's new partners a year, each with an interval
    and a note that says what the row means."""
    t = pd.read_csv(DEFAULT_DATASET / "data" / "nsfg_partner_counts.csv")
    assert list(t.columns) == ["role", "sex", "group", "quantity", "value", "low", "high", "n", "note"]
    assert set(t.role) == {"dating", "before", "outside", "sees_others"} and t.notna().all().all()
    assert not t.duplicated(["role", "sex", "group", "quantity"]).any()
    assert (t.low <= t.value).all() and (t.value <= t.high).all() and (t.n >= 50).all()
    wide = t.pivot(index=["group", "sex"], columns="quantity", values="value")
    assert wide.notna().all().all() and all(set(x.sex) == {"f", "m"} for _, x in t.groupby("group"))
    assert (wide["share with none"] + wide["share with five or more"] <= 1).all()
    even = wide["mean new partners a year, if undescribed partners are new as often as described ones"]
    assert (even <= wide["mean new partners a year"]).all() and (even > 0).all()


def test_nsfg_tables_are_reproduced_from_the_survey_files():
    """Both NSFG tables come out of the survey's public-use files again. The files (300 MB) are not in the repository."""
    raw = DEFAULT_DATASET / "cache" / "nsfg"
    cycles = ("2006_2010", "2011_2013", "2013_2015", "2015_2017", "2017_2019")
    files = [raw / f"{c}_{who}{'' if c == '2006_2010' else 'Data'}.dat" for c in cycles for who in ("FemResp", "Male")]
    files += [raw / f"{c}_{who}Setup.dct" for c in cycles for who in ("FemResp", "Male")]
    if not all(f.exists() for f in files):
        pytest.skip("the NSFG public-use files are not in safer-dataset/cache/nsfg")
    done = subprocess.run([sys.executable, "-I", DEFAULT_DATASET / "scripts" / "derive_nsfg.py", "--check"], capture_output=True, text=True)
    assert done.returncode == 0, done.stderr
    assert done.stdout.split() == ["nsfg_partnerships.csv", "reproduced", "nsfg_partner_counts.csv", "reproduced"]
