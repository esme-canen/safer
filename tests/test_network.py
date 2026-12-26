import copy

import numpy as np
import pandas as pd
import pytest

from safer import Dataset
from safer.abm import AbmOptions, refit, simulate
from safer.model import CURABLE, HPV_TYPES
from safer.network import _COND, NetOptions, Network, gradient_weights, like_with_like, solve_many


@pytest.fixture(scope="module")
def ds():
    return Dataset.load()


@pytest.fixture(scope="module")
def nw(ds):
    return Network(ds, NetOptions(n_draws=200))


@pytest.fixture(scope="module")
def nw_total(ds):
    """One multiplier per infection and system, fitted to total prevalence, without the encounter rules
    and ongoing partners: the version the agent-based check can simulate."""
    return Network(ds, NetOptions(n_draws=100, calibrate="total", budget=False, ongoing=False, turnover=0))


def one_class(ds, **overrides):
    """A Network whose MSM system has a single class and no screening: a plain SIS model."""
    cfg = copy.deepcopy(ds.config)
    msm = cfg["network"]["systems"]["msm"]
    msm["classes"] = {"p5_9": {"label": "all", "upper": None}}
    msm["pathogens"] = ["syphilis"]
    small = Dataset(ds.root, ds.rows, ds.sources, cfg, ds._by_param, ds.targets)
    return Network(small, NetOptions(n_draws=64, elasticity=1.0, assortativity=0.0, calibrate=False, budget=False, ongoing=False, max_iter=20000, tol=1e-12,
                                     overrides={"screened_share": 0.0, "quarterly_share": 0.0, **overrides}))


def test_single_class_matches_sis_closed_form(ds):
    """One class, one compartment, no calibration: prevalence is 1 - 1/R0 above threshold, 0 below."""
    for rate in (40.0, 0.5):
        net = one_class(ds, new_partners_per_year_p5_9=rate)
        eq = net.solve("msm", "2026")
        T = -np.expm1(net.log_escape("syphilis", "msm", "men", "2026", _COND, 1.0))[0, 0]
        dur = net.duration_years("syphilis", "msm", "men", "any", "2026", None)
        r0 = rate * T * dur
        got = eq.prev["syphilis"]["men"][0, 0, 0]
        if rate > 1:
            assert (r0 > 1.5).all()
            assert np.allclose(got, 1 - 1 / r0, rtol=1e-6)
        else:
            assert (r0 < 1).all() and (got < 1e-3).all()


def test_transmission_matches_strategy_model(ds, nw):
    """A standard partnership's transmission is the strategy model's per-partner risk with
    partner prevalence set to 1."""
    m = nw.model
    T = -np.expm1(nw.log_escape("syphilis", "msm", "men", "2026", _COND, 1.0))[0, 0]
    ref = m.per_partner_risk("syphilis", "2026", "versatile_anal", "msm", _COND) / m.partner_prevalence("syphilis", "2026", "msm")
    assert np.allclose(T, ref, rtol=1e-9)


@pytest.mark.parametrize("system", ["msm", "het"])
def test_partnerships_balance(nw, system):
    st = nw.structure(system, "2026")
    a, b = st.sides[0], st.partner[st.sides[0]]
    rho = {s: st.share[s] * st.rate[s] / (st.share[s] * st.rate[s]).sum(0) for s in st.sides}
    assert np.allclose(st.joint.sum((0, 1)), 1)
    assert np.allclose(st.joint.sum(1), rho[a]) and np.allclose(st.joint.sum(0), rho[b])     # each class gets the partnerships it offers
    for s in st.sides:
        assert np.allclose(st.mix[s].sum(1), 1)
        assert np.allclose(st.beh[s].sum(1), 1) and (st.beh[s] >= -1e-12).all()
    if system == "het":
        totals = [(st.share[s] * st.rate[s]).sum(0) for s in st.sides]
        assert np.allclose(totals[0], totals[1])                                               # one woman and one man per partnership
    else:
        assert np.allclose(st.joint, np.swapaxes(st.joint, 0, 1))


def test_like_with_like_is_diagonal_for_equal_marginals():
    rho = np.array([[0.5], [0.3], [0.2]])
    assert np.allclose(like_with_like(rho, rho)[:, :, 0], np.diag(rho[:, 0]))
    other = np.array([[0.2], [0.3], [0.5]])
    c = like_with_like(rho, other)[:, :, 0]
    assert np.allclose(c.sum(1), rho[:, 0]) and np.allclose(c.sum(0), other[:, 0])


@pytest.mark.parametrize("system,era", [("msm", "2026"), ("msm", "2006"), ("het", "2026")])
def test_calibration_reproduces_survey_prevalence(nw, system, era):
    eq = nw.solve(system, era)
    assert eq.converged
    assert set(eq.pathogens) == set(nw.net["systems"][system]["pathogens"])
    for k in eq.pathogens:
        target = nw.survey_prevalence(k, system, era)
        incidence = nw.survey_incidence(k, system, era)
        for s, v in target.items():                     # every surveyed site and sex is reproduced
            for c, want in v.items():
                if incidence is None:
                    assert np.allclose(eq.population_prevalence(k, s, c), want, rtol=1e-4, atol=1e-9), (k, s, c)
                else:                                   # syphilis: calibrated to new infections a year
                    got = (eq.st.weight(s) * eq.lam[k][s][:, :, 0] * (1 - eq.prev[k][s][:, :, 0])).sum((0, 1))
                    assert np.allclose(got, incidence[s][c], rtol=1e-4, atol=1e-12), (k, s, c)
                    assert np.allclose(eq.population_incidence(k, s), got)
        assert (eq.kappa[k] > 0).all()
        # No monotonicity check by class: the more active classes screen more (and in 2026 use doxyPEP
        # more), and with like-with-like mixing their partners do too, so neither prevalence nor
        # acquisition has to rise with class in every draw.


def test_single_multiplier_reproduces_total_prevalence(nw_total):
    """calibrate="total": the sum over surveyed sites and sexes is matched; the split is the model's own."""
    eq = nw_total.solve("msm", "2026")
    assert eq.converged
    for k in eq.pathogens:
        target = nw_total.survey_prevalence(k, "msm", "2026")
        want = sum(sum(v.values()) for v in target.values())
        got = sum(eq.population_prevalence(k, s, c) for s, v in target.items() for c in v)
        assert np.allclose(got, want, rtol=1e-5), k
        assert np.allclose(eq.kap[k]["men"], eq.kappa[k][None])
    split = eq.population_prevalence("chlamydia", "men", "rectal") / nw_total.survey_prevalence("chlamydia", "msm", "2026")["men"]["rectal"]
    assert not np.allclose(split, 1, rtol=0.05)


def test_lasting_infections(nw):
    """HPV, HSV-2, HIV and hepatitis B: vaccination, who can transmit, imported infections."""
    msm, het = nw.solve("msm", "2026"), nw.solve("het", "2026")
    g = nw.g
    # HIV: the pool's undiagnosed fraction is spread over testing behaviours, not changed
    w = msm.st.weight("men") * msm.prev["hiv"]["men"][:, :, 0]
    by_beh = msm.undiagnosed_fraction("hiv", "men")
    assert np.allclose((w * by_beh[None]).sum((0, 1)) / w.sum((0, 1)), g("undiagnosed_fraction", "hiv", "2026", "msm"), rtol=1e-6)
    order = [msm.st.behaviours["men"].index(b) for b in ("unscreened", "annual", "quarterly")]
    assert (np.diff(by_beh[order], axis=0) < 0).all()                       # the more often you test, the less likely unaware
    # incidence is prevalence / years in prevalence, type by type
    for k in ("hiv", "hsv2"):
        pi, lam = msm.prev[k]["men"], msm.lam[k]["men"]
        assert np.allclose(lam * (1 - pi), pi / g("prevalent_years_per_infection", k, "2026"), rtol=1e-5)
    # vaccination: the population share lies below the 25-year-old cohort's, and is zero before the vaccine
    cohort = nw.immune_share("hpv9v", "het", "women", "2026", "net_unscreened")
    pop = het.immune["hpv9v"]["women"]
    assert (pop > 0).all() and (pop < cohort).all()
    assert not np.any(nw.solve("het", "2006").immune["hpv9v"]["women"])
    assert not np.any(het.immune["hsv2"]["women"])
    # imported infections: the survey prevalence in every type, and the other infections' mean multiplier
    for eq, system, k in [(msm, "msm", "hbv"), (het, "het", "hiv"), (het, "het", "hbv")]:
        for s in eq.st.sides:
            assert np.allclose(eq.prev[k][s], nw.survey_prevalence(k, system, "2026")[s]["any"])
        others = [np.log(eq.kappa[j]) for j in eq.pathogens if not nw.imported(j, system)]
        assert np.allclose(np.log(eq.kappa[k]), np.mean(others, axis=0))
    # asking excludes partners who know; a recent negative HIV test lowers the risk further
    for k in ("hiv", "hsv2"):
        ask = msm.per_partner(k, "men", "unscreened", own_class="p5_9")
        dont = msm.per_partner(k, "men", "unscreened", own_class="p5_9", conversation=False)
        assert (ask < dont).all()
    usual = msm.per_partner("hiv", "men", "unscreened", own_class="p5_9")
    assert (msm.per_partner("hiv", "men", "unscreened", own_class="p5_9", days_since_test=30) < usual).all()
    assert np.allclose(msm.per_partner("hsv2", "men", "unscreened", own_class="p5_9", days_since_test=30),
                       msm.per_partner("hsv2", "men", "unscreened", own_class="p5_9"))
    # the time an infection stays undiagnosed is in years, also where HIV is imported, so a partner's negative test
    # today leaves only what the window period hides
    for eq in (msm, het, nw.solve("wsw", "2026")):
        for s in eq.st.sides:
            years = eq.undx_years[("hiv", s)]
            assert np.allclose(years, eq.w["hiv"][s][0] * g("prevalent_years_per_infection", "hiv", "2026"))
            b = eq.st.behaviours[s].index("unscreened")
            assert np.median(years[0, b, 0]) > 1
            asked_of = eq.st.partner[s]                                      # the side whose partners are on side `s`
            usual_state = eq._partner_state("hiv", asked_of)[:, b]
            tested = eq._partner_state("hiv", asked_of, days_since_test=0)[:, b]
            assert np.median(tested[usual_state > 0] / usual_state[usual_state > 0]) < 0.05
    # a person's own PrEP and vaccines count
    none = msm.annual_risk("men", 5, "none")
    bio = msm.annual_risk("men", 5, "ideal_2026_biomedical_perfect")
    assert (bio["hiv"] < 0.2 * none["hiv"]).all() and (bio["hpv9v"] < none["hpv9v"]).all() and (bio["hbv"] <= none["hbv"]).all()
    assert np.allclose(bio["hpv_other"], msm.annual_risk("men", 5, "ideal_2026_biomedical_realistic")["hpv_other"])
    r = msm.annual_risk("men", 5, "quarterly")
    assert (r["any"] >= r["any_ex_hpv"]).all() and (r["any_ex_hpv"] >= r["curable"]).all()
    # nobody here can catch trichomoniasis, so leaving it out as well changes nothing
    assert np.allclose(r["any_ex_hpv_trich"], r["any_ex_hpv"]) and np.allclose(1 - r["any"], (1 - r["any_ex_hpv"]) * (1 - r["hpv"]))
    assert np.allclose(r["qaly"], sum(r[f"qaly_{k}"] for k in msm.pathogens))
    assert np.allclose(r["infections"], r["infections_ex_hpv"] + sum(-np.log1p(-r[k] / (1 - msm.person(k, "men", 5, "quarterly")["immune"]))
                                                                     * (1 - msm.person(k, "men", 5, "quarterly")["immune"]) for k in HPV_TYPES))


def test_optional_structure(ds, nw):
    """Sorting by behaviour and venue-survey weighting: both still reproduce the surveys."""
    base = nw.solve("msm", "2026")
    sorted_ = Network(ds, NetOptions(n_draws=200, sorting=0.5)).solve("msm", "2026")
    venue_nw = Network(ds, NetOptions(n_draws=200, survey_elasticity=0.3))
    venue = venue_nw.solve("msm", "2026")
    assert sorted_.converged and venue.converged
    want = nw.survey_prevalence("chlamydia", "msm", "2026")["men"]["rectal"]
    assert np.allclose(sorted_.population_prevalence("chlamydia", "men", "rectal"), want, rtol=1e-4)
    assert np.allclose(venue.population_prevalence("chlamydia", "men", "rectal", surveyed=True), want, rtol=1e-4)
    # the venue sample is more active than the population (not in every draw: active classes also screen more)
    assert np.median(venue.population_prevalence("chlamydia", "men", "rectal") / want) < 0.97
    assert np.allclose(venue.population_prevalence("syphilis", "men"), base.population_prevalence("syphilis", "men"), rtol=1e-4)   # not a venue survey
    # people in quarterly care who meet each other meet partners whose infections are found sooner
    b = base.st.behaviours["men"].index("quarterly")
    assert np.median(sorted_.lam["chlamydia"]["men"][:, b] / sorted_.kap["chlamydia"]["men"]) < np.median(base.lam["chlamydia"]["men"][:, b] / base.kap["chlamydia"]["men"])
    with pytest.raises(ValueError, match="calibrate='total'"):
        simulate(base, "gonorrhea", 0, AbmOptions(population=200, years=1, burn_in=0))


def test_movement_between_classes_and_visit_events(ds, nw):
    """Movement between activity classes (heterosexual and WSW systems, v0.29): people change class and take their
    infections along, so prevalence is flatter across classes, more so the longer an infection lasts, while calibration
    still reproduces the surveys. And PrEPX's hazard ratios count one event per visit with a diagnosis."""
    assert nw.structure("msm", "2016").turnover is None and nw.structure("het", "2016").turnover is not None and nw.structure("wsw", "2016").turnover is not None
    still = Network(ds, NetOptions(n_draws=200, turnover=0))
    assert still.structure("het", "2016").turnover is None
    assert still.solve("msm", "2016").prev["chlamydia"]["men"] == pytest.approx(nw.solve("msm", "2016").prev["chlamydia"]["men"])   # MSM have none
    a, b = still.solve("het", "2016"), nw.solve("het", "2016")
    assert b.converged
    spread = lambda eq, k: np.median(eq.class_prevalence(k, "women", "genital")[-1] / eq.class_prevalence(k, "women", "genital")[0])
    for k in ("chlamydia", "hpv_other"):
        np.testing.assert_allclose(b.population_prevalence(k, "women", "genital"), a.population_prevalence(k, "women", "genital"), rtol=1e-5)     # same survey level
        assert 1 < spread(b, k) < spread(a, k)
    # a lifelong infection ends up spread far more evenly over current activity classes
    assert 1 < spread(b, "hsv2") < 2 < 2.5 < spread(a, "hsv2")
    # the mean prevalence people carry between classes is the population's: movement at a very high rate makes every class alike
    fast = Network(ds, NetOptions(n_draws=50, turnover={"het": 1e4}))
    assert fast.structure("wsw", "2016").turnover is not None and fast.structure("wsw", "2016").turnover.max() < 10     # a dict leaves other systems alone
    cp = fast.solve("het", "2016").class_prevalence("chlamydia", "women", "genital")
    np.testing.assert_allclose(cp[-1], cp[0], rtol=2e-2)
    # per-visit events saturate, so the hazard ratios are lower than the ratio of diagnosis rates, most of all for the top band
    hr = lambda net_: net_.solve("msm", "2016").validate("prepx").query("measure == 'hazard_ratio'").model.values
    visit, plain = hr(nw), hr(Network(ds, NetOptions(n_draws=200, visit_events=False)))
    assert np.all(visit < plain) and np.all(visit > 1)
    assert (plain - visit)[-1] == (plain - visit).max()
    # only cohorts marked `hazard_ratio_counts: visits` are compared that way
    him = lambda net_: net_.solve("msm", "2006").validate("him").query("measure == 'infections_per_100py'").model.values
    np.testing.assert_allclose(him(nw), him(Network(ds, NetOptions(n_draws=200, visit_events=False))))


def test_incidence_ratio_by_reported_partners(ds, nw):
    """Cohorts that give incidence by partners reported in a recall window (Walker 2012, Aghaizu 2014): each group is
    the mix of activity classes that would report that count (`Equilibrium.reported`), so a short window dilutes the
    contrast between groups."""
    eq = nw.solve("het", "2006")
    for band in [(0, 0), (1, 1), (2, None)]:
        w = eq.reported("women", *band, months=3)
        assert w.shape[0] == len(eq.st.classes) and np.allclose(w.sum(0), 1) and (w >= 0).all()
    everyone = eq.reported("women", 0, None, months=3)
    np.testing.assert_allclose(everyone, eq.st.share["women"] / eq.st.share["women"].sum(0))
    # those reporting two or more in three months are drawn from more active classes than those reporting none
    mean_rate = lambda w: (w * eq.st.partners["women"]).sum(0)
    assert (mean_rate(eq.reported("women", 2, None, 3)) > mean_rate(eq.reported("women", 1, 1, 3))).all()
    assert (mean_rate(eq.reported("women", 1, 1, 3)) > mean_rate(eq.reported("women", 0, 0, 3))).all()
    # ... and a longer window sorts people better
    assert (mean_rate(eq.reported("women", 2, None, 12)) < mean_rate(eq.reported("women", 2, None, 3))).all()
    assert (mean_rate(eq.reported("women", 0, 0, 12)) < mean_rate(eq.reported("women", 0, 0, 3))).all()
    v = eq.validate("walker2012").query("measure == 'incidence_ratio'")
    assert len(v) == 2 and (v.model.values > 1).all() and v.model.iloc[1] > v.model.iloc[0]
    one = nw.solve("het", "2006").validate("aghaizu2014").query("measure == 'incidence_ratio'")
    assert len(one) == 1 and 1 < one.model.iloc[0] < 20


def test_sex_act_budget_and_ongoing_partners(ds):
    """The encounter rules and ongoing partnerships (on by default since v0.28; network appendix §A2),
    alone and together: the surveys are still reproduced, one person's rates equal their type's, the
    multipliers move the expected way, and risk still rises with partners."""
    fixed = dict(n_draws=60, elasticity=0.3)        # one gamma for every version, so that only the structure differs
    base = Network(ds, NetOptions(budget=False, ongoing=False, **fixed)).solve("msm", "2016")
    rectal = base.comps["chlamydia"]["men"].index("rectal")
    for kw in [dict(budget=True, ongoing=False), dict(budget=False, ongoing=True), dict(budget=True, ongoing=True)]:
        n = Network(ds, NetOptions(**kw, **fixed))
        for system, side, site in [("msm", "men", "rectal"), ("het", "women", "cervicovaginal")]:
            eq = n.solve(system, "2016")
            st = eq.st
            assert eq.converged
            assert np.allclose(eq.population_prevalence("chlamydia", side, site), n.survey_prevalence("chlamydia", system, "2016")[side][site], rtol=1e-4)
            for k in ("chlamydia", "trichomoniasis" if system == "het" else "syphilis", "hsv2"):
                for a in (0, len(st.classes) - 1):
                    p = eq.person(k, side, st.partners[side][a], st.behaviours[side][0], own_class=st.classes[a], conversation=False, ongoing="population")
                    assert np.allclose(p["lam"], eq.lam[k][side][a, 0], rtol=1e-5)
        msm, het = n.solve("msm", "2016"), n.solve("het", "2016")
        # ongoing partners supply transmission the multiplier otherwise has to; one encounter per one-time
        # partner takes some away
        ratio = np.median(msm.kap["chlamydia"]["men"][rectal]) / np.median(base.kap["chlamydia"]["men"][rectal])
        assert ratio < 0.7 if not kw["budget"] else True
        assert ratio > 1.5 if not kw["ongoing"] else True
        for own in ("quarterly", "ideal_2026_biomedical_perfect"):
            risk = [np.median(msm.annual_risk("men", x, own, ongoing="population")["any_ex_hpv"]) for x in (2, 5, 15, 40)]
            assert (np.diff(risk) > 0).all()
        one = msm.ongoing_partner("chlamydia", "men", "quarterly", "p10_19", "unscreened")
        assert ((one >= 0) & (one <= 1)).all()
        if kw["budget"]:
            # MSM: a one-time partner is one encounter; heterosexual: the busier of two people sets the number
            assert msm.st.enc_fixed == 1 and msm.st.enc is None
            enc = het.st.enc["women"]
            # N new partners share d1 + d2 N encounters a year; fewer than one a year have the one-partner mean
            d1, d2 = het.st.budget
            assert all(np.allclose(het.st.mean_encounters(x) * max(x, 1), d1 + d2 * max(x, 1)) for x in (0.2, 1, 5, 40))
            assert (np.diff(np.median(enc, axis=1)) < 0).all() and np.allclose(het._pair_median("women", ("class", 0), 4), np.minimum(enc[0], het.st.enc["men"][4]))
        if kw["ongoing"]:
            # MSM only. Ongoing partners add risk, a larger share of it (in the median) for men with few new
            # partners, though the most active men hold more of them
            assert het.st.ongoing is None
            held = msm.st.ongoing["casual"]["men"]
            assert (held[-1] > held[0]).all() and (np.diff(np.median(held, axis=1)) > 0).all()
            share = msm.inflow["syphilis"]["men"] / msm.lam["syphilis"]["men"]
            assert (share > 0).all() and (share < 1).all() and np.median(share[0]) > np.median(share[-1])
            with_, without = (msm.person("syphilis", "men", 5, "quarterly", ongoing=o)["lam_any"] for o in (1, 0))
            assert (with_ > without).all()
    total = Network(ds, NetOptions(n_draws=20, calibrate="total")).solve("msm", "2016")
    with pytest.raises(NotImplementedError, match="sex-act budget"):
        simulate(total, "gonorrhea", 0, AbmOptions(population=200, years=1, burn_in=0))


def test_caught_once_infections_count_distinct_partners(ds):
    """NetOptions(caught_once=True), the rule of v0.32-v0.35, off since v0.36: HSV-2, HIV and hepatitis B count every partner in
    full in the heterosexual and WSW systems, and nothing else changes. Checked against two models without the rule: in `linear` every infection
    counts partners in full (gamma = 1), in `plain` none does. With the rule, each infection must match one or the other."""
    fixed = dict(n_draws=60)
    rule = Network(ds, NetOptions(elasticity=0.5, caught_once=True, **fixed))
    plain = Network(ds, NetOptions(elasticity=0.5, **fixed))
    linear = Network(ds, NetOptions(elasticity=1.0, **fixed))
    once = {"hsv2", "hiv", "hbv"}
    for system, side in [("het", "women"), ("het", "men"), ("wsw", "women")]:
        eq, eq_plain, eq_linear = (n.solve(system, "2016") for n in (rule, plain, linear))
        assert eq.converged and {k for k in eq.pathogens if rule.caught_once(k, system)} == once
        imported = set(rule.net["systems"][system]["imported"])
        for k in eq.pathogens:
            same, other = (eq_linear, eq_plain) if k in once else (eq_plain, eq_linear)
            # an imported infection borrows its multiplier from the fitted ones, which differ between the models: compare without it
            lam = lambda e: e.lam[k][side] / (e.kap[k][side] if k in imported else 1.0)
            np.testing.assert_allclose(lam(eq), lam(same), rtol=1e-4, err_msg=f"{system} {side} {k}")
            assert not np.allclose(lam(eq), lam(other), rtol=1e-2), (system, side, k)
            if k not in imported:
                np.testing.assert_allclose(eq.prev[k][side], same.prev[k][side], rtol=1e-4)
                np.testing.assert_allclose(eq.person(k, side, 0.2, "unscreened")["lam_any"], same.person(k, side, 0.2, "unscreened")["lam_any"], rtol=1e-4)
            # one partner is one partner, whether met in one year or spread over five; on the common curve the slow
            # route counts for more than twice as much (5 x 0.2^0.5)
            spread_out = 5 * eq.exposure(side, 0.2, k) / eq.exposure(side, 1.0, k)
            np.testing.assert_allclose(spread_out, 1.0 if k in once else 5 * 0.2 ** 0.5)
            # encounters with each partner are the survey's either way
            np.testing.assert_array_equal(eq.st_of(k).encounters(5), eq.st.encounters(5))
    # MSM: the rule is not listed, so switching it changes nothing
    a, b = rule.solve("msm", "2016"), plain.solve("msm", "2016")
    assert not any(rule.caught_once(k, "msm") for k in a.pathogens)
    for k in a.pathogens:
        np.testing.assert_array_equal(a.lam[k]["men"], b.lam[k]["men"])


def _arrays(x, path=""):
    if isinstance(x, np.ndarray):
        yield path, x
    elif isinstance(x, dict):
        for key, v in x.items():
            yield from _arrays(v, f"{path}/{key!r}")
    elif isinstance(x, (list, tuple)):
        for i, v in enumerate(x):
            yield from _arrays(v, f"{path}[{i}]")


def test_solving_in_other_processes_gives_the_same_arrays(ds, tmp_path, monkeypatch):
    """`solve_many` (separate processes, and the directory several programs share) must return exactly what
    `Network.solve` computes here: the notebooks rely on it."""
    opt = NetOptions(n_draws=24)
    jobs = lambda n: [(n, "msm", "2016"), (n, "het", "2016"), (n, "wsw", "2026"), (n, "msm", "2006", "him")]
    here = Network(ds, opt)
    want = [here.solve(*j[1:]) for j in jobs(here)]

    def same(got, network):
        for a, b in zip(want, got):
            assert b.network is network and b.st is network.structure(b.system, b.era)
            assert a.iterations == b.iterations and a.converged == b.converged and a.local_cohort == b.local_cohort
            for name in ("prev", "lam", "kappa", "kap", "w", "immune", "inflow", "_Q", "_L", "_cache"):
                xa, xb = dict(_arrays(getattr(a, name))), dict(_arrays(getattr(b, name)))
                assert xa.keys() == xb.keys(), name
                assert all(np.array_equal(xa[key], xb[key], equal_nan=True) for key in xa), name

    there = Network(ds, opt)
    same(solve_many(jobs(there), workers=2), there)
    assert list(there.model.draws.used) == list(here.model.draws.used)                     # the same rows count as consulted, in the same order
    assert there.solve("msm", "2016") is there._solutions[("msm", "2016", None)]          # kept: not solved again

    monkeypatch.setenv("SAFER_SOLVE_CACHE", str(tmp_path))
    first = Network(ds, opt)
    same(solve_many(jobs(first), workers=2, shared=True), first)
    files = sorted(f.name for f in tmp_path.iterdir())
    assert len(files) == len(want)
    second = Network(ds, opt)
    same(solve_many(jobs(second), workers=1, shared=True), second)                         # read back, nothing solved
    assert list(second.model.draws.used) == list(here.model.draws.used)
    assert sorted(f.name for f in tmp_path.iterdir()) == files
    # a solution is named by what it depends on: other options or other data must not find it
    assert Network(ds, NetOptions(n_draws=24, turnover=0))._solve_key("het", "2016", None) != first._solve_key("het", "2016", None)
    row = {"param_id": "partner_exposure_elasticity", "population": "msm"}
    changed = ds.with_rows([(row, {"mode": 0.31})])
    assert Network(changed, opt)._solve_key("msm", "2016", None) != first._solve_key("msm", "2016", None)
    assert Network(ds, opt)._solve_key("msm", "2016", None) == first._solve_key("msm", "2016", None)
    # the ego layer works on a solution taken over from another process (last: it adds to the solutions' caches)
    risk = lambda n: n.solve("msm", "2016").annual_risk("men", 5, "quarterly", ongoing="population")
    for other in (there, second):
        assert all(np.array_equal(risk(here)[key], risk(other)[key]) for key in risk(here))


def test_more_partners_and_riskier_partners_mean_more_risk(nw):
    eq = nw.solve("msm", "2026")
    low, high = (eq.annual_risk("men", n, "quarterly")["any"] for n in (2, 20))
    assert (high > low).all()
    top = eq.annual_risk("men", 5, "quarterly", partner_class="p50plus")["any"]
    bottom = eq.annual_risk("men", 5, "quarterly", partner_class="p0_1")["any"]
    assert (top > bottom).all()
    usual = eq.annual_risk("men", 5, "quarterly", partner_class="p10_19", partner_behaviour="unscreened")["any"]
    tested = eq.annual_risk("men", 5, "quarterly", partner_class="p10_19", partner_behaviour="unscreened", days_since_test=7)["any"]
    assert (tested < usual).all()
    # a named strategy with condoms on every act beats the condomless quarterly behaviour
    condoms = eq.annual_risk("men", 5, "ideal_2026_biomedical_condoms_perfect")["any"]
    assert np.median(condoms) < np.median(eq.annual_risk("men", 5, "quarterly")["any"])


def test_risk_does_not_jump_at_class_boundaries(nw):
    """Whom a person meets is interpolated between activity classes: at a class's own partner
    count they mix exactly as that class does, and risk is continuous in between."""
    eq = nw.solve("het", "2026")
    st = eq.st
    w = st.class_weights("women", 3.0)
    assert np.allclose(w.sum(0), 1) and ((w > 0).sum(0) <= 2).all()
    assert (st.class_weights("women", 0.001)[0] == 1).all() and (st.class_weights("women", 1e4)[-1] == 1).all()
    a = st.classes.index("p5_9")
    at_class = np.zeros_like(w)
    at_class[a] = 1
    assert np.allclose(eq.per_partner("chlamydia", "women", "unscreened", own_class=at_class, partners=("class", a)),
                       eq.per_partner("chlamydia", "women", "unscreened", own_class="p5_9"))
    ns = np.linspace(4, 14, 41)
    risk = np.array([np.median(eq.annual_risk("women", n, "unscreened")["any"]) for n in ns])
    assert (np.diff(risk) > 0).all() and np.diff(risk).max() < 3 * np.diff(risk).mean()


def test_ongoing_and_closed_group(nw):
    eq = nw.solve("msm", "2026")
    for k in eq.pathogens:
        ongoing = eq.ongoing_partner(k, "men", "quarterly", "p10_19", "unscreened")
        open_ = eq.closed_group_member(k, "men", "quarterly", "p10_19", "unscreened", tested=False)
        tested = eq.closed_group_member(k, "men", "quarterly", "p10_19", "unscreened", tested=True)
        assert ((ongoing >= 0) & (ongoing <= 1)).all()
        assert (tested <= open_ + 1e-12).all()
        if k in CURABLE or k == "hiv":                  # what a routine test on joining covers
            assert (tested < open_).any()
        else:
            assert np.allclose(tested, open_)
        # one partner cannot give you more risk than their own chance of being infected
        a, b = eq.st.classes.index("p10_19"), eq.st.behaviours["men"].index("unscreened")
        infected = 1 - np.prod(1 - eq.prev[k]["men"][a, b], axis=0)
        assert (open_ <= infected + 1e-12).all()
        if k not in CURABLE:
            # during the year the partner can acquire it only if neither protected by vaccination nor already infected
            h = np.maximum(eq._encounter_hazard(k, "men", "quarterly")[b], 1e-12)
            able = np.maximum(1 - eq.immune[k]["men"] - eq.prev[k]["men"][a, b], 0)
            carried = np.prod(1 - eq._partner_state(k, "men")[a, b] * -np.expm1(-h), axis=0)
            acquired = (eq.lam[k]["men"][a, b] * able * (1 + np.expm1(-h) / h)).sum(0)
            assert np.allclose(ongoing, 1 - carried * np.exp(-acquired))


def test_risk_is_counted_per_person_not_per_site(nw):
    """One partnership can infect several sites; that is one infection. The rate of infection at
    any site lies between the largest site rate and the sum of the site rates."""
    for system, side, own in [("msm", "men", "quarterly"), ("het", "women", "unscreened")]:
        eq = nw.solve(system, "2026")
        for k in eq.pathogens:
            p = eq.person(k, side, 5, own)
            assert (p["lam_any"] <= p["lam"].sum(0) * (1 + 1e-9)).all()
            assert (p["lam_any"] >= p["lam"].max(0) * (1 - 1e-9)).all()
            if len(p["sites"]) == 1:
                assert np.allclose(p["lam_any"], p["lam"][0])
        gon = eq.person("gonorrhea", side, 5, own)
        assert (gon["lam_any"] < gon["lam"].sum(0)).any()


def test_exposure_elasticity_is_needed(ds):
    """With every partner adding equal exposure (gamma = 1) the model's hazard ratio for the top
    PrEPX band is several times the observed 2.47 (about 10 counted per visit, as PrEPX did; over 20
    as a ratio of diagnosis rates); the dataset value is close."""
    hr = {}
    for label, opt in [("proportional", NetOptions(n_draws=100, elasticity=1.0)), ("rates", NetOptions(n_draws=100, elasticity=1.0, visit_events=False)),
                       ("dataset", NetOptions(n_draws=100))]:
        v = Network(ds, opt).solve("msm", "2016").validate("prepx")
        hr[label] = float(v[(v.measure == "hazard_ratio") & (v.band == "51+")].model.iloc[0])
    assert hr["proportional"] > 7 and hr["rates"] > 20
    assert 1.5 < hr["dataset"] < 4.5


def test_validation_tables_cover_every_target(ds, nw):
    for cohort, c in nw.net["cohorts"].items():
        v = nw.solve(c["system"], c["era"]).validate(cohort)
        n = sum(1 for t in ds.targets if t["cohort"] == cohort and t["measure"] != "cohort_share")
        assert (~v.measure.isin(["prevalence_ratio", "lifetime_prevalence_ratio"])).sum() == n
        # each prevalence band but the reference also gives a ratio to the reference
        for level, ratio in (("prevalence_pct", "prevalence_ratio"), ("lifetime_prevalence_pct", "lifetime_prevalence_ratio")):
            prev = v[v.measure == level]
            assert (v.measure == ratio).sum() == len(prev) - prev.groupby(["pathogen", "sex"]).ngroups
            if "prevalence_reference" in c and len(prev):
                assert v[v.measure == ratio].band.str.endswith("vs " + c["prevalence_reference"]).all()
        modelled = v[v.draws.notna()]
        assert all(np.isfinite(d).all() and (d >= 0).all() for d in modelled.draws)
    w, ess = gradient_weights(nw.solve("msm", "2016").validate("prepx"))
    assert np.isclose(w.sum(), 1) and 1 <= ess <= len(w)


def test_simulation_matches_equilibrium_far_from_threshold(ds):
    """Agent-based check: with gamma = 1 and no calibration, syphilis in the MSM system is far
    above threshold (a quarter of men infected), where the comparison is well conditioned. (Gonorrhea
    was used before v0.22; with its measured, shorter durations it is no longer far from threshold.)"""
    net = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False, budget=False, ongoing=False))
    eq = net.solve("msm", "2026")
    r = simulate(eq, "syphilis", 0, AbmOptions(population=5000, years=12, burn_in=4, seed=3))
    total = r[r.cls == "all"]
    assert (total.equilibrium > 0.05).all()
    assert np.allclose(total.simulated, total.equilibrium, rtol=0.2)
    # re-fitting kappa in the simulation should find a factor near 1 here
    factor, final, slope = refit(eq, "syphilis", 0, AbmOptions(population=5000, years=12, burn_in=4, seed=3), iterations=5, low=0.5, high=2.0)
    assert 0.8 < factor < 1.25 and slope > 0
    assert set(final.columns) >= {"side", "site", "cls", "simulated", "equilibrium"}


def test_network_config_errors_are_reported(ds):
    cfg = copy.deepcopy(ds.config)
    cfg["network"]["systems"]["msm"]["classes"]["p99"] = {"label": "x", "upper": None}
    cfg["network"]["behaviours"]["annual"]["condoms"] = "sometimes"
    cfg["network"]["behaviours"]["unscreened"]["swabs"] = "routine"
    bad = Dataset(ds.root, ds.rows, ds.sources, cfg, ds._by_param, ds.targets + [dict(ds.targets[0], cohort="nope")])
    errors = "\n".join(bad._validate_network())
    assert "no row activity_share_p99" in errors and "condoms must be" in errors and "cohort is not in network.yaml" in errors
    assert "swabs must be null exactly when there is no routine testing" in errors
    assert "class `upper` bounds" in errors


def test_cohort_calibrated_to_its_own_prevalence(ds, nw):
    """Health in Men reports its own prevalence: the model compared with it is calibrated to those
    values (and solves only the infections it reports), and the default solution is untouched."""
    eq = nw.solve("msm", "2006", local="him")
    assert eq.converged and set(eq.pathogens) == {"chlamydia", "gonorrhea"}
    local = nw.local_targets("him")
    for (k, site, _), want in local.items():
        assert np.allclose(eq.population_prevalence(k, "men", site), want, rtol=1e-4)
    base = nw.solve("msm", "2006")
    assert not np.allclose(base.population_prevalence("gonorrhea", "men", "rectal"), eq.population_prevalence("gonorrhea", "men", "rectal"), rtol=0.05)
    # a site the cohort did not measure moves by the mean factor of those it did
    f = lambda site: np.median(eq.population_prevalence("gonorrhea", "men", site) / base.population_prevalence("gonorrhea", "men", site))
    assert min(f("urethral"), f("rectal")) < f("pharyngeal") < max(f("urethral"), f("rectal"))
    v = base.validate("him")                               # delegates to the locally calibrated solution
    row = v[(v.measure == "local_prevalence_pct") & (v.pathogen == "gonorrhea") & (v.site == "rectal")].iloc[0]
    assert abs(row.model / row.observed - 1) < 0.15


def test_swab_coverage(ds, nw):
    """Only a share of MSM's routine tests sample the rectum and throat (v0.23): at those sites a
    testing type is a mix of people tested there and people who are not. Urethral infections, the
    heterosexual system and a cohort's own protocol are unaffected."""
    full = Network(ds, NetOptions(n_draws=200, partial_swabs=False))
    eq, eq_full = nw.solve("msm", "2016"), full.solve("msm", "2016")
    k, xs, bs = "chlamydia", eq.comps["chlamydia"]["men"], eq.st.behaviours["men"]
    w, dur, det = eq._parts(k, "men")                                   # (P, B, X, D)
    assert np.allclose(w.sum(0), 1) and w.shape[0] == 2
    for b in bs:
        for x in xs:
            c = nw.swab_share("msm", "men", x, "2016", b)
            partial = x in ("rectal", "pharyngeal") and b != "unscreened"
            assert (c is not None) == partial
            if partial:
                assert ((0 < c) & (c < 1)).all()
            bi, xi = bs.index(b), xs.index(x)
            tested, never = (nw.duration_years(k, "msm", "men", x, "2016", i) for i in (nw.net["behaviours"][b]["testing_interval_days"], None))
            mean = eq._durations(k, "men")[bi, xi]
            assert np.allclose(mean, c * tested + (1 - c) * never if partial else tested)
            assert np.allclose(eq_full._durations(k, "men")[bi, xi], tested)
    assert nw.swab_share("het", "women", "genital", "2016", "annual") is None
    # prevalence is the mix of the two parts, not the prevalence at the mean duration
    lam = eq.lam[k]["men"]
    by_part = lam[None] * dur[:, None]
    assert np.allclose(eq._prevalence(k, "men", lam), (w[:, None] * by_part / (1 + by_part)).sum(0))
    assert np.allclose(eq.prev[k]["men"], (1 - eq.immune[k]["men"]) * eq._prevalence(k, "men", lam), rtol=1e-5, atol=1e-9)
    # fewer infections are found, and people who test carry more of what their tests miss
    v, v_full = eq.validate("nhbs_2014"), eq_full.validate("nhbs_2014")
    assert (v.model < v_full.model).all()
    r, r_full = eq.validate("nhbs_2017"), eq_full.validate("nhbs_2017")
    assert set(r.measure) == {"tested_prevalence_ratio"} and (r.model > r_full.model).all()
    # a cohort's own protocol swabs every site: at the same acquisition rates its members' diagnoses would not change
    p = eq.person(k, "men", 10, "quarterly", interval=91)
    d = np.stack([nw.detection(k, "msm", "men", x, "2016", 91) for x in xs])
    assert np.allclose(p["diagnosed"], p["incidence"] * d)


def test_trichomoniasis_test_coverage(ds, nw):
    """Only a share of people's routine tests look for trichomoniasis (v0.44): a testing type is a mix of people
    tested for it and people who are not, as at the sites only some MSM's tests sample. Other infections are
    unaffected, a test a partner took finds less of it, and with fewer infections found the survey prevalence
    needs a smaller multiplier."""
    k, eq = "trichomoniasis", nw.solve("het", "2026")
    for side, host in (("women", "f"), ("men", "m")):
        x = eq.comps[k][side][0]
        share = nw.model.test_share(k, "2026", host)
        w, dur, det = eq._parts(k, side)
        assert w.shape[0] == 2 and np.allclose(w.sum(0), 1)
        for bi, b in enumerate(eq.st.behaviours[side]):
            interval = nw.net["behaviours"][b]["testing_interval_days"]
            c = nw.test_coverage(k, "het", side, x, "2026", b)
            assert (c is None) == (interval is None)
            tested, never = (nw.duration_years(k, "het", side, x, "2026", i) for i in (interval, None))
            if c is None:
                assert np.allclose(eq._durations(k, side)[bi, 0], never)
            else:
                assert np.allclose(c, share) and np.allclose(eq._durations(k, side)[bi, 0], c * tested + (1 - c) * never)
        assert np.allclose(nw.test_sensitivity(k, "het", side, x, "2026"), nw.natural_history(k, "het", side, x, "2026")[3] * share)
        for other in ("chlamydia", "syphilis"):
            xo = eq.comps[other][side][0]
            assert nw.test_coverage(other, "het", side, xo, "2026", "annual") is None and eq._parts(other, side)[0].shape[0] == 1
            assert np.allclose(nw.test_sensitivity(other, "het", side, xo, "2026"), nw.natural_history(other, "het", side, xo, "2026")[3])
    # prevalence is the mix of the two parts, and still the survey's
    assert np.allclose(eq.population_prevalence(k, "women", x), nw.model.observed_prevalence(k, "2026", "wsm"), rtol=1e-3)
    every = Network(ds, NetOptions(n_draws=200, overrides={"trich_test_share": 1.0})).solve("het", "2026")
    assert every._parts(k, "women")[0].shape[0] == 2 and np.allclose(every._parts(k, "women")[0][1], 0)
    assert np.allclose(every.population_prevalence(k, "women", x), eq.population_prevalence(k, "women", x), rtol=1e-3)
    assert np.all(every.kap[k]["women"] > eq.kap[k]["women"])
    # nothing else that is fitted moves; a partner who tested negative yesterday is likelier to carry it than if every test looked
    assert np.array_equal(every.kap["chlamydia"]["women"], eq.kap["chlamydia"]["women"])
    a2, b2 = eq.st.classes.index("p2"), eq.st.behaviours["men"].index("annual")
    tested, usual = (eq._partner_state(k, "women", days_since_test=d)[a2, b2] for d in (1, None))
    tested_every = every._partner_state(k, "women", days_since_test=1)[a2, b2]
    assert np.all(tested < usual) and np.all(tested / usual > tested_every / every._partner_state(k, "women")[a2, b2])


def test_simulation_with_swab_coverage(ds):
    """The agent-based check gives each agent the trait (swabbed at a site or not) and agrees with
    the solved mix. Durations are lengthened so that the infection is far above threshold."""
    opts = dict(n_draws=8, elasticity=1.0, calibrate=False, budget=False, ongoing=False, overrides={"untreated_duration_years": 4.0})
    eq = Network(ds, NetOptions(**opts)).solve("msm", "2026")
    eq_full = Network(ds, NetOptions(partial_swabs=False, **opts)).solve("msm", "2026")
    sim = lambda e: simulate(e, "gonorrhea", 0, AbmOptions(population=5000, years=12, burn_in=4, seed=3)).query("cls == 'all'").set_index("site")
    r, r_full = sim(eq), sim(eq_full)
    assert np.allclose(r.simulated, r.equilibrium, rtol=0.05) and np.allclose(r_full.simulated, r_full.equilibrium, rtol=0.05)
    assert r.equilibrium["rectal"] > 1.08 * r_full.equilibrium["rectal"] and r.simulated["rectal"] > 1.05 * r_full.simulated["rectal"]


def test_symptomatic_share_by_pool(ds, nw):
    """Urethral chlamydia among MSM has its own share symptomatic (v0.23); other men keep the general value."""
    m = nw.model
    msm, other = (m._natural_history_at("chlamydia", "2016", "m", "urethral", pool)[1] for pool in ("msm", "wsm"))
    assert np.median(msm) > 2 * np.median(other)
    assert np.allclose(other, m._natural_history_at("chlamydia", "2016", "m", "urethral")[1])
    assert np.allclose(nw.natural_history("chlamydia", "msm", "men", "urethral", "2016")[1], msm)
    assert np.allclose(nw.natural_history("chlamydia", "het", "men", "genital", "2016")[1], other)
    # a higher share with symptoms means fewer untreated days, at any testing interval
    assert (m.untreated_days("chlamydia", "2016", "m", 365, pool="msm") < m.untreated_days("chlamydia", "2016", "m", 365)).all()


def test_encounters_with_new_partners_are_the_surveys(ds):
    """Heterosexual and WSW (v0.36): the distribution of encounters between new partnerships has the mean NSFG gives for that many
    new partners (data/nsfg_partnerships.csv), and is as unequal."""
    nw = Network(ds, NetOptions(n_draws=400))
    t = pd.read_csv(ds.root / "data" / "nsfg_partnerships.csv")
    seen = t[t.quantity == "mean encounters per new partner, first year"].set_index(["sex", "group"]).value
    for system in ("het", "wsw"):
        st = nw.structure(system, "2016")
        for group, n in (("1", 1), ("2", 2), ("3", 3), ("4", 4), ("5-6", 5.4)):
            mean = np.median(st.mean_encounters(n))
            assert min(seen["f", group], seen["m", group]) * 0.75 < mean < max(seen["f", group], seen["m", group]) * 1.25, group
        np.testing.assert_allclose(st.mean_encounters(0.1), st.mean_encounters(1))
        nodes, w = nw.model.encounter_nodes(st.encounters(5), st.enc_sd)
        assert 12 < np.median(nodes @ w) < 16 and 2 < np.median(st.encounters(5)) < 5
        once, many = (nodes <= 1) @ w, (nodes >= 50) @ w
        assert 0.2 < np.median(once) < 0.45 and 0.02 < np.median(many) < 0.12
    assert nw.structure("msm", "2016").enc is None and nw.structure("msm", "2016").enc_sd is None
    # without log_sd the spread is the acts_per_partnership row's, which the condom studies use
    a, b = nw.model.encounter_nodes(3.0)[0], nw.model.encounter_nodes(3.0, 1.7)[0]
    assert np.median(b.max(1)) > 3 * np.median(a.max(1))


def test_settled_and_dating(ds):
    """Heterosexual and WSW (v0.36): nobody holds an established partner alongside new ones unless `overlap` is on; then the partners
    in the exclusive class pass nothing on, and the others do. MSM do not change, and a person can be given ongoing partners
    of one kind."""
    kw = dict(n_draws=40, elasticity=0.5)
    base, over = (Network(ds, NetOptions(overlap=x, **kw)) for x in (False, True))
    for system, side in (("het", "women"), ("wsw", "women")):
        assert base.solve(system, "2016").st.ongoing is None
        eq = over.solve(system, "2016")
        st, k = eq.st, "trichomoniasis"
        assert eq.converged and list(st.ongoing) == ["established"] and st.exclusive == {"established": 0}
        np.testing.assert_allclose(eq.population_prevalence(k, side), over.survey_prevalence(k, system, "2016")[side]["any"], rtol=1e-4)
        assert (eq.inflow[k][side] > 0).all()
        # partners drawn only from the exclusive class bring nothing
        s2 = st.partner[side]
        inc = np.ones_like(eq.prev[k][s2])
        only = np.zeros_like(inc)
        only[0] = 1.0
        one = np.ones((1, 1, 1, over.D))
        assert not eq._ongoing_inflow(k, side, only, one).any() and eq._ongoing_inflow(k, side, inc, one).all()
    # someone who is dating has no established partner, whatever the population around them does
    single, dating, usual = (over.solve("het", "2016").person("chlamydia", "women", 5, "unscreened", ongoing=x)["lam_any"] for x in (0, "casual", "population"))
    np.testing.assert_array_equal(single, dating)
    assert (usual > single).all()
    a, b = (nw.solve("msm", "2016") for nw in (base, over))
    for k in a.pathogens:
        np.testing.assert_array_equal(a.lam[k]["men"], b.lam[k]["men"])
    lam = {x: a.person("gonorrhea", "men", 5, "quarterly", ongoing=x)["lam"] for x in (0, "casual", "main", "population")}
    assert (lam[0] <= lam["casual"]).all() and (lam["casual"] <= lam["population"]).all() and (lam[0].sum(0) < lam["casual"].sum(0)).all()
    np.testing.assert_allclose(lam["casual"] + lam["main"] - lam[0], lam["population"])
    with pytest.raises(ValueError, match="ongoing"):
        a.person("gonorrhea", "men", 5, "quarterly", ongoing="spouse")
