import copy

import numpy as np
import pytest

from safer import Dataset
from safer.abm import AbmOptions, refit, simulate
from safer.network import _COND, NetOptions, Network, gradient_weights, like_with_like


@pytest.fixture(scope="module")
def ds():
    return Dataset.load()


@pytest.fixture(scope="module")
def nw(ds):
    return Network(ds, NetOptions(n_draws=200))


def one_class(ds, **overrides):
    """A Network whose MSM system has a single class and no screening: a plain SIS model."""
    cfg = copy.deepcopy(ds.config)
    msm = cfg["network"]["systems"]["msm"]
    msm["classes"] = {"p5_9": {"label": "all", "upper": None}}
    msm["pathogens"] = ["syphilis"]
    small = Dataset(ds.root, ds.rows, ds.sources, cfg, ds._by_param, ds.targets)
    return Network(small, NetOptions(n_draws=64, elasticity=1.0, assortativity=0.0, calibrate=False, max_iter=20000, tol=1e-12,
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
    for k in eq.pathogens:
        target = nw.survey_prevalence(k, system, era)
        want = sum(sum(v.values()) for v in target.values())
        got = sum(eq.population_prevalence(k, s, c) for s, v in target.items() for c in v)
        assert np.allclose(got, want, rtol=1e-5), k
        assert (eq.kappa[k] > 0).all()
        # No monotonicity check by class: the more active classes screen more (and in 2026 use doxyPEP
        # more), and with like-with-like mixing their partners do too, so neither prevalence nor
        # acquisition has to rise with class in every draw.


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
    assert np.allclose(eq.per_partner("chlamydia", "women", "unscreened", own_class=at_class),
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
        assert (tested <= open_ + 1e-12).all() and (tested < open_).any()
        # one partner cannot give you more risk than their own chance of being infected
        a, b = eq.st.classes.index("p10_19"), eq.st.behaviours["men"].index("unscreened")
        infected = 1 - np.prod(1 - eq.prev[k]["men"][a, b], axis=0)
        assert (open_ <= infected + 1e-12).all()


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
    PrEPX band is an order of magnitude above the observed 2.47; the dataset value is close."""
    hr = {}
    for label, opt in [("proportional", NetOptions(n_draws=100, elasticity=1.0)), ("dataset", NetOptions(n_draws=100))]:
        v = Network(ds, opt).solve("msm", "2016").validate("prepx")
        hr[label] = float(v[(v.measure == "hazard_ratio") & (v.band == "51+")].model.iloc[0])
    assert hr["proportional"] > 20
    assert 1.5 < hr["dataset"] < 4.5


def test_validation_tables_cover_every_target(ds, nw):
    for cohort, c in nw.net["cohorts"].items():
        v = nw.solve(c["system"], c["era"]).validate(cohort)
        n = sum(1 for t in ds.targets if t["cohort"] == cohort and t["measure"] != "cohort_share")
        assert len(v) == n
        modelled = v[v.draws.notna()]
        assert all(np.isfinite(d).all() and (d >= 0).all() for d in modelled.draws)
    w, ess = gradient_weights(nw.solve("msm", "2016").validate("prepx"))
    assert np.isclose(w.sum(), 1) and 1 <= ess <= len(w)


def test_simulation_matches_equilibrium_far_from_threshold(ds):
    """Agent-based check: with gamma = 1 and no calibration, gonorrhea in the MSM system is far
    above threshold (several times its calibrated prevalence), where the comparison is well conditioned."""
    net = Network(ds, NetOptions(n_draws=8, elasticity=1.0, calibrate=False))
    eq = net.solve("msm", "2026")
    r = simulate(eq, "gonorrhea", 0, AbmOptions(population=5000, years=12, burn_in=4, seed=3))
    total = r[r.cls == "all"]
    assert (total.equilibrium > 0.05).all()
    assert np.allclose(total.simulated, total.equilibrium, rtol=0.2)
    # re-fitting kappa in the simulation should find a factor near 1 here
    factor, final, slope = refit(eq, "gonorrhea", 0, AbmOptions(population=5000, years=12, burn_in=4, seed=3), iterations=5, low=0.5, high=2.0)
    assert 0.8 < factor < 1.25 and slope > 0
    assert set(final.columns) >= {"side", "site", "cls", "simulated", "equilibrium"}


def test_network_config_errors_are_reported(ds):
    cfg = copy.deepcopy(ds.config)
    cfg["network"]["systems"]["msm"]["classes"]["p99"] = {"label": "x", "upper": None}
    cfg["network"]["behaviours"]["annual"]["condoms"] = "sometimes"
    bad = Dataset(ds.root, ds.rows, ds.sources, cfg, ds._by_param, ds.targets + [dict(ds.targets[0], cohort="nope")])
    errors = "\n".join(bad._validate_network())
    assert "no row activity_share_p99" in errors and "condoms must be" in errors and "cohort is not in network.yaml" in errors
    assert "class `upper` bounds" in errors
