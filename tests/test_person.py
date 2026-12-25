import numpy as np
import pytest

from safer import Cell, Dataset, Network, NetOptions, PersonRun, analysis
from safer.model import CURABLE, METRICS, SHORT_LABELS

BIO = "ideal_2026_biomedical_perfect"


@pytest.fixture(scope="module")
def nw():
    return Network(Dataset.load(), NetOptions(n_draws=200))


@pytest.fixture(scope="module")
def run(nw):
    return PersonRun(nw)


@pytest.mark.parametrize("profile,pool,system,side", [("versatile_anal", "msm", "msm", "men"), ("receptive_vaginal", "msw", "het", "women"),
                                                      ("insertive_vaginal", "wsm", "het", "men"), ("wsw", "wsw", "wsw", "women")])
def test_matches_the_network_models_own_person(nw, run, profile, pool, system, side):
    """In each population's own role the numbers are `Equilibrium.annual_risk`'s."""
    you = {"ongoing": "casual"} if system == "msm" else {}
    want = nw.solve(system, "2026").annual_risk(side, 5, BIO, **you)
    got = run.metrics(run.cell(profile, "2026", BIO, pool), 5)
    for mine, theirs in [("p_any", "any"), ("p_any_ex_hpv", "any_ex_hpv"),
                         ("p_any_ex_hpv_trich", "any_ex_hpv_trich"), ("p_hpv", "hpv"), ("p_curable", "curable"), ("infections", "infections"), ("qaly", "qaly")]:
        assert np.allclose(got[mine], want[theirs], rtol=1e-9), mine
    for k in nw.solve(system, "2026").pathogens:
        assert np.allclose(got[f"annual_{k}"], want[k], rtol=1e-9), k


def test_the_check_is_the_strategy_model_on_the_same_draws(nw, run):
    cells = [Cell("receptive_anal", "msm", "2016", "ideal_msm_2016_perfect"), Cell("receptive_vaginal", "msw", "2026", BIO)]
    a, b = run.simple(cells), nw.model.run(cells=cells)
    for c in cells:
        for m in METRICS:
            assert np.array_equal(a.metrics(c, 5)[m], b.metrics(c, 5)[m])
    r = analysis.paired(run, cells[1], cells[1], "qaly", 5, run_b=a)
    assert np.isfinite(r["ratio_median"])


def test_roles(nw, run):
    """Someone only ever receptive or insertive has no infection at the site those acts leave out, partners'
    sites likewise, and HIV ranks receptive > versatile > insertive."""
    none = {p: Cell(p, "msm", "2026", "none") for p in ("receptive_anal", "versatile_anal", "insertive_anal")}
    site = lambda p, k: run.rates(none[p], 5)[2][run.pathogens.index(k)]
    for k in ("chlamydia", "gonorrhea"):
        assert not np.any(site("insertive_anal", k)["rectal"]) and np.all(site("receptive_anal", k)["rectal"] > 0)
        # a receptive man's urethra is exposed only to mouths, so much less of his risk is there
        assert np.median(site("receptive_anal", k)["urethral"]) < np.median(site("insertive_anal", k)["urethral"])
    hiv = [np.median(run.metrics(none[p], 5)["p_hiv"]) for p in ("receptive_anal", "versatile_anal", "insertive_anal")]
    assert hiv[0] > hiv[1] > hiv[2]
    # the versatile profile passed explicitly is the population's own
    eq = nw.solve("msm", "2026")
    a, b = (eq.person("gonorrhea", "men", 5, "none", ongoing="population", profile=p)["lam_any"] for p in (None, "versatile_anal"))
    assert np.array_equal(a, b)
    with pytest.raises(ValueError):
        eq.person("gonorrhea", "men", 5, "quarterly", profile="receptive_anal")


def test_dropping_an_act_group(nw, run):
    """Leaving oral sex out lowers a person's risk and empties the throat; the population does not move. HPV is
    allowed a few percent either way: with a multiplier per site the any-site rate uses their average
    (`Equilibrium.person`), which moves when the throat, with its low one, is left out."""
    bare = PersonRun(nw, drop=("oral",))
    for prof, pool in nw.model.scenarios():
        c = Cell(prof, pool, "2026", BIO)
        a, b = bare.metrics(c, 5), run.metrics(c, 5)
        assert np.all(a["p_any_ex_hpv"] <= b["p_any_ex_hpv"] + 1e-12)
        assert np.median(a["p_hpv"] / b["p_hpv"]) < 1.05
    c = Cell("versatile_anal", "msm", "2026", BIO)
    assert not np.any(bare.rates(c, 5)[2][run.pathogens.index("gonorrhea")]["pharyngeal"])
    nothing = PersonRun(nw, drop=("main", "oral", "genital", "toys"))
    assert not np.any(nothing.metrics(Cell("wsw", "wsw", "2026", BIO), 5)["infections"])


def test_every_measure_and_era(run):
    """Every era solves, 1996 included, and each measure is finite and ordered sensibly."""
    for prof, pool in run.model.scenarios():
        for s, e in run.model.native_strategies(pool, "perfect").items():
            m = run.metrics(run.cell(prof, e, s, pool), 5)
            base = run.metrics(run.cell(prof, e, "none", pool), 5)
            assert set(SHORT_LABELS) <= set(m) and all(np.all(np.isfinite(m[x])) for x in SHORT_LABELS if x != "qaly_duration_scaled")
            assert np.median(m["qaly"]) < np.median(base["qaly"]), (prof, s)
            assert np.all(m["p_any_ex_hpv"] <= m["p_any"] + 1e-12)


def test_what_the_options_do(nw, run):
    """No calibration changes levels, not the solved population; `always_ask` matters only where nobody asks;
    ongoing partners add risk; added strategies stay out of the decade ideals."""
    c, none = Cell("versatile_anal", "msm", "2026", BIO), Cell("receptive_vaginal", "msw", "2026", "none")
    kap = nw.solve("msm", "2026").kap["gonorrhea"]["men"].copy()
    assert not np.allclose(PersonRun(nw, calibrated=False).metrics(c, 5)["p_curable"], run.metrics(c, 5)["p_curable"])
    assert np.array_equal(nw.solve("msm", "2026").kap["gonorrhea"]["men"], kap)
    asks = PersonRun(nw, always_ask=True)
    assert np.array_equal(asks.metrics(c, 5)["qaly"], run.metrics(c, 5)["qaly"])
    assert np.all(asks.metrics(none, 5)["p_herpes"] < run.metrics(none, 5)["p_herpes"])
    assert np.array_equal(asks.metrics(none, 5)["p_hiv"], run.metrics(none, 5)["p_hiv"])      # people with HIV always disclose
    assert np.all(PersonRun(nw, ongoing=0).metrics(c, 5)["p_curable"] < run.metrics(c, 5)["p_curable"])
    ideals = run.model.native_strategies("msm")
    run.add_strategies({"bio_no_doxy": dict(base=BIO, doxypep=False)})
    assert run.model.native_strategies("msm") == ideals
    assert np.all(run.metrics(run.cell("versatile_anal", "2026", "bio_no_doxy", "msm"), 5)["p_curable"] > run.metrics(c, 5)["p_curable"])


def test_untreated_days_follow_testing(run):
    """Quarterly testing leaves fewer untreated days per infection than none, for the same infections."""
    c = run.cell("versatile_anal", "2026", BIO, "msm")
    m = run.metrics(c, 5)
    curable = sum(m[f"infections_{k}"] for k in CURABLE)
    none = run.metrics(run.cell("versatile_anal", "2026", "none", "msm"), 5)
    assert np.all(m["untreated_days"] / curable < none["untreated_days"] / sum(none[f"infections_{k}"] for k in CURABLE))
    assert np.all(m["qaly_duration_scaled"] < m["qaly"])


def test_a_second_run_can_add_the_same_strategy(nw):
    """Runs on one network share its model: adding a strategy to the second one must register its cells there too."""
    extra = {"condoms_never": dict(base="ideal_1996_perfect", condoms={g: "none" for g in ("vaginal", "anal", "oral", "barrier")}, pools=["msw", "wsm"])}
    runs = [PersonRun(nw, cells=[]), PersonRun(nw, cells=[], drop=("oral",))]
    for r in runs:
        r.add_strategies(extra)
        never = r.cell("receptive_vaginal", "2016", "condoms_never", "msw")
        assert np.all(r.metrics(never, 5)["p_curable"] > r.metrics(Cell("receptive_vaginal", "msw", "2016", "ideal_1996_perfect"), 5)["p_curable"])


def test_rates_worked_out_in_other_processes_are_the_same(tmp_path, monkeypatch):
    """`precompute` gives the arrays `rates` gives, and leaves the same dataset rows recorded as consulted, in the
    same order, whether the results come from worker processes or from the directory another program left them in."""
    from safer.network import solve_many
    monkeypatch.setenv("SAFER_SOLVE_CACHE", str(tmp_path))
    ds = Dataset.load()
    extra = {"what_if": dict(base=BIO, label="what if", doxypep=False)}
    cells = [Cell("receptive_vaginal", "msw", "2026", BIO), Cell("insertive_vaginal", "wsm", "2026", "ideal_2016_realistic"),
             Cell("versatile_anal", "msm", "2026", BIO), Cell("receptive_anal", "msm", "2026", "none"), Cell("wsw", "wsw", "2026", "none")]

    def everything(precompute):
        """the rates of several kinds of run on one network, asked for in a fixed order, and the rows consulted"""
        nw = Network(ds, NetOptions(n_draws=60))
        solve_many([(nw, system, "2026") for system in nw.net["systems"]], shared=True)
        runs = [PersonRun(nw), PersonRun(nw, drop=("oral",)), PersonRun(nw, ongoing=0, calibrated=False), PersonRun(nw, always_ask=True)]
        runs[0].add_strategies(extra)
        asked = [(r, c, n) for r in runs for c in cells for n in (2, 5)] + [(runs[0], Cell("receptive_vaginal", "msw", "2026", "what_if"), 5)]
        if precompute:
            for r in runs:
                r.precompute([(c, n) for q, c, n in asked if q is r], workers=2)
                assert len(r._ready) == sum(q is r for q, _, _ in asked)
                assert all(isinstance(v, str) for v in r._ready.values()) == (precompute != "no directory")
        out = []
        for r, c, n in asked:
            out.append(r.rates(c, n))
            r.metrics(c, n)                 # what a notebook does between two cells: this consults rows of its own
        return out, list(nw.model.draws.used)

    monkeypatch.setenv("SAFER_WORKERS", "1")
    here, rows_here = everything(False)
    monkeypatch.delenv("SAFER_WORKERS")
    for how in ("in workers", "from disk", "no directory"):
        if how == "no directory":           # nothing is kept: the workers are handed the populations in temporary files
            monkeypatch.delenv("SAFER_SOLVE_CACHE")
        there, rows_there = everything(how)
        assert rows_there == rows_here, how
        for (lam, immune, shares), (lam2, immune2, shares2) in zip(here, there):
            assert np.array_equal(lam, lam2) and np.array_equal(immune, immune2), how
            assert len(shares) == len(shares2) and all(a.keys() == b.keys() and all(np.array_equal(a[s], b[s]) for s in a) for a, b in zip(shares, shares2)), how
