import numpy as np
import pandas as pd
import pytest

from safer import DEFAULT_DATASET, Dataset, Draws, Model, Options, expected_untreated_days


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
    run = Model(ds, Options(acts="uncertainty", min_acts=0, n_draws=20000)).run()
    m = run.summary(metrics=("p_any", "p_any_ex_hpv", "qaly")).merge(
        ref, on=["profile", "era", "strategy", "partners"], suffixes=("", "_ref"))
    assert len(m) == len(ref)
    for col in ("p_any_median", "p_any_ex_hpv_median", "qaly_median"):
        rel = (m[col] / m[col + "_ref"] - 1).abs()
        assert rel.max() < 0.05, col


def test_monotone_in_partners_and_condoms(ds):
    run = Model(ds, Options(n_draws=2000)).run(eras=["2026"], strategies=["ideal_2026_biomedical",
                                                                          "ideal_2026_biomedical_condoms"])
    for prof in ("receptive_vaginal", "insertive_vaginal"):
        bio = run.cell(prof, "2026", "ideal_2026_biomedical")
        both = run.cell(prof, "2026", "ideal_2026_biomedical_condoms")
        assert np.all(run.metrics(bio, 5)["p_any"] <= run.metrics(bio, 15)["p_any"])
        assert np.all(run.metrics(both, 5)["p_any"] <= run.metrics(bio, 5)["p_any"] + 1e-12)
