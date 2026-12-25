"""Validate the dataset and run the reference Bernoulli Monte Carlo.

This is a reference implementation to prove the dataset is complete and to
sanity-check magnitudes; the analysis model can be built on it or replace it.

Acquisition, per pathogen k, per new partner:
    pi_k   = prevalence x undiagnosed_fraction      (syphilis: P&S rate x factor)
    a_k,a  = per_act x (1 - condom_use x condom_eff) x (1 - PrEP) x (1 - VE)
    P_k    = pi_k x (1 - doxyPEP_k) x [1 - prod over acts (1 - a_k,a)]
    annual = 1 - (1 - P_k)^N ; expected infections = N x P_k

Testing does not change acquisition. It changes how long a curable infection
goes untreated:
    duration = min(natural clearance, care if symptomatic, detection by screening)
reported as untreated-infection-days per year for CT, NG, syphilis, trichomoniasis.
"""

import csv
import math
import pathlib
import sys

import numpy as np
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
RNG = np.random.default_rng(20261124)
NDRAW = 20000
ERAS = ["1996", "2006", "2016", "2026"]
PATHOGENS = ["hiv", "hsv2", "gonorrhea", "chlamydia", "syphilis", "trichomoniasis", "hpv9v", "hbv"]
CURABLE = ["gonorrhea", "chlamydia", "syphilis", "trichomoniasis"]

rows = list(csv.DictReader(open(ROOT / "data" / "parameters.csv")))
sources = {r["source_id"] for r in csv.DictReader(open(ROOT / "data" / "sources.csv"))}
cfg = yaml.safe_load(open(ROOT / "data" / "strategies.yaml"))


def expand_strategies(cfg):
    """One concrete strategy per adherence level (same rule as lib/safer/data.py)."""
    levels, out = cfg.get("adherence_levels", {}), {}
    for name, st in cfg["strategies"].items():
        if "adherence" not in st:
            out[name] = st
            continue
        for level in st["adherence"]:
            lv = levels[level]
            new = {k: v for k, v in st.items() if k != "adherence"}
            new["base"], new["adherence"] = name, level
            new["condoms"] = {g: (lv["condoms"] if use else "none") for g, use in st["condoms"].items()}
            new["prep"] = lv["prep_oral"] if st["prep"] == "oral" else st["prep"]
            out[name if len(st["adherence"]) == 1 else f"{name}_{level}"] = new
    return out


cfg["strategies"] = expand_strategies(cfg)

ACT_VOCAB = {"all", "vaginal", "anal", "oral", "vaginal_receptive", "vaginal_insertive", "anal_receptive", "anal_insertive",
             "fellatio_giving", "fellatio_receiving", "cunnilingus_giving", "cunnilingus_receiving",
             "digital_genital", "genital_genital", "toy_shared"}

# ---------------------------------------------------------------- validation
errors = []
for i, r in enumerate(rows):
    for s in filter(None, r["sources"].split(";")):
        if s.rstrip("+") not in sources:
            errors.append(f"row {i} {r['param_id']}: unknown source {s}")
    if r["quality"] not in {"A", "B", "C", "X"}:
        errors.append(f"row {i}: bad quality {r['quality']}")
    if r["basis"] not in {"measured", "derived", "extrapolated", "assumed", "scenario", "definitional"}:
        errors.append(f"row {i}: bad basis {r['basis']}")
    if r["basis"] in {"derived", "extrapolated", "assumed"} and len(r["notes"]) < 40:
        errors.append(f"row {i} {r['param_id']} {r['pathogen']}: {r['basis']} row without an explanatory note")
    for a in r["act"].split(";"):
        if a not in ACT_VOCAB:
            errors.append(f"row {i} {r['param_id']}: unknown act {a}")
    if r["population"] not in {"all", "msw", "wsm", "msm", "wsw"} or r["host"] not in {"all", "f", "m"}:
        errors.append(f"row {i}: bad population/host")
    if r["era"] not in ERAS + ["all"]:
        errors.append(f"row {i}: bad era {r['era']}")
    if r["dist"] == "pert":
        lo, mo, hi = float(r["low"]), float(r["mode"]), float(r["high"])
        if not (lo <= mo <= hi) or lo == hi:
            errors.append(f"row {i} {r['param_id']} {r['pathogen']}: bad pert {lo},{mo},{hi}")
    if r["dist"] in ("lognormal", "inverse_gamma") and not (0 < float(r["low"]) < float(r["mode"]) < float(r["high"])):
        errors.append(f"row {i}: bad {r['dist']}")
    if r["quality"] in {"A", "B"} and not r["sources"]:
        errors.append(f"row {i} {r['param_id']} {r['pathogen']}: graded {r['quality']} with no source")
if errors:
    print("\n".join(errors))
    sys.exit(1)
print(f"validation ok: {len(rows)} rows, every source id resolves")

# ---------------------------------------------------------------- sampling
_cache = {}


def sample(idx):
    if idx in _cache:
        return _cache[idx]
    r = rows[idx]
    d = r["dist"]
    if d == "point":
        x = np.full(NDRAW, float(r["mode"]))
    elif d == "uniform":
        x = RNG.uniform(float(r["low"]), float(r["high"]), NDRAW)
    elif d == "pert":
        lo, mo, hi = float(r["low"]), float(r["mode"]), float(r["high"])
        a = 1 + 4 * (mo - lo) / (hi - lo)
        b = 1 + 4 * (hi - mo) / (hi - lo)
        x = lo + RNG.beta(a, b, NDRAW) * (hi - lo)
    elif d == "lognormal":
        med, hi = float(r["mode"]), float(r["high"])
        x = np.exp(RNG.normal(math.log(med), math.log(hi / med) / 1.96, NDRAW))
    elif d == "inverse_gamma":
        # a duration whose rate (1 / duration) is Gamma: median `mode`, 97.5th percentile `high`
        from scipy import optimize, stats
        med, hi = float(r["mode"]), float(r["high"])
        shape = optimize.brentq(lambda a: stats.gamma.ppf(0.5, a) / stats.gamma.ppf(0.025, a) - hi / med, 0.05, 1000.0)
        x = 1.0 / RNG.gamma(shape, (1.0 / med) / stats.gamma.ppf(0.5, shape), NDRAW)
    else:
        raise ValueError(d)
    _cache[idx] = x
    return x


ACTS = ["vaginal_receptive", "vaginal_insertive", "anal_receptive", "anal_insertive",
        "fellatio_giving", "fellatio_receiving", "cunnilingus_giving", "cunnilingus_receiving"]
ACT_GROUP = {a: g for g, acts in cfg["condom_act_groups"].items() for a in acts}
ACT_SITE = {a: site for site, acts in cfg["exposure_sites"].items() for a in acts}


def get(pid, pathogen="all", era="all", population="all", host="all", act="all", default=None):
    """Most specific matching row wins (exact match beats 'all' on each key).
    The act column may hold several acts separated by ';'."""
    best, best_score = None, -1
    for i, r in enumerate(rows):
        if r["param_id"] != pid:
            continue
        paths = r["pathogen"].split(";")
        acts = r["act"].split(";")
        if pathogen not in paths and "all" not in paths:
            continue
        if act not in acts and "all" not in acts:
            continue
        if r["era"] not in (era, "all") or r["population"] not in (population, "all") or r["host"] not in (host, "all"):
            continue
        score = ((pathogen in paths) + (r["era"] == era) + (r["population"] == population)
                 + (r["host"] == host) + (act in acts))
        if score > best_score:
            best, best_score = i, score
    if best is None:
        if default is None:
            raise KeyError((pid, pathogen, era, population, host, act))
        return np.full(NDRAW, float(default))
    return sample(best)


# ---------------------------------------------------------------- components
def hpv_vaccine_effect(era, host):
    """VE_eff = efficacy_naive x type_coverage(era) x (1 - prior_exposure(age at vaccination)).
    Licensed age band only sets off_label; a product not licensed for this host/era gives 0."""
    age = get("focal_age_at_hpv_vaccination")[0]
    band = "le18" if age <= 18 else "19_26" if age <= 26 else "27_45"   # >45 reuses 27_45 (optimistic)
    available = get("hpv_vaccine_available_to_host", "hpv9v", era, host=host)[0] > 0
    if not available:
        return np.zeros(NDRAW), False
    max_age = get("hpv_vaccine_licensed_max_age", "hpv9v", era, host=host)[0]
    ve = (get("hpv_vaccine_efficacy_naive", "hpv9v")
          * get("hpv_vaccine_type_coverage", "hpv9v", era)
          * (1 - get(f"hpv_prior_exposure_fraction_{band}", "hpv9v")))
    return ve, bool(age > max_age)


def condom_use(mode, era, group, pool):
    if mode == "none":
        return 0
    if mode == "always":
        return 1.0
    return get("condom_use_prob_realistic", "all", era, pool, act=group)


def anachronisms(strat, era):
    s = cfg["strategies"][strat]
    av = cfg["availability"][era]
    out = []
    if s["prep"] != "none" and not av["prep"]:
        out.append("prep")
    if s["prep"] == "lenacapavir" and era != "2026":
        out.append("lenacapavir")
    if s["doxypep"] and not av["doxypep"]:
        out.append("doxypep")
    return out


def partner_risk(pathogen, era, scenario, strat):
    """Probability of acquiring `pathogen` from one new partner."""
    s = cfg["strategies"][strat]
    prof = cfg["act_profiles"][scenario["profile"]]
    pool, host = scenario["partner_pool"], prof["host"]
    if pathogen == "syphilis":
        # v0.22: incidence (counted diagnoses x infections per counted diagnosis) x expected untreated time under
        # symptom-driven care: symptomatic infections are treated after t_sym unless they clear first (exponential clearance).
        d = get("untreated_duration_years", pathogen) * 365.0
        untreated = d * (1 - get("p_symptomatic", pathogen) * np.exp(-get("days_to_treatment_if_symptomatic") / d)) / 365.0
        pi = (get("syphilis_diagnosis_rate_per_100k", pathogen, era, pool) / 1e5
              * get("syphilis_infections_per_diagnosis", pathogen, era, pool) * untreated)
    else:
        pi = get("prevalence", pathogen, era, pool) * get("undiagnosed_fraction", pathogen, era, pool)

    n = get("acts_per_partnership")
    mult = np.ones(NDRAW)
    if pathogen == "hiv":
        mult = mult * get("undiagnosed_infectivity_multiplier", "hiv")
        if s["prep"] != "none":
            mult = mult * (1 - get(f"prep_efficacy_{s['prep']}", "hiv", era))
    # vaccines: a list of chosen vaccines, or "cohort" (age-cohort coverage x efficacy)
    vac = s["vaccines"]
    if pathogen == "hbv" or pathogen == "hpv9v":
        ve = get("vaccine_efficacy", "hbv", era, host=host) if pathogen == "hbv" else hpv_vaccine_effect(era, host)[0]
        if vac == "cohort":
            ve = ve * get("vaccination_coverage", pathogen, era, host=host)
        elif {"hbv": "hbv", "hpv9v": "hpv"}[pathogen] not in vac:
            ve = ve * 0
        mult = mult * (1 - ve)

    def log_escape(act, rate):
        """Per-encounter log-escape for an act that occurs on a fraction `rate` of encounters:
        log(1 - rate * a), not rate * log(1 - a)."""
        a = np.clip(get("per_act", pathogen, act=act) * mult, 0, 1)
        group = ACT_GROUP[act]
        u = condom_use(s["condoms"][group], era, group, pool)
        if not (np.isscalar(u) and u == 0):
            a = a * (1 - u * get("condom_effectiveness", pathogen, act=act))
        return np.log1p(-np.clip(rate * a, 0, 1 - 1e-12))

    def by_site(acts_rates):
        out = {}
        for act, rate in acts_rates:
            out[ACT_SITE[act]] = out.get(ACT_SITE[act], 0) + n * log_escape(act, rate)
        return out

    main = by_site([(prof["main"], 1.0)])
    groups = []
    for g in prof["groups"].values():
        frac = get(g["frac"])
        groups.append((get(g["p_include"]), by_site([(a, frac) for a in g["acts"]])))

    # Mixture over which optional act groups a partnership includes.
    # DoxyPEP is applied per exposure site to the probability that the site is infected.
    p_inf = np.zeros(NDRAW)
    for mask in range(2 ** len(groups)):
        w = np.ones(NDRAW)
        sites = dict(main)
        for j, (p_inc, g_sites) in enumerate(groups):
            if mask >> j & 1:
                w = w * p_inc
                for site, L in g_sites.items():
                    sites[site] = sites.get(site, 0) + L
            else:
                w = w * (1 - p_inc)
        escape = np.ones(NDRAW)
        for site, L in sites.items():
            p_site = 1 - np.exp(L)
            if s["doxypep"]:
                site_act = cfg["exposure_sites"][site][0]
                p_site = p_site * (1 - get("doxypep_efficacy", pathogen, "2026", act=site_act, default=0))
            escape = escape * (1 - p_site)
        p_inf = p_inf + w * (1 - escape)
    return pi * p_inf


def untreated_days(pathogen, era, host, interval, asked=None):
    """Days an acquired curable infection goes untreated (one stochastic realization per draw).
    `asked`: days between the trichomoniasis tests the person asks for when their routine panel leaves it out."""
    # Natural history is keyed by exposure site in the dataset (v0.9); the reference model uses the
    # host's genital site for every infection.
    genital = {"m": "vaginal_insertive", "f": "vaginal_receptive"}[host]
    t_clear = RNG.exponential(get("untreated_duration_years", pathogen, host=host, act=genital) * 365.0)
    symptomatic = RNG.random(NDRAW) < get("p_symptomatic", pathogen, host=host, act=genital)
    t_sym = get("days_to_treatment_if_symptomatic")
    if interval:
        if pathogen in ("chlamydia", "gonorrhea"):
            sens = get("bacterial_test_sensitivity", pathogen, era)
        elif pathogen == "syphilis":
            sens = get("syphilis_test_sensitivity", "syphilis")
        else:
            sens = get("trich_test_sensitivity", "trichomoniasis", era)
        misses = RNG.geometric(np.clip(sens, 1e-6, 1)) - 1
        t_screen = RNG.uniform(0, interval, NDRAW) + interval * misses
        if pathogen == "trichomoniasis":
            # only a share of people's routine tests look for it (v0.44): the rest are never screened for it
            # unless the person asks for the test themselves (v0.45: the 2026 ideals do, at every routine test)
            t_asked = RNG.uniform(0, asked, NDRAW) + asked * (RNG.geometric(np.clip(sens, 1e-6, 1)) - 1) if asked else np.inf
            t_screen = np.where(RNG.random(NDRAW) < get("trich_test_share", "trichomoniasis", era, host=host), t_screen, t_asked)
    else:
        t_screen = np.full(NDRAW, np.inf)
    t_detect = np.where(symptomatic, t_sym, t_screen)
    return np.minimum(t_clear, t_detect)


# ---------------------------------------------------------------- run
# The reference model covers the heterosexual scenarios only (v0.4 scope). MSM
# profiles need site-specific prevalence and multi-act main profiles: see lib/safer.
SCENARIOS = [sc for sc in cfg["scenarios"]["profiles"] if sc["partner_pool"] in ("msw", "wsm")]
out = []
for sc in SCENARIOS:
    host = cfg["act_profiles"][sc["profile"]]["host"]
    for era in ERAS:
        for strat, s in cfg["strategies"].items():
            if "pools" in s and not {"msw", "wsm"} & set(s["pools"]):      # the MSM and WSW ideals
                continue
            per = {k: partner_risk(k, era, sc, strat) for k in PATHOGENS}
            days = {k: untreated_days(k, era, host, s["testing_interval_days"], s.get("trich_test_interval_days")) for k in CURABLE}
            anach = anachronisms(strat, era)
            native = s["native_era"] in (None, era)
            _, off_label = hpv_vaccine_effect(era, host)
            for N in cfg["scenarios"]["new_partners_per_year"]:
                annual = {k: 1 - (1 - p) ** N for k, p in per.items()}
                any_inf = 1 - np.prod([1 - a for a in annual.values()], axis=0)
                any_ex_hpv = 1 - np.prod([1 - a for k, a in annual.items() if k != "hpv9v"], axis=0)
                q = sum(N * per[k] * get("qaly_loss_per_infection", k, era, host=host) for k in PATHOGENS)
                d = sum(N * per[k] * days[k] for k in CURABLE)
                row = dict(profile=sc["profile"], partner_pool=sc["partner_pool"], era=era, strategy=strat,
                           partners=N, native=native, anachronistic=";".join(anach),
                           hpv_off_label=bool(off_label and "hpv" in s["vaccines"]))
                for name, x in [("p_any", any_inf), ("p_any_ex_hpv", any_ex_hpv), ("qaly", q), ("untreated_days", d)]:
                    row[f"{name}_median"] = float(np.median(x))
                    row[f"{name}_p05"] = float(np.quantile(x, 0.05))
                    row[f"{name}_p95"] = float(np.quantile(x, 0.95))
                for k in PATHOGENS:
                    row[f"p_{k}_median"] = float(np.median(annual[k]))
                out.append(row)

with open(ROOT / "scripts" / "reference_output.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0]))
    w.writeheader()
    w.writerows(out)


def show(r):
    return (f"{r['p_any_median']:.3f} [{r['p_any_p05']:.3f}-{r['p_any_p95']:.3f}]  "
            f"exHPV {r['p_any_ex_hpv_median']:.3f}  QALY {r['qaly_median']:.4f}  "
            f"days {r['untreated_days_median']:5.1f}  HIV {r['p_hiv_median']:.1e}")


for sc in SCENARIOS:
    print(f"\n{sc['profile']} with partners from the {sc['partner_pool']} pool, 5 new partners/yr, each decade's ideal in its own era")
    print("  medians; P(any) shown with 90% interval; days = untreated curable-STI days/yr")
    for era in ERAS:
        for r in out:
            if r["profile"] == sc["profile"] and r["partners"] == 5 and r["era"] == era and r["native"]:
                print(f"  {era} {r['strategy']:<30} {show(r)}")
