"""New and established partners of heterosexual people, from the NSFG public-use files (dataset v0.36).

    .venv/bin/python -I safer-dataset/scripts/derive_nsfg.py            # writes data/nsfg_partnerships.csv
    .venv/bin/python -I safer-dataset/scripts/derive_nsfg.py --check    # recomputes and compares with it

The National Survey of Family Growth (2006-10, 2011-13, 2013-15, 2015-17, 2017-19; ages 15-44, then 15-49)
records, for each person's three most recent opposite-sex partners in the past 12 months, the months of first
and last sex, and for the person the number of partners in the year and how often they had sex in the last 4
weeks. No published table splits sex between new and established partners, so this script does, from CDC's
microdata (about 300 MB, downloaded once into the gitignored cache/nsfg/).

Definitions
    new           first sex within the 12 months before the interview
    established   first sex earlier than that (which need not mean a relationship)
    now           last sex with them in the month of the interview or the month before
    overlap       sex with an established partner went on for a month or more after a new one began

What limits it: self-report; only the three most recent partners are described, so anything said about people
with four or more rests on those three; dates are to the month; men's partner counts are top-coded at 7; women
seldom report sex "only once" (their one-time partners show up as first and last sex in the same month). The
intervals are from a bootstrap over people and ignore the survey's clustering, so they are too narrow.
"""
from __future__ import annotations

import argparse
import pathlib
import re
import urllib.request

import numpy as np
import pandas as pd

ROOT = pathlib.Path(__file__).resolve().parents[1]
CACHE = ROOT / "cache" / "nsfg"
OUT = ROOT / "data" / "nsfg_partnerships.csv"
URL = "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NSFG/"
CYCLES = {"2006_2010": ("", "WGTQ1Q16"), "2011_2013": ("Data", "WGT2011_2013"), "2013_2015": ("Data", "WGT2013_2015"),
          "2015_2017": ("Data", "WGT2015_2017"), "2017_2019": ("Data", "WGT2017_2019")}
PER_YEAR = 365.25 / 28                                        # 4-week counts to a year
MONTH = 30.44 / 28                                            # months to 4-week periods
COLUMN = re.compile(r'_column\((\d+)\)\s+(\w+)\s+(\S+)\s+%(\d+)\w*\s+"(.*)"')


def fetch(name: str, folder: str) -> pathlib.Path:
    path = CACHE / name
    if not path.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        part = path.with_suffix(path.suffix + ".part")
        urllib.request.urlretrieve(URL + folder + name, part)
        part.rename(path)
    return path


def read(cycle: str, who: str):
    """function giving one variable of a file as floats (NaN where the cycle lacks it), and the number of people"""
    spec = {}
    for line in open(fetch(f"{cycle}_{who}Setup.dct", "stata/"), errors="replace"):
        m = COLUMN.search(line)
        if m:
            spec[m[3].upper()] = (int(m[1]) - 1, int(m[4]))
    lines = [x.rstrip("\r\n") for x in open(fetch(f"{cycle}_{who}{CYCLES[cycle][0]}.dat", ""), errors="replace")]

    def get(v):
        if v not in spec:
            return np.full(len(lines), np.nan)
        a, w = spec[v]
        return pd.to_numeric(pd.Series([x[a:a + w].strip() for x in lines]), errors="coerce").to_numpy(float)
    return get, len(lines)


def load() -> tuple[pd.DataFrame, pd.DataFrame]:
    """(people who have ever had sex, their described partners of the past year)"""
    people, partners = [], []
    for cycle, (_, weight) in CYCLES.items():
        for who, sex in (("FemResp", "f"), ("Male", "m")):
            g, n = read(cycle, who)
            f = sex == "f"
            r = pd.DataFrame(dict(id=[f"{cycle}{sex}{i}" for i in range(n)], cycle=cycle, sex=sex, parts=g("PARTS1YR"),
                                  freq=g("PST4WKSX" if f else "SEXFREQ"), interview=g("CMINTVW"), last_ever=g("LSEXDATE"), marital=g("RMARITAL"), w=g(weight)))
            people.append(r)
            for i in (1, 2, 3):
                x = "" if i == 1 else str(i)
                old = cycle == "2006_2010"
                last = g(("CMLSEXX" if old else "CMLSEX") + x) if f else g(f"CMLSXP{i}")
                current = g("P1YCURRP" + x) if f else g(f"P{i}CURRPRT" if old else "PXCURRPRT" + x)
                partners.append(pd.DataFrame(dict(id=r.id, i=i, dur=g(f"PARTDUR{i}"), last=r.last_ever if i == 1 else last, current=current)))
    R = pd.concat(people, ignore_index=True)
    R = R[R.parts.notna() & (R.parts < 90)]
    R = R[(R.parts > 0) | (R.last_ever < 9990)]
    P = pd.concat(partners, ignore_index=True).merge(R, on="id")
    P = P[(P.parts >= P.i) & P.dur.notna() & (P["last"] < 9000)]
    P = P[P.interview - P["last"] <= 12].copy()
    P["once"] = P.dur == 997
    P["months"] = np.where(P.once, 0, P.dur)                  # first to last sex so far
    P["first"] = P["last"] - P.months
    P["since"], P["gone"] = P.interview - P["first"], P.interview - P["last"]
    P["new"] = P.since <= 12
    P["now"] = P.gone <= 1
    P["going"] = (P.current == 1) | (P.current.isna() & P.now)
    return R, P


def wmean(x, w) -> float:
    return float((np.asarray(x, float) * w).sum() / np.sum(w))


def floored(mean: float, sigma: float, n: int = 400_001) -> np.ndarray:
    """quantiles of a lognormal with a floor of one, whose mean before flooring is `mean`"""
    from scipy.special import ndtri
    z = ndtri((np.arange(n) + 0.5) / n)
    return np.maximum(mean * np.exp(sigma * z - sigma ** 2 / 2), 1.0)


def top_fifth(x: np.ndarray) -> float:
    x = np.sort(x)
    return float(x[-len(x) // 5:].sum() / x.sum())


def derive() -> pd.DataFrame:
    R, P = load()
    rng = np.random.default_rng(20261217)
    rows = []

    def add(table, sex, group, quantity, value, n, low=np.nan, high=np.nan):
        rows.append(dict(table=table, sex=sex, group=group, quantity=quantity, value=value, low=low, high=high, n=int(n)))

    def add_mean(table, sex, group, quantity, x, w):
        x, w = np.asarray(x, float), np.asarray(w, float)
        b = [wmean(x[i], w[i]) for i in (rng.integers(0, len(x), len(x)) for _ in range(300))]
        add(table, sex, group, quantity, wmean(x, w), len(x), *np.percentile(b, [2.5, 97.5]))

    by = P.groupby("id")
    S = pd.DataFrame(dict(seen=by.size(), new=by.new.sum(), old=by.new.apply(lambda x: (~x).sum())))
    S["old_now"] = P[~P.new & P.now].groupby("id").size()
    S["new_now"] = P[P.new & P.now & ~(P.once & (P.gone > 0))].groupby("id").size()
    S["old_last"] = P[~P.new].groupby("id")["last"].max()
    S["new_first"] = P[P.new].groupby("id")["first"].min()
    S["overlap"] = (S.old_last - S.new_first).fillna(0)       # months an established partner went on after the first new one
    T = R.merge(S, left_on="id", right_index=True, how="left")
    T[["seen", "new", "old", "old_now", "new_now", "overlap"]] = T[["seen", "new", "old", "old_now", "new_now", "overlap"]].fillna(0)
    T["f"] = T.freq.where(T.freq < 900).clip(upper=60)
    bands = {"0-1": (0, 1), "2": (2, 2), "3-4": (3, 4), "5-9": (5, 9), "10+": (10, 99)}

    for sex in "fm":
        # 1. who has new and established partners, by partners in the past year
        for band, (lo, hi) in bands.items():
            q = T[(T.sex == sex) & T.parts.between(lo, hi) & (T.seen >= T.parts.clip(upper=3))]
            if len(q) < 200:
                continue
            # partners not described are taken to be new (they are the less recent of four or more)
            add_mean("partners", sex, band, "new partners a year", q.parts - q.old, q.w)
            add_mean("partners", sex, band, "has an established partner now", q.old_now > 0, q.w)
            if lo >= 2:
                add_mean("partners", sex, band, "established partner went on 1+ months after a new one began", q.overlap >= 1, q.w)
                add_mean("partners", sex, band, "established partner went on 3+ months after a new one began", q.overlap >= 3, q.w)
                add_mean("partners", sex, band, "the same, and now living with a spouse or partner", (q.overlap >= 3) & q.marital.isin([1, 2]), q.w)
        q = T[(T.sex == sex) & (T.old > 0)]
        add_mean("partners", sex, "everyone with an established partner", "established partner went on 1+ months after a new one began", q.overlap >= 1, q.w)
        q = T[(T.sex == sex) & (T.parts == 1) & (T.old == 1) & (T.old_now == 1) & T.f.notna()]
        add_mean("sex", sex, "one partner, established", "encounters a year", q.f * PER_YEAR, q.w)

        # 2. encounters with each new partner in its first year, by new partners a year. A person's sex in the last 4 weeks is
        # with new partners if only those are current, with the established one if only that is, and split if both are.
        q = T[(T.sex == sex) & (T.parts > 0) & (T.seen > 0) & T.f.notna()].copy()
        q["N"] = q.parts - q.old
        for label, lo, hi in (("1", 1, 1), ("2", 2, 2), ("3", 3, 3), ("4", 4, 4), ("5-6", 5, 6), ("7+", 7, 99)):
            z = q[q.N.between(lo, hi)]
            if len(z) < 50:
                continue
            for split, tag in ((0.35, ""), (0.2, " (a fifth of the sex with new partners when both are current)"), (0.5, " (half)")):
                share = np.where(z.old_now == 0, 1.0, np.where(z.new_now > 0, split, 0.0))
                y = (z.f * share).to_numpy()
                est = lambda i: PER_YEAR * wmean(y[i], z.w.to_numpy()[i]) / wmean(z.N.to_numpy()[i], z.w.to_numpy()[i])
                if tag:
                    add("encounters", sex, label, "mean encounters per new partner, first year" + tag, est(np.arange(len(z))), len(z))
                else:
                    b = [est(rng.integers(0, len(z), len(z))) for _ in range(300)]
                    add("encounters", sex, label, "mean encounters per new partner, first year", est(np.arange(len(z))), len(z), *np.percentile(b, [2.5, 97.5]))

        # 3. how unequal new partnerships are: once, or for as long as partnerships last (Kaplan-Meier over those that began
        # in the year), at the frequency people with one current partner report at that stage, drawn at one quantile throughout
        now = P[P.now].groupby("id").size().rename("n_now")
        A = P[(P.sex == sex) & (P.gone == 0) & ~P.once & (P.freq < 900) & (P.parts >= 2)].merge(now, on="id")
        A = A[A.n_now == 1]
        for k in (1, 2, 3):
            z = P[(P.sex == sex) & P.new & (P.parts <= 3)].merge(S[S.new == k][[]], left_on="id", right_index=True)
            once, r, n = wmean(z.once, z.w), z[~z.once], 200_000
            s, surv = 1.0, []
            for m in range(13):
                at = (r.months >= m) & (r.since >= m)
                ended = at & (r.months == m) & ~r.going
                s *= 1 - r.w[ended].sum() / max(r.w[at].sum(), 1e-9)
                surv.append(s)
            lasted = (rng.random(n)[:, None] < np.array(surv)[None]).sum(1)
            months = np.where(lasted >= 13, 12.0, np.clip(lasted + rng.random(n) - 0.5, 0.1, 12))
            u, freq = rng.random(n), []
            for lo, hi in ((1, 2), (2, 3), (4, 12)):
                p = A[A.since.between(lo, hi)].sort_values("freq")
                freq.append(np.interp(u, np.cumsum(p.w) / p.w.sum(), p.freq.clip(upper=60)))
            x = MONTH * (freq[0] * np.minimum(months, 2) + freq[1] * np.clip(months - 2, 0, 1) + freq[2] * np.clip(months - 3, 0, 9))
            x = np.where(rng.random(n) < once, 1.0, np.maximum(np.round(x), 2))
            add("spread", sex, str(k), "reported as sex only once", once, len(z))
            add("spread", sex, str(k), "once, or first and last sex in the same month", wmean(z.months == 0, z.w), len(z))
            add("spread", sex, str(k), "still going after 3 months", surv[3] * (1 - once), len(z))
            add("spread", sex, str(k), "still going after 12 months", surv[12] * (1 - once), len(z))
            top = top_fifth(x)
            add("spread", sex, str(k), "share of the sex in the top fifth of new partnerships", top, len(z))
            grid = np.arange(0.6, 3.0, 0.02)
            mean = 3.4 + 50 / k                                # the rule fitted to table 2 (build_dataset.py)
            add("spread", sex, str(k), "log-sd of a lognormal (floor 1) with that share", float(grid[np.argmin([abs(top_fifth(floored(mean, s, 40_001)) - top) for s in grid])]), len(z))

    # 4. the rule: mean encounters per new partner = (a + b N) / N, weighted least squares on the logs of table 2
    from scipy.optimize import least_squares
    E = pd.DataFrame(rows)
    E = E[(E.quantity == "mean encounters per new partner, first year") & ~((E.sex == "m") & (E.group == "7+"))]
    N = E.group.map({"1": 1, "2": 2, "3": 3, "4": 4, "5-6": 5.4, "7+": 8.7}).to_numpy(float)
    se = np.maximum((np.log(E.high) - np.log(E.low)).to_numpy() / 3.92, 0.15)     # no group counts for more than +-15%
    fit = lambda y: least_squares(lambda p: (np.log((np.exp(p[0]) + np.exp(p[1]) * N) / N) - y) / se, np.log([50, 4.5])).x
    y = np.log(E.value.to_numpy())
    best = np.exp(fit(y))
    boot = np.exp([fit(y + se * rng.standard_normal(len(y))) for _ in range(300)])
    for j, q in enumerate(("encounters a year with new partners: fixed part", "encounters a year with new partners: for each new partner")):
        add("rule", "both", "all", q, best[j], E.n.sum(), *np.percentile(boot[:, j], [2.5, 97.5]))
    out = pd.DataFrame(rows)
    out[["value", "low", "high"]] = out[["value", "low", "high"]].round(3)
    return out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--check", action="store_true", help="recompute and compare with the committed table")
    check = ap.parse_args().check
    new = derive()
    if check:
        pd.testing.assert_frame_equal(new, pd.read_csv(OUT, dtype={"group": str}), rtol=1e-6)
        print(f"{OUT.name} reproduced")
    else:
        new.to_csv(OUT, index=False)
        print(new.to_string())
