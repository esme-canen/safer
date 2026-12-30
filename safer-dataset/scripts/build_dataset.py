"""Build the Safer STI risk parameter dataset (v0.53).

Writes data/parameters.csv, data/sources.csv and data/validation_targets.csv from the tables below, so that
every number lives next to its source ids, quality grade and notes. sources.csv also carries each
source's DOI, PMID, PMCID and open full-text link, merged from data/source_links.csv, which
scripts/fetch_sources.py maintains (and which may be edited by hand).

Conventions
-----------
population: the partner pool a prevalence row describes:
            msw = men who have sex with women; wsm = women who have sex with men;
            msm = men who have sex with men; wsw = women who have sex with women
            (a subgroup of wsm: see subgroup_pools in strategies.yaml). "all" for
            everything else.
host      : anatomy of the exposed person, for things that depend on it
            (sequelae/QALYs, clearance, symptoms, vaccine licensure):
            f = has vagina/cervix, m = has penis. "all" otherwise.
act       : the act and the exposed person's role in it. No sex or orientation:
            vaginal_receptive, vaginal_insertive, anal_receptive, anal_insertive,
            fellatio_giving (your mouth, partner's penis), fellatio_receiving,
            cunnilingus_giving (your mouth, partner's vulva), cunnilingus_receiving,
            and between women (v0.21) digital_genital (partner's fingers),
            genital_genital (vulva to vulva), toy_shared (a toy used in partner's
            vagina, then yours).
            A row may list several acts separated by ";".
dist      : pert(low, mode, high) | uniform(low, high) | lognormal(median=mode,
            97.5th percentile=high; low is the 2.5th percentile, informational)
            | inverse_gamma(a duration whose rate is Gamma: median=mode, 97.5th=high,
            2.5th=low, checked) | point(mode)
quality   : A  RCT / national probability survey / regulatory fact
            B  surveillance, large cohort, meta-analysis, model fit to good data
            C  weak, old, single-site, derived or extrapolated
            X  conjecture by us (no direct source; a placeholder to be replaced)
            A trailing "+" on a source id means the figure was not checked against
            the study that produced it: it came from the earlier research report, or
            the source cited is secondhand (a review, a model's input table, a
            recommendation) and the primary is still to be read.
"""

import csv
import math
import pathlib

import numpy as np
from scipy.stats import beta, chi2

ROOT = pathlib.Path(__file__).resolve().parents[1]

COLS = ["param_id", "group", "pathogen", "era", "population", "host", "act", "dist",
        "low", "mode", "high", "units", "quality", "basis", "sources", "notes"]

rows = []


def P(param_id, group, pathogen, era, who, act, dist, low, mode, high,
      units, quality, sources, notes="", basis=None):
    # `who` is a partner population (msw/wsm/msm), a host anatomy (f/m), or "all".
    population = who if who in ("msw", "wsm", "msm", "wsw") else "all"
    host = who if who in ("f", "m") else "all"
    rows.append(dict(param_id=param_id, group=group, pathogen=pathogen, era=era,
                     population=population, host=host, act=act, dist=dist, low=low, mode=mode,
                     high=high, units=units, quality=quality, sources=sources,
                     notes=notes, basis=basis))


ERAS = ["1996", "2006", "2016", "2026"]

# ---------------------------------------------------------------------------
# 1. Partner pool: prevalence and fraction undiagnosed
#    Effective partner prevalence (pi) = prevalence x undiagnosed_fraction,
#    because the model assumes nobody has sex with a partner known to be positive.
# ---------------------------------------------------------------------------
G = "partner_pool"

# HIV ------------------------------------------------------------------------
# Male partners of women: NHANES men 0.72% (1999-2006) includes MSM and PWID;
# heterosexual-only prevalence is lower. Derived, wide.
P("prevalence", G, "hiv", "1996", "msw", "all", "pert", 0.0015, 0.0035, 0.0072, "proportion", "C",
  "nhanes_hiv_db4;nhanes_hiv_1999_2018", basis="extrapolated", notes=
  "Extrapolated: no 1996 survey value retrieved; NHANES 1999-2006 said to be roughly equivalent to 1988-94. Upper bound = all-male NHANES 0.72% (includes MSM/PWID).")
P("prevalence", G, "hiv", "2006", "msw", "all", "pert", 0.0012, 0.003, 0.0072, "proportion", "C",
  "nhanes_hiv_db4", "Upper bound = all-male NHANES 1999-2006 (0.72%), which includes MSM/PWID; mode is our heterosexual-partner guess.")
P("prevalence", G, "hiv", "2016", "msw", "all", "pert", 0.0004, 0.0009, 0.004, "proportion", "X",
  "nhanes_hiv_1999_2018", basis="extrapolated", notes=
  "Extrapolated from the 2006 male-partner value (0.30%) using the female/young-adult declines: women fell 0.22%->0.06% and age 18-39 fell 0.37%->0.11% (x0.27-0.30), giving ~0.09%. Male-specific 2015-18 NHANES value not retrieved. Upper bound keeps the all-male (MSM/PWID-inclusive) range.")
P("prevalence", G, "hiv", "2026", "msw", "all", "pert", 0.0003, 0.0008, 0.0035, "proportion", "X",
  "cdc_hiv_facts_2022",
  "Extrapolated from 2016 (0.09%): heterosexual incidence fell ~11% 2018-2022 (7,900 -> 7,000/yr). No post-2018 NHANES HIV estimate retrieved.")
P("prevalence", G, "hiv", "1996", "wsm", "all", "pert", 0.001, 0.0022, 0.004, "proportion", "C",
  "nhanes_hiv_db4", "Proxy: NHANES women 18-49 1999-2006 = 0.22%; widened for 1996.")
P("prevalence", G, "hiv", "2006", "wsm", "all", "pert", 0.0012, 0.0022, 0.0035, "proportion", "B",
  "nhanes_hiv_db4", "NHANES women 18-49, 1999-2006: 0.22%.")
P("prevalence", G, "hiv", "2016", "wsm", "all", "pert", 0.0002, 0.0006, 0.0012, "proportion", "B",
  "nhanes_hiv_1999_2018", "NHANES women, 2015-2018: 0.06%.")
P("prevalence", G, "hiv", "2026", "wsm", "all", "pert", 0.0002, 0.0005, 0.0011, "proportion", "X",
  "nhanes_hiv_1999_2018;cdc_hiv_facts_2022", "Extrapolated from the 2015-18 NHANES value with the 2018-22 heterosexual incidence decline.")
P("undiagnosed_fraction", G, "hiv", "1996", "all", "all", "pert", 0.24, 0.33, 0.45, "proportion", "X",
  "cdc_mmwr_2006_hiv", "No 1996 estimate found. 2003 estimate was 24-27%; assumed higher in 1996 (testing less common, home collection just approved).")
P("undiagnosed_fraction", G, "hiv", "2006", "all", "all", "pert", 0.18, 0.21, 0.27, "proportion", "B",
  "cdc_hiv_2006_npr;cdc_mmwr_2006_hiv", "CDC: 21% unaware in 2006; 24-27% in 2003.")
P("undiagnosed_fraction", G, "hiv", "2016", "all", "all", "pert", 0.13, 0.145, 0.16, "proportion", "B",
  "li2019_hiv_continuum;cdc_vitalsigns_2019", "14.5% undiagnosed (2016); 15% (2015); 14% (2017).")
P("undiagnosed_fraction", G, "hiv", "2026", "all", "all", "pert", 0.11, 0.13, 0.15, "proportion", "B",
  "kff_hiv_basics", "CDC estimate 13% unaware (2022). Heterosexual men are likely above average (not quantified here).")
P("undiagnosed_infectivity_multiplier", G, "hiv", "all", "all", "all", "pert", 1.0, 1.5, 3.0, "multiplier", "X",
  "patel2014",
  "Undiagnosed partners are enriched for acute/early infection (acute 7.25x asymptomatic, 95% CI 3.05-17.3, Patel 2014). Applied to per-act HIV risk. Pure assumption on the mixture.")

# Known-positive partners (v0.7). Every strategy except the no-prevention baseline includes a
# sexual-health conversation, so partners who know they are infected are excluded and only the
# undiagnosed fraction counts. In the baseline there is no conversation: diagnosed partners with
# chronic HSV-2 or HBV are in the pool too, transmitting at `diagnosed_relative_transmission` times
# the per-act risk. People with diagnosed HIV are assumed always to disclose (project decision), and
# nobody has sex while symptomatic, in any strategy.
P("diagnosed_relative_transmission", G, "hiv", "all", "all", "all", "point", "", 0.0, "", "multiplier", "X", "user_scenario",
  "Project decision: people with diagnosed HIV are assumed always to disclose, even without a sexual-health conversation, so diagnosed "
  "partners carry no risk in any strategy.")
P("diagnosed_relative_transmission", G, "hsv2", "all", "all", "all", "pert", 0.6, 1.0, 1.0, "multiplier", "X", "", basis="assumed",
  notes="Assumed: a partner who knows they have HSV-2 transmits like an unaware one between outbreaks (sex during outbreaks is excluded in every "
        "strategy; the per-act values come from couples counselled to avoid sex during lesions). Lower bound allows for suppressive therapy, "
        "which roughly halves transmission and which some diagnosed people take.")
P("diagnosed_relative_transmission", G, "hbv", "all", "all", "all", "pert", 0.5, 0.9, 1.0, "multiplier", "X", "", basis="assumed",
  notes="Assumed: a diagnosed chronic HBV carrier transmits like an undiagnosed one, slightly reduced because some are on antiviral therapy "
        "that lowers viral load.")
P("diagnosed_relative_transmission", G, "hpv9v;hpv_other", "all", "all", "all", "point", "", 0.0, "", "multiplier", "A", "definition",
  "No routine HPV testing or diagnosis in men or for partner selection (undiagnosed_fraction is 1), so there are no known-positive partners.")
for pth in ["chlamydia", "gonorrhea", "trichomoniasis", "syphilis"]:
    P("diagnosed_relative_transmission", G, pth, "all", "all", "all", "point", "", 0.0, "", "multiplier", "A", "definition",
      "Curable: a diagnosed infection is treated within days, and nobody has sex while symptomatic, so diagnosed partners carry no risk.")

# Chlamydia ------------------------------------------------------------------
P("prevalence", G, "chlamydia", "1996", "all", "all", "pert", 0.015, 0.025, 0.04, "proportion", "C",
  "datta2007;cdc_std_1997",
  "No national survey in 1996. Proxy: NHANES 1999-2002 (2.2%), nudged up for the 1999->2008 decline. Family-planning-clinic positivity among "
  "women aged 15-24 ranged from 2.0% to 11.2% across states in 1997 (young women, not general pop; the 1996 report was not found).")
P("prevalence", G, "chlamydia", "2006", "all", "all", "pert", 0.014, 0.019, 0.028, "proportion", "B",
  "datta2007;torrone2014_ct_nhanes", "NHANES ages 14-39: 2.2% (1999-2002), 1.7% (2007-2012).")
P("prevalence", G, "chlamydia", "2026", "all", "all", "pert", 0.013, 0.02, 0.03, "proportion", "X",
  "kreisel2021_ctng;cdc_sti_2024", "No post-2018 national prevalence survey retrieved. 2016 value nudged down for falling reported cases 2022-2024; reported cases also track screening.")
P("prevalence", G, "chlamydia", "2016", "all", "all", "pert", 0.015, 0.022, 0.03, "proportion", "C",
  "kreisel2021_ctng", "Derived: 2.4M prevalent urogenital infections among ages 15-39 (2018) / ~108M people that age. Population denominator is our approximation.")
for e in ERAS:
    P("undiagnosed_fraction", G, "chlamydia", e, "all", "all", "point", "", 1.0, "", "proportion", "A", "definition",
      "Point 1.0 (v0.9). Survey prevalence counts current, mostly asymptomatic infections; a diagnosed infection is treated within days and the model already excludes symptomatic partners, so no further discount applies. The earlier 0.85-0.95 double-counted treatment.")

# Gonorrhea ------------------------------------------------------------------
P("prevalence", G, "gonorrhea", "1996", "all", "all", "pert", 0.001, 0.0025, 0.005, "proportion", "C",
  "cdc_nnds_1996;datta2007", "Proxy: reported rate in 1996 (122.8/100k; Summary of Notifiable Diseases 1996) similar to early-2000s; NHANES 1999-2002 0.24%.")
P("prevalence", G, "gonorrhea", "2006", "all", "all", "pert", 0.0013, 0.0025, 0.0047, "proportion", "B",
  "datta2007;torrone_ng_1999_2008", "NHANES 14-39: 0.24% (1999-2002); 0.27% (0.13-0.47%) over 1999-2008.")
# By sex since v0.22: the durations are now by sex (same source), and a man's infection lasts about a third as long as a woman's,
# so one prevalence for both gave men about 3 infections per 100 a year, several times their reported cases.
_GC_SEX = "CDC's estimate of prevalent urogenital infections at ages 15-39 in 2018, per 100,000 (Kreisel 2021 Table 2): women 286 " \
          "(25th-75th percentile 242-339), men 90 (72-113); both sexes 190. Modelled by CDC from case reports, symptoms and clearance " \
          "(there has been no national gonorrhea survey since 2008). Extragenital infections not included."
for pool, who, lo, mode, hi in [("wsm", "Women", 0.0019, 0.0029, 0.0042), ("msw", "Men", 0.0005, 0.0009, 0.0015)]:
    P("prevalence", G, "gonorrhea", "2016", pool, "all", "pert", lo, mode, hi, "proportion", "C", "kreisel2021_ctng", basis="derived",
      notes=f"{who}. {_GC_SEX} Range widened to about a 95% interval. v0.22 replaces one row for both sexes (0.2%).")
    P("prevalence", G, "gonorrhea", "2026", pool, "all", "pert", lo, mode, hi, "proportion", "X", "kreisel2021_ctng;cdc_sti_2024", basis="extrapolated",
      notes=f"{who}. Carried from 2016; reported cases rose to 2021 then fell to 543k in 2024. {_GC_SEX}")
for e in ERAS:
    P("undiagnosed_fraction", G, "gonorrhea", e, "all", "all", "point", "", 1.0, "", "proportion", "A", "definition",
      "Point 1.0 (v0.9). Survey prevalence counts current, mostly asymptomatic infections; a diagnosed infection is treated within days and the model already excludes symptomatic partners, so no further discount applies. The earlier 0.85-0.95 double-counted treatment; in the msm pool the urethral site row is already lowered for symptomatic urethritis.")

# Trichomoniasis -------------------------------------------------------------
P("prevalence", G, "trichomoniasis", "1996", "wsm", "all", "pert", 0.02, 0.031, 0.045, "proportion", "C",
  "flagg2019", "Female partners. Proxy: NHANES 2001-2004 women 14-49 = 3.1% (cited in Flagg 2019).")
P("prevalence", G, "trichomoniasis", "2006", "wsm", "all", "pert", 0.025, 0.031, 0.04, "proportion", "B",
  "flagg2019", "Female partners. NHANES 2001-2004 women 14-49 = 3.1%.")
P("prevalence", G, "trichomoniasis", "2016", "wsm", "all", "pert", 0.015, 0.019, 0.023, "proportion", "B",
  "flagg2019;cdc_trich_stats", "Female partners. NHANES 2013-2016: 1.8-2.1% in women.")
P("prevalence", G, "trichomoniasis", "2026", "wsm", "all", "pert", 0.013, 0.019, 0.025, "proportion", "C",
  "flagg2019;cdc_trich_stats", "Female partners. Carried from 2013-2016 (no newer survey retrieved); widened.")
P("prevalence", G, "trichomoniasis", "1996", "msw", "all", "pert", 0.003, 0.006, 0.015, "proportion", "X", "",
  "Male partners. No pre-2013 male survey data found.")
P("prevalence", G, "trichomoniasis", "2006", "msw", "all", "pert", 0.003, 0.006, 0.015, "proportion", "X", "",
  "Male partners. No pre-2013 male survey data found.")
P("prevalence", G, "trichomoniasis", "2016", "msw", "all", "pert", 0.003, 0.005, 0.008, "proportion", "B",
  "cdc_trich_stats", "Male partners. NHANES 2013-2016 men: 0.5%.")
P("prevalence", G, "trichomoniasis", "2026", "msw", "all", "pert", 0.003, 0.005, 0.009, "proportion", "C",
  "cdc_trich_stats", "Male partners. Extrapolated: carried forward from NHANES 2013-2016 men (0.5%); no newer male survey retrieved; upper bound widened.")
for e in ERAS:
    P("undiagnosed_fraction", G, "trichomoniasis", e, "all", "all", "point", "", 1.0, "", "proportion", "A", "definition",
      "Point 1.0 (v0.9). Survey prevalence counts current, mostly asymptomatic infections; a diagnosed infection is treated within days and the model already excludes symptomatic partners, so no further discount applies. The earlier 0.85-0.95 double-counted treatment.")

# Syphilis -------------------------------------------------------------------
# Infectious-syphilis prevalence = reported P&S rate (ages ~15-44) x factor k.
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "1996", "all", "all", "pert", 3.0, 5.5, 9.0, "per 100k per yr", "C",
  "cdc_nnds_1996",
  "Overall P&S 1996 = 4.3/100k (11,387 cases; men 4.7, women 4.0), a mostly heterosexual epidemic. Scaled up for concentration in ages 15-44.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2006", "wsm", "all", "pert", 0.5, 1.0, 2.0, "per 100k per yr", "X",
  "cdc_std_2006+",
  "Female partners. Overall P&S 2006 = 3.3/100k, mostly among MSM, so the female rate was far lower. Female-specific 2006 rate not retrieved.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2006", "msw", "all", "pert", 0.5, 1.2, 2.5, "per 100k per yr", "X",
  "cdc_std_2006+", "Male heterosexual partners: assumed similar to the female rate.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2016", "wsm", "all", "pert", 2.5, 4.0, 5.5, "per 100k per yr", "B",
  "trivedi2019_syph_women;odphp_syph_women",
  "Female partners. P&S rate among all women 1.9/100k (2016); women 15-44 5.1/100k (2017 Healthy People baseline).")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2016", "msw", "all", "pert", 2.5, 5.0, 8.0, "per 100k per yr", "C",
  "deSouza2017_syph_msw",
  "Male heterosexual partners. 2015: P&S among men who have sex with women only = 309/106 = 2.9/100k adult men (44 states); scaled up for ages 15-44.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2026", "wsm", "all", "pert", 10.0, 15.0, 18.0, "per 100k per yr", "B",
  "odphp_syph_women;cdc_sti_2024",
  "Female partners. Women 15-44: 17.7/100k (2023). Female P&S cases -13.8% in 2024 -> ~15.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2026", "msw", "all", "pert", 8.0, 14.0, 20.0, "per 100k per yr", "X",
  "cdc_sti_2024", "Male heterosexual partners: assumed near the female rate. Male P&S totals include MSM.")
P("syphilis_infections_per_diagnosis", G, "syphilis", "all", "all", "all", "pert", 3.0, 4.2, 5.5, "infections per counted diagnosis", "C",
  "kreisel2021_sti;cdc_std_2018", basis="derived", notes="New infections per reported primary and secondary (P&S) case. CDC estimates 146,000 new syphilis "
  "infections at ages 14-49 in 2018 (121,000 men, 25,000 women; Kreisel 2021, which tabulates Spicknall 2021), against 35,063 reported P&S cases "
  "(30,034 men, 4,995 women; STD Surveillance 2018, Tables 27-29): 4.2 overall, 4.0 for men, 5.0 for women. Most "
  "infections are found at a later stage or not reported as P&S. Infectious untreated prevalence = diagnosis rate x this x the expected untreated "
  "time of an infection under symptom-driven care (model.observed_prevalence). v0.22 replaces an assumed 1.3 and a formula that multiplied by the "
  "whole untreated duration.")
P("syphilis_infections_per_diagnosis", G, "syphilis", "all", "msm", "all", "pert", 0.7, 1.0, 1.5, "infections per counted diagnosis", "X",
  "", basis="assumed", notes="Assumed. The MSM diagnosis rate counts diagnoses of any stage as reported by the men themselves (NHBS), so most "
  "infections are already in it: below 1 if men over-report (an old treated infection counted again), above 1 for infections never diagnosed.")
P("undiagnosed_fraction", G, "syphilis", "all", "all", "all", "point", "", 1.0, "", "proportion", "A", "definition",
  "Prevalence is already of untreated infectious syphilis (incidence x expected untreated time).")

# HSV-2 ----------------------------------------------------------------------
P("prevalence", G, "hsv2", "1996", "wsm", "all", "pert", 0.22, 0.26, 0.30, "proportion", "C",
  "fleming1997;xu_mmwr_2010",
  "Female partners. NHANES III (1988-94), ages 12 and over: women 25.6%, men 17.8% (Fleming 1997); 21.0% overall at ages 14-49 (Xu 2010).")
P("prevalence", G, "hsv2", "2006", "wsm", "all", "pert", 0.19, 0.209, 0.23, "proportion", "B",
  "xu_mmwr_2010", "Female partners. NHANES 2005-08 women 14-49 = 20.9%.")
P("prevalence", G, "hsv2", "2016", "wsm", "all", "pert", 0.14, 0.159, 0.18, "proportion", "B",
  "mmwr_2018_hsv_quickstats", "Female partners. NHANES 2015-16 women 14-49, age-adjusted: 15.9%.")
P("prevalence", G, "hsv2", "2026", "wsm", "all", "pert", 0.10, 0.13, 0.155, "proportion", "X",
  "mmwr_2018_hsv_quickstats", "Female partners. Extrapolated continued decline; no NHANES HSV data after 2015-16 retrieved.")
P("prevalence", G, "hsv2", "1996", "msw", "all", "pert", 0.13, 0.17, 0.21, "proportion", "C",
  "fleming1997", "Male partners. Derived from the 1988-94 overall rate, men lower than women. Fleming 1997 measured 17.8% in men aged 12 and over; the mode here (17%) predates that check.")
P("prevalence", G, "hsv2", "2006", "msw", "all", "pert", 0.10, 0.115, 0.13, "proportion", "C",
  "xu_mmwr_2010", "Male partners. Derived: overall 16.2%, women 20.9%, so men ~11.5%.")
P("prevalence", G, "hsv2", "2016", "msw", "all", "pert", 0.07, 0.082, 0.095, "proportion", "B",
  "mmwr_2018_hsv_quickstats", "Male partners. NHANES 2015-16 men 14-49, age-adjusted: 8.2%.")
P("prevalence", G, "hsv2", "2026", "msw", "all", "pert", 0.05, 0.065, 0.085, "proportion", "X",
  "mmwr_2018_hsv_quickstats", "Male partners. Extrapolated continued decline.")
P("undiagnosed_fraction", G, "hsv2", "1996", "all", "all", "pert", 0.85, 0.9, 0.95, "proportion", "C",
  "fleming1997;fanfair2013", "NHANES III (1988-94): 9.2% of seropositives reported a history of genital herpes (Fleming 1997); 90.7% (88.1-92.8%) had never been told "
  "they had it (Fanfair 2013, Table 2: non-Hispanic black and white people aged 14-49 combined; other groups were not analysed).")
P("undiagnosed_fraction", G, "hsv2", "2006", "all", "all", "pert", 0.78, 0.811, 0.84, "proportion", "B",
  "xu_mmwr_2010", "81.1% of HSV-2 seropositives had not received a diagnosis (2005-08).")
P("undiagnosed_fraction", G, "hsv2", "2016", "all", "all", "pert", 0.82, 0.87, 0.9, "proportion", "C",
  "fanfair2013", basis="extrapolated", notes="Extrapolated from NHANES 2007-2010: 87.4% of seropositives aged 14-49 had never been told by a health professional "
  "that they had genital herpes (95% CI 83.7-90.3%; 90.7% in 1988-94, and 84.6% and 82.3% in 1999-2002 and 2003-06; Fanfair 2013, Table 2, "
  "non-Hispanic black and white people combined). No estimate for 2015-16 was found: the NCHS data brief for those years "
  "(cited here until v0.16) reports prevalence only.")
P("undiagnosed_fraction", G, "hsv2", "2026", "all", "all", "pert", 0.8, 0.87, 0.92, "proportion", "X",
  "fanfair2013", "Extrapolated: carried forward unchanged from the NHANES 2007-2010 estimate (87.4% never diagnosed; Fanfair 2013, Table 2); widened.")

# HSV-2 measurement and infectiousness (v0.8) -------------------------------------------------
# Prevalence rows are seroprevalence. True prevalence = (observed - (1 - spec)) / (sens - (1 - spec));
# all misclassification falls in the never-diagnosed group, so the diagnosed share is kept as observed.
# The msw and wsm HSV-2 rows are all on the NHANES scale (1996 from NHANES III, 2006 and 2016 measured, 2026 carried forward), so
# the assay correction applies to them. The msm rows come from a single cohort whose assay was not verified, so they are not corrected.
for pool in ("msw", "wsm"):
    P("serology_specificity", G, "hsv2", "all", pool, "all", "pert", 0.995, 0.999, 1.0, "proportion", "B", "lee1985_gg2;nhanes_hsv_lab", basis="measured",
      notes="NHANES uses the Emory glycoprotein G-2 immunodot (same method since NHANES III). Lee 1985: none of 631 HSV-2-negative sera "
            "(seronegative adults, children, nuns, primary HSV-1 genital infection) reacted with gG-2, so specificity >= ~99.5%. Not the commercial "
            "EIA whose low-index results have a known false-positive problem.")
    P("serology_sensitivity", G, "hsv2", "all", pool, "all", "pert", 0.85, 0.95, 1.0, "proportion", "C", "ashley1988_gg;safrin1992_gg2", basis="assumed",
      notes="Assumed from validation studies: the gG-2 immunodot did not mistype any of 137 culture-proven genital herpes sera (Ashley 1988) "
            "but is less sensitive early after infection, and detected only 8 of 16 culture-proven HSV-2 infections in people with AIDS "
            "(Safrin). Range for a mostly immunocompetent population.")
P("undiagnosed_infectivity_multiplier", G, "gonorrhea;chlamydia;syphilis;trichomoniasis;hbv;hpv9v;hpv_other", "all", "all", "all", "point", "", 1.0, "",
  "multiplier", "A", "definition", "Partners unaware of these infections transmit like any other infected partner; no evidence of a difference.")
P("undiagnosed_infectivity_multiplier", G, "hsv2", "all", "all", "all", "pert", 0.6, 0.8, 1.0, "multiplier", "C", "tronstein2011", basis="derived",
  notes="DERIVED. Per-act HSV-2 values come from couples whose source partner had recognized genital herpes and who avoided sex during "
        "lesions, so they reflect subclinical shedding in symptomatic infection: 13.1% of days (Tronstein 2011). Partners unaware of "
        "their infection shed on 10.2% of days in total (lesions included, since they don't recognize them), with similar viral "
        "quantity: 10.2/13.1 = 0.78. Lower bound uses their subclinical-only rate (8.8/13.1 = 0.67), widened.")

# HPV (9-valent vaccine types, pooled) ---------------------------------------
P("prevalence", G, "hpv9v", "1996", "msw", "all", "pert", 0.11, 0.16, 0.22, "proportion", "C",
  "han2017_hpv_men", basis="extrapolated", notes="Male partners; prevaccine proxy at or slightly above the 2013-14 measurement (15.4%), since male vaccination had barely begun by then.")
P("prevalence", G, "hpv9v", "2006", "msw", "all", "pert", 0.11, 0.16, 0.22, "proportion", "C",
  "han2017_hpv_men", basis="extrapolated", notes="Male partners. Extrapolated: same prevaccine proxy as 1996 (NHANES 2013-14 men, 9v-type 15.4%); no male HPV data before 2013.")
P("prevalence", G, "hpv9v", "2016", "msw", "all", "pert", 0.11, 0.154, 0.20, "proportion", "C",
  "han2017_hpv_men", "Male partners. NHANES 2013-14 men 18-59: any 9v type 15.4% in vaccine-eligible men; male vaccine coverage still low (10.7%).")
P("prevalence", G, "hpv9v", "2026", "msw", "all", "pert", 0.07, 0.12, 0.18, "proportion", "X",
  "rosenblum2022_hpv", "Male partners. Assumed modest decline from male vaccination (male VE 51% in 2013-16).")
P("prevalence", G, "hpv9v", "1996", "wsm", "all", "pert", 0.10, 0.15, 0.25, "proportion", "C",
  "rositch2021_hpv_ltsp;liu2016_hpv_sero", "Female partners; prevaccine. Unvaccinated women 27-45 with >5 lifetime partners: 9v-type 13.4%. 9v seroprevalence (ever infected) 40.5% in 2005-06.")
P("prevalence", G, "hpv9v", "2006", "wsm", "all", "pert", 0.10, 0.15, 0.25, "proportion", "C",
  "rositch2021_hpv_ltsp", "As 1996 (vaccine licensed June 2006, no population effect yet).")
P("prevalence", G, "hpv9v", "2016", "wsm", "all", "pert", 0.05, 0.10, 0.16, "proportion", "C",
  "rositch2021_hpv_ltsp;rosenblum2022_hpv", "Female partners. Vaccine-type prevalence falling in young women by 2013-16; adult partner pool mixed.")
P("prevalence", G, "hpv9v", "2026", "wsm", "all", "pert", 0.03, 0.07, 0.12, "proportion", "X",
  "rosenblum2022_hpv", "Female partners. Large declines in vaccine types among young women (female VE 60-84%). Magnitude for 9v types in adult partners assumed.")
for e in ERAS:
    P("undiagnosed_fraction", G, "hpv9v", e, "all", "all", "point", "", 1.0, "", "proportion", "X", "",
      "No routine HPV testing for men or for partner selection.")

# HPV, other high-risk types (v0.6): HPV 35/39/51/56/59/66/68, the high-risk types detected by
# clinical HPV tests but not covered by any licensed vaccine. Low-risk non-vaccine types are
# omitted: they cause few warts (HPV 6/11 cause ~90%) and mainly CIN1, so their burden is minimal.
_HPVO = ("NHANES 2013-16 (Lewis 2021): {sex} 15-59 with any disease-associated type (6/11 + 14 high-risk) {union}; "
         "9v-type prevalence ~{v9}. Persons with a non-9v high-risk type are therefore at least {floor}, "
         "and more given co-infection with 9v types.")
# One row per pool for all eras: the prevalence is assumed constant, so one draw is shared by every
# era (separate era rows would be sampled independently and add spurious cross-era noise).
for pool, sex, union, v9, floor, hi in (("msw", "men", "24.2%", "15.4% (Han 2017)", "8.8%", 0.18),
                                        ("wsm", "women", "19.9%", "13.4% among unvaccinated women 27-45 with >5 lifetime partners (Lewis 2021 LTSP)", "6.5%", 0.17)):
    note = _HPVO.format(sex=sex, union=union, v9=v9, floor=floor)
    P("prevalence", G, "hpv_other", "all", pool, "all", "pert", 0.07 if pool == "wsm" else 0.08, 0.11 if pool == "wsm" else 0.12, hi, "proportion", "C",
      "lewis2021_hpv_incidence;han2017_hpv_men;rositch2021_hpv_ltsp;rosenblum2022_hpv", basis="derived",
      notes="DERIVED for 2013-16 and applied to all eras: non-4vHPV-type prevalence did not decline in NHANES 2003-2018 "
            "(women: 51.1% before vaccination, 47.6% in 2015-18; Rosenblum 2022). " + note)
P("undiagnosed_fraction", G, "hpv_other", "all", "all", "all", "point", "", 1.0, "", "proportion", "X", "",
  "No routine HPV testing for men or for partner selection.")

# Hepatitis B (chronic, HBsAg+) ---------------------------------------------
P("prevalence", G, "hbv", "1996", "all", "all", "pert", 0.003, 0.0045, 0.009, "proportion", "X",
  "hbv_db361", "Past-or-present infection fell 5.7% (1999-2002) -> 4.3% (2015-18); chronic prevalence assumed slightly higher in 1996.")
P("prevalence", G, "hbv", "2006", "all", "all", "pert", 0.0025, 0.004, 0.009, "proportion", "C", "hbv_db361;conners2023_hbv+", "")
P("prevalence", G, "hbv", "2016", "all", "all", "pert", 0.002, 0.0035, 0.009, "proportion", "B",
  "hbv_db361;conners2023_hbv+", "NHANES 2015-2018 era.")
P("prevalence", G, "hbv", "2026", "all", "all", "pert", 0.002, 0.0035, 0.009, "proportion", "B",
  "conners2023_hbv+", "580,000-2.4M living with HBV / ~260M adults; NHANES 2013-2018: 880,000 (95% CI 580,000-1,170,000), 0.36%. Figures as quoted "
  "in CDC's 2023 screening recommendation, not checked against the analyses it cites.")
P("undiagnosed_fraction", G, "hbv", "1996", "all", "all", "pert", 0.6, 0.75, 0.9, "proportion", "X", "conners2023_hbv+", basis="extrapolated",
  notes="Extrapolated backward from the 2023 estimate (~2/3 unaware), assumed higher before risk-based screening expanded (2008 CDC guidance).")
P("undiagnosed_fraction", G, "hbv", "2006", "all", "all", "pert", 0.6, 0.72, 0.85, "proportion", "X", "conners2023_hbv+", basis="extrapolated",
  notes="Extrapolated backward from the 2023 estimate (~2/3 unaware); slightly higher pre-2008 screening guidance.")
P("undiagnosed_fraction", G, "hbv", "2016", "all", "all", "pert", 0.5, 0.67, 0.8, "proportion", "C",
  "conners2023_hbv+", basis="extrapolated", notes="Extrapolated: assumed the same as the 2023 estimate (~2/3 unaware); no 2016-specific estimate retrieved.")
P("undiagnosed_fraction", G, "hbv", "2026", "all", "all", "pert", 0.5, 0.67, 0.8, "proportion", "B",
  "conners2023_hbv+", "'Two thirds ... might be unaware' (67%), as quoted in CDC's 2023 screening recommendation from an NHANES analysis that was not checked.")

# ---------------------------------------------------------------------------
# 1b. MSM partner pool (v0.5)
#     Partners are men who have sex with men. For chlamydia, gonorrhea and HPV,
#     prevalence differs sharply by anatomic site, and which site you are exposed
#     to depends on your act and role. These rows are therefore keyed by the
#     exposed person's acts that draw on that partner site (see
#     `partner_source_sites` in strategies.yaml):
#       partner urethra  -> vaginal_receptive; anal_receptive; fellatio_giving
#       partner rectum   -> anal_insertive
#       partner pharynx  -> fellatio_receiving; cunnilingus_receiving
#     The model treats a partner's site infections as independent. Pools without
#     act-keyed rows (msw, wsm) keep a single any-site infection per partner.
# ---------------------------------------------------------------------------
_URETH = "vaginal_receptive;anal_receptive;fellatio_giving"
_RECT = "anal_insertive"
_PHAR = "fellatio_receiving;cunnilingus_receiving"

# HIV ------------------------------------------------------------------------
P("prevalence", G, "hiv", "1996", "msm", "all", "pert", 0.07, 0.11, 0.17, "proportion", "C",
  "catania2001_umhs", basis="extrapolated", notes=
  "Extrapolated down from the Urban Men's Health Study (1997-98, 4 large cities, phone probability sample): 17% (15-19%); 20% SF/LA, 14% NY/Chicago. National MSM prevalence lower than these epicentres; upper bound = UMHS.")
P("prevalence", G, "hiv", "2006", "msm", "all", "pert", 0.10, 0.13, 0.19, "proportion", "C",
  "nhbs_20city_2008_2011;msm_hiv_rates_2012", basis="extrapolated", notes=
  "Extrapolated between the 2012 national estimate (15.0%) and earlier years; upper bound = NHBS 2008 venue-based 20-city prevalence (19%), which over-represents urban, venue-attending MSM.")
P("prevalence", G, "hiv", "2016", "msm", "all", "pert", 0.12, 0.15, 0.18, "proportion", "B",
  "msm_hiv_rates_2012", "National estimate for 2012: 15.0% (666,900 living with HIV / 4.45M MSM); diagnosed prevalence 11.1%. Modelled denominator.")
P("prevalence", G, "hiv", "2026", "msm", "all", "pert", 0.11, 0.14, 0.18, "proportion", "C",
  "cdc_hiv_surv_2021_msm;msm_hiv_rates_2012", notes=
  "Derived: 716,900 MSM living with HIV in 2021 over an MSM population of ~4.5-5.5M (the 2012 denominator, grown).")
P("undiagnosed_fraction", G, "hiv", "1996", "msm", "all", "pert", 0.30, 0.40, 0.55, "proportion", "X",
  "nhbs_2008_mmwr", basis="extrapolated", notes=
  "Extrapolated: no 1996 MSM estimate. NHBS 2008 (21 cities) found 44% of HIV-infected MSM unaware; national undiagnosed fractions were higher in 1996 than 2006 (overall ~33% vs 21%).")
P("undiagnosed_fraction", G, "hiv", "2006", "msm", "all", "pert", 0.20, 0.26, 0.44, "proportion", "C",
  "nhbs_2008_mmwr;cdc_hiv_2006_npr", basis="extrapolated", notes=
  "Extrapolated: national all-population 21% unaware (2006); NHBS 2008 venue sample 44% unaware (younger, minority MSM over-represented) sets the upper bound.")
P("undiagnosed_fraction", G, "hiv", "2016", "msm", "all", "pert", 0.14, 0.16, 0.19, "proportion", "B",
  "cdc_hiv_surv_2021_msm;li2019_hiv_continuum", basis="extrapolated", notes="MSM: 85.8% diagnosed in 2021 (14.2% unaware); all-population 14.5% unaware in 2016 (Li 2019, which has no MSM-specific figure). "
  "The 2016 MSM value is read back from 2021, not measured for 2016.")
P("undiagnosed_fraction", G, "hiv", "2026", "msm", "all", "pert", 0.12, 0.14, 0.16, "proportion", "B",
  "cdc_msm_fastfacts;cdc_hiv_surv_2021_msm", "CDC: 86 of every 100 gay and bisexual men with HIV knew their status (2022); 85.8% diagnosed in 2021.")

# Syphilis (diagnoses per 100k MSM per year) -------------------------------------
# v0.22: self-reported diagnoses in NHBS, the venue-recruited population the chlamydia, gonorrhea and HIV rows describe. Earlier
# versions used reported P&S cases over an estimate of all MSM (309 per 100,000 in 2015, de Voux 2017), a far less active population:
# the network model then gave a fifth of the syphilis incidence seen in PrEP cohorts.
_NHBS_SYPH = ("Syphilis diagnosis (any stage) in the past 12 months, self-reported, NHBS venue-recruited MSM. For scale: reported P&S "
              "cases per 100,000 of all MSM were about 140 in 2006 and 309 in 2015 (de Voux 2017); all stages together are about three times that.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "1996", "msm", "all", "pert", 50.0, 170.0, 600.0, "per 100k per yr", "X",
  "nhbs_msm_2008;heffelfinger2007;cdc_nnds_1996", basis="extrapolated", notes=
  "Extrapolated, very uncertain: the 2006 value x 0.07, the ratio of estimated MSM P&S rates in 1996 (~10 per 100,000) and 2006 (~140).")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2006", "msm", "all", "pert", 1800.0, 2400.0, 3100.0, "per 100k per yr", "C",
  "nhbs_msm_2008", "NHBS 2008 (21 cities): 197 of 8,175 men (2.4%). " + _NHBS_SYPH)
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2016", "msm", "all", "pert", 4300.0, 5200.0, 6200.0, "per 100k per yr", "C",
  "nhbs_msm_2014;cunningham2017_selfreport", "NHBS 2014 (20 cities, Table 9): 503 of 9,640 men (5.2%); 3.2% of HIV-negative men, 8.8% of HIV-positive men unaware of it, "
  "14.3% of those aware. " + _NHBS_SYPH + " Self-report was compared with laboratory records at one Los Angeles clinic (Cunningham "
  "2017, 2011-15): of 125 men with syphilis in the past year, 56% reported it as in the past year; of 164 whose syphilis was older, 16% "
  "did; of 10,240 with no positive result there, 3% did (some diagnosed elsewhere). The errors run both ways and the net is not known, "
  "so the figure is not adjusted.")
P("syphilis_diagnosis_rate_per_100k", G, "syphilis", "2026", "msm", "all", "pert", 3000.0, 5000.0, 7500.0, "per 100k per yr", "X",
  "nhbs_msm_2014;cdc_sti_2023_msm;cdc_sti_2024", basis="extrapolated", notes=
  "Extrapolated from NHBS 2014 (5.2%): reported MSM P&S cases in 2023 were near their 2015 level and fell in 2024 as doxyPEP spread. " + _NHBS_SYPH)

# Chlamydia and gonorrhea, by partner site ------------------------------------
# Anchor: NHBS 2017, community-venue MSM in 5 cities (rectal CT 7.3%, rectal GC 4.5%,
# pharyngeal GC 4.6%, pharyngeal CT 1.4%; urethra not tested: v0.22 takes it from Health in Men and Kent 2005). Other eras scaled.
_SITE_CTGC = {
    # (pathogen, site acts): 2016 (low, mode, high), grade, note
    ("chlamydia", _RECT): ((0.055, 0.073, 0.09), "B", "Rectal chlamydia 7.3% (NHBS 2017 community-venue MSM, 5 cities)."),
    ("chlamydia", _PHAR): ((0.008, 0.014, 0.022), "B", "Pharyngeal chlamydia 1.4% (NHBS 2017)."),
    ("chlamydia", _URETH): ((0.009, 0.018, 0.027), "C", "Urethral chlamydia. Between two measurements, neither of the NHBS population: 0.92% (95% CI 0.46-1.64) at the first test of a community cohort (Health in Men, Sydney 2003, n=1,210) and 2.7% (133 of 4,891) of men without urethral symptoms screened at a San Francisco STD clinic and gay men's health centre in 2003 (Kent 2005). v0.22 replaces an assumed 2.5%.", "jin2007_him;kent2005_msm_sites"),
    ("gonorrhea", _RECT): ((0.03, 0.045, 0.06), "B", "Rectal gonorrhea 4.5% (NHBS 2017)."),
    ("gonorrhea", _PHAR): ((0.03, 0.046, 0.06), "B", "Pharyngeal gonorrhea 4.6% (NHBS 2017)."),
    ("gonorrhea", _URETH): ((0.003, 0.005, 0.008), "C", "Urethral gonorrhea. Between two measurements, neither of the NHBS population: 0.33% (95% CI 0.09-0.85) at the first test of a community cohort (Health in Men, Sydney 2003) and 0.8% (37 of 4,857) of men without urethral symptoms screened in San Francisco in 2003 (Kent 2005). Urethral gonorrhea is mostly symptomatic and treated quickly. v0.22 replaces an assumed 1.5%.", "jin2007_him;kent2005_msm_sites"),
}
_ERA_SCALE = {"1996": 0.6, "2006": 0.75, "2016": 1.0, "2026": 0.9}
for (path, acts), ((lo, mo, hi), q, note, *src) in _SITE_CTGC.items():
    for e, k in _ERA_SCALE.items():
        if e == "2016":
            P("prevalence", G, path, e, "msm", acts, "pert", lo, mo, hi, "proportion", q,
              src[0] if src else "mmwr2019_extragenital_nhbs;review2016_extragenital;prep_demo_sites", note, basis="extrapolated" if src else None)
        else:
            # widen the extrapolated eras
            P("prevalence", G, path, e, "msm", acts, "pert", round(lo * k * 0.6, 5), round(mo * k, 5), round(hi * k * 1.4, 5),
              "proportion", "X", (src[0] + ";" if src else "") + "mmwr2019_extragenital_nhbs;cdc_sti_2024", basis="extrapolated", notes=
              f"Extrapolated: 2016 value x{k} ({'MSM gonorrhea/chlamydia reports rose through the 2000s-2010s' if e != '2026' else 'reported cases fell 2022-2024 as doxyPEP spread'}); range widened. 2016 basis: {note}")

# Trichomoniasis --------------------------------------------------------------
P("prevalence", G, "trichomoniasis", "all", "msm", "all", "pert", 0.0005, 0.002, 0.006, "proportion", "X", "", basis="assumed",
  notes="Assumed: trichomoniasis is rare in MSM (rectal and oral infection uncommon). Immaterial to results: per-act transmission via anal and oral acts is 0.")

# HSV-2 ----------------------------------------------------------------------
P("prevalence", G, "hsv2", "1996", "msm", "all", "pert", 0.17, 0.25, 0.34, "proportion", "X",
  "involvement_hsv2;fleming1997", basis="extrapolated", notes=
  "Extrapolated from the 2010s Atlanta HIV-negative MSM estimate (19.5%) scaled by the general-population ratio 1988-94 to 2015-16 (21% / 16% = 1.3): 25%.")
P("prevalence", G, "hsv2", "2006", "msm", "all", "pert", 0.15, 0.21, 0.29, "proportion", "C",
  "involvement_hsv2;xu_mmwr_2010", basis="extrapolated", notes=
  "Extrapolated: Atlanta InvolveMENt cohort (2010-12) HIV-negative MSM 19.5% (Black 23%, white 16%), carried back with the general-population ratio 2005-08 to 2015-16 (16.2% / 15% ~ 1.08): 21%.")
P("prevalence", G, "hsv2", "2016", "msm", "all", "pert", 0.14, 0.195, 0.26, "proportion", "C",
  "involvement_hsv2", "Atlanta InvolveMENt cohort (2010-12), HIV-negative MSM: 77/394 = 19.5% seropositive. Single city; HIV-positive MSM (higher HSV-2) are in the partner pool but not this estimate.")
P("prevalence", G, "hsv2", "2026", "msm", "all", "pert", 0.11, 0.17, 0.24, "proportion", "X",
  "involvement_hsv2;mmwr_2018_hsv_quickstats", basis="extrapolated", notes="Extrapolated: 2016 value (19.5%) with the general-population decline continued (~x0.87).")

# HPV (9-valent types), by partner site ----------------------------------------
_HPV_SITE = {
    _RECT: ((0.35, 0.457, 0.55), "B", "Anal DNA of at least one 9v type in 45.7% (381 of 834) of MSM aged 18-26 without HIV, Chicago and Los Angeles, "
            "2012-14 (Meites 2016, Table 3; any anal HPV 69.4%). Applied to partners of all ages. In 145 young MSM with HIV, 70% had a 9v type "
            "(Kahn 2019). Until v0.17 this row was an assumed 30%."),
    _URETH: ((0.08, 0.15, 0.25), "C", "Extrapolated from penile 9v-type prevalence in US men generally (NHANES 2013-14: 15.4%); MSM penile prevalence assumed similar."),
    _PHAR: ((0.02, 0.04, 0.07), "B", "Oral 9v-type HPV 4.0% (37/922) among young MSM, Chicago and LA, 2012-14."),
}
for acts, ((lo, mo, hi), q, note) in _HPV_SITE.items():
    src = "ymhp_anal;kahn2019_hpv_msm_hiv" if acts == _RECT else "han2017_hpv_men" if acts == _URETH else "ymhp_oral"
    for e in ERAS:
        if e == "2026":
            P("prevalence", G, "hpv9v", e, "msm", acts, "pert", round(lo * 0.6, 4), round(mo * 0.8, 4), hi, "proportion", "X", src,
              basis="extrapolated", notes=f"Extrapolated: pre-vaccine value x0.8 for male/MSM vaccination since 2011. Basis: {note}")
        else:
            P("prevalence", G, "hpv9v", e, "msm", acts, "pert", lo, mo, hi, "proportion", q if e == "2016" else "X", src,
              basis="extrapolated" if e != "2016" or q != "B" else None,
              notes=(note if e == "2016" else f"Extrapolated: same as 2016 (pre-vaccine in MSM; male vaccine coverage still low in 2016). Basis: {note}"))

# HPV, other high-risk types (35/39/51/56/59/66/68), by partner site: no vaccine effect, so era-constant
_HPVO_SITE = {
    _RECT: ((0.12, 0.22, 0.40), "X", "goldstone2011_msm_hpv;ymhp_anal",
            "Assumed. Young HIV-negative MSM (<=5 lifetime partners, 2000s trial baseline): anal-canal DNA 4.1-10.2% for each of HPV 35/39/51/56/59 "
            "(Goldstone 2011, Table 3). Any of the seven types assumed ~22%. Consistent with Meites 2016 (MSM aged 18-26 without HIV): any of 14 high-risk types 52.5%, "
            "HPV 16 or 18 17.4% and any of 31/33/45/52/58 24.2%, which under independence leaves about 24% for the seven non-vaccine types "
            "(bounds 11-52%)."),
    _URETH: ((0.08, 0.12, 0.20), "C", "lewis2021_hpv_incidence;han2017_hpv_men",
             "Extrapolated from US men generally (see msw row: NHANES 2013-16 implies >=8.8%); MSM penile prevalence assumed similar."),
    _PHAR: ((0.005, 0.015, 0.04), "X", "ymhp_oral",
            "Assumed: oral HPV is uncommon; oral 9v-type HPV was 4.0% in young MSM, and the other high-risk types are assumed to be about a third of that."),
}
for acts, ((lo, mo, hi), q, src, note) in _HPVO_SITE.items():
    P("prevalence", G, "hpv_other", "all", "msm", acts, "pert", lo, mo, hi, "proportion", q, src,
      basis="extrapolated" if acts == _URETH else "assumed",
      notes=f"{note} Applied to all eras (no vaccine effect on these types).")

# Hepatitis B ----------------------------------------------------------------
P("prevalence", G, "hbv", "1996", "msm", "all", "pert", 0.005, 0.012, 0.03, "proportion", "X",
  "uspstf2020_hbv", basis="assumed", notes=
  "Assumed: USPSTF 2020 lists MSM among high-prevalence groups, HBsAg 1.1-2.3% in the studies it cites; set higher before adult vaccination expanded (low uptake through the 1990s).")
P("prevalence", G, "hbv", "2006", "msm", "all", "pert", 0.004, 0.01, 0.025, "proportion", "X",
  "uspstf2020_hbv", basis="assumed", notes="Assumed: as 1996, slightly lower with growing adult vaccination.")
P("prevalence", G, "hbv", "2016", "msm", "all", "pert", 0.002, 0.007, 0.02, "proportion", "X",
  "uspstf2020_hbv", basis="assumed", notes=
  "Assumed: USPSTF 2020 lists MSM among high-prevalence groups (HBsAg 1.1-2.3% in the studies it cites); a 2020s HIV-vaccine-trial cohort of MSM/TGW had 0.11% HBsAg+. Mode between.")
P("prevalence", G, "hbv", "2026", "msm", "all", "pert", 0.001, 0.005, 0.02, "proportion", "X",
  "uspstf2020_hbv", basis="assumed", notes="Assumed: as 2016, lower with universal adult HBV vaccination (ACIP 2022).")

# ---------------------------------------------------------------------------
# 1c. WSW partner pool (v0.21)
#     Partners are women who have sex with women. The pool is a subgroup of wsm
#     (subgroup_pools in strategies.yaml): its prevalence is the wsm value times
#     subgroup_prevalence_ratio, from surveys that compare women who report female
#     partners with women who report only male partners. Many women in such surveys
#     also have male partners, and the ratios include whatever they acquire from them.
# ---------------------------------------------------------------------------
_RATIO = "ratio to women with male partners only"
P("subgroup_prevalence_ratio", G, "hpv9v", "all", "wsw", "all", "pert", 1.1, 1.36, 1.7, _RATIO, "B", "reiter2017_hpv_smw", basis="measured",
  notes="NHANES 2003-2012, women 20-59: vaccine-type HPV 19.1% among women with any female partner vs 14.0% among women with male "
        "partners only (ratio 1.36; unadjusted OR 1.47, 95% CI 1.11-1.95). Adjusted for age, partner numbers and other factors the OR is "
        "0.87 (0.64-1.18): the excess goes with other differences, which is what a partner's prevalence should include. Women with female "
        "partners only had lower odds than women with male partners only after adjustment. Range set around the unadjusted interval.")
P("subgroup_prevalence_ratio", G, "hpv_other", "all", "wsw", "all", "pert", 1.1, 1.34, 1.65, _RATIO, "B", "reiter2017_hpv_smw", basis="derived",
  notes="NHANES 2003-2012, women 20-59: any high-risk HPV 37.7% vs 28.2% (ratio 1.34; unadjusted OR 1.55, 1.22-1.96; adjusted 0.88). "
        "Applied to the non-vaccine high-risk types, which are not reported separately.")
P("subgroup_prevalence_ratio", G, "chlamydia", "all", "wsw", "all", "pert", 1.0, 1.35, 1.7, _RATIO, "C", "paris2025_ct_sero;singh2011_ct_wsw+",
  basis="measured", notes="Paris 2025 (NHANES 2013-2016, women 18-39, Pgp3 serology): seroprevalence 38.9% among women who had ever had a female partner "
        "(all of whom also reported male partners) vs 28.6% among women with male partners only, ratio 1.36 (1.14-1.62). "
        "Singh 2011 (family-planning clinics, from the abstract): positivity 7.1% among WSW vs 5.3% among women with male partners only (1.34). "
        "Seroprevalence marks past infection, so the ratio for current infection may differ.")
P("subgroup_prevalence_ratio", G, "gonorrhea", "all", "wsw", "all", "pert", 1.0, 1.35, 2.0, _RATIO, "X", "", basis="assumed",
  notes="Assumed equal to the chlamydia ratio, with a wider upper range: no US comparison of gonorrhea by partner sex among women retrieved.")
P("subgroup_prevalence_ratio", G, "syphilis", "all", "wsw", "all", "pert", 0.8, 1.6, 3.0, _RATIO, "C", "gore2026_syph_wsw;xu2010_wsw+", basis="derived",
  notes="DERIVED: among women with early syphilis whose partners' sex was recorded, 0.7% reported female partners only and 5.8% female and "
        "male partners (Gore 2026); about 2.7% of US women reported a female partner in the past year in NHANES 2001-2006 (Xu 2010, abstract), "
        "probably more now (lifetime same-sex contact 17.4% in NSFG 2011-2013, Copen 2016). The mode puts 6.5% of cases in 4% of women.")
P("subgroup_prevalence_ratio", G, "trichomoniasis", "all", "wsw", "all", "pert", 0.5, 1.0, 1.8, _RATIO, "X", "muzny2012_trich_wsw+", basis="assumed",
  notes="Assumed: female-to-female transmission of T. vaginalis is documented (Muzny 2012, from the abstract) but no population comparison "
        "by partner sex was retrieved.")
P("subgroup_prevalence_ratio", G, "hsv2", "all", "wsw", "all", "pert", 0.9, 1.2, 1.7, _RATIO, "X", "xu2010_wsw+", basis="assumed",
  notes="Assumed. NHANES 2001-2006 (Xu 2010, abstract only): HSV-2 seroprevalence was higher among women who had ever had a female partner "
        "and identified as heterosexual or bisexual, and not higher among those identifying as lesbian; the full text, with the numbers, is "
        "still to be read.")
P("subgroup_prevalence_ratio", G, "hiv", "all", "wsw", "all", "pert", 0.3, 1.0, 2.0, _RATIO, "X", "", basis="assumed",
  notes="Assumed: no US estimate of HIV prevalence among women by partner sex retrieved. Female-to-female transmission is very rare; "
        "WSW who also inject drugs or have male partners carry what HIV there is.")
P("subgroup_prevalence_ratio", G, "hbv", "all", "wsw", "all", "pert", 0.5, 1.0, 2.0, _RATIO, "X", "", basis="assumed",
  notes="Assumed: no US estimate of chronic HBV among women by partner sex retrieved.")

# ---------------------------------------------------------------------------
# 2. Per-act transmission probability, untreated infected partner, no barrier
# ---------------------------------------------------------------------------
G = "transmission"
U = "per act"

# Encounters with each new partner (the acts_per_partnership row in section 6 uses these), and the
# per-act probability that reproduces a per-partnership transmission probability over that
# distribution, exactly as the model integrates it (24-node Gauss-Hermite, floor of one encounter).
ACTS_MEDIAN, ACTS_P975 = 3, 20


def per_act_from_partnership(p_partnership: float) -> float:
    mu, sigma = math.log(ACTS_MEDIAN), math.log(ACTS_P975 / ACTS_MEDIAN) / 1.96
    x, w = np.polynomial.hermite.hermgauss(24)
    n, w = np.maximum(np.exp(mu + math.sqrt(2) * sigma * x), 1.0), w / math.sqrt(math.pi)
    lo, hi = 0.0, 1.0
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (lo, mid) if w @ (1 - (1 - mid) ** n) > p_partnership else (mid, hi)
    return round((lo + hi) / 2, 3)

# Per-act probability that an exposed person acquires infection from one act with an
# infected (untreated, undiagnosed) partner, no barrier. Keyed by act and role only.
# Sources mostly measured these in particular populations (heterosexual couples,
# MSM cohorts); the act/role is what transfers, and notes say where it came from.

# HIV (Patel 2014 / Boily 2009) ---------------------------------------------
P("per_act", G, "hiv", "all", "all", "vaginal_receptive", "pert", 0.0006, 0.0008, 0.0011, U, "B", "patel2014;boily2009", "Receptive vaginal, high-income settings: 8/10,000.")
P("per_act", G, "hiv", "all", "all", "vaginal_insertive", "pert", 0.0001, 0.0004, 0.0014, U, "B", "patel2014;boily2009", "Insertive vaginal: 4/10,000.")
P("per_act", G, "hiv", "all", "all", "anal_receptive", "pert", 0.0102, 0.0138, 0.0186, U, "B", "patel2014", basis="measured", notes="Receptive anal: 138/10,000 (meta-analysis, mostly MSM data).")
P("per_act", G, "hiv", "all", "all", "anal_insertive", "pert", 0.0004, 0.0011, 0.0028, U, "B", "patel2014", "Insertive anal: 11/10,000.")
P("per_act", G, "hiv", "all", "all", "fellatio_giving", "pert", 0.0, 0.00005, 0.0004, U, "C", "patel2014", "Receptive oral: 'low' (0-4/10,000).")
P("per_act", G, "hiv", "all", "all", "fellatio_receiving", "pert", 0.0, 0.00002, 0.0004, U, "C", "patel2014", "Insertive oral: 'low' (0-4/10,000).")
P("per_act", G, "hiv", "all", "all", "cunnilingus_giving;cunnilingus_receiving", "pert", 0.0, 0.00001, 0.0001, U, "X", "patel2014", basis="assumed",
  notes="Assumed below fellatio: no documented-risk estimate for cunnilingus; Patel 2014 classes all oral sex as 'low'.")


# HSV-2 (v0.18). Two per-act measurements exist and they are far apart: Wald 2001 (US couples who knew one partner
# was infected and were counselled to avoid sex during outbreaks) and Magaret 2016 (HIV-1/HSV-2-discordant African
# couples, unprotected acts). A new partner who does not know is probably between them, so each row is a lognormal
# whose 2.5th percentile is Wald's estimate and whose 97.5th is Magaret's; the median is their geometric mean.
P("per_act", G, "hsv2", "all", "all", "vaginal_receptive", "lognormal", 0.00089, 0.005, 0.0285, U, "C", "wald2001;magaret2016", basis="derived", notes=
  "Male->female. DERIVED from two measurements about 30-fold apart: 8.9 per 10,000 acts (26 acquisitions; Wald 2001, US couples who knew of the infection "
  "and avoided sex during outbreaks) and 28.5 per 1,000 unprotected acts (95% CI 10.8-74.1; Magaret 2016, HIV-1/HSV-2-discordant African couples). "
  "Lognormal with those as its 2.5th and 97.5th percentiles; the median, 5 per 1,000, is their geometric mean. Until v0.17 this row was Wald's value "
  "alone, PERT(0.0004, 0.00089, 0.002).")
P("per_act", G, "hsv2", "all", "all", "vaginal_insertive", "lognormal", 0.00015, 0.0005, 0.0017, U, "C", "wald2001;magaret2016", basis="derived", notes=
  "Female->male. DERIVED as the male->female row: 1.5 per 10,000 acts (only 5 events; Wald 2001) and 1.7 per 1,000 unprotected acts (95% CI 0.6-4.4; "
  "Magaret 2016) as the 2.5th and 97.5th percentiles; median 5 per 10,000. Until v0.17: PERT(0.00003, 0.00015, 0.0005).")
P("per_act", G, "hsv2", "all", "all", "anal_receptive", "lognormal", 0.0012, 0.0068, 0.038, U, "X", "wald2001;magaret2016", basis="extrapolated",
  notes="Extrapolated from the receptive vaginal row x1.35 (assumed at least as high for receptive anal; the factor is the one earlier versions used); no per-act anal HSV-2 data.")
P("per_act", G, "hsv2", "all", "all", "anal_insertive", "lognormal", 0.0002, 0.00067, 0.0023, U, "X", "wald2001;magaret2016", basis="extrapolated",
  notes="Extrapolated from the insertive vaginal row x1.33 (nudged up, as in earlier versions); no insertive anal HSV-2 data.")
P("per_act", G, "hsv2", "all", "all", "fellatio_giving;cunnilingus_giving", "pert", 0.0, 0.0001, 0.0005, U, "X", "", basis="assumed",
  notes="Assumed: HSV-2 rarely establishes in the oropharynx; no per-act estimate found.")
P("per_act", G, "hsv2", "all", "all", "fellatio_receiving;cunnilingus_receiving", "pert", 0.0, 0.00005, 0.0003, U, "X", "", basis="assumed",
  notes="Assumed: oral HSV-2 shedding is uncommon. (Genital HSV-1 via oral sex is common but HSV-1 is not modeled.)")

# Gonorrhea -------------------------------------------------------------------
P("per_act", G, "gonorrhea", "all", "all", "vaginal_receptive", "pert", 0.21, 0.5, 0.79, U, "C", "platt1983;kirkcaldy2019+",
  "Penile->vaginal: 6 of 12 women were infected after one exposure, 6 of 7 after two and 7 of 7 after more than two (Platt 1983; women "
  "named as contacts of men with gonorrhea, cultured a median of about 9-13 days after first exposure). Women who could not definitely recall "
  "more than one exposure were counted as having one, which biases the one-exposure figure upward. Mode 6/12; the range "
  "is the binomial 95% CI for 6 of 12 (v0.18; it was 0.4-0.73). Kirkcaldy 2019's review gives 50-73% from this and older studies, not checked. Over the model's ~5 encounters per partnership this gives ~90% transmission from an infected partner, "
  "above the 50-70% partner studies report, so the per-act value may be high or encounters with new partners fewer; flagged for review.")
P("per_act", G, "gonorrhea", "all", "all", "vaginal_insertive", "pert", 0.15, 0.2, 0.53, U, "C", "hooper1978;kirkcaldy2019+",
  "Vaginal->penile ~20%; Hooper 1978: 0.19 (white) to 0.53 (Black) per exposure.")
P("per_act", G, "gonorrhea", "all", "all", "anal_receptive", "pert", 0.5, 0.84, 0.95, U, "C", "kirkcaldy2019+", basis="derived", notes="Urethral->rectal 84%: not a measurement but a value fitted by calibrating a transmission model of MSM to gonorrhea prevalence by site (Hui 2015), as quoted in Kirkcaldy 2019's review; Hui 2015 was not checked.")
P("per_act", G, "gonorrhea", "all", "all", "anal_insertive", "pert", 0.005, 0.02, 0.1, U, "C", "kirkcaldy2019+", basis="derived", notes="Rectal->urethral 2%: not a measurement but a value fitted by calibrating a transmission model of MSM to gonorrhea prevalence by site (Hui 2015), as quoted in Kirkcaldy 2019's review; Hui 2015 was not checked.")
P("per_act", G, "gonorrhea", "all", "all", "fellatio_giving", "pert", 0.3, 0.63, 0.8, U, "C", "kirkcaldy2019+", basis="derived", notes="Urethral->pharyngeal 63%: not a measurement but a value fitted by calibrating a transmission model of MSM to gonorrhea prevalence by site (Hui 2015), as quoted in Kirkcaldy 2019's review; Hui 2015 was not checked.")
P("per_act", G, "gonorrhea", "all", "all", "fellatio_receiving", "pert", 0.03, 0.09, 0.2, U, "C", "kirkcaldy2019+", basis="derived", notes="Pharyngeal->urethral 9%: not a measurement but a value fitted by calibrating a transmission model of MSM to gonorrhea prevalence by site (Hui 2015), as quoted in Kirkcaldy 2019's review; Hui 2015 was not checked.")
P("per_act", G, "gonorrhea", "all", "all", "cunnilingus_giving", "pert", 0.0, 0.05, 0.2, U, "X", "", basis="assumed",
  notes="Assumed: vaginal->pharyngeal transmission is plausible but unquantified; no estimate found.")
P("per_act", G, "gonorrhea", "all", "all", "cunnilingus_receiving", "pert", 0.0, 0.03, 0.1, U, "X", "", basis="assumed",
  notes="Assumed: pharyngeal->vulvovaginal transmission is plausible but unquantified; no estimate found.")

# Chlamydia -------------------------------------------------------------------
# Per act, DERIVED since v0.52, when the vaginal rows were cut by a factor of about 2.2. Nothing has ever measured a per-act probability for
# chlamydia: the observed quantities are per partnership (Lewis 2021, Katz 1992), and every per-act figure in the literature is a parameter
# fitted inside a transmission model, where its value is tied to that model's assumed number of sex acts. Until v0.52 this row took its value
# from one fit (Althaus 2012, 9.5%, one act assumed every five days) and its act rate from another (Althaus 2015, 86 acts a year, counted from
# Natsal-2), which are not compatible: a per-act probability fitted at a low act rate, used at a high one, gives an established couple about
# twice the risk the studies of couples observed. The value now comes from the same fit as the act rate. See docs/scenario_tests.md.
_CT_BETA      = 0.030   # Althaus 2015 Table 3: maximum-likelihood per-act probability for Natsal-2, 3.0% (1.9-4.1%), fitted with the linear
_CT_BETA_HIGH = 0.044   #   act model (Table 2) this dataset's established_partnership_encounters_per_year also uses. High end: the largest of
                        #   the three per-act rates that Althaus 2012 (J R Soc Interface) Table 1 fitted to Natsal-2000 prevalence with three
                        #   models harmonised on the same behaviour data (Kretzschmar 4.4%, Turner 3.5%, ClaSS 2.2%).
_CT_CONDOM = 0.378 * 0.91   # Althaus 2015's estimates "include protected and unprotected sexual intercourse" (p. 9), so they are divided by the
                            # share of acts a condom does not stop: condom_use_prob_realistic (vaginal, 1996/2006, Natsal-2's own years) x
                            # condom_effectiveness (0.91 per act). 3.0% -> 4.6%, 4.4% -> 6.7%.
_CT_VAGINAL = (0.019, round(_CT_BETA / (1 - _CT_CONDOM), 3), round(_CT_BETA_HIGH / (1 - _CT_CONDOM), 3))   # (0.019, 0.046, 0.067)
_CT_PRE_V052 = (0.04, 0.10, 0.17)   # what the vaginal_receptive row held until v0.52; the extrapolated rows below still rest on it
P("per_act", G, "chlamydia", "all", "all", "vaginal_receptive", "pert", *_CT_VAGINAL, U, "C",
  "althaus2015_sex_acts;althaus2012_ct_models;althaus2012;lewis2021_ct;davies2014", basis="derived", notes=
  "DERIVED (v0.52) from Althaus 2015's per-act probability for Natsal-2, 3.0% (1.9-4.1%) (Table 3), which was fitted with the same counted act "
  "model as this dataset's 86 encounters a year in an established partnership (6.64 + 0.17 x new partners per 4 weeks, Table 2). Because that "
  "estimate covers protected and unprotected acts alike (the paper says so, and gives it as the reason its values are 'somewhat lower than "
  "previous estimates (9.5%...)'), it is divided by 1 - 0.378 x 0.91, leaving 4.6% per unprotected act. The high end, 6.7%, is the largest of "
  "the three per-act rates fitted to Natsal-2000 by the three models Althaus 2012 (J R Soc Interface) harmonised on the same behaviour data "
  "(Kretzschmar 4.4%, Turner 3.5%, ClaSS 2.2%, Table 1), adjusted the same way; the low end, 1.9%, is Althaus 2015's own lower confidence limit "
  "taken at face value, as if it had already excluded protected acts. Grade C, basis derived, and the quantity itself has never been measured: "
  "a research priority, not a finding. Until v0.52: PERT(0.04, 0.10, 0.17), around Althaus 2012's (Sex Transm Dis) 9.5% (IQR 6.0-16.7%), a fit "
  "whose exposure window was assumed rather than counted; Davies 2014 is a review of what nine models assumed (0.0375-0.154), not a measurement. "
  "CHANGED AFTER RESULTS WERE SEEN, in response to the test on studies of couples (docs/scenario_tests.md, docs/dev/model_choices.md): at the old "
  "value an established couple's chlamydia came out 1.4 to 3.3 times the observed figure across the chlamydia comparisons with couples, and at this "
  "one 1.1 to 1.7, Golden 2005's within 10%. The per-partnership check this row used to name is weaker than it was: over the simple calculation's encounters with one infected "
  "new partner (2006, realistic condom use) it gives 0.20 male->female and 0.17 female->male, where it gave 0.30 and 0.25 before, against Lewis "
  "2021's 0.32 (Natsal-2) and 0.35 (NHANES) one way and 0.21 and 0.05 the other. Still within a factor of two of the male-to-female figures, but no "
  "longer a match, and nothing here reconciles the two.")
P("per_act", G, "chlamydia", "all", "all", "vaginal_insertive", "pert", *[round(x * 0.7, 3) for x in _CT_VAGINAL], U, "C",
  "althaus2015_sex_acts;lewis2021_ct;quinn1996", basis="derived", notes=
  "DERIVED (v0.52): 0.7 x the vaginal_receptive row, the mode ratio this row has carried since v0.1 (0.07 against 0.10). Per-partnership "
  "female->male 21.4% (Natsal-2) vs 4.6% (NHANES): direction asymmetry uncertain; Quinn 1996 found bidirectional and equal.")
P("per_act", G, "chlamydia", "all", "all", "anal_receptive", "pert", *_CT_PRE_V052, U, "X", "althaus2012;althaus2011_abstract", basis="extrapolated",
  notes="Extrapolated from penile-vaginal transmission as that row stood before v0.52 (Althaus 2012 heterosexual pair model 9.5%, IQR 6.0-16.7%; "
        "the 2011 abstract's 4.5%). No per-act estimate for anal sex found. NOT rescaled when the vaginal rows were cut (v0.52): that cut rests on "
        "a counted act rate for heterosexual partnerships, which says nothing about rectal infection, while rescaling this row would raise the MSM "
        "chlamydia multiplier from about 16 to about 27 and move every MSM result the fair test bears on. It is therefore now an assumption "
        "standing on its own, not a multiple of a current row - which is also why it stays grade X. (Until v0.16 this row cited a '5.8% anal fit "
        "in MSM' to the Althaus abstract, which reports heterosexual couples only.)")
P("per_act", G, "chlamydia", "all", "all", "anal_insertive", "pert", 0.01, 0.04, 0.10, U, "X", "lewis2021_ct", basis="extrapolated",
  notes="Extrapolated: rectal->urethral assumed somewhat below the vaginal->penile range as it stood before v0.52 (0.02-0.15); no direct estimate. "
        "Not rescaled with the vaginal rows in v0.52, for the reasons in the anal_receptive note.")
P("per_act", G, "chlamydia", "all", "all", "fellatio_giving;cunnilingus_giving", "pert", 0.0, 0.02, 0.05, U, "X", "", basis="assumed",
  notes="Assumed: pharyngeal chlamydia is uncommon and genital->pharyngeal transmission appears inefficient; no per-act estimate found.")
P("per_act", G, "chlamydia", "all", "all", "fellatio_receiving;cunnilingus_receiving", "pert", 0.0, 0.01, 0.03, U, "X", "", basis="assumed",
  notes="Assumed: pharyngeal->genital transmission appears inefficient; no per-act estimate found.")

# Syphilis (contact with an infectious lesion; any act) -----------------------
# Observed per partnership (an infectious partner, primary or secondary syphilis): PERT(0.3, 0.6, 0.8), converted to
# per act over this model's encounters per new partner. No study counted acts, so per act is not observed.
_SYPH_PARTNERSHIP = (0.3, 0.6, 0.8)
P("per_act", G, "syphilis", "all", "all", "all", "pert", *[per_act_from_partnership(x) for x in _SYPH_PARTNERSHIP], U, "C",
  "garnett1997;schober1983;stoltey2015;gray2010", basis="derived", notes=
  "DERIVED from per-partnership transmission, PERT(0.3, 0.6, 0.8), converted to the per-act value that reproduces it over this model's "
  "encounters per new partner (acts_per_partnership). Observed per partnership: Alexander & Schoch 1949 placebo controls 63% (102/161; "
  "Garnett's best estimate, ~60%); contact tracing 51% (Schober 1983; 49% homosexual, 58% heterosexual contacts), 64-80% in older series "
  "(biased upward); Schroeter 28% and Moore 9% are lower bounds (contacts with signs or reactive serology excluded) (Garnett 1997 Tables 3-4; "
  "Stoltey 2015). No study recorded the number of acts (Garnett 1997). Gray 2010's 1-2% per act is the same ~60% spread over an assumed 50-100 "
  "acts a year in a regular partnership, not a separate measurement; if traced partnerships had more encounters than a new partner here, "
  "per act is lower. NSFG's much more unequal spread of encounters (new_partner_encounters_log_sd, v0.36) would give 0.05, 0.23 and 0.50 instead, too close to change the row. "
  "Oral transmission documented.")

# Trichomoniasis (urogenital) --------------------------------------------------
# No study has measured transmission per act. Two studies tested both people in ongoing partnerships and
# reported how often the partner of an infected person was infected too. v0.35 inverts that share through
# the steady state the network model itself uses for an ongoing partnership, which is the only quantity
# a cross-sectional concordance can speak to: prevalence = lam*D/(1 + lam*D), lam = per-act x acts a year.
# Both studies measured infection in the male partner, so the men's untreated duration row below is used.
def _trich_per_act(partner_share: float, duration_years: float, acts_per_year: float) -> float:
    return partner_share / (1 - partner_share) / duration_years / acts_per_year

_TV_SENA = _trich_per_act(177 / 247, 0.11, 3 * 52)       # Sena 2007, men's duration at its mode
_TV_BOCHNER = _trich_per_act(195 / 857, 0.11, 4 * 12)    # Bochner 2017, the same
_TV_PER_ACT = (round(_trich_per_act(195 / 857, 0.25, 4 * 12), 3),      # Bochner at the longest duration
               round(math.sqrt(_TV_SENA * _TV_BOCHNER), 2),            # the two central values, geometric mean
               round(_trich_per_act(177 / 247, 0.05, 3 * 52), 2))      # Sena at the shortest duration
P("per_act", G, "trichomoniasis", "all", "all", "vaginal_receptive;vaginal_insertive", "pert", *_TV_PER_ACT,
  U, "C", "sena2007;bochner2017", basis="derived",
  notes=f"Derived: no per-act estimate exists. Two studies tested both people in ongoing partnerships. Sena 2007: 177 of 247 male "
        f"partners of women with trichomoniasis were infected (71.7%, 66.0-77.3%), the women reporting about 3 acts a week with that "
        f"partner; condoms were used almost never by 169 of 245. Bochner 2017: among 7,531 African HIV-serodiscordant couples, 195 of "
        f"the 857 women with trichomoniasis had an infected partner (22.8%), with a median of 4 acts in the prior month. Inverting each "
        f"through prevalence = lam*D/(1 + lam*D) at the men's untreated duration (0.11 y) gives {_TV_SENA:.2f} and {_TV_BOCHNER:.3f} per "
        f"act; the mode here is their geometric mean and the range is each at the end of the duration row that favours it. Two biases "
        f"run opposite ways: some of these men were the source of the woman's infection, not the recipient, which pushes the estimate up, "
        f"while a third of Bochner's couples reported any unprotected sex in the month, so counting all their acts pushes it down (at a "
        f"third of the acts Bochner's value would be 0.17, close to Sena's). Replaces an assumed 0.05/0.2/0.5 (v0.34 and earlier).")
P("per_act", G, "trichomoniasis", "all", "all", "anal_receptive;anal_insertive;fellatio_giving;fellatio_receiving;cunnilingus_giving;cunnilingus_receiving",
  "point", "", 0.0, "", U, "C", "", basis="definitional", notes="Negligible outside penile-vaginal (and vulva-to-vulva, not modeled) contact.")

# HPV (9v types pooled) --------------------------------------------------------
# v0.39: derived from the HITCH cohort (Montreal, 2005-11: women 18-24 and their male partners, together for no
# more than six months, both tested for 36 types). Until v0.38 the value was a guess (PERT 0.01 / 0.2 / 0.6).
# At enrolment, the share of a couple's type-specific infections that both partners carried is the chance that
# the type had been passed on by then (Burchell 2010). With a constant chance per act it is 1 - (1 - p)^n over
# the n acts so far that were as exposed as an act without a condom, the model's own rule for a partnership.
_HITCH_CONDOMS = ((0.09, 0.0), (0.26, 0.13), (0.28, 0.505), (0.18, 0.875), (0.19, 1.0))   # Burchell 2010, Table 1: share of couples, share of acts
_HITCH_CONDOM_SHARE = sum(w * u for w, u in _HITCH_CONDOMS)                                 # 0.52 of acts with a condom
_CONDOM_MODE = 0.91                                                                          # the condom_effectiveness row's mode

def _hpv_per_act(shared: float, encounters: float, condom_share: float = _HITCH_CONDOM_SHARE) -> float:
    return 1 - (1 - shared) ** (1 / (encounters * (1 - condom_share * _CONDOM_MODE)))

# The follow-up of couples still discordant for a type (Malagon 2021): person-months by condom use (its Table 3,
# men and women) give the share of acts with a condom; 4 acts a week is the median at follow-up (Burchell 2011).
_HITCH_FOLLOWUP_PM = ((2085, 0.0), (898, 0.13), (548, 0.505), (472, 0.875), (407, 1.0))
_HITCH_FOLLOWUP_CONDOMS = sum(m * u for m, u in _HITCH_FOLLOWUP_PM) / sum(m for m, _ in _HITCH_FOLLOWUP_PM)
_HPV_FOLLOWUP = 0.042 / (4 * 52 / 12 * (1 - _HITCH_FOLLOWUP_CONDOMS * _CONDOM_MODE))
_HPV_ALL, _HPV_EARLY, _HPV_LATE = _hpv_per_act(0.42, 63), _hpv_per_act(0.25, 12), _hpv_per_act(0.68, 112)
_HPV_PER_ACT = (round(_HPV_FOLLOWUP, 3), round(_HPV_ALL, 3), round(_HPV_EARLY, 3))
_HPV_ORAL_FACTOR = 0.25
_HPV_ORAL = tuple(float(f"{x * _HPV_ORAL_FACTOR:.2g}") for x in _HPV_PER_ACT)
_HPV_NOTE = (
    f"Derived from the HITCH cohort: no study measures transmission per act. Young couples who had been together a median of "
    f"3.9 months and 63 vaginal sex encounters (Burchell 2010): of 583 type-specific infections in 169 couples, both partners "
    f"carried the type in 42% (36-47%); 25% in couples with under two months of vaginal sex (1-24 encounters) and 68% at 5-6 "
    f"months (100-124 encounters). Read as the chance that a type one partner brought had been passed on, and inverted through "
    f"1 - (1 - p)^n with n the encounters times the share as exposed as an unprotected act ({_HITCH_CONDOM_SHARE:.0%} of acts "
    f"were with a condom, from the paper's Table 1; condom effectiveness at its mode, {_CONDOM_MODE}), the three give "
    f"{_HPV_ALL:.1%}, {_HPV_EARLY:.1%} (at 12 encounters) and {_HPV_LATE:.1%} per act: roughly constant over the first six "
    f"months. Mode: the overall figure. High: the couples in their first two months. Low: the same cohort's couples still "
    f"discordant for a type at enrolment, followed on (Malagon 2021): 4.2 transmissions per 100 person-months (3.1-5.3) at a "
    f"median of 4 acts a week (Burchell 2011) and {_HITCH_FOLLOWUP_CONDOMS:.0%} of acts with a condom, or {_HPV_FOLLOWUP:.2%} "
    f"per act; lower because couples in which a type passes easily had already shared it, and because the first partner's "
    f"infection clears (the rate was 6.1 times higher where it persisted). Biases: sex in the two days before the visit "
    f"raised the shared proportion (49% against 29-35%), probably virus deposited and not an infection, which would put the "
    f"mode near 1.2%; both partners bringing the same type by chance adds a few points; clearance of either infection takes "
    f"some away. One value for both directions: at enrolment types were as often in the man only as in the woman only "
    f"(odds ratio 1.1, 0.8-1.4), and on follow-up women passed types to men 1.6 times as fast (1.0-2.5). A type-specific "
    f"value, used here for the pooled types: a partner with any of them carries a little over one on average. Replaces an "
    f"assumed 0.01 / 0.2 / 0.6 (v0.38 and earlier), which rested on a simulation's median of 40% per act (Burchell 2006).")
P("per_act", G, "hpv9v", "all", "all", "vaginal_receptive;vaginal_insertive", "pert", *_HPV_PER_ACT, U, "C",
  "burchell2010_hpv_couples;malagon2021_hpv;burchell2011", basis="derived", notes=_HPV_NOTE)
# Anal sex (v0.40): from the HYPER cohort (Melbourne, 2010-13: 200 men aged 16-20 who have sex with men, tested at the anus,
# penis and mouth at 0, 3, 6 and 12 months; Zou 2015). The paper estimates transmission per partner for the four
# quadrivalent types: new infections divided by the partners estimated to carry the type (partners x prevalence).
# Pooled over the four types, definite or possible infections (its Table 3): penis to anus 47 infections among 85
# partners estimated infected, anus to penis 15 among 303. Until v0.39 both roles took the vaginal value.
_HYPER_TO_ANUS = (0.34, 47 / 85, 0.86)        # per partner: lowest single type, pooled, highest single type (definite infections)
_HYPER_TO_PENIS = (0.008, 15 / 303, 0.142)    # per partner: lowest single type with an infection, pooled, highest
# Per act over the model's standard partnership, as for syphilis. The high end of the receptive value is the pooled
# figure taken as one encounter per partner; the high end of the insertive one, its highest single type over the partnership.
_HPV_ANAL_RECEPTIVE = (round(per_act_from_partnership(_HYPER_TO_ANUS[0]), 2), round(per_act_from_partnership(_HYPER_TO_ANUS[1]), 2), round(_HYPER_TO_ANUS[1], 2))
_HPV_ANAL_INSERTIVE = (per_act_from_partnership(_HYPER_TO_PENIS[0]), per_act_from_partnership(_HYPER_TO_PENIS[1]), per_act_from_partnership(_HYPER_TO_PENIS[2]))
_HYPER_NOTE = (
    "Derived from the HYPER cohort of 200 men aged 16-20 who have sex with men (Zou 2015): no study measures anal transmission per "
    "act. The paper divides new type-specific infections by the number of partners estimated to carry the type (partners in the "
    "period x prevalence), for HPV 6, 11, 16 and 18. ")
P("per_act", G, "hpv9v", "all", "all", "anal_receptive", "pert", *_HPV_ANAL_RECEPTIVE, U, "C", "zou2015_hyper;zou2014_hyper", basis="derived",
  notes=_HYPER_NOTE +
        f"Penis to anus: 47 definite or possible infections among 85 partners estimated infected, {_HYPER_TO_ANUS[1]:.0%} per partner "
        f"(26 of 42 for definite infections alone; single types 34-86%). Converted to a value per act over the model's standard "
        f"partnership (median {ACTS_MEDIAN} encounters), as the syphilis row is: {_HPV_ANAL_RECEPTIVE[1]:.0%}. Low: the lowest single "
        f"type, {_HYPER_TO_ANUS[0]:.0%} per partner. High: the pooled figure if each partner was met once. The cohort did not report "
        f"encounters per partner. Biases: the partners' prevalence is borrowed from men in a vaccine trial who had five or fewer "
        f"lifetime partners (Goldstone 2011), so it is probably too low and the estimate too high; a positive swab soon after sex "
        f"may be virus deposited and not an infection, which also pushes it up; some of the sex was with condoms (over 40% of the men "
        f"used them inconsistently), which pushes the value for an act without one down. Supported by the cohort's "
        f"baseline (Zou 2014): anal HPV in 10% of men with no receptive anal partner and 47% of those with four or more. Used for "
        f"receptive anal sex whoever the partners are; the pooled 9v types take the value measured for four of them. Replaces the "
        f"vaginal value ({_HPV_PER_ACT[1]:.1%}), carried over in v0.39.")
P("per_act", G, "hpv9v", "all", "all", "anal_insertive", "pert", *_HPV_ANAL_INSERTIVE, U, "C", "zou2015_hyper", basis="derived",
  notes=_HYPER_NOTE +
        f"Anus to penis: 15 definite or possible infections among 303 partners estimated infected, {_HYPER_TO_PENIS[1]:.1%} per partner "
        f"(4 of 150 for definite infections alone; single types 0.8-14%, and two of the four had no definite infection). Converted to "
        f"a value per act over the model's standard partnership (median {ACTS_MEDIAN} encounters): {_HPV_ANAL_INSERTIVE[1]:.1%}. Low "
        f"and high: the lowest and highest single type. Here the partners' anal prevalence is the cohort's own at baseline. Close to "
        f"the vaginal value ({_HPV_PER_ACT[1]:.1%}), which it replaces. Biases as in the receptive row, except the borrowed prevalence.")
P("per_act", G, "hpv9v", "all", "all", "fellatio_giving;cunnilingus_giving;fellatio_receiving;cunnilingus_receiving", "pert", *_HPV_ORAL, U, "X",
  "burchell2010_hpv_couples;malagon2021_hpv", basis="assumed",
  notes=f"Assumed: {_HPV_ORAL_FACTOR:g} times the vaginal value (the ratio of the two modes before v0.39, when both were guesses). "
        "No estimate of oral HPV transmission per act or per partner was found.")
for acts, vals in (("vaginal_receptive;vaginal_insertive", _HPV_PER_ACT),
                   ("fellatio_giving;cunnilingus_giving;fellatio_receiving;cunnilingus_receiving", _HPV_ORAL)):
    P("per_act", G, "hpv_other", "all", "all", acts, "pert", *vals, U, "X", "burchell2010_hpv_couples;malagon2021_hpv", basis="extrapolated",
      notes="Extrapolated: set equal to the 9v-type value for these acts. In the couples that value comes from, high-risk and "
            "low-risk types were shared about equally often (43% and 39%; Burchell 2010), and transmission rates differed little by type.")
for act, vals in (("anal_receptive", _HPV_ANAL_RECEPTIVE), ("anal_insertive", _HPV_ANAL_INSERTIVE)):
    P("per_act", G, "hpv_other", "all", "all", act, "pert", *vals, U, "X", "zou2015_hyper", basis="extrapolated",
      notes="Extrapolated: set equal to the 9v-type value for this act, which was estimated for HPV 6, 11, 16 and 18 (Zou 2015).")

# Hepatitis B -----------------------------------------------------------------
_HBV = ("No direct per-act estimate exists. Undiagnosed partners are mostly CHRONIC carriers (often HBeAg-negative, low viral load), "
        "far less infectious per act than acute infection. Anchors: a fitted transmission model uses 3.06e-3 per penile-vaginal contact "
        "toward the receptive partner (Sci Rep 2025, citing its ref 59), which is the mode here because it is the only fitted estimate; "
        "long-term partners of chronic carriers are infected over years of exposure at a rate implying ~1e-4 to 1e-3 per act, which sets "
        "the lower range. A chronic-carrier-only pool would sit near the lower bound. ")
P("per_act", G, "hbv", "all", "all", "vaginal_receptive", "pert", 0.0001, 0.003, 0.02, U, "X", "hbv_china_model2025", basis="extrapolated",
  notes=_HBV + "Extrapolated from that fitted model's receptive-partner value; range spans chronic-carrier and acute-partner scenarios.")
P("per_act", G, "hbv", "all", "all", "vaginal_insertive", "pert", 0.0001, 0.001, 0.01, U, "X", "hbv_china_model2025", basis="extrapolated",
  notes=_HBV + "Insertive assumed ~1/3 of receptive (direction asymmetry as for HIV/HSV-2); the fitted model's insertive value (2e-7) looks degenerate.")
P("per_act", G, "hbv", "all", "all", "anal_receptive", "pert", 0.0002, 0.006, 0.04, U, "X", "hbv_china_model2025", basis="extrapolated",
  notes=_HBV + "Receptive anal assumed ~2x receptive vaginal (mucosal trauma), by analogy with other bloodborne infections.")
P("per_act", G, "hbv", "all", "all", "anal_insertive", "pert", 0.0001, 0.001, 0.01, U, "X", "hbv_china_model2025", basis="extrapolated",
  notes=_HBV + "Insertive anal assumed equal to insertive vaginal.")
P("per_act", G, "hbv", "all", "all", "fellatio_giving;cunnilingus_giving;fellatio_receiving;cunnilingus_receiving", "pert", 0.0, 0.0003, 0.002, U, "X", "", basis="assumed",
  notes="Assumed ~1/10 of vaginal: HBV is present in saliva at low titer; oral sex is considered low risk but not zero. No quantitative estimate found.")

# Sex between women (v0.21). No per-act measurements exist for any of these acts; each row is the
# receptive vaginal value (for syphilis, the all-acts value) times assumed factors, with ranges
# wide enough to include near zero. Fingers carry little fluid; vulva-to-vulva contact is skin and
# mucosa without penetration, so infections spread by skin contact (HSV-2, HPV, syphilis) keep a
# good share of their risk and those needing secretions (HIV, HBV, chlamydia, gonorrhea) little;
# a shared toy carries the partner's vaginal fluid, so the secretion-borne infections keep more.
_WSW_BASE = {"hiv": (0.0006, 0.0008, 0.0011), "gonorrhea": (0.21, 0.5, 0.79), "chlamydia": _CT_PRE_V052,
             "trichomoniasis": _TV_PER_ACT, "hpv9v": _HPV_PER_ACT, "hpv_other": _HPV_PER_ACT,
             "hbv": (0.0001, 0.003, 0.02), "syphilis": tuple(per_act_from_partnership(x) for x in _SYPH_PARTNERSHIP)}
_WSW_FACTOR = {   # (fingers, vulva to vulva, shared toy), each (low, mode, high)
    "hiv":            ((0, 0.002, 0.01), (0, 0.01, 0.05), (0, 0.05, 0.2)),
    "hsv2":           ((0.01, 0.1, 0.3), (0.1, 0.5, 1.0), (0.02, 0.2, 0.5)),
    "gonorrhea":      ((0, 0.02, 0.1), (0, 0.05, 0.2), (0.05, 0.3, 0.7)),
    "chlamydia":      ((0, 0.02, 0.1), (0, 0.05, 0.2), (0.05, 0.3, 0.7)),
    "trichomoniasis": ((0.01, 0.1, 0.3), (0.02, 0.2, 0.5), (0.1, 0.4, 0.8)),
    "hpv9v":          ((0.02, 0.2, 0.5), (0.1, 0.5, 1.0), (0.05, 0.3, 0.7)),
    "hpv_other":      ((0.02, 0.2, 0.5), (0.1, 0.5, 1.0), (0.05, 0.3, 0.7)),
    "syphilis":       ((0.01, 0.1, 0.3), (0.1, 0.5, 1.0), (0.02, 0.2, 0.5)),
    "hbv":            ((0, 0.01, 0.05), (0, 0.05, 0.2), (0.05, 0.3, 0.7)),
}
_WSW_ACT_TEXT = {"digital_genital": "partner's fingers", "genital_genital": "vulva-to-vulva contact", "toy_shared": "a shared toy"}
_WSW_EXTRA_NOTE = {"chlamydia":   # see the chlamydia vaginal_receptive and anal_receptive notes
    " The receptive vaginal value here is the one that row held before v0.52, PERT(0.04, 0.10, 0.17): these rows were deliberately not rescaled "
    "when it was cut, because that cut rests on a counted act rate in heterosexual partnerships and says nothing about sex between women. They "
    "are assumptions standing on their own, not multiples of a current row."}
for _k, _fs in _WSW_FACTOR.items():
    for _act, (_flo, _fmo, _fhi) in zip(_WSW_ACT_TEXT, _fs):
        _note = (f"Assumed: {_WSW_ACT_TEXT[_act]}, {_fmo:g} (range {_flo:g}-{_fhi:g}) times the "
                 f"{'all-acts' if _k == 'syphilis' else 'receptive vaginal'} value. No per-act estimate exists for sex between women."
                 + _WSW_EXTRA_NOTE.get(_k, ""))
        if _k == "hsv2":   # lognormal like the vaginal rows: scale median and 97.5th by the mode factor
            P("per_act", G, _k, "all", "all", _act, "lognormal", 0.00089 * _fmo, 0.005 * _fmo, 0.0285 * _fmo, U, "X", "", basis="assumed",
              notes=f"Assumed: {_WSW_ACT_TEXT[_act]}, {_fmo:g} times the receptive vaginal value (same lognormal spread). "
                    "No per-act estimate exists for sex between women.")
        else:
            _lo, _mo, _hi = _WSW_BASE[_k]
            P("per_act", G, _k, "all", "all", _act, "pert", round(_lo * _flo, 8), round(_mo * _fmo, 8), round(_hi * _fhi, 8), U, "X", "",
              basis="assumed", notes=_note)

G = "intervention"

# Condom effectiveness per use (vaginal/anal acts). Since v0.34 one measured quantity, the share of uses that leave the partner exposed, serves
# every infection but HSV-2; until v0.33 each infection had a per-person effect from studies of consistent users, converted to a per-act value.
# Those studies are now tests (data/condom_studies.yaml): the model has to reproduce them.
P("condom_effectiveness", G, "gonorrhea;chlamydia;trichomoniasis;hiv;hbv;syphilis;hpv9v;hpv_other", "all", "all", "all", "pert", 0.76, 0.91, 0.965,
  "relative reduction (per act)", "B",
  "macaluso2007_semen;duerr2011_condoms;warner2008;crosby2012_condoms",
  "DERIVED as 1 minus the share of condom uses that leave the partner exposed as if no condom had been worn: 9% (3.5-24%). Lowest: semen in the vagina "
  "after 3.5% of 635 uses (prostate-specific antigen of at least 22 ng/ml) in one randomised trial of trained couples at low risk (Macaluso 2007; Duerr 2011 "
  "reports the same trial), where 14.8% of uses had some contact before the condom was on. Mode: a use problem (breakage, slippage, late on or early off) in 8.9% of uses among STD-clinic patients "
  "(Warner 2008). Highest: an error or problem in 23.9% of uses in daily diaries (Crosby 2012); not every problem is a full exposure. Not fitted to "
  "the studies of infection among condom users, which it reproduces once over-reporting of condom use is allowed for (condom_studies.yaml; strategy "
  "appendix, A7). Syphilis and HPV also spread from skin a condom does not cover, so for them the value could be too high; their studies do not show it.",
  basis="derived")
# HSV-2 (v0.31): one value for both sexes. Until v0.30 it was 0.96 for the receptive partner and 0.65 for the insertive one, both from Magaret 2016.
P("condom_effectiveness", G, "hsv2", "all", "all", "all", "pert", 0.30, 0.65, 0.90, "relative reduction (per act)", "C",
  "stanaway2012_hsv_condoms;martin2009_hsv;magaret2016;wald2005_hsv_condoms;corey2004_valacyclovir;gottlieb2004_hsv;gallo2008_hsv",
  "DERIVED by weighing the studies. Stanaway 2012 compares each person with themselves over time (419 infections in the six datasets of Martin 2009): odds "
  "of infection rise 3.6% (2.1-5.2) per unprotected act and 0.8% (-1.3 to 3.0) per protected act, about 77% lower per act, with no difference between the "
  "sexes (P = 0.34 and 0.48). Comparisons between people give less, and are biased towards no effect because condom use goes with riskier partners and is "
  "over-reported: 30% (6-60%) for always vs never in Martin 2009's pooled analysis; about 45% for over 75% vs under 25% of acts in Wald 2005, with no "
  "adjustment giving women more protection than men (P = 0.39); about 28% in Corey 2004's couples; half the risk with casual partners in Gottlieb 2004 "
  "(no sex difference, P = 0.98); 0.8 (0.2-2.3) for consistent vs inconsistent use in Gallo 2008. Magaret 2016 alone measures per act: women 96% (84-99%), men 65% (-5 to 88%), but "
  "the women's figure rests on 14 infections and few unprotected acts (about 3% of those reported). Mode: Magaret's value for men, between the within-person and the between-person estimates; "
  "the range spans the pooled analysis and the top of the per-act estimates.", basis="derived")

# Realistic condom use probability per act with a new partner (strategy 'condoms_realistic'). Surveys ask people, and some reported use did not
# happen (v0.34): among women reporting a condom at every act, about 30% (12-55%) had had unprotected sex, for perhaps half (20-90%) of their
# acts (condom_studies.yaml, `reporting`), so about 16% (7-30%) of reported uses were not uses. Each survey value is multiplied by the rest.
def _true_use(lo, mo, hi):
    return round(lo * 0.70, 3), round(mo * 0.84, 3), round(hi * 0.93, 3)

_REPORTED = (" The survey value, {0:g} ({1:g}-{2:g}), is multiplied by 0.84 (0.70-0.93) for over-reporting, measured with semen markers among women who "
             "reported a condom at every act (Rose 2009, Rosenbaum 2014, Jadack 2006, Mose 2013); applied to everyone by assumption.")
_YSRC = ";rose2009_ychrom;rosenbaum2014_ychrom"
P("condom_use_prob_realistic", G, "all", "1996", "all", "vaginal", "pert", *_true_use(0.3, 0.45, 0.65), "probability per act", "C", "bankole1999" + _YSRC,
  "DERIVED. Current condom use 34% among never-married non-cohabiting women (1995); assumed higher with new partners." + _REPORTED.format(0.45, 0.3, 0.65), basis="derived")
P("condom_use_prob_realistic", G, "all", "2006", "all", "vaginal", "pert", *_true_use(0.3, 0.45, 0.6), "probability per act", "C", "nasrullah2017" + _YSRC,
  "DERIVED. Condom at last sex 24.8% overall; 46.4% among unmarried adults (2006-2013)." + _REPORTED.format(0.45, 0.3, 0.6), basis="derived")
P("condom_use_prob_realistic", G, "all", "2016", "all", "vaginal", "pert", *_true_use(0.25, 0.4, 0.55), "probability per act", "C", "nasrullah2017;copen2017" + _YSRC,
  "DERIVED. NSFG 2011-2015/2019." + _REPORTED.format(0.4, 0.25, 0.55), basis="derived")
P("condom_use_prob_realistic", G, "all", "2026", "all", "vaginal", "pert", *_true_use(0.25, 0.4, 0.55), "probability per act", "C", "nasrullah2017;copen2017" + _YSRC,
  "DERIVED. Most recent national data are 2011-2019; carried forward." + _REPORTED.format(0.4, 0.25, 0.55), basis="derived")
# v0.10: the arbitrary 'condom_use_prob_ideal' (95%) is gone. Strategies run at two adherence levels: 'perfect'
# (a condom on every act; the consistent-use effectiveness rows then apply directly) and 'realistic' (these survey rows).
for e, lo, mo, hi in [("1996", 0.15, 0.3, 0.5), ("2006", 0.15, 0.25, 0.4), ("2016", 0.12, 0.22, 0.33), ("2026", 0.12, 0.22, 0.33)]:
    P("condom_use_prob_realistic", G, "all", e, "all", "anal", "pert", *_true_use(lo, mo, hi), "probability per act", "C" if e in ("2016", "2026") else "X",
      "nsfg_2011_2019_behaviors" + _YSRC, basis="derived" if e in ("2016", "2026") else "extrapolated",
      notes="Condom at last anal sex with opposite-sex partner: 27-29% (men), 15-18% (women), 2011-2019." + ("" if e in ("2016", "2026") else
            " Extrapolated backward with a modest increase (condom norms were stronger in the 1990s-2000s).") + _REPORTED.format(mo, lo, hi))

# MSM anal sex (v0.18): condom use among last sexual encounters that included anal sex, from NHBS (venue-based samples).
# Until v0.17 these rows were 1 - "condomless anal sex at last sex" (Paz-Bailey 2016), a share of all men with a male
# partner, a quarter of whose last encounters included no anal sex; that overstated condom use at anal sex.
for e, lo, mo, hi, q, src, b, note in [
        ("1996", 0.45, 0.65, 0.8, "X", "nhbs_msm_2008;paz_bailey2016_msm_condoms", "extrapolated",
         "Extrapolated: condom norms among MSM peaked in the 1990s; set above the 2005-2008 NHBS level (58-61%). No measurement."),
        ("2006", 0.45, 0.58, 0.70, "C", "nhbs_msm_2008;paz_bailey2016_msm_condoms", "measured",
         "NHBS 2008, most recent encounter with a casual male partner (n = 4,427): a condom was used in 58% of those with insertive anal sex "
         "(1,202 of 2,886 unprotected) and 56% of those with receptive anal sex (928 of 2,128 unprotected); with main partners 53% and 51%. "
         "NHBS 2005: condomless anal sex at last sex 28.7% of HIV-negative MSM (Paz-Bailey 2016), about 61% condom use if 74% of last encounters "
         "included anal sex, as in 2014. Last-encounter use stands in for per-act use with new partners."),
        ("2016", 0.33, 0.45, 0.57, "C", "nhbs_msm_2014;paz_bailey2016_msm_condoms", "measured",
         "NHBS 2014, HIV-negative MSM (n = 6,847), most recent encounter with a male partner: 74.2% included anal sex and 41.5% condomless anal sex, "
         "so a condom was used in 44% of encounters with anal sex (any partner type; in 2008 use was about 5 points higher with casual partners). "
         "Paz-Bailey 2016 has the same survey at 40.5% condomless. Last-encounter use stands in for per-act use with new partners."),
        ("2026", 0.12, 0.20, 0.30, "C", "nhbs_msm_2023", "measured",
         "NHBS 2023, HIV-negative cisgender MSM (n = 4,351), most recent encounter with a male partner: 72.9% included anal sex and 58.1% condomless "
         "anal sex, so a condom was used in 20% of encounters with anal sex. Includes PrEP users. Last-encounter use stands in for per-act use with "
         "new partners. Until v0.17 this row was an assumed 40%.")]:
    P("condom_use_prob_realistic", G, "all", e, "msm", "anal", "pert", *_true_use(lo, mo, hi), "probability per act", q, src + _YSRC, basis="derived" if b == "measured" else b,
      notes=note + _REPORTED.format(mo, lo, hi))
# PrEP
P("prep_efficacy_oral_typical", G, "hiv", "all", "all", "all", "pert", 0.55, 0.75, 0.87, "relative reduction", "A", "baeten2012",
  "Partners PrEP intention-to-treat: F/TDF 75% (55-87%). Women need higher adherence than men.")
P("prep_efficacy_oral_typical", G, "hiv", "all", "all", "anal_receptive;anal_insertive", "pert", 0.15, 0.44, 0.63, "relative reduction", "A", "grant2010_iprex", basis="measured", notes=
  "iPrEx intention-to-treat (MSM/TGW): 44% (95% CI 15-63%) with trial-typical adherence; the drug-level subgroup is the high-adherence row.")
P("prep_efficacy_oral_high_adherence", G, "hiv", "all", "all", "all", "pert", 0.80, 0.90, 0.97, "relative reduction", "B", "baeten2012",
  "90% among those with detectable tenofovir.")
P("prep_efficacy_oral_high_adherence", G, "hiv", "all", "all", "anal_receptive;anal_insertive", "pert", 0.86, 0.96, 0.995, "relative reduction", "B",
  "grant2014_iprex_ole;anderson2012_prep",
  "Anal exposure, MSM: iPrEx drug-level model, 96% (95% CI 90 to >99%) at 4 doses/week and 99% (96 to >99%) at 7 (Anderson 2012). iPrEx OLE: no infections "
  "at drug levels indicating 4-7 tablets/week, a 100% reduction (95% CI 86-100% vs concurrent off-PrEP participants; Grant 2014).")
P("prep_efficacy_lenacapavir", G, "hiv", "2026", "all", "all", "pert", 0.90, 0.99, 1.0, "relative reduction", "A", "bekker2024;kelley2024", basis="measured", notes=
  "PURPOSE 1 (cis women): 0 infections in 2,134. PURPOSE 2 (MSM/TGW): IRR 0.04.")
# PrEP against hepatitis B (v0.25). Tenofovir and emtricitabine are both active against HBV (both oral PrEP products,
# F/TDF and F/TAF); lenacapavir and cabotegravir are not. Applied per act, like the HIV rows, to people the vaccine
# has not protected.
P("prep_efficacy_oral_high_adherence", G, "hbv", "all", "all", "all", "pert", 0.60, 0.88, 0.98, "relative reduction", "C",
  "mizushima2023_prep_hbv;gatanaga2013_hbv;heuft2014_hbv;shilaih2016_hbv;falade2015_macs_hbv;wu2025_croprep_hbv", basis="measured", notes=
  "HIV-negative MSM in Tokyo on F/TDF PrEP (daily or event-driven; adherence about 95% in the clinic's earlier study): 1 incident HBV infection "
  "in 223 person-years on PrEP, in a daily user who had taken none, against 21 in 560 off PrEP; HR 0.13 (95% CI 0.017-0.94), unadjusted, since "
  "there were too few events to adjust (Mizushima 2023, full text). PrEP users had more bacterial STIs and less condom use, so the per-exposure "
  "effect is if anything larger. People with HIV on tenofovir-containing ART (full texts): TDF + FTC, the PrEP combination, adjusted HR 0.16 "
  "(0.05-0.55), TDF + lamivudine 0.03 (0.00-0.43), lamivudine alone 0.41 (Shilaih 2016, Swiss HIV Cohort, Table 3); tenofovir-containing ART "
  "HR 0.07 (0.02-0.25), 0.14 vs 2.85 per 100 person-years without HBV-active drugs (Heuft 2014, Amsterdam MSM); TDF-containing ART 0 infections in "
  "233 person-years against 30 in 446 with no ART, while 7 occurred on lamivudine-only ART, half with lamivudine-resistant virus (Gatanaga 2013, "
  "Tokyo MSM). The protection needs the drug taken: on HBV-active ART without HIV suppression, HR 0.6 (0.2-1.7) (Shilaih 2016) and IRR 1.1 "
  "(0.5-2.5) (Falade-Nwulia 2015, MACS). A Chinese PrEP cohort, 0 infections in 278 person-years on "
  "F/TDF and 1 in 130 off it, is consistent but uninformative (Wu 2025). Mode 0.88 = the PrEP cohort's incidence rate ratio; the range spans "
  "the ART cohorts. No study of F/TAF: assumed the same.")
_HBV_PREP_HIGH = 0.88
for acts, (hi_lo, hi_mo, hi_hi), (ty_lo, ty_mo, ty_hi), src in [
        ("all", (0.80, 0.90, 0.97), (0.55, 0.75, 0.87), "baeten2012"),
        ("anal_receptive;anal_insertive", (0.86, 0.96, 0.995), (0.15, 0.44, 0.63), "grant2010_iprex")]:
    share = ty_mo / hi_mo          # how much of the high-adherence HIV effect trial-typical adherence keeps
    P("prep_efficacy_oral_typical", G, "hbv", "all", "all", acts, "pert", round(0.60 * ty_lo / hi_lo, 2), round(_HBV_PREP_HIGH * share, 2),
      round(0.98 * ty_hi / hi_hi, 2), "relative reduction", "X", f"mizushima2023_prep_hbv;{src}", basis="derived", notes=
      f"No HBV study at trial-typical adherence. The high-adherence HBV row scaled by the share of the high-adherence HIV effect that trial-typical "
      f"adherence keeps in the matching HIV rows ({ty_mo:.2f} / {hi_mo:.2f}; low and high scaled the same way): the effect needs the drug on board, "
      f"for HBV as for HIV (Falade-Nwulia 2015: no protection on ART without HIV suppression).")
P("prep_efficacy_lenacapavir", G, "hbv", "2026", "all", "all", "point", "", 0.0, "", "relative reduction", "B", "lee2026_hbv_tdf_sparing", basis="measured", notes=
  "Lenacapavir, a capsid inhibitor, has no activity against HBV, nor has cabotegravir; acute HBV has been reported after switching people "
  "with HIV from tenofovir-containing ART to long-acting cabotegravir/rilpivirine (reviewed in Lee 2026, abstract read).")

# Treatment of the partner who carries the infection (v0.47). Read only by the scenario model, for a named partner
# known to have herpes or HIV.
P("suppressive_therapy_relative_transmission", G, "hsv2", "all", "all", "all", "lognormal", 0.27, 0.52, 0.99,
  "relative hazard of transmission, partner with HSV-2 on daily valacyclovir against not", "B", "corey2004_valacyclovir", basis="measured", notes=
  "Corey 2004, a randomised trial in 1,484 heterosexual couples over eight months, valacyclovir 500 mg once daily against placebo. Any new HSV-2 "
  "infection (symptoms or seroconversion): 14 of 743 partners against 27 of 741, hazard ratio 0.52 (95% CI 0.27-0.99; Table 2). The trial's "
  "primary end point was infection with symptoms, 0.25 (0.08-0.75); it is not used, because the model counts every infection. The comparison is with "
  "a partner who knows and is not on daily therapy. No difference by sex was found (interaction P = 0.73), so one row serves both. Every source "
  "partner had recurrent herpes with fewer than ten episodes a year, and all couples were counselled and offered condoms. Applied to every act "
  "and to men with male partners by assumption: the trial had none.")

# HIV with the virus suppressed is not transmitted: the project owner's decision (27 December 2026), and the public health message.
# It rests on studies that saw no infection from a partner who was suppressed. What those studies can rule out is worked out below for
# the row's note only: it is why a range could have been used, and no result of any model rests on it. It differs between kinds of sex:
#   1. With 0 events the exact upper 95% Poisson limit (two-sided, as in PARTNER) is 3.69 events. Divided by each study's
#      couple-years it gives the limits the papers print, which the assertions check.
#   2. How many infections the same couples would have had without treatment: their acts times the per-act rows' modes for the
#      two roles.
#   3. The most they can't rule out is 3.69 over that number, added up over independent studies.
# Men with male partners: PARTNER2 (Rodger 2019; its first phase, Rodger 2016, is inside it and is not added) and Opposites Attract
# (Bavinton 2018, other countries), condomless anal acts without PrEP. Opposites Attract counts acts by role (Table 5). PARTNER2 does
# not: it says how many HIV-negative men ever reported each kind, receptive without ejaculation 577 of 773 and insertive 709 of 777, and
# its acts are divided in that proportion, 45% receptive (an assumption). Its own estimate of 472 transmissions without treatment from
# receptive acts alone, at the 1.4% an act of the review it cites (Baggaley 2010), comes to about 34,000 acts, or 44%.
# Heterosexual couples: PARTNER's (Rodger 2016, Table 2, acts reported by the HIV-negative partner; Figure 1, couple-years),
# all taken as vaginal although some had anal sex too, which understates what they rule out. And HPTN 052 (Cohen 2016,
# Table 1), which counts no acts, so rate against rate: the delayed arm's linked infections up to the interim analysis, for as many
# person-years as the early arm had by then. That is the randomised part. The later years are left out, because by then the delayed arm
# was being treated, and an untreated rate from the first years would be too high for couples still uninfected after them.
def _per_act_mode(pathogen: str, act: str) -> float:
    (m,) = [r["mode"] for r in rows if r["param_id"] == "per_act" and r["pathogen"] == pathogen and r["act"] == act]
    return m

def _untreated(**acts) -> float:
    """Infections expected without treatment from these numbers of acts, by role of the HIV-negative partner."""
    return sum(n * _per_act_mode("hiv", act) for act, n in acts.items())

_ZERO_EVENTS_UPPER = chi2.ppf(0.975, 2) / 2
_per_100 = lambda couple_years: round(100 * _ZERO_EVENTS_UPPER / couple_years, 2)
_PARTNER2_COUPLE_YEARS, _PARTNER2_ACTS, _OPPOSITES_COUPLE_YEARS = 1593, 76088, 232.2
_OPPOSITES_ACTS = dict(anal_insertive=8081, anal_receptive=1958 + 2408)                        # receptive: with withdrawal, with ejaculation
_PARTNER_COUPLE_YEARS, _PARTNER_ACTS = (418, 381), dict(vaginal_insertive=18431, vaginal_receptive=17509)       # HIV-negative men, women
assert (_per_100(_PARTNER2_COUPLE_YEARS), _per_100(_OPPOSITES_COUPLE_YEARS)) == (0.23, 1.59)       # the limits the papers print
assert tuple(map(_per_100, _PARTNER_COUPLE_YEARS)) == (0.88, 0.97) and _per_100(sum(_PARTNER_COUPLE_YEARS)) == 0.46
assert sum(_OPPOSITES_ACTS.values()) == 12447
_PARTNER2_RECEPTIVE = (577 / 773) / (577 / 773 + 709 / 777)
_PARTNER2_UNTREATED = _untreated(anal_receptive=_PARTNER2_ACTS * _PARTNER2_RECEPTIVE, anal_insertive=_PARTNER2_ACTS * (1 - _PARTNER2_RECEPTIVE))
_OPPOSITES_UNTREATED, _PARTNER_UNTREATED = _untreated(**_OPPOSITES_ACTS), _untreated(**_PARTNER_ACTS)
_HPTN_DELAYED, _HPTN_EARLY_YEARS = (36, 1731.1), 1751.4
_HPTN_UNTREATED = _HPTN_DELAYED[0] / _HPTN_DELAYED[1] * _HPTN_EARLY_YEARS
_SUPPRESSED_UPPER_MSM, _SUPPRESSED_UPPER = (float(f"{_ZERO_EVENTS_UPPER / untreated:.2g}") for untreated in
                                            (_PARTNER2_UNTREATED + _OPPOSITES_UNTREATED, _PARTNER_UNTREATED + _HPTN_UNTREATED))
P("hiv_suppressed_relative_transmission", G, "hiv", "all", "all", "all", "point", "", 0.0, "",
  "transmission per act, partner with HIV virally suppressed relative to untreated", "X",
  "user_scenario;rodger2019_partner2;bavinton2018_opposites;rodger2016_partner;cohen2016_hptn052", basis="scenario", notes=
  "Project decision (27 December 2026): someone with HIV whose virus is suppressed does not pass it on, whoever their partner is. That is the public health message, and it rests on "
  "studies that saw no linked infection from a suppressed partner: PARTNER2 (Rodger 2019) and Opposites Attract (Bavinton 2018) in male couples, PARTNER (Rodger 2016) in both kinds of couple, "
  "HPTN 052 (Cohen 2016) mostly in heterosexual ones (8 linked infections after treatment began, all judged to come from a time when the virus was not suppressed). For the record, and used by no model: "
  f"a study with no events can't rule out every rate above zero. With the upper 95% limit for none, {_ZERO_EVENTS_UPPER:.2f} events, over the infections expected without treatment at this model's "
  f"per-act risks, these studies rule out a ratio above {_SUPPRESSED_UPPER_MSM} in male couples ({_PARTNER2_UNTREATED:.0f} and {_OPPOSITES_UNTREATED:.0f} infections expected, in {_PARTNER2_ACTS:,} and "
  f"{sum(_OPPOSITES_ACTS.values()):,} condomless acts) and above {_SUPPRESSED_UPPER} in heterosexual couples ({_PARTNER_UNTREATED:.0f} expected in PARTNER's {sum(_PARTNER_ACTS.values()):,} acts, "
  f"{_HPTN_UNTREATED:.0f} in HPTN 052 before its interim analysis). Suppressed means under 200 copies/mL (HPTN 052: under 400). Being on treatment is not the same thing: see hiv_on_treatment_suppressed_share.")

# DoxyPEP (extrapolated to heterosexuals)
# DoxyPEP efficacy is applied per exposure SITE (the model groups acts by the site they expose).
# Urethral, rectal and pharyngeal sites: MSM/TGW trials measured these directly.
# Cervicovaginal site (vaginal_receptive, cunnilingus_receiving): only dPEP Kenya, which was null with poor adherence.
_NONCV = "vaginal_insertive;anal_receptive;anal_insertive;fellatio_giving;fellatio_receiving;cunnilingus_giving"
_CV = "vaginal_receptive;cunnilingus_receiving"
P("doxypep_efficacy", G, "chlamydia", "2026", "all", _NONCV, "pert", 0.75, 0.88, 0.95, "relative reduction", "B", "luetkemeyer2023", basis="measured",
  notes="DoxyPEP trial (MSM/TGW, urethral/rectal/pharyngeal sites): chlamydia RR 0.12-0.26.")
P("doxypep_efficacy", G, "syphilis", "2026", "all", _NONCV, "pert", 0.6, 0.87, 0.95, "relative reduction", "B", "luetkemeyer2023", basis="measured", notes="DoxyPEP trial (MSM/TGW): syphilis RR 0.13-0.23.")
P("doxypep_efficacy", G, "gonorrhea", "2026", "all", _NONCV, "pert", 0.2, 0.55, 0.68, "relative reduction", "B", "luetkemeyer2023", basis="measured",
  notes="DoxyPEP trial (MSM/TGW): gonorrhea RR 0.43-0.45; erodes with tetracycline resistance (~20% US baseline in trial).")
P("doxypep_efficacy", G, "chlamydia", "2026", "all", _CV, "pert", 0.0, 0.6, 0.9, "relative reduction", "X",
  "stewart2023;haaland2024;luetkemeyer2023", basis="extrapolated",
  notes="Extrapolated to the cervicovaginal site from the MSM/TGW trial, discounted: dPEP Kenya ITT overall RR 0.88 (0.60-1.29), chlamydia RR 0.73 (0.47-1.13), "
        "drug detected in only 29% of hair samples. Vaginal drug levels above the MIC for 4 days (chlamydia) and 3 days (syphilis) after a 200 mg dose (Haaland 2024). Mode assumes an adherent user.")
P("doxypep_efficacy", G, "syphilis", "2026", "all", _CV, "pert", 0.0, 0.6, 0.9, "relative reduction", "X", "stewart2023;haaland2024;menza2026", basis="extrapolated",
  notes="Extrapolated to the cervicovaginal site from the MSM/TGW trial, discounted: no direct trial data. Ecological study (King County, WA): syphilis among cisgender women 46.9% (95% CI 35.5-58.3%) below the counterfactual after doxyPEP rollout, mostly indirect since few women used it (Menza 2026).")
P("doxypep_efficacy", G, "gonorrhea", "2026", "all", _CV, "pert", 0.0, 0.15, 0.5, "relative reduction", "X", "stewart2023;haaland2024", basis="extrapolated",
  notes="Extrapolated to the cervicovaginal site, heavily discounted: mucosal levels above the MIC of tetracycline-sensitive gonorrhea for only ~2 days (Haaland 2024); all Kenyan isolates resistant.")
for pth in ["trichomoniasis", "hsv2", "hpv9v", "hpv_other", "hbv", "hiv"]:
    P("doxypep_efficacy", G, pth, "2026", "all", "all", "point", "", 0.0, "", "relative reduction", "A", "definition", "No activity against this pathogen (pharmacology).")

# Vaccines
for e in ERAS:
    P("vaccine_efficacy", G, "hbv", e, "all", "all", "pert", 0.85, 0.93, 0.98, "relative reduction", "B", "report_hbv_vaccine+",
      ">90% seroprotection after a complete series in healthy adults. Available in all eras; adult uptake was low in 1996.")
# Age-cohort vaccination coverage (v0.10), for the no-prevention baseline: the share of 25-year-olds in each era
# who were vaccinated as infants or adolescents without choosing a safer-sex strategy.
for e, lo, mo, hi, q, note in [
        ("1996", 0.0, 0.03, 0.1, "X", "Born ~1971: no infant or adolescent HBV programme; adult uptake outside risk groups was minimal."),
        ("2006", 0.1, 0.25, 0.4, "X", "Born ~1981: universal infant vaccination (1991) came too late; adolescent catch-up (recommended 1995-97) reached a minority."),
        ("2016", 0.4, 0.6, 0.8, "X", "Born ~1991: on the cusp of universal infant vaccination (Nov 1991) plus adolescent catch-up and school-entry requirements in many states."),
        ("2026", 0.85, 0.9, 0.95, "B", "Born ~2001: infant 3-dose coverage ~90% (NIS, 2003-04 birth cohorts)."),]:
    P("vaccination_coverage", G, "hbv", e, "all", "all", "pert", lo, mo, hi, "proportion", q, "nis_hbv_coverage+" if q == "B" else "", basis="assumed" if q == "X" else None, notes=note)
for e, host, lo, mo, hi, q, note in [
        ("1996", "all", 0, 0, 0, "A", "No HPV vaccine."),
        ("2006", "all", 0, 0, 0, "A", "Licensed June 2006; a 25-year-old in 2006 had no prior opportunity."),
        ("2016", "f", 0.4, 0.5, 0.6, "B", "Women 19-26, NHIS 2016-18: ~50-53% had >=1 dose."),
        ("2016", "m", 0.15, 0.22, 0.3, "B", "Men 19-26, NHIS 2017-18: ~21-26% had >=1 dose."),
        ("2026", "f", 0.55, 0.68, 0.78, "C", "Born ~2001 (13-17 in 2014-18): NIS-Teen >=1 dose ~70% of girls by 2018; adult coverage runs a little below the cohort's adolescent coverage."),
        ("2026", "m", 0.5, 0.62, 0.75, "C", "Born ~2001: NIS-Teen >=1 dose ~65% of boys by 2018; extrapolated to adulthood."),]:
    if lo == mo == hi:
        P("vaccination_coverage", G, "hpv9v", e, host, "all", "point", "", 0, "", "proportion", q, "fda_gardasil_2006", note)
    else:
        P("vaccination_coverage", G, "hpv9v", e, host, "all", "pert", lo, mo, hi, "proportion", q, "mmwr_adult_vax_2018" if q == "B" else "nis_teen_2018+",
          basis="extrapolated" if q == "C" else None, notes=note + " Coverage is >=1 dose, so this slightly overstates full protection.")

# HPV vaccine. Effective protection against new 9v-type acquisition is
#   VE_eff = efficacy_naive x type_coverage(era) x (1 - prior_exposure_fraction(age at vaccination))
# The licensed age band does NOT gate the vaccine in the model: it only sets the
# off_label flag. What age changes is how much of the 9v-type risk was already
# acquired before vaccination (vaccines do not clear existing infections).
P("hpv_vaccine_efficacy_naive", G, "hpv9v", "all", "all", "all", "pert", 0.78, 0.89, 0.98, "relative reduction", "A",
  "castellsague2011;rosenblum2022_hpv;joura2015",
  "Per-protocol efficacy vs vaccine-type persistent infection/disease in type-naive recipients. Women 24-45: 88.7% (78.1-94.8%); younger women ~97-98%. "
  "Men 27-45 efficacy inferred from immunobridging, not measured.")
# 1996: no HPV vaccine (hpv_vaccine_available_to_host = 0), so no type-coverage row.
P("hpv_vaccine_type_coverage", G, "hpv9v", "2006", "all", "all", "pert", 0.4, 0.5, 0.6, "fraction of 9v-type risk", "C", "han2017_hpv_men",
  "4vHPV covers HPV 6/11/16/18 only: ~half of 9v-type infections (4v-type 7.1% vs 9v-type 15.4% prevalence in men, NHANES 2013-14).")
P("hpv_vaccine_type_coverage", G, "hpv9v", "2016", "all", "all", "point", "", 1.0, "", "fraction of 9v-type risk", "A", "fda_gardasil9_2014", "9vHPV licensed Dec 2014.")
P("hpv_vaccine_type_coverage", G, "hpv9v", "2026", "all", "all", "point", "", 1.0, "", "fraction of 9v-type risk", "A", "definition", "9vHPV.")
P("hpv_prior_exposure_fraction_le18", G, "hpv9v", "all", "all", "all", "pert", 0.0, 0.05, 0.15, "fraction of 9v-type risk already acquired", "X", "",
  "Vaccinated at age <=18 (mostly before sexual debut).")
P("hpv_prior_exposure_fraction_19_26", G, "hpv9v", "all", "all", "all", "pert", 0.1, 0.25, 0.4, "fraction", "X", "liu2016_hpv_sero",
  "Vaccinated at 19-26. Anchored loosely on 9v-type seroprevalence (ever infected) of 40.5% in women 14-59, 2005-06; lower in younger ages.")
P("hpv_prior_exposure_fraction_27_45", G, "hpv9v", "all", "all", "all", "pert", 0.25, 0.4, 0.6, "fraction", "X", "liu2016_hpv_sero;acip2019_hpv_adults",
  "Vaccinated at 27-45. ACIP judged population benefit 'minimal' at these ages mainly because of prior exposure. Natural immunity is partial "
  "(weak in men), so this is an approximation.")
P("hpv_vaccine_available_to_host", G, "hpv9v", "2006", "m", "all", "point", "", 0, "", "boolean", "A", "fda_gardasil_2006",
  "Not licensed for males until 2009. Treat male vaccination in 2006 as a counterfactual.")
P("hpv_vaccine_available_to_host", G, "hpv9v", "2006", "f", "all", "point", "", 1, "", "boolean", "A", "fda_gardasil_2006", "")
P("hpv_vaccine_available_to_host", G, "hpv9v", "2016", "all", "all", "point", "", 1, "", "boolean", "A", "fda_gardasil9_2014", "")
P("hpv_vaccine_available_to_host", G, "hpv9v", "2026", "all", "all", "point", "", 1, "", "boolean", "A", "fda_gardasil9_2018", "")
P("hpv_vaccine_available_to_host", G, "hpv9v", "1996", "all", "all", "point", "", 0, "", "boolean", "A", "fda_gardasil_2006", "")
# Licensed-age rows exist only where the vaccine is available to the host (see hpv_vaccine_available_to_host).
P("hpv_vaccine_licensed_max_age", G, "hpv9v", "2006", "f", "all", "point", "", 26, "", "years", "A", "fda_gardasil_2006",
  "Informational only: sets an off_label flag; vaccination above this age is still modeled.")
P("hpv_vaccine_licensed_max_age", G, "hpv9v", "2016", "all", "all", "point", "", 26, "", "years", "A", "fda_gardasil9_2014",
  "Informational only. 9vHPV licensed to 26 for women and (from Dec 2015) men.")
P("hpv_vaccine_licensed_max_age", G, "hpv9v", "2026", "all", "all", "point", "", 45, "", "years", "A", "fda_gardasil9_2018;acip2019_hpv_adults",
  "Informational only. Routine to 26; shared clinical decision-making 27-45; >45 off-label.")

# ---------------------------------------------------------------------------
# 4. Testing and natural history (used for duration / burden, not acquisition)
# ---------------------------------------------------------------------------
# Exposure sites (your anatomy) used to key natural history and test sensitivity (v0.9). The model looks a
# site's values up with the first act listed for it in strategies.yaml, so the acts between women (v0.21),
# also at the cervicovaginal site, take these rows without being listed in them.
_URE = "vaginal_insertive;anal_insertive;fellatio_receiving"
_CVX = "vaginal_receptive;cunnilingus_receiving"
_REC = "anal_receptive"
_PHX = "fellatio_giving;cunnilingus_giving"
G = "testing"
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "1996", "all", "all", "pert", 0.6, 0.75, 0.9, "sensitivity", "C",
  "ridgway1996_lcr;lcr_military_1998", "Culture/EIA dominant; early LCR NAAT. Urine LCR 88.6% vs cervical culture 71.4%.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2006", "all", "all", "pert", 0.86, 0.92, 0.96, "sensitivity", "C", "lunny2015", basis="extrapolated",
  notes="Genital NAAT. Lunny 2015 (meta-analysis): self-collected samples detected 92% (95% CI 87-95%) of the chlamydia infections found on clinician-collected samples. That is agreement between sampling methods, not sensitivity against true infection status, so the value is extrapolated; a NAAT accuracy synthesis is still to be cited.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2016", "all", "all", "pert", 0.86, 0.92, 0.96, "sensitivity", "C", "lunny2015", basis="extrapolated",
  notes="Genital NAAT. Lunny 2015 (meta-analysis): self-collected samples detected 92% (95% CI 87-95%) of the chlamydia infections found on clinician-collected samples. That is agreement between sampling methods, not sensitivity against true infection status, so the value is extrapolated; a NAAT accuracy synthesis is still to be cited.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2026", "all", "all", "pert", 0.86, 0.92, 0.96, "sensitivity", "C", "lunny2015", basis="extrapolated",
  notes="NAAT incl. self-collected. Lunny 2015 (meta-analysis): self-collected samples detected 92% (95% CI 87-95%) of the chlamydia infections found on clinician-collected samples. That is agreement between sampling methods, not sensitivity against true infection status, so the value is extrapolated; a NAAT accuracy synthesis is still to be cited.")
# Extragenital sites (v0.9): culture misses most pharyngeal/rectal infections; NAAT was off-label until 2019.
_EXG = _REC + ";" + _PHX
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "1996", "all", _EXG, "pert", 0.1, 0.3, 0.6, "sensitivity", "C", "ccdr2020_extragenital_naat",
  "Extragenital culture, when done at all: culture detected 13% of pharyngeal gonorrhea and 38% of rectal chlamydia found by NAAT.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2006", "all", _EXG, "pert", 0.1, 0.4, 0.9, "sensitivity", "X", "ccdr2020_extragenital_naat", basis="assumed",
  notes="Assumed: extragenital testing was uncommon and culture-based in 2006 (CDC first recommended rectal/pharyngeal screening of MSM in 2002; NAAT off-label), so sensitivity is between culture and NAAT.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2016", "all", _EXG, "pert", 0.6, 0.85, 0.96, "sensitivity", "C", "bachmann2020_extragenital_naat",
  "Off-label NAAT at most clinics; assay sensitivity 82-96% (rectal CT) and 67-99% (rectal GC) across four assays.")
P("bacterial_test_sensitivity", G, "chlamydia;gonorrhea", "2026", "all", _EXG, "pert", 0.8, 0.92, 0.98, "sensitivity", "B", "bachmann2020_extragenital_naat",
  "FDA-cleared extragenital NAAT (2019); sensitivity 82-99% by assay and site.")
# HIV test window periods were removed in v0.9: testing has no modelled effect on HIV acquisition.

G = "natural_history"
# Natural history is keyed by the exposure site (v0.9): urethral and cervicovaginal rows carry the
# host-specific genital values; rectal and pharyngeal rows are site-specific and host-independent.
P("untreated_duration_years", G, "chlamydia", "all", "f", _CVX, "pert", 1.13, 1.35, 1.63, "years", "B", "lewis2017_ct_clear+", "Cervicovaginal. Slow-clearing infections (77% of incident): mean 1.35 years (95% CrI 1.13-1.63). This is Price 2013's "
  "estimate for women as quoted by Lewis 2017, whose own estimate is the one for men; Price 2013 was not checked.")
P("untreated_duration_years", G, "chlamydia", "all", "m", _URE, "pert", 0.85, 1.0, 2.84, "years", "C", "kreisel2021_ctng;lewis2017_ct_clear",
  basis="measured", notes="Urethral. Mode: the time to natural clearance CDC used for its 2018 incidence estimates, 361 days (25th-75th percentile 314-423; "
  "Kreisel 2021 Table 1, bootstrapped from empirical studies that were not checked here). Upper end: Lewis 2017's mean for slow-clearing "
  "infections, 2.84 y (95% CrI 0.87-18.79), which rests on up to 6 months' follow-up. v0.22 replaces Lewis 2017 alone (inverse gamma, mean 5.5 y): "
  "with it the model gave a quarter of the urethral chlamydia incidence seen in two MSM cohorts, and CDC's own estimates imply about 0.65 y "
  "infected per infection in men (1.05 million prevalent, 1.62 million incident).")
P("untreated_duration_years", G, "chlamydia", "all", "msm", _URE, "pert", 0.17, 0.36, 1.2, "years", "X", "barbee2022_rectal_exgen", basis="extrapolated",
  notes="Urethral, among MSM (v0.30). EXTRAPOLATED from the rectum: the same values as the rectal and pharyngeal row (ExGen, 140 MSM with weekly "
  "swabs; it took no urine samples), in place of the general-population value for men (mode 1.0 y). One study has followed urethral chlamydia "
  "among MSM (Liu 2026, read for v0.38): 9 infections without symptoms, 7 of which cleared within 12 weeks, or about 32 days each (95% interval 17-79). It counts a single "
  "positive as an infection and a single negative as clearance, and by that count rectal chlamydia lasts about 50 days, where ExGen has 0.36 y; scaled "
  "by the two, the urethra comes to about 0.23 y (0.09-0.47), which does not differ clearly from the value here. Two cohorts say it turns over much faster among MSM than 1.0 y allows. PrEPX: 2.18% of men had it at enrolment and 12.0 per 100 "
  "were diagnosed each year afterwards, the same ratio (5.5 a year) as at the rectum (6.21%, 34.3). Health in Men: 0.92% at the first test and "
  "7.43 diagnoses per 100 a year, so about 45 days per infection, symptomatic ones included. Neither figure is used to set the value, so both "
  "cohorts remain tests. What shortens it is not known: more antibiotic use and treatment as a partner's contact are candidates, and a route "
  "through partners' positive tests was modelled and found too weak on its own (the infections a urethral one comes from, rectal and "
  "pharyngeal, are seldom diagnosed). Chosen after seeing that the model "
  "gave half the urethral chlamydia diagnoses in PrEPX and a quarter to a third of those in Health in Men.")
rows[-1]["host"] = "m"
P("untreated_duration_years", G, "gonorrhea", "all", "all", _URE, "pert", 0.08, 0.125, 0.25, "years", "X", "kreisel2021_ctng", basis="extrapolated",
  notes="Urethral. Extrapolated from women: the time to natural clearance in men used for CDC's 2018 estimates, 45.5 days (25th-75th percentile "
  "38.6-54.4; Kreisel 2021 Table 1), is CDC's assumption that men clear twice as fast as women (the studies in men are decades old and used culture). "
  "Supported by one cohort: in Health in Men 0.33% of men had urethral gonorrhea at the first test and 3.49 per 100 were diagnosed each year, so an "
  "infection lasted at most 34 days on average, symptomatic ones included (network appendix, Table A5.3). Range widened. v0.22 replaces an assumed "
  "0.5 y for both sexes.")
P("untreated_duration_years", G, "gonorrhea", "all", "all", _CVX, "pert", 0.17, 0.25, 0.4, "years", "C", "kreisel2021_ctng", basis="measured",
  notes="Cervicovaginal. Time to natural clearance in women used for CDC's 2018 estimates: 91.3 days (25th-75th percentile 77.3-108.6; Kreisel 2021 "
  "Table 1), bootstrapped from a single study of 16 women tested by NAAT (its reference 16, not checked here); range widened. v0.22 replaces an "
  "assumed 0.5 y for both sexes.")
P("untreated_duration_years", G, "gonorrhea", "all", "all", _PHX, "pert", 0.14, 0.4, 0.57, "years", "B", "barbee2021_pharyngeal_gc", basis="derived",
  notes="Pharyngeal. Natural-history study of 140 MSM, weekly NAAT: Kaplan-Meier median 16.3 weeks (95% CI 5.1-19.7); ~10 weeks if "
  "single-positive blips count as infections. The model treats durations as exponential, so mean = median / ln 2: 0.45 y (0.14-0.55), "
  "0.27 y on the blip definition. v0.14: earlier versions used the median as the mean (0.31 y).")
P("untreated_duration_years", G, "gonorrhea", "all", "all", _REC, "pert", 0.08, 0.25, 0.4, "years", "B", "barbee2022_rectal_exgen", basis="derived",
  notes="Rectal. ExGen: 140 MSM, weekly self-collected rectal swabs for 48 weeks; 20 incident rectal gonococcal infections, Kaplan-Meier "
  "median 9 weeks (95% CI 3-12), 30% censored for treatment, longest 23 weeks. Exponential mean = median / ln 2 = 0.25 y (0.08-0.33); "
  "upper end widened for the censoring. v0.14 replaces an assumption (mode 0.5 y). Chow 2016's prevalence/incidence ratio (346 days) is "
  "longer but counts incidence only at test visits, which misses short infections.")
P("untreated_duration_years", G, "chlamydia", "all", "all", _REC + ";" + _PHX, "pert", 0.17, 0.36, 1.2, "years", "C", "barbee2022_rectal_exgen;chow2016_extragenital_duration", basis="derived",
  notes="Rectal and pharyngeal. Mode: ExGen (140 MSM, weekly rectal swabs), 32 rectal chlamydial infections, Kaplan-Meier median 13 weeks (95% CI "
  "6 weeks-undefined), 60% censored, some lasting 42 weeks; exponential mean = median / ln 2 = 0.36 y (lower end 0.17 y from the interval). Upper "
  "end 1.2 y allows for a slow-clearing class and leans towards Chow 2016 (prevalence/incidence ratio, 4 cohorts: rectal 1.6 y, pharyngeal 1.8 y), "
  "which overstates duration because it counts incidence only at test visits. v0.22 moves the mode from 1.0 y, halfway between the two, to the "
  "direct observation (the rule: observed before derived); with 1.0 y the model gave about 0.6 of the rectal chlamydia incidence in PrEP cohorts.")
P("untreated_duration_years", G, "syphilis", "all", "all", "all", "pert", 0.25, 0.5, 1.0, "years", "X", "", basis="assumed",
  notes="Assumed: duration of the infectious stages (primary, secondary, early latent with relapse) if untreated, from the natural history of syphilis; no synthesis retrieved. Shared with the prevalence derivation.")
P("untreated_duration_years", G, "trichomoniasis", "all", "f", "all", "pert", 0.4, 0.69, 1.5, "years", "C", "lewis2021_tv;vanderpol2005_tv;hernandez2021_tv", basis="derived",
  notes="Mode: CDC's estimate of the time to natural clearance, 252 days (quartiles 215-302; Lewis 2021, Table 1), bootstrapped from 37 infections found by weekly "
  "PCR in US women aged 14-17 (Van Der Pol 2005). In a Colombian cohort about half of 69 infected women had cleared within six months (Hernandez-Buelvas 2021, PCR), "
  "0.72 y as an exponential mean; its clearance rate, 15 per 100 woman-months, gives 0.56 y. Range ours, wider above: some clearances may be treatment nobody recorded "
  "(Van Der Pol says so of 10 episodes that ended without any), and clearance seems slower in older women. Bowden & Garnett 2000 (abstract) put it at 3-5 years, "
  "but as the value their model needed to reach observed prevalence, not as an observation. v0.32 replaces an assumption (0.5 / 1.0 / 3.0).")
P("untreated_duration_years", G, "trichomoniasis", "all", "m", "all", "pert", 0.05, 0.11, 0.25, "years", "C", "lewis2021_tv;krieger1993_tv;vangerwen2024_tv", basis="derived",
  notes="DERIVED from untreated men seen again: 5 of 14 had cleared (Krieger 1993, culture, about 2-3 weeks), 11 of 37 (Van Gerwen 2024, NAAT, 8 days on average) and 11 of 16 "
  "(Schwebke 2011, NAAT, 15-45 days, as Van Gerwen reports it). Together 27 clearances in about 840 man-days (those who cleared counted to the middle of their interval): "
  "a mean of 31 days, 0.085 y (95% 0.06-0.13). CDC's 2018 model has 52 days, 0.14 y (quartiles 44-61 days; Lewis 2021), from Schwebke's 16 men and the time since they last had sex. "
  "Mode between the two. One of Krieger's men carried it for four months. Clinic patients, and repeat tests can miss an infection. v0.32 replaces an assumption (0.03 / 0.1 / 0.5).")
P("p_symptomatic", G, "chlamydia", "all", "m", _URE, "pert", 0.082, 0.158, 0.262, "probability", "C", "chesson2021_cost+", "Urethral. Chesson 2021's model input (Table 1), taken from the models behind CDC's 2018 incidence and prevalence estimates; the studies behind those were not checked.")


def _incident_symptomatic(s, duration_days, interval_days, sensitivity=0.9):
    """Share of NEW infections that become symptomatic, from the share s of clinic DIAGNOSES that were symptomatic.
    Every symptomatic infection is diagnosed; a symptomless one only if a screen finds it before it clears, with
    probability q = sensitivity x (D/I)(1 - exp(-I/D)) for exponential duration D and a test every I days (the model's
    own detection formula). Then s = p / (p + (1 - p) q), so p = s q / (1 - s + s q)."""
    q = sensitivity * duration_days / interval_days * (1 - math.exp(-interval_days / duration_days))
    return s * q / (1 - s + s * q)


_KENT_URE = 181 / (181 + 133)        # Kent 2005: urethral chlamydia in men with / without urethral symptoms
P("p_symptomatic", G, "chlamydia", "all", "msm", _URE, "pert", round(_incident_symptomatic(_KENT_URE, 361, 730), 2),
  round(_incident_symptomatic(_KENT_URE, 361, 365), 2), round(_KENT_URE, 2), "probability", "C", "kent2005_msm_sites", basis="derived", notes=
  "Urethral, among MSM (v0.23). San Francisco STD clinic and gay men's health centre, 2003: 181 of the 314 urethral chlamydial infections "
  "were in men with urethral symptoms or signs (58%). That is a share of diagnoses, and a symptomless infection is diagnosed only if a "
  "screen finds it before it clears, so the share of new infections with symptoms is lower. DERIVED with the model's own duration "
  "(361 days) and test sensitivity (0.9): 0.44 if those men were screened yearly (mode), 0.34 if every two years (low); the clinic share "
  "itself is the upper end. For MSM this replaces the 16% of CDC's incidence model for the general population (its source, a "
  "population screening study, was not checked). Health in Men points the same way: fewer than one in ten urethral chlamydia diagnoses "
  "were made at the yearly study test. With 16% the model gave 0.37 of the urethral chlamydia diagnoses in PrEPX and under 0.2 of those in "
  "Health in Men. The same derivation for urethral gonorrhea (325 of 362 with symptoms) gives 0.50-0.66, inside the general row's "
  "range, so no MSM row is added for it.")
rows[-1]["host"] = "m"
P("p_symptomatic", G, "chlamydia", "all", "f", _CVX, "pert", 0.177, 0.254, 0.344, "probability", "C", "chesson2021_cost+", "Cervicovaginal. Chesson 2021's model input (Table 1), taken from the models behind CDC's 2018 incidence and prevalence estimates; the studies behind those were not checked.")
P("p_symptomatic", G, "gonorrhea", "all", "m", _URE, "pert", 0.314, 0.589, 0.830, "probability", "C", "chesson2021_cost+", "Urethral. Chesson 2021's model input (Table 1), taken from the models behind CDC's 2018 incidence and prevalence estimates; the studies behind those were not checked.")
P("p_symptomatic", G, "gonorrhea", "all", "f", _CVX, "pert", 0.155, 0.314, 0.510, "probability", "C", "chesson2021_cost+", "Cervicovaginal. Chesson 2021's model input (Table 1), taken from the models behind CDC's 2018 incidence and prevalence estimates; the studies behind those were not checked.")
_KENT_REC = (44 + 42) / (316 + 264)   # Kent 2005: rectal chlamydia (44 of 316) and gonorrhea (42 of 264) in men with rectal symptoms
P("p_symptomatic", G, "chlamydia;gonorrhea", "all", "all", _REC, "pert", round(_incident_symptomatic(_KENT_REC, 110, 730), 2),
  round(_incident_symptomatic(_KENT_REC, 110, 365), 2), round(_KENT_REC, 2), "probability", "C", "kent2005_msm_sites", basis="derived", notes=
  "Rectal. San Francisco MSM clinics, 2003: 86 of 580 rectal chlamydial and gonococcal infections were in men with rectal symptoms (15%). "
  "That is a share of diagnoses; symptomless infections are diagnosed only if a screen finds them before they clear, so the share of new "
  "infections with symptoms is lower. DERIVED with the model's own durations (about 110 days, between the gonorrhea and chlamydia rows) "
  "and test sensitivity 0.9: 0.04 with yearly screening (mode), 0.02 with two-yearly (low); the clinic share is the upper end. "
  "v0.23 replaces PERT 0.08 / 0.15 / 0.25, which used the clinic share as the mode on the argument that clinic samples "
  "over-represent symptomless infections; for diagnoses, as opposed to a cross-section, the bias runs the other way. One city.")
P("p_symptomatic", G, "chlamydia;gonorrhea", "all", "all", _PHX, "pert", 0.02, 0.07, 0.15, "probability", "C", "kent2005_msm_sites;review2016_extragenital",
  "Pharyngeal. Pharyngeal infections are rarely symptomatic (>90% asymptomatic in screening studies).")
P("p_symptomatic", G, "trichomoniasis", "all", "m", "all", "pert", 0.051, 0.081, 0.224, "probability", "C", "lewis2021_tv;chesson2021_cost", basis="derived",
  notes="Not observed: CDC's 2018 model started from an assumed range and fitted the share with symptoms to the number of cases treated (8.1% (quartiles 6.2-11.5%); Lewis 2021, Table 1, one minus the share "
  "without symptoms). Range from Chesson 2021 (Table 1), which uses the same model.")
P("p_symptomatic", G, "trichomoniasis", "all", "f", "all", "pert", 0.118, 0.192, 0.328, "probability", "C", "lewis2021_tv;chesson2021_cost;vanderpol2005_tv", basis="derived",
  notes="Not observed: CDC's 2018 model started from an assumed range and fitted the share with symptoms to the number of cases treated (19.2% (16.2-22.9%); Lewis 2021, Table 1, one minus the share "
  "without symptoms). Range from Chesson 2021 (Table 1), which uses the same model. Van Der Pol 2005 saw discharge in 29 of 54 infected adolescents at clinic visits, but discharge is common without trichomoniasis too.")
P("days_to_treatment_if_symptomatic", G, "all", "all", "all", "all", "pert", 3, 10, 30, "days", "X", "", basis="assumed",
  notes="Assumed delay from symptom onset to treatment (care-seeking + testing + treatment). Same in every era.")
P("p_symptomatic", G, "syphilis", "all", "all", "all", "pert", 0.3, 0.5, 0.7, "probability", "X", "",
  "Probability primary/secondary syphilis prompts care. Chancres are often painless or unseen (cervical, anal, oral).")
P("syphilis_test_sensitivity", "testing", "syphilis", "all", "all", "all", "pert", 0.7, 0.85, 0.95, "sensitivity", "C", "report_syph_serology+",
  "Nontreponemal sensitivity ~62-78% in primary, ~100% in secondary; treponemal tests more sensitive early. Same principle in every era.")
P("trich_test_sensitivity", "testing", "trichomoniasis", "1996", "all", "all", "pert", 0.4, 0.6, 0.75, "sensitivity", "X", "", basis="assumed",
  notes="Assumed from the wet mount / culture era: wet mount sensitivity is commonly cited at 50-60%, culture higher; no synthesis retrieved.")
P("trich_test_sensitivity", "testing", "trichomoniasis", "2006", "all", "all", "pert", 0.4, 0.6, 0.8, "sensitivity", "X", "", basis="assumed",
  notes="Assumed: wet mount, culture and rapid antigen tests in mixed use; NAAT not yet routine. No synthesis retrieved.")
P("trich_test_sensitivity", "testing", "trichomoniasis", "2016", "all", "all", "pert", 0.85, 0.95, 0.99, "sensitivity", "B", "flagg2019", "NAAT (Aptima TV) available; whether a routine panel includes it varies.")
P("trich_test_sensitivity", "testing", "trichomoniasis", "2026", "all", "all", "pert", 0.85, 0.95, 0.99, "sensitivity", "B", "flagg2019", "NAAT.")

# Whether a routine test looks for trichomoniasis at all (v0.44). A chlamydia and gonorrhea panel does not include it unless
# whoever orders the test adds it, and CDC recommends screening only women with HIV. Which clinician orders the test decides it
# far more than anything about the patient (Baron 2026: median odds ratio between providers 8.3), so the model treats it as a
# fixed trait: this share of people who test have trichomoniasis on every routine test, and the rest on none. Care for symptoms
# is separate and unchanged (p_symptomatic, days_to_treatment_if_symptomatic).
_TV_CLAIMS = ("US insurance claims, 2023 (MarketScan, commercial and Medicaid; 89,160 people's first chlamydia or gonorrhea test of the year): "
              "a molecular trichomoniasis test was billed the same day in {pct}% of the tests of {sex} coded as screening (Baron 2026, Figure 3; "
              "{all}% of all {sex}'s tests, {sym}% of those with symptoms). Range ours, wider than the sampling interval: insured people only, "
              "wet mounts are not counted, and the reason for a test is inferred from billing codes. The study was paid for by a maker of these tests.")
_TV_CLINICS = ("15 US STD clinics, 2010-2011: 3,909 of 19,197 women with no sign or symptom of it were screened for trichomoniasis (20.4%; "
               "1.6% to 84.8% by jurisdiction), nearly all by wet mount (Meites 2013). ")
for era, f, m, qf, qm, bf, bm, nf, nm in [
    ("1996", (0.03, 0.20, 0.50), (0.0, 0.02, 0.10), "C", "X", "extrapolated", "assumed",
     _TV_CLINICS + "Extrapolated back to this era and from STD clinics to all routine testing; no earlier measurement was found.",
     "Assumed: before nucleic acid tests there was no practical test for men, and testing them 'is not commonly conducted' (Meites 2013). No measurement."),
    ("2006", (0.03, 0.20, 0.50), (0.0, 0.02, 0.10), "C", "X", "extrapolated", "assumed",
     _TV_CLINICS + "Extrapolated from STD clinics to all routine testing.",
     "Assumed: before nucleic acid tests there was no practical test for men, and testing them 'is not commonly conducted' (Meites 2013). No measurement."),
    ("2016", (0.10, 0.27, 0.45), (0.02, 0.10, 0.25), "X", "X", "extrapolated", "extrapolated",
     "Extrapolated: between the 20% of women without symptoms screened at STD clinics in 2010-2011 (Meites 2013) and the 34% of women's screening tests in 2023 claims (Baron 2026).",
     "Extrapolated: between almost none before nucleic acid tests (Meites 2013) and the 22% of men's screening tests in 2023 claims (Baron 2026)."),
    ("2026", (0.22, 0.34, 0.50), (0.10, 0.22, 0.35), "B", "B", "measured", "measured",
     _TV_CLAIMS.format(pct=34, sex="women", all="40.7", sym=62), _TV_CLAIMS.format(pct=22, sex="men", all="24.4", sym=29)),
]:
    src = "meites2013_tv_clinics" if era in ("1996", "2006") else "meites2013_tv_clinics;baron2026_sti_testing" if era == "2016" else "baron2026_sti_testing"
    P("trich_test_share", "testing", "trichomoniasis", era, "f", "all", "pert", *f, "share of people who test", qf, src, basis=bf, notes=nf)
    P("trich_test_share", "testing", "trichomoniasis", era, "m", "all", "pert", *m, "share of people who test", qm, src, basis=bm, notes=nm)

# ---------------------------------------------------------------------------
# 5. Severity: discounted lifetime QALYs lost per incident infection
# ---------------------------------------------------------------------------
G = "severity"
P("qaly_loss_per_infection", G, "hiv", "2016", "all", "all", "pert", 4.4, 5.8, 8.0, "QALYs", "B", "chesson2016_syph_cea+",
  "Lifetime QALYs lost per HIV infection, 5.8 (4.4-8.0): an input of Chesson 2016's syphilis screening analysis, taken from Farnham 2013, which was not checked.")
P("qaly_loss_per_infection", G, "hiv", "2026", "all", "all", "pert", 3.5, 5.0, 8.0, "QALYs", "X", "chesson2016_syph_cea+",
  "2010s estimate shifted down for modern ART and earlier diagnosis. Assumed.")
P("qaly_loss_per_infection", G, "hiv", "2006", "all", "all", "pert", 5.0, 8.0, 12.0, "QALYs", "X", "", "Assumed: higher than the 2010s estimate (5.8) because ART in 2006 was less effective and diagnosis later.")
P("qaly_loss_per_infection", G, "hiv", "1996", "all", "all", "pert", 8.0, 13.0, 20.0, "QALYs", "X", "", "Assumed: HAART just emerging; high mortality.")
P("qaly_loss_per_infection", G, "syphilis", "all", "all", "all", "pert", 0.03, 0.09, 0.19, "QALYs", "B", "lee2022_syph_qaly", "Average across populations, 2018: 0.09 (95% UI 0.03-0.19). The same paper gives 0.06 for MSM, not used here: one value serves every pool.")
P("qaly_loss_per_infection", G, "hsv2", "all", "all", "all", "pert", 0.02, 0.05, 0.08, "QALYs", "B", "you2023_gh_qaly", "Genital herpes (HSV-1 and HSV-2), adults. The upper bound is the combined estimate's; the HSV-2-specific interval reaches 0.09.")
# Li et al. 2023, discounted lifetime QALYs lost per incident infection (reported per 1000 infections;
# converted here). mode = point estimate, low/high = 95% uncertainty interval. UIs are right-skewed.
for pth, sx, lo, mo, hi, ages in [
        ("chlamydia", "f", 12.87, 46.98, 113.27, "15-39"),
        ("chlamydia", "m", 0.12, 0.94, 3.85, "15-39"),
        ("gonorrhea", "f", 3.26, 14.22, 39.14, "15-39"),
        ("gonorrhea", "m", 0.19, 1.43, 5.48, "15-39"),
        ("trichomoniasis", "f", 0.003, 1.35, 10.67, "15-59"),
        ("trichomoniasis", "m", 0.01, 0.12, 0.52, "15-59")]:
    P("qaly_loss_per_infection", G, pth, "all", sx, "all", "pert", round(lo / 1000, 8), round(mo / 1000, 8), round(hi / 1000, 8), "QALYs", "B", "li2023_qaly",
      f"Discounted (3%) lifetime QALYs lost per incident genital infection, ages {ages}, US 2018. Dominated by PID sequelae in women; "
      "highly sensitive to sequelae disutilities and durations. Reported per 1000 infections; divided by 1000 here.")
P("qaly_loss_per_infection", G, "hpv9v", "all", "f", "all", "pert", 0.0012, 0.0028, 0.006, "QALYs", "C",
  "chesson2021_hpv_cost;lewis2021_hpv_incidence;chesson2020_hpv_adult_cea", basis="derived", notes=(
  "DERIVED. Lifetime diagnosed cases attributable to HPV infections acquired in 2018 by women 15-59 (Chesson 2021: warts 25,442; CIN1 162,974; "
  "CIN2/3 52,074; cervical cancer 3,153; vulvar+vaginal 849; anal 780; oropharyngeal 587) x QALYs lost per case (Chesson 2020 CEA, women 40-44: "
  "warts 0.024, CIN1 0.007, CIN2/3 0.010, cervical 4.80, vulvar 3.69/vaginal 6.01 -> 4.5, anal 5.19, oropharyngeal 7.07), discounted 3%/yr to "
  "infection over assumed lags (warts 1 y, CIN 5-8 y, cancers 25-40 y) = ~13,200 QALYs, / 6.1M incident disease-associated HPV infections in women "
  "(Lewis 2021) = 0.0022 per infection; x 0.88/0.68 to convert to 9v-type infections (9v types cause ~88% of outcomes but ~68% of disease-associated "
  "infections) = 0.0028. Range covers per-case QALY ranges and lag/discount choices. Reflects 2018 screening practice."))
P("qaly_loss_per_infection", G, "hpv9v", "all", "m", "all", "pert", 0.0009, 0.0021, 0.005, "QALYs", "C",
  "chesson2021_hpv_cost;lewis2021_hpv_incidence;chesson2020_hpv_adult_cea", basis="derived", notes=(
  "DERIVED as for women: men's attributable cases (warts 24,967; anal 675; penile 454; oropharyngeal 3,665) x QALYs per case (penile assumed 4.5; "
  "per-case values are from a women's CEA, applied to men = extrapolation), discounted over lags (oropharyngeal 38 y) = ~10,900 QALYs, / 6.9M "
  "incident infections in men = 0.0016; x 0.88/0.68 for 9v types = 0.0021. Oropharyngeal cancer dominates and arises from oral infection, which "
  "this model's genital-act structure only partly represents."))
P("qaly_loss_per_infection", G, "hpv_other", "all", "f", "all", "pert", 0.0002, 0.0004, 0.0009, "QALYs", "C",
  "mmwr2019_hpv_cancers;cebp2015_cin_attribution;chesson2021_hpv_cost;lewis2021_hpv_incidence;chesson2020_hpv_adult_cea", basis="derived", notes=(
  "DERIVED. Same discounted QALYs per outcome as the 9v row (~13,200 QALYs from infections acquired by women in 2018), weighted by the share "
  "due to non-9v high-risk types: cervical cancer 11% (MMWR 2019: 1,200 of 10,900 HPV-attributable), vulvar/vaginal ~10%, anal ~2%, "
  "oropharyngeal ~5%, CIN2/3 ~25% (three-quarters of US CIN2+ attributable to 9v oncogenic types, CEBP 2015), CIN1 ~40% (assumed), warts 0 "
  "(HPV 6/11) = ~1,550 QALYs (11%). Divided by ~3.7M women with an incident non-9v high-risk infection (6.1M with any disease-associated type, "
  "Lewis 2021, x ~0.6 from relative prevalence) = 0.0004 per infection, ~15% of a 9v-type infection. The 9v (0.68) and other-type (0.6) shares are "
  "shares of persons with >=1 infection of each class and overlap through co-infection, so they need not sum to 1. Range covers the CIN shares and incidence split."))
P("qaly_loss_per_infection", G, "hpv_other", "all", "m", "all", "pert", 0.0001, 0.0002, 0.0005, "QALYs", "C",
  "mmwr2019_hpv_cancers;chesson2021_hpv_cost;lewis2021_hpv_incidence;chesson2020_hpv_adult_cea", basis="derived", notes=(
  "DERIVED as for women: men's discounted QALYs (~10,900) weighted by the non-9v share of attributable cancers (MMWR 2019: oropharyngeal "
  "800 of 11,300 = 7%, anal 100 of 2,000 = 5%, penile 100 of 800 = 12%; warts 0) = ~750 QALYs (7%), / ~3.4M men with an incident non-9v "
  "high-risk infection (6.9M with any disease-associated type x ~0.5) = 0.0002 per infection."))
P("qaly_loss_per_infection", G, "hbv", "all", "all", "all", "pert", 0.15, 0.29, 0.6, "QALYs", "C",
  "hall2022_hbv_cea;hoerger2013", basis="derived", notes=(
  "DERIVED: QALYs gained per acute adult HBV infection averted by vaccination (includes downstream chronic infection, ~6% of acute in these models). "
  "Hall 2022 universal adult vaccination: +0.0008 QALY per vaccinated person, NNV 372 per acute infection averted -> 0.30. Adults with diagnosed diabetes (Hoerger 2013): "
  "1,218 QALYs / 4,271 acute infections prevented -> 0.29. Both discount at 3%."))

# ---------------------------------------------------------------------------
# 6. Behavior
# ---------------------------------------------------------------------------
G = "behavior"
# Partner counts per year are the scenario grid in strategies.yaml (scenarios.new_partners_per_year).
P("acts_per_partnership", G, "all", "all", "all", "all", "lognormal", 0.45, ACTS_MEDIAN, ACTS_P975, "sexual encounters", "X", "",
  "The simple calculation's assumption, for every pool and any number of partners. NSFG (v0.36, new_partner_encounters_log_sd) supports the median for heterosexual people with about five new partners a year but finds a far longer tail (97.5th percentile about 90), which the network calculation uses. "
  "Assumed number of encounters with each new/casual partner (median 3, 97.5th percentile 20; the 2.5th percentile 0.45 is implied; the model "
  "floors each partnership at one encounter, which puts ~13% of partnerships at exactly 1). Each encounter includes the profile's main act; other acts occur on a fraction of encounters (see act profiles in strategies.yaml).")
P("p_partnership_includes_oral", G, "all", "all", "all", "all", "pert", 0.6, 0.8, 0.92, "probability", "C", "nsfg_2011_2019_behaviors", basis="derived",
  notes="DERIVED: ~88% of men and 85-89% of women had oral sex with an opposite-sex partner in the past year (person-level). Per new partnership "
        "the share is lower, as for the anal row (21-25% person-year -> 12%), but oral sex is far more routine, so the discount is small.")
P("p_partnership_includes_oral", G, "all", "all", "msm", "all", "pert", 0.80, 0.90, 0.97, "probability", "X", "", basis="assumed",
  notes="Assumed: oral sex is near-universal in MSM partnerships; no per-partnership US estimate retrieved.")
P("p_partnership_includes_anal", G, "all", "all", "all", "all", "pert", 0.05, 0.12, 0.25, "probability", "C", "nsfg_2011_2019_behaviors",
  "21-25% had anal sex in the past year (person-level); per-partnership lower.")
P("oral_acts_fraction", G, "all", "all", "all", "all", "pert", 0.5, 0.8, 1.0, "fraction of encounters, each oral act", "X", "", basis="assumed",
  notes="Assumed: in partnerships that include oral sex, each oral act in the profile occurs on most encounters. No per-act frequency data found.")
# Sex between women (v0.21): the wsw act profile. Schick 2012 (US online sample of women whose last
# partner was a woman, from the abstract): genital rubbing, fingering, cunnilingus and vibrator use were
# reported by most at some time; barriers by a minority. Marrazzo 2005 (Seattle, from the abstract): toys
# were often shared without cleaning or condoms. Per-partnership and per-encounter frequencies were not
# reported, so the rows below are assumed.
P("digital_acts_fraction", G, "all", "all", "wsw", "all", "pert", 0.7, 0.9, 1.0, "fraction of encounters", "X", "schick2012_wsw+", basis="assumed",
  notes="Assumed: a partner's fingers in the vagina on most encounters; fingering was near-universal over a lifetime (Schick 2012, abstract).")
P("p_partnership_includes_oral", G, "all", "all", "wsw", "all", "pert", 0.7, 0.85, 0.95, "probability", "C", "schick2012_wsw+", basis="derived",
  notes="DERIVED: cunnilingus was reported by nearly all women over a lifetime (Schick 2012, abstract); per new partnership somewhat lower.")
P("p_partnership_includes_genital_contact", G, "all", "all", "wsw", "all", "pert", 0.6, 0.8, 0.95, "probability", "C", "schick2012_wsw+", basis="derived",
  notes="DERIVED: genital rubbing was reported by nearly all women over a lifetime (Schick 2012, abstract); per new partnership lower.")
P("genital_contact_acts_fraction", G, "all", "all", "wsw", "all", "pert", 0.3, 0.5, 0.8, "fraction of encounters", "X", "", basis="assumed",
  notes="Assumed: in partnerships that include vulva-to-vulva contact, it occurs on about half of encounters. No frequency data found.")
P("p_partnership_includes_shared_toys", G, "all", "all", "wsw", "all", "pert", 0.1, 0.3, 0.5, "probability", "X", "marrazzo2005_wsw+;schick2012_wsw+",
  basis="assumed", notes="Assumed: most women had used a vibrator with a partner at some time (Schick 2012, abstract) and toys were often shared "
  "(Marrazzo 2005, abstract), but a toy moved from one partner's vagina to the other's without washing in a new partnership is less common.")
P("shared_toys_acts_fraction", G, "all", "all", "wsw", "all", "pert", 0.1, 0.3, 0.6, "fraction of encounters", "X", "", basis="assumed",
  notes="Assumed: in partnerships that share toys, a minority of encounters. No frequency data found.")
P("anal_acts_fraction", G, "all", "all", "all", "all", "pert", 0.1, 0.3, 0.6, "fraction of encounters", "X", "", basis="assumed",
  notes="Assumed: in partnerships that include anal sex, it occurs on a minority of encounters. No per-act frequency data found.")
P("focal_age_at_hpv_vaccination", G, "all", "all", "all", "all", "point", "", 25, "", "years", "X", "user_scenario",
  "Age when the focal person was (or would be) vaccinated. Selects the prior-exposure band; above the licensed band it sets off_label.")

# ---------------------------------------------------------------------------
# Treatment that does not work (v0.53; the scenario model only, docs/scenario_model.md, change 14)
#    The share of treatments of a diagnosed curable infection that leave the person still infected. In the model a
#    diagnosis then clears nothing, and the infection goes on at the same rates, so it can be found again: the expected
#    duration is multiplied by 1 / (1 - det x f), where det is the chance that the infection would be diagnosed at all.
#    These are *use*-effectiveness figures where they exist, not trial efficacy: what fails in the field is mostly
#    adherence, re-exposure counted as failure, and the drug, and they cannot be told apart in any of these studies.
#    Only the scenario model reads them. The strategy and network models still have treatment always work, so a named
#    person's infections last longer than those of the population type they are read from (a stated limitation).
# ---------------------------------------------------------------------------
G = "treatment"

P("treatment_failure_share", G, "chlamydia", "all", "all", "all", "pert", 0.03, 0.08, 0.13, "share of treatments", "C",
  "kissinger2016_azithro_failure;batteiger2010_ct_repeat;tu2011_ct_markov;geisler2015_ct_trial;cdc_sti_tx_2021", basis="derived", notes=
  "DERIVED from the field studies, which agree on about 6-13%. Kissinger 2016 harmonised three prospective studies of men with chlamydia-related "
  "non-gonococcal urethritis given azithromycin 1 g and re-analysed them: failure was 12.8% (31 of 242) crude, 6.2% (15 of 242) when possible "
  "re-infections and early tests were reclassified as negative, and 10.9% (15 of 138) when they were excluded. Batteiger 2010 followed 210 adolescent "
  "women quarterly with ompA genotyping, which separates re-infection from failure: 13.7% of paired repeat infections were probable or possible "
  "failures, and over all 318 episodes with an outcome the use-effectiveness of treatment was 92.1%, i.e. 7.9% failure. The mode is that figure "
  "rounded. The low end is supervised trial efficacy, which bounds the drug's own contribution: Geisler 2015 gave directly observed treatment in "
  "youth correctional facilities and saw 5 failures of 155 on azithromycin (3.2%) and 0 of 155 on doxycycline (95% CI 0.0-2.4%). The high end is "
  "Kissinger's crude figure. Doxycycline, a 7-day course, has been first line since 2021 (CDC, cdc_sti_tx_2021) and is the better drug under "
  "observation, so in 2026 the field figure is carried by not finishing the course rather than by the drug: the range is kept at the field studies' "
  "and not lowered for the change of drug, which no field study here measures. Tu 2011 fits the same arithmetic as this model's (a treated "
  "infection that persists, a new infection, or neither) to 1173 quarterly tests of 200 adolescent women in the same cohort as Batteiger 2010, and "
  "puts the use-effectiveness failure at 9.6% (median 9.8%, 95% credible interval 0.081-0.322); its upper tail is not taken into the range, because "
  "the prior was Beta(0.1, 0.9) with an effective sample size of 1 and quarterly data cannot separate a failed course from re-infection by the same "
  "untreated partner within the quarter.")
P("treatment_failure_share", G, "gonorrhea", "all", "all", "all", "pert", 0.005, 0.02, 0.08, "share of treatments", "C",
  "cdc_sti_tx_2021", basis="derived", notes=
  "DERIVED from CDC's own synthesis of the treatment trials (cdc_sti_tx_2021, Gonococcal Infections), used as a review of its own field. A single "
  "injection of ceftriaxone 250 mg cured >99% of anogenital infections of circulating isolates (95% CI 97.6-99.7%), and the recommended dose is now "
  "500 mg; so failure at urogenital and rectal sites is about 0.3-2.4%. The pharynx is harder: 'few antimicrobial regimens reliably cure >90% of "
  "gonococcal pharyngeal infections'. The row is one value for every site, so the mode is set a little above the anogenital figure and the high end "
  "covers a person whose infection is pharyngeal. Not site-specific, which it should be: most gonorrhea in the model's heterosexual couples is "
  "urogenital, and most of a man's throat infections among MSM would clear at the high end of this range. Resistance could move this value in a way "
  "nothing here anticipates.")
P("treatment_failure_share", G, "trichomoniasis", "all", "f", "all", "pert", 0.03, 0.069, 0.12, "share of treatments", "C",
  "howe2017_tv_meta;cdc_sti_tx_2021", basis="derived", notes=
  "DERIVED by pooling the six trials of Howe 2017's meta-analysis (Table 2) over the multi-dose arms, which is what CDC recommends for women "
  "(metronidazole 500 mg twice a day for 7 days): 32 failures of 462 women followed, 6.9%. The arms by study are 2/74, 3/49, 7/83, 11/130, 5/66 and "
  "4/60. Range from the studies' spread, widened for two things that both push the true value down and cannot be separated: not every positive test "
  "at follow-up was a failure rather than re-infection from an untreated partner, and all but one trial read the result by microscopy, whose "
  "sensitivity can be as low as 48%. All but one of the six was published before 1982.")
P("treatment_failure_share", G, "trichomoniasis", "all", "m", "all", "pert", 0.07, 0.126, 0.20, "share of treatments", "X",
  "howe2017_tv_meta;cdc_sti_tx_2021", basis="extrapolated", notes=
  "EXTRAPOLATED: men get a single 2 g dose of metronidazole, which CDC still recommends for them, and the trials that measured it were in women. "
  "Pooling Howe 2017's single-dose arms gives 60 failures of 475 (12.6%), against 6.9% for multi-dose; the meta-analysis's own pooled risk ratio is "
  "1.87 (95% CI 1.23-2.82). The mode is that pooled figure, applied to men unchanged, which nothing measures: 'no randomized trials are available "
  "that compare these doses among men' (cdc_sti_tx_2021). The caveats of the women's row apply here too.")
P("treatment_failure_share", G, "syphilis", "all", "all", "all", "pert", 0.0, 0.02, 0.08, "share of treatments", "X",
  "cdc_sti_tx_2021", basis="assumed", notes=
  "ASSUMED, and the weakest of these rows. What the model needs is the chance that a treated person still passes syphilis on, and no study here "
  "measures it. Benzathine penicillin G is held to clear early syphilis reliably, and CDC gives no failure rate for it; what the guidelines do "
  "define is inadequate *serologic* response (a nontreponemal titre that does not fall fourfold), which is common but is not the same thing and is "
  "not evidence of persisting infectiousness. A low value with a tail, so that syphilis is not alone among the curable infections in having "
  "treatment never fail. Nothing in the results should be read as a measurement of syphilis after treatment.")

# ---------------------------------------------------------------------------
# Partners notifying each other (the scenario model; docs/scenario_model.md, "Partners notifying each other")
# ---------------------------------------------------------------------------
G = "notification"
# Trials that the scenario model is tested on (Golden 2005, Kissinger 2006, Schillinger 2003, Schwebke 2010, Whittington 2001)
# are not sources here, nor is Mohammed 2010, which has participants of Kissinger 2006: docs/scenario_tests.md, rule 8.
P("partner_notified_main", G, "all", "all", "all", "all", "pert", 0.50, 0.85, 0.95, "probability", "C",
  "braun2018_pn_lima;charoen2017_pn_bangkok;wang2020_pn_shenzhen;vanaar2012_pn_msm;mcmahon2025_pn_types", basis="derived", notes=
  "Chance that someone diagnosed notifies a main partner. Five studies with notification by kind of partner: Lima 0.53, Bangkok 0.73 (274 of 376), Shenzhen 0.76 (488 of 641), Dutch clinics 0.87 (34 of 39), one UK service 0.93 (96 of 103). Half way between the median of all five (0.76) and the mean of the last two (0.90), which count only partners who could be reached: 0.83, rounded. As patients reported. Low: Lima, rounded.")
P("partner_notified_casual", G, "all", "all", "all", "all", "pert", 0.25, 0.65, 0.95, "probability", "C",
  "braun2018_pn_lima;charoen2017_pn_bangkok;wang2020_pn_shenzhen;vanaar2012_pn_msm;mcmahon2025_pn_types", basis="derived", notes=
  "Chance that someone diagnosed notifies a casual partner who is named. The same five studies and the same rule: Lima 0.25, Bangkok 0.37 (76 of 204), Shenzhen 0.03 (37 of 1,108, most of whom could not be contacted), Dutch clinics 0.93 (154 of 165), one UK service 0.95 (41 of 43). Half way between the median of all five (0.37) and the mean of the last two (0.94): 0.66, rounded. A judgement: none of the five found anything near it.")
P("partner_care_main", G, "all", "all", "all", "all", "pert", 0.50, 0.80, 0.90, "probability", "B",
  "mcmahon2025_pn_types;wang2020_pn_shenzhen;vanaar2012_pn_msm;estcourt2022_lustrum", basis="measured", notes=
  "Chance that a main partner who was notified is seen (tested or treated). Median of four, rounded: 0.74 (71 of 96), 0.81 (395 of 488), 0.82 (28 of 34), 0.88 (83.7% treated, over the 95% notified). Low: the last with every unknown outcome counted as not treated (400 of 880, over 0.95 = 0.48).")
P("partner_care_casual", G, "all", "all", "all", "all", "pert", 0.25, 0.50, 0.80, "probability", "C",
  "vanaar2012_pn_msm;mcmahon2025_pn_types;wang2020_pn_shenzhen;estcourt2022_lustrum", basis="measured", notes=
  "Chance that a casual partner who was notified is seen (tested or treated). Median of four, rounded: 0.37 (57 of 154, unknown outcomes counted as not tested), 0.39 (16 of 41), 0.62 (23 of 37), 0.79 (75.4% treated, over the 95% notified; unknown for 455 of 687). Without the last the median is 0.39. Low: the last with every unknown outcome counted as not treated (175 of 687, over 0.95 = 0.27).")
P("partner_treated_at_once", G, "all", "all", "all", "all", "pert", 0, 0.90, 1, "probability", "C",
  "rowlinson2020_epi_tx;teker2026_pn_amsterdam;cdc_sti_tx_2021", basis="measured", notes=
  "Chance that the direct partner of someone diagnosed, once seen, is treated the same day without waiting for a result. Usual: one Seattle clinic whose policy was to do so, 88% of 8,886 visits by contacts of chlamydia or gonorrhea without symptoms, 1994-2018 (87% in 2014-18), rounded up as US guidelines recommend it. Low: clinics that don't. In Amsterdam people notified by a partner alone, with no health worker, were not treated without a result, before or after its change of policy in 2020.")
P("days_to_notice", G, "all", "all", "all", "all", "pert", 0, 2, 14, "days", "X",
  "estcourt2015_apt_pilot;althaus2014_hta+", basis="assumed", notes=
  "Assumed: days from a diagnosis to the notice to a partner; no study measured it. Bounded by the days from the diagnosis to the partner's treatment: medians of 0 in a UK pilot (Estcourt 2015) and 3 in an earlier study (Estcourt 2012, as quoted in Althaus 2014), and 14, which Althaus 2014 takes from Brook 2011. The simulation uses the three values and doesn't draw it.")
P("days_notice_to_seen", G, "all", "all", "all", "all", "pert", 1, 3, 7, "days", "C",
  "hall2025_pn_sydney+", basis="measured", notes=
  "Days from the notice to being seen, among those who came. Sydney: median 3, middle half 1 to 7, 2,182 visits (abstract only). The simulation uses the three values and doesn't draw it.")
P("days_test_to_treatment", G, "all", "all", "all", "all", "pert", 5, 7, 8, "days", "B",
  "teker2026_pn_amsterdam", basis="measured", notes=
  "Days from the test to treatment for a partner treated only on a positive result. Amsterdam: median 7, middle half 5 to 8, for chlamydia; 6 (4 to 7) for gonorrhea. Clinics with same-day results have less. The simulation uses the three values and doesn't draw it.")

# ---------------------------------------------------------------------------
# 7. Validation targets (v0.11): observed incidence in cohorts, for the notebook's plausibility
#    check. These rows are read by the notebook, not by the model; the notebook states which
#    scenario, strategy and screening interval each cohort is compared with.
# ---------------------------------------------------------------------------
G = "validation"
V = "per 100 person-years"
P("observed_incidence", G, "chlamydia", "2016", "msm", "all", "pert", 42, 45, 48, V, "B", "traeger2019_prepx",
  "PrEPX, Melbourne 2016-18: 2,981 mostly gay and bisexual men on daily PrEP, quarterly testing, mean follow-up 1.1 y; 1,434 chlamydia diagnoses.")
P("observed_incidence", G, "gonorrhea", "2016", "msm", "all", "pert", 36, 39, 42, V, "B", "traeger2019_prepx", "PrEPX: 1,242 gonorrhoea diagnoses.")
P("observed_incidence", G, "syphilis", "2016", "msm", "all", "pert", 7, 8, 9, V, "B", "traeger2019_prepx", "PrEPX: 252 syphilis diagnoses.")
P("observed_incidence", G, "hiv", "2006", "msm", "all", "pert", 3.0, 3.9, 4.9, V, "A", "grant2010_iprex",
  "iPrEx placebo arm, 2007-09 (MSM and transgender women, mostly Peru, Ecuador, Brazil; condoms and counselling provided): 3.9 per 100 PY. Interval is our approximation.")
P("observed_incidence", G, "hiv", "2016", "msm", "all", "pert", 2.99, 4.7, 7.76, V, "B", "grant2014_iprex_ole",
  "iPrEx OLE 2011-13: HIV incidence 4.7 per 100 PY among participants receiving PrEP with no drug detected in dried blood spots (Grant 2014; "
  "counts and interval are in a figure only, so the interval is our approximation).")
P("observed_quarterly_incidence_any", G, "chlamydia;gonorrhea;syphilis", "2026", "msm", "all", "pert", 0.26, 0.319, 0.38, "share of quarters with >=1 diagnosis", "A", "luetkemeyer2023",
  "DoxyPEP trial 2020-22 (San Francisco, Seattle), standard-of-care arm of the PrEP cohort: >=1 bacterial STI in 82 of 257 quarterly visits (31.9%). Quarterly testing. Interval is our approximation.")
P("observed_quarterly_incidence", G, "chlamydia", "2026", "msm", "all", "pert", 0.08, 0.121, 0.16, "share of quarters with a diagnosis", "A", "luetkemeyer2023",
  "DoxyPEP trial, standard-of-care arm: chlamydia in 31 of 257 quarters (12.1%).")
P("observed_incidence", G, "hsv2", "2006", "msw", "all", "pert", 0.85, 1.1, 1.45, V, "B", "herpevac_control_2013",
  "Herpevac Trial for Women control arm, 2002-08 (US and Canada): 3,438 HSV-seronegative women 18-30 followed 20 months; HSV-2 incidence 1.1 per 100 PY (56 infections). Interval is our approximation.")
P("observed_incidence", G, "chlamydia", "2006", "msw", "all", "pert", 2.5, 3.4, 4.6, V, "B", "popi_chlamydia_cohort",
  "UK community cohort (POPI trial), 2004-06: 907 sexually active women 16-27 who tested negative at baseline, retested after ~1 year; 3.4 per 100 PY (6.6 among teenagers).")
P("observed_incidence", G, "chlamydia", "2016", "msw", "all", "pert", 7.8, 8.2, 8.7, "per 100 women per year (modelled incidence, all women 15-24)", "B", "kreisel2021_ctng",
  "Modelled US chlamydia incidence 2018: ~1.73 million infections among women 15-24, 8,219 per 100,000. Infections, not diagnoses, and the denominator includes women with no partners that year.")


# ---------------------------------------------------------------------------
# 8. Network model (v0.13): who has how many partners, who screens, how people mix.
#    Read by lib/safer/network.py, not by the prevention strategy model. Activity classes
#    are listed in data/network.yaml; a class's share and new-partner rate are the rows
#    activity_share_<class> and new_partners_per_year_<class> for that population
#    (msm = men who have sex with men; wsm = women, msw = men, in the heterosexual system).
#    Shares are renormalised to sum to 1 in each draw.
# ---------------------------------------------------------------------------
G = "network"
_ART = ("DERIVED from ARTnet (US, 2017-19, n=4,904): one-time partners per year have quartiles 0, 2.0 and 8.0 and mean 8.5 "
        "(0.163 per week); class shares were chosen to reproduce those four numbers (they give median in the 2-4 class, 75th "
        "percentile in the 5-9 class, mean 8.6). ARTnet is an online convenience sample, and the upper tail is not reported.")
for cls, lo, mo, hi in [("p0_1", 0.30, 0.38, 0.45), ("p2_4", 0.17, 0.22, 0.27), ("p5_9", 0.13, 0.17, 0.21),
                        ("p10_19", 0.08, 0.11, 0.14), ("p20_49", 0.06, 0.09, 0.12), ("p50plus", 0.015, 0.03, 0.05)]:
    P(f"activity_share_{cls}", G, "all", "all", "msm", "all", "pert", lo, mo, hi, "share of men", "C", "weiss2020_artnet", _ART, basis="derived")
for cls, lo, mo, hi, q in [("p0_1", 0.1, 0.3, 0.6, "X"), ("p2_4", 2.2, 3, 3.8, "C"), ("p5_9", 6, 7, 8, "C"), ("p10_19", 12, 14, 16, "C"),
                           ("p20_49", 25, 30, 36, "C"), ("p50plus", 60, 80, 120, "X")]:
    P(f"new_partners_per_year_{cls}", G, "all", "all", "msm", "all", "pert", lo, mo, hi, "new partners per year", q, "weiss2020_artnet",
      "DERIVED: mean new partners a year within the class, taken near the middle of its range; the lowest class (mostly men with a steady "
      "partner or none) and the open-ended top class are assumptions.", basis="derived")

# Ongoing partnerships among MSM (v0.28). The activity classes count one-time partners (ARTnet), each of whom is
# one encounter (network.yaml: new_partner_encounters: 1); repeat sex is with ongoing main and casual partners,
# held alongside. How many a man holds in each class is derived below from ARTnet's degree table (Weiss 2020,
# Table 3) and ARTnet's one-time contact rates by degree (Jenness 2022 appendix, Supplemental Table 4).
def _ongoing_by_class():
    """E[main | class] and E[casual | class] for the MSM activity classes. Assumes a man's one-time partner
    rate is (his degree group's mean rate) x U, with U the same Gamma distribution in every degree group,
    its shape chosen so that the mixture reproduces the classes' shares (modes) and the ARTnet mean of 8.5."""
    from scipy import optimize, stats
    T = np.array([[1432, 719, 320, 338], [1463, 271, 136, 130], [48, 19, 21, 7]], float)   # main 0-2 x casual 0, 1, 2, 3+
    n, main, cas = np.zeros(4), np.zeros(4), np.zeros(4)
    for m in range(3):
        for c in range(4):
            d = min(m + c, 3)
            n[d] += T[m, c]; main[d] += T[m, c] * m; cas[d] += T[m, c] * c
    P = n / n.sum()
    rate = np.array([0.049, 0.057, 0.121, 0.284])               # one-time contacts a week at total degree 0, 1, 2, 3+
    c = rate / (P * rate).sum()
    upper = np.array([1.5, 4.5, 9.5, 19.5, 49.5, np.inf]); lower = np.r_[0, upper[:-1]]
    target = np.array([0.38, 0.22, 0.17, 0.11, 0.09, 0.03]); target = target / target.sum()
    def within(k):
        return np.stack([stats.gamma.cdf(upper / c[d], k, scale=8.5 / k) - stats.gamma.cdf(lower / c[d], k, scale=8.5 / k) for d in range(4)])
    k = np.exp(optimize.minimize_scalar(lambda lk: ((np.log((P[:, None] * within(np.exp(lk))).sum(0) + 1e-9) - np.log(target)) ** 2).sum(),
                                        bounds=(np.log(0.05), np.log(5)), method="bounded").x)
    post = P[:, None] * within(k)
    post = post / post.sum(0)
    return (post * (main / n)[:, None]).sum(0), (post * (cas / n)[:, None]).sum(0), k

_MAIN, _CAS, _K = _ongoing_by_class()
_ONG = ("DERIVED: ongoing {kind} partners of men in this class. ARTnet (Weiss 2020, Table 3, 4,904 men) gives the number of men by main "
        "and casual degree; ARTnet's one-time contact rate rises with total degree (0.049, 0.057, 0.121 and 0.284 a week at degree 0, 1, "
        "2 and 3+; Jenness 2022 appendix, Supplemental Table 4). Assuming a man's one-time rate is his degree group's mean times a factor "
        f"with the same Gamma distribution in every group (shape {_K:.2f}, fitted to the class shares), Bayes' rule gives each class's "
        "degree mix. Population means: main 0.45, casual 0.70 (ARTnet: 0.45 and 0.74). Range: +-25%, assumed.")
for i, cls in enumerate(["p0_1", "p2_4", "p5_9", "p10_19", "p20_49", "p50plus"]):
    for kind, v in (("main", _MAIN[i]), ("casual", _CAS[i])):
        P(f"ongoing_partners_{kind}_{cls}", G, "all", "all", "msm", "all", "pert", round(0.75 * v, 3), round(v, 3), round(1.25 * v, 3),
          "ongoing partners per man", "C", "weiss2020_artnet;jenness2022_partner_services_app", _ONG.format(kind=kind), basis="derived")
P("main_partnership_encounters_per_year", G, "all", "all", "msm", "all", "pert", 60, 79, 117, "anal-sex encounters per year", "B",
  "jenness2022_partner_services_app;goodreau2017_disparities_app",
  "DERIVED from ARTnet's Poisson model of anal acts a year in ongoing partnerships (Jenness 2022 appendix, Supplemental Table 5): "
  "White-White partnership, combined age 74, outside Atlanta, averaged over partnership ages with ARTnet's mean of 272.5 weeks "
  "(exponential): 79. Black-Black: 66; Black with Hispanic or White partner: 111. Atlanta studies (Goodreau 2017 appendix, "
  "Section 4.2): 1.19-1.79 a week (62-93 a year). In the MSM act profile every encounter includes anal sex, so acts = encounters; "
  "partnerships with oral sex only are not separated.", basis="derived")
P("casual_partnership_encounters_per_year", G, "all", "all", "msm", "all", "pert", 22, 28, 59, "anal-sex encounters per year", "B",
  "jenness2022_partner_services_app;goodreau2017_disparities_app",
  "DERIVED as the main row, for casual (repeat, non-main) partnerships, mean age 133 weeks: 28 (Black-Black 23, Black with Hispanic "
  "or White 39). Atlanta studies: 0.75-1.13 a week (39-59 a year), which sets the upper end of the range.", basis="derived")
# Sex with new partners, heterosexual (v0.36), from NSFG microdata (scripts/derive_nsfg.py -> data/nsfg_partnerships.csv). Until
# v0.35 a year's whole sex (Natsal-2, Althaus 2015) was divided among new partners, established ones' share included, and
# the resulting average was used as a median.
_NSFG_PUF = ("DERIVED from the NSFG public-use files 2006-2019 (about 29,000 women and 25,000 men aged 15-49 with a partner in the past year): first and "
             "last sex with each of a person's three most recent partners of the past 12 months, and sex in the last 4 weeks (safer-dataset/scripts/derive_nsfg.py; "
             "every figure is in data/nsfg_partnerships.csv). New = first sex in the past 12 months; established = earlier. ")
P("new_partner_encounters_per_year", G, "all", "all", "all", "all", "pert", 40, 50, 61, "sexual encounters per year", "B", "nsfg_puf_2006_2019",
  _NSFG_PUF + "Encounters in the first year with each of N new partners average (this + encounters_per_new_partner x N) / N: 65 (women) and 48 (men) with one new "
  "partner, 34 and 20 with two, 20 and 19 with three, 19 and 13 with four, 14 and 14 with five or six. The two parts are fitted to those means (50, 40-61; "
  "3.4, 0.5-6.8). The sex of people who also have an established partner is split between the two; giving new partners a fifth or a half of it "
  "moves the means by under 10%. Extrapolated beyond six new partners, and to people with fewer than one a year, who have the one-partner mean. "
  "Used by the heterosexual system and, by assumption, WSW. Same encounter definition as acts_per_partnership (each includes the profile's main act).", basis="derived")
P("encounters_per_new_partner", G, "all", "all", "all", "all", "pert", 0.5, 3.4, 6.8, "sexual encounters per new partner", "B", "nsfg_puf_2006_2019",
  "DERIVED with new_partner_encounters_per_year: the part of a year's sex with new partners that grows with their number. Natsal-2 gives 2.2 (0.1-4.3) for all "
  "the year's sex (Althaus 2015).", basis="derived")
P("new_partner_encounters_log_sd", G, "all", "all", "all", "all", "pert", 1.3, 1.7, 2.0, "standard deviation of log encounters", "C", "nsfg_puf_2006_2019",
  _NSFG_PUF + "How unequal new partnerships are. Their lengths (Kaplan-Meier) and the frequency of sex at each stage put 60-70% of the sex in a fifth of the "
  "partnerships among people with one new partner, 74-82% with two and 80-84% with three; a lognormal floored at one encounter has those shares at a log-sd of 1.1-1.3, "
  "1.5-1.8 and 1.7-1.9. With five new partners a year this gives a mean of 13, a median of 3, a third of partners once only and 6% fifty times or more. Men and women "
  "disagree about 'only once' (men with three new partners 38%, women 11%), less about first and last sex in the same month or only once (57%, 52%).", basis="derived")
# Established partners of people by partners in the past year (v0.36): read only by NetOptions(overlap=True).
_EST = (_NSFG_PUF + "Share with an established partner now (sex with them this month or last). In the 0-1 class such a partner is the year's only one, so these people "
        "are exclusive by definition; in the others the partner overlaps with the year's new ones. Sex with an established partner went on for three months or more after a new "
        "one began for 16% of people with two partners in the year and 32% with three or four; for 3-5% while living with a spouse or partner. "
        "Not used by the model as it stands, in which people who are dating have new partners only: NetOptions(overlap=True).")
for cls, v, q, extra in [("p0_1", 0.69, "B", ""), ("p2", 0.30, "B", ""), ("p3_4", 0.31, "B", ""), ("p5_9", 0.31, "C", " Women 26%, men 36%."),
                         ("p10plus", 0.31, "X", " Too few people to say for ten or more: the value for five to nine.")]:
    P(f"ongoing_partners_established_{cls}", G, "all", "all", "all", "all", "pert", round(0.85 * v, 3), v, round(1.15 * v, 3), "established partners per person", q,
      "nsfg_puf_2006_2019", _EST + extra, basis="extrapolated" if cls == "p10plus" else "derived")
P("established_partnership_encounters_per_year", G, "all", "all", "all", "all", "pert", 75, 86, 95, "sexual encounters per year", "B", "nsfg_puf_2006_2019;althaus2015_sex_acts",
  _NSFG_PUF + "People whose only partner of the year is established: 87 a year (women), 85 (men), from 93 and 83 in 2006-10 to 80 and 78 in 2017-19. "
  "Natsal-2: 87 (6.64 in 4 weeks, Althaus 2015). Read only by NetOptions(overlap=True).", basis="derived")

_NSFG = ("DERIVED from NSFG 2006-2008, ages 15-44, opposite-sex partners in the last 12 months, renormalised to people who have ever had sex "
         "(women: none 6.1%, one 69.0%, two 7.6%, three 2.5%, four or more 2.9%; men: 6.6%, 62.5%, 8.6%, 3.9%, 6.0%). ")
_TAIL = ("The split of four-or-more into 4, 5-9 and 10+ uses NSFG 2015-2019 (five or more: women 2.0%, men 2.9%, ages 15-49) and, "
         "within five or more, an assumed 3:1 split between 5-9 and 10+.")
for who, vals in [("wsm", [("p0_1", 0.83, 0.852, 0.87, "B"), ("p2", 0.075, 0.086, 0.097, "B"), ("p3_4", 0.03, 0.039, 0.048, "C"),
                           ("p5_9", 0.01, 0.016, 0.022, "C"), ("p10plus", 0.003, 0.006, 0.012, "X")]),
                  ("msw", [("p0_1", 0.765, 0.788, 0.81, "B"), ("p2", 0.085, 0.098, 0.112, "B"), ("p3_4", 0.068, 0.08, 0.092, "C"),
                           ("p5_9", 0.017, 0.024, 0.031, "C"), ("p10plus", 0.005, 0.009, 0.016, "X")])]:
    for cls, lo, mo, hi, q in vals:
        P(f"activity_share_{cls}", G, "all", "all", who, "all", "pert", lo, mo, hi, "share of women" if who == "wsm" else "share of men",
          q, "chandra2011_nsfg;nsfg_keystats_2015_2019", _NSFG + (_TAIL if cls in ("p3_4", "p5_9", "p10plus") else ""), basis="derived")
_NEWP = (_NSFG_PUF + "The classes are defined by partners in the past 12 months, which counts established ones too, so this is the mean number who were new: {v}. "
         "Partners beyond the three described are taken to be new. Men's and women's rates are then scaled to balance (men report more partners than women). "
         "Assumed to hold for WSW. Until v0.35 these rows were assumed (0.15, 1.5, 3, 6).")
for cls, lo, mo, hi, v in [("p0_1", 0.08, 0.105, 0.14, "women 0.10, men 0.11"), ("p2", 1.0, 1.12, 1.3, "women 1.08, men 1.17"),
                           ("p3_4", 2.1, 2.3, 2.6, "women 2.29, men 2.31"), ("p5_9", 4.8, 5.2, 5.8, "women 5.22, men 5.24")]:
    P(f"new_partners_per_year_{cls}", G, "all", "all", "all", "all", "pert", lo, mo, hi, "new partners per year", "B", "nsfg_puf_2006_2019", _NEWP.format(v=v), basis="derived")
P("new_partners_per_year_p10plus", G, "all", "all", "all", "all", "pert", 10, 15, 30, "new partners per year", "X", "", basis="assumed",
  notes="Assumed: ten or more partners in a year, nearly all new; open-ended, so the mean is a guess. NSFG describes 31 such women (mean 19 partners) and codes men's "
        "counts as seven or more. Men's and women's rates are then scaled to balance.")

# Women who have sex with women (v0.21): female partners a year among women in the WSW system.
for cls, lo, mo, hi in [("p0_1", 0.5, 0.62, 0.75), ("p2", 0.1, 0.16, 0.22), ("p3_4", 0.06, 0.11, 0.16),
                        ("p5_9", 0.03, 0.07, 0.11), ("p10plus", 0.01, 0.03, 0.06)]:
    P(f"activity_share_{cls}", G, "all", "all", "wsw", "all", "pert", lo, mo, hi, "share of women", "X", "bailey2003_wsw+", basis="assumed",
      notes="Assumed: no US distribution of female partners per year retrieved. Bailey 2003 (UK lesbian and bisexual women, from the abstract) "
            "reports a median of one female partner in the past year; the tail is assumed somewhat heavier than among women with male partners, "
            "since women in the WSW system are those who have had a female partner.")

# Movement between activity classes (v0.29). Used by the systems with `class_turnover: true` in network.yaml (heterosexual, WSW).
P("activity_class_turnover_per_year", G, "all", "all", "all", "all", "pert", 0.3, 0.5, 0.8, "changes of activity class per person per year", "C",
  "humblet2003_core;althaus2015_sex_acts",
  "DERIVED (v0.31) from the Dunedin birth cohort (Humblet 2003): of people with five or more partners in the past year, 7 of 29 women and 13 of 42 men still "
  "had that many three years later (ages 18 to 21), and 5 of 32 women and 16 of 66 men five years later (21 to 26). If people leave their class at a rate mu "
  "and rejoin one in proportion to class size, the share still there after t years is w + (1 - w) exp(-mu t), with w the share of everyone in the group: "
  "the four give 0.56, 0.54, 0.44 and 0.40 a year, together 0.48 (95% 0.38-0.67). The range is wider because it is one cohort of young New Zealanders, followed "
  "over ages at which sexual behaviour changes most, and because a count in one year is a noisy measure of someone's habit, which makes movement look faster. "
  "Before v0.31 the rate was 1 (0.5-2), the assumption of Althaus 2015's model. Humblet cites a Norwegian estimate of 0.12 a year for leaving the group (Stigum), not read. "
  "People who change class take their infections with them. The rate trades off against partner_exposure_elasticity in the surveys (network appendix, section A2).",
  basis="derived")
P("mixing_assortativity", G, "all", "all", "all", "all", "pert", 0.0, 0.25, 0.7, "share of partnerships formed within one's own activity class", "X", "",
  "Assumed. 0 = proportionate mixing (partners drawn in proportion to the partnerships each class offers); 1 = people only meet their own "
  "activity class. Egocentric surveys cannot measure it (ARTnet: 'unobserved'); contact-tracing studies suggest some like-with-like mixing, "
  "and models fitted to STI data often sit near proportionate.", basis="assumed")

# Exposure elasticity: one per population, fitted with that population's structures in the model (v0.28), and refitted in v0.29 with
# movement between classes (heterosexual, WSW; refitted again in v0.31) and with PrEPX's outcome counted per visit (MSM).
# The row for `all` serves the systems whose classes count every partner in the year (heterosexual, WSW).
P("partner_exposure_elasticity", G, "all", "all", "msm", "all", "pert", 0.1, 0.3, 0.5, "exponent gamma", "C", "traeger2019_prepx",
  "DERIVED by fitting the network model to PrEPX: the exposure of a man with N one-time partners a year is N^gamma encounters (one encounter "
  "each; his ongoing main and casual partners are counted separately). PrEPX's hazard ratios are for a diagnosis of any STI in a "
  "time-to-event analysis, so the model's counterpart is the chance of a visit with one diagnosis or more (v0.29; before, the ratio of "
  "summed diagnosis rates, which gave 0.22, 0.1-0.4). The four hazard ratios for casual anal partners in 6 months give gamma 0.29 (95% 0.10-0.55; "
  "uniform prior on 0.05-1; 0.30, 0.10-0.50 before v0.30 shortened urethral chlamydia among MSM, and the row keeps that range); with gamma = 1 the model predicts about a 10-fold ratio for >50 vs 1-5 partners (22-fold as a ratio of "
  "diagnosis rates) where PrEPX observed 2.47. Not fitted: the Health in Men incidence gradient, which is flatter than the model at every gamma scanned (0.05 and up). Nor the hazard ratios by number of partners in EXPLORE (v0.31): HIV prefers 0.57 (0.30-0.85), HSV-2 0.16 (0.05-0.40). It is a "
  "cross-sectional pattern between people, not the effect of one person adding partners. The network appendix repeats the fit (§A2).",
  basis="derived")
P("partner_exposure_elasticity", G, "all", "all", "all", "all", "pert", 0.48, 0.59, 0.73, "exponent gamma", "C", "torrone2014_ct_nhanes;sonnenberg2013_natsal3;fenton2001_natsal2",
  "DERIVED by fitting the network model, with the encounters and new partners NSFG finds (new_partner_encounters_per_year, new_partners_per_year_*) and people "
  "changing activity class at the rate measured in the Dunedin cohort (activity_class_turnover_per_year), to the ratio of chlamydia prevalence "
  "between partner bands in three national probability samples, nine ratios in all: NHANES 2007-2012, Natsal-3 and, since v0.43, Natsal-2: gamma 0.59 "
  "(95% 0.50-0.70; uniform prior on 0.05-1). The row is the posterior mean, with the 95% range widened by half a grid step at each end. Natsal-2 was one of the studies "
  "of the test on cohorts the model had not seen (docs/fair_test.md): its four ratios were all below observed with the earlier value, 0.53 (0.38-0.70, fitted to the "
  "other two surveys' five ratios; 0.50 before v0.36), and the refit, by rules written beforehand, was made after seeing that. The surveys disagree: alone, NHANES prefers "
  "0.45, Natsal-3 0.62 and Natsal-2 0.72. Until v0.30 the movement rate was an assumed 1 a year and "
  "the same fit gave 0.67: the two trade off, and the surveys cannot tell them apart. Not fitted (values as of v0.42, before the refit): Natsal-3 high-risk HPV among women (prefers 0.72, "
  "0.55-0.95), chlamydia incidence by new partners reported in two cohorts of young women (walker2012_ct_incidence, "
  "aghaizu2014_ct_incidence: 0.60, 0.45-0.75), and herpes by lifetime partners in NHANES 2005-2008 (0.52, 0.45-0.60). From v0.32 to v0.35 it was not applied to HSV-2, HIV and hepatitis B (`caught_once`); since v0.36 it is. Used for "
  "heterosexual people and, by assumption, for WSW. The network appendix repeats the fit (section A2).", basis="derived")

# Behaviour by activity class. Shares are population averages; screening_class_or tilts them towards the more active classes.
P("screened_share", G, "all", "2026", "msm", "all", "pert", 0.38, 0.475, 0.57, "share screening at least yearly", "C", "amis2019",
  "AMIS 2019: 47.5% of sexually active MSM had a gonorrhea, chlamydia or syphilis test in the past 12 months (Abara 2022). Extrapolated from 2019 to 2026.", basis="extrapolated")
P("screened_share", G, "all", "2016", "msm", "all", "pert", 0.32, 0.42, 0.52, "share screening at least yearly", "C", "amis2017_extragenital",
  "AMIS 2017: 42% reported any STI test in the past 12 months (16% an extragenital test; de Voux 2019); proxy for the 2016 era.", basis="extrapolated")
P("screened_share", G, "all", "2006", "msm", "all", "pert", 0.2, 0.33, 0.5, "share screening at least yearly", "X", "",
  "Assumed: fewer MSM screened yearly before extragenital NAAT and PrEP visits; no estimate retrieved.", basis="assumed")
P("screened_share", G, "all", "1996", "msm", "all", "pert", 0.15, 0.30, 0.5, "share screening at least yearly", "X", "",
  "Assumed: about the 2006 value, with a lower floor; no estimate retrieved. The calibration reproduces survey prevalence whatever this is, so it moves little.", basis="assumed")
P("screened_share", G, "all", "all", "wsm", "all", "pert", 0.15, 0.25, 0.40, "share screening at least yearly", "X", "",
  "Assumed share of sexually experienced women 15-44 screened for chlamydia/gonorrhea at least yearly without symptoms. US screening "
  "recommendations cover sexually active women under 25; coverage in that group is about half.", basis="assumed")
P("screened_share", G, "all", "all", "msw", "all", "pert", 0.05, 0.12, 0.22, "share screening at least yearly", "X", "",
  "Assumed share of sexually experienced men 15-44 screened at least yearly without symptoms; routine screening of heterosexual men is not recommended.", basis="assumed")
P("quarterly_share", G, "all", "all", "all", "all", "point", "", 0.0, "", "share screening every three months", "X", "",
  "Assumed: no quarterly-screening (PrEP-style) group is modelled in the heterosexual system.", basis="assumed")
P("quarterly_share", G, "all", "1996", "msm", "all", "point", "", 0.0, "", "share screening every three months", "A", "definition",
  "PrEP, and the quarterly visits that come with it, did not exist.")
P("quarterly_share", G, "all", "2006", "msm", "all", "point", "", 0.0, "", "share screening every three months", "A", "definition",
  "PrEP, and the quarterly visits that come with it, did not exist.")
P("quarterly_share", G, "all", "2016", "msm", "all", "pert", 0.05, 0.10, 0.18, "share screening every three months", "X", "",
  "Assumed: PrEP users (quarterly visits) as a share of all MSM around 2016, when uptake was rising quickly.", basis="assumed")
P("quarterly_share", G, "all", "2026", "msm", "all", "pert", 0.14, 0.20, 0.28, "share screening every three months", "C", "amis2019",
  "AMIS 2019: 20.3% of MSM without HIV used PrEP in the past 12 months (Abara 2022); PrEP care includes quarterly STI testing. Extrapolated to 2026.", basis="extrapolated")
P("doxypep_share_of_quarterly", G, "all", "2026", "all", "all", "pert", 0.05, 0.2, 0.4, "share of quarterly screeners using doxyPEP", "X", "",
  "Assumed: doxyPEP uptake among people in quarterly (PrEP-style) care in 2026; no national estimate retrieved.", basis="assumed")
P("screening_class_or", G, "all", "all", "all", "all", "pert", 1.3, 1.7, 2.3, "odds ratio per activity class step", "C", "woodhall2015_natsal3",
  "DERIVED from Natsal-3 (Britain, ages 16-24; Woodhall 2015): tested for chlamydia in the past year, by partners in the past year (0-1, 2, 3-4, 5+): "
  "women 46.6%, 65.2%, 69.7%, 74.8% (crude odds ratios vs 0-1: 2.15, 2.63, 3.40); men 26.0%, 40.3%, 43.0%, 60.9% (1.92, 2.15, 4.42). That is 1.5 (women) "
  "to 1.65 (men) per class step, a little under the mode. The odds ratios quoted here until v0.16 were not in the source then cited. "
  "Applied to quarterly screening too.", basis="derived")
P("ongoing_encounters_per_year", G, "all", "all", "all", "all", "pert", 20, 50, 100, "sexual encounters per year", "X", "",
  "Assumed frequency of sex with an ongoing partner (about weekly), used for the risk from ongoing partners and closed groups.", basis="assumed")

# Network model, infections that are not cured by a course of treatment (v0.19). The model's prevalence is
# lam D / (1 + lam D); for these D is the time an infection stays counted in the surveyed, sexually active
# population, taken as (people with the infection) / (new infections a year) from the same national estimates.
_PY = "years an infection is counted in prevalence"
for _k in ("hpv9v", "hpv_other"):
    P("prevalent_years_per_infection", G, _k, "all", "all", "all", "pert", 1.0, 2.0, 3.5, _PY, "C", "lewis2021_hpv_incidence;giuliano2011_him",
      "DERIVED. Upper end: Lewis 2021 estimate 42.5 million people with a disease-associated HPV type and 13.0 million acquiring one in 2018 "
      "(ages 15-59), i.e. 3.3 years of prevalence per incident infection, for infection with any of a group of types. Lower end: single-type "
      "infections last a median 7.5 months (any type) to 12.2 months (HPV-16) in men (Giuliano 2011, HIM cohort), a mean of 0.9-1.5 years if "
      "clearance is exponential. The model's 'infection' is carrying any type of the group, so it sits between. Genital data; applied to anal "
      "and oral infection too. Treatment and testing do not shorten it.", basis="derived")
P("prevalent_years_per_infection", G, "hsv2", "all", "all", "all", "pert", 27, 32.5, 39, _PY, "C", "spicknall2021_hsv;kreisel2021_sti",
  "DERIVED from Spicknall 2021's estimates, as tabulated in the CDC overview of the 2018 estimates (Kreisel 2021, Tables 2 and 3; Spicknall 2021 "
  "itself has no open copy): 18.6 million (quartiles 18.1-19.0 million) prevalent and 572,000 (479,000-673,000) incident HSV-2 infections "
  "among people aged 15-49 in 2018, i.e. 32.5 (27.6-38.8) years. The incidence estimate is itself modelled from NHANES seroprevalence by age, so this is close to the "
  "length of the surveyed age range. HSV-2 is lifelong; an infection leaves the surveyed population when the person ages out.", basis="derived")
for _era, _lo, _mo, _hi, _src, _txt in [
        ("1996", 12, 15, 19, "karon1996_hiv_prevalence;hall2008_hiv_incidence",
         "650,000-900,000 people living with HIV in 1992 (Karon 1996) and about 49,000 new infections a year in the early 1990s, 58,000 in the "
         "late 1990s (Hall 2008, back-calculation): 11-18 years, about 15 at the middle of both"),
        ("2006", 16, 20, 24, "hall2008_hiv_incidence;cdc_hiv_2006_npr",
         "56,300 new infections in 2006 (Hall 2008) and about 1.1 million people living with HIV (CDC, 2006): 20 years"),
        ("2016", 23, 28, 33, "li2019_hiv_continuum",
         "1,104,900 people living with HIV and 38,700 transmissions in 2016 (Li 2019, Table): 28.6 years. For MSM including those who inject "
         "drugs, 699,000 and 30,400: 23 years"),
        ("2026", 30, 37, 43, "kff_hiv_basics;cdc_hiv_facts_2022",
         "1.2 million people living with HIV and 31,800 new infections in 2022: 37.7 years. Extrapolated from 2022 to 2026")]:
    P("prevalent_years_per_infection", G, "hiv", _era, "all", "all", "pert", _lo, _mo, _hi, _PY, "C", _src,
      f"DERIVED: {_txt}. People with HIV now live for decades, and prevalence was built by the higher incidence of earlier years, so the "
      "ratio keeps the model's incidence in line with CDC's estimate when prevalence is matched.", basis="derived")
P("hiv_diagnosed_unsuppressed_share", G, "hiv", "1996", "all", "all", "pert", 0.8, 0.93, 1.0, "share of people with diagnosed HIV who are not virally suppressed", "X", "",
  "Assumed for 1996: combination treatment, the first that suppressed the virus for long, was licensed that year and few people were on it yet; no estimate retrieved.", basis="assumed")
P("hiv_diagnosed_unsuppressed_share", G, "hiv", "2006", "all", "all", "pert", 0.5, 0.65, 0.8, "share of people with diagnosed HIV who are not virally suppressed", "X", "",
  "Assumed for 2006, before treatment was recommended for everyone with HIV; no estimate retrieved.", basis="assumed")
P("hiv_diagnosed_unsuppressed_share", G, "hiv", "2016", "all", "all", "pert", 0.33, 0.40, 0.47, "share of people with diagnosed HIV who are not virally suppressed", "B", "li2019_hiv_continuum",
  "DERIVED from Li 2019 (Table, 2016): aware and not in care 22.6% of people with HIV, in care but not suppressed 11.3%, suppressed 51.2%; "
  "(22.6 + 11.3) / (22.6 + 11.3 + 51.2) = 40%.", basis="derived")
P("hiv_diagnosed_unsuppressed_share", G, "hiv", "2026", "all", "all", "pert", 0.28, 0.345, 0.42, "share of people with diagnosed HIV who are not virally suppressed", "C", "kff_hiv_basics",
  "DERIVED: in 2022, 13% of people with HIV were unaware and 57% of all people with HIV were virally suppressed (CDC figures as summarised "
  "by KFF), so 57 / 87 = 65.5% of the diagnosed were suppressed. Extrapolated from 2022 to 2026.", basis="extrapolated")
# Share of people on HIV treatment who are suppressed (v0.47). No table gives it, so it is worked out from CDC's two systems for
# 2024. They differ in who is in the denominator and in how a missing viral load counts. In the Medical Monitoring Project
# someone with no medical record counts as neither prescribed treatment nor suppressed.
_MMP_PRESCRIBED, _MMP_TAKING, _MMP_LATEST, _MMP_SUSTAINED = 79.6, 95.4, 62.4, 58.7         # % of people with diagnosed HIV: Tables 4, 8a and 3
_NHSS_SUPPRESSED, _NHSS_ANY_TEST, _NHSS_VL_TEST = 756523, 849766, 821340                    # people: Table 4a, Total
_ON_ART = [round(x, 2) for x in (_MMP_SUSTAINED / _MMP_TAKING, (_MMP_LATEST / _MMP_PRESCRIBED + _NHSS_SUPPRESSED / _NHSS_ANY_TEST) / 2,
                                 _NHSS_SUPPRESSED / _NHSS_VL_TEST)]
P("hiv_on_treatment_suppressed_share", G, "hiv", "2026", "all", "all", "pert", *_ON_ART, "share of people on HIV treatment who are virally suppressed", "C",
  "cdc_mmp_2024;cdc_mmp_2024_tables;cdc_nhss_care_2024;cdc_nhss_care_2024_tables",
  f"DERIVED and provisional: no source gives this share directly. All figures are CDC's for 2024, people with diagnosed HIV. Mode {_ON_ART[1]}: midway between two "
  f"ratios. Medical Monitoring Project, {_MMP_LATEST}% suppressed at the latest test / {_MMP_PRESCRIBED}% prescribed treatment, both from medical records = "
  f"{_MMP_LATEST / _MMP_PRESCRIBED:.0%} (Tables 3 and 4). National HIV Surveillance System, {_NHSS_SUPPRESSED:,} suppressed / {_NHSS_ANY_TEST:,} with a CD4 or viral load test = "
  f"{_NHSS_SUPPRESSED / _NHSS_ANY_TEST:.0%} (Table 4a), which is people in care, not on treatment. Low {_ON_ART[0]}: {_MMP_SUSTAINED}% suppressed at every test in the year / {_MMP_TAKING}% who say "
  "they take treatment (Tables 3 and 8a); a missing viral load or record counts as not suppressed, so this is a floor. "
  f"High {_ON_ART[2]}: suppressed among the {_NHSS_VL_TEST:,} with a viral load test. The ends are the lowest and highest readings of these tables. Check: Li 2019 has 82% of people in care "
  "in 2016, from CDC's transmission model. Read only by the scenario model, for a partner said to be on treatment whose suppression is not known.", basis="derived")
P("hiv_unsuppressed_relative_transmission", G, "hiv", "all", "all", "all", "pert", 0.5, 0.73, 1.0,
  "transmissions per person-year, diagnosed and unsuppressed relative to undiagnosed", "C", "li2019_hiv_continuum",
  "DERIVED from Li 2019 (Table, 2016; a model fitted to surveillance and NHBS behaviour): people unaware of their infection (164,000) generated "
  "14,500 transmissions, 8.8 per 100 person-years; people diagnosed but not suppressed (375,000) generated 24,200, 6.5 per 100. Ratio 0.73. "
  "It includes behaviour after diagnosis as well as infectiousness. Used only for who sustains HIV in the population; a person who has a "
  "sexual-health conversation is still assumed not to have sex with a partner known to have HIV (project scenario).", basis="derived")
P("hiv_years_to_diagnosis_unscreened", G, "hiv", "all", "all", "all", "pert", 3.0, 4.3, 8.0, "years from infection to diagnosis without routine testing", "C", "dailey2017_hiv_delay",
  "DERIVED from Dailey 2017: among people diagnosed in 2015 the median time from infection to diagnosis was 3.0 years (interquartile range "
  "0.7-7.8), a mean of 4.3 years if delays are exponential. That is across everyone diagnosed, including people who test often, so the lower "
  "bound is the median itself and the range leans upward. Used only relative to the testing intervals of people who screen: it spreads each "
  "draw's undiagnosed fraction across the model's testing behaviours.", basis="derived")
P("hiv_test_window_days", G, "hiv", "all", "all", "all", "lognormal", 7.5, 17.8, 42.4, "days after infection before a laboratory antigen/antibody test turns positive", "B", "delaney2017_hiv_window",
  "Delaney 2017, Table 3: window period for laboratory antigen/antibody tests, median 17.8 days (interquartile range 13.0-23.6), 99th percentile "
  "44.3, estimated from seroconversion panels plus a simulated eclipse period. A lognormal fitted to the median and interquartile range "
  "(sigma 0.44) gives 7.5 and 42.4 days at the 2.5th and 97.5th percentiles and 50 at the 99th, a little above the paper's. Until v0.20 this "
  "was a PERT 10/18/44 with an assumed mode. Used for the risk from a partner who tested negative some days ago.", basis="derived")

# ---------------------------------------------------------------------------
# 9. Network validation targets (v0.13): data/validation_targets.csv. Cohort and survey results
#    broken down by number of partners. Not parameters: nothing here is sampled or fitted except
#    that hazard-ratio gradients weight the assortativity draws. Partner bands are counts over
#    `recall_months`; an empty band is the whole cohort. How each cohort is modelled (pool, era,
#    screening) is in data/network.yaml.
# ---------------------------------------------------------------------------
TARGET_COLS = ["cohort", "measure", "pathogen", "site", "sex", "partners_low", "partners_high", "recall_months",
               "value", "low", "high", "source", "notes"]
TARGETS = []


# Share of men who test for STIs whose tests include a rectal or a throat swab (v0.23). The network model's population testing
# shortens rectal and pharyngeal infections only for this share; a cohort's own protocol (PrEPX, the DoxyPEP trial, Health in
# Men) is applied in full.
_AMIS = ("DERIVED from the American Men's Internet Survey 2017 (10,049 sexually active MSM; Table 1): {who}. Of men who "
         "reported an extragenital test, 82% gave a rectal swab and 87% a throat swab, so each site is taken as 0.85 of that. "
         "An internet sample; specimen type is self-reported, and a man tested several times counts if any test included a swab.")
for pid, v06, v16, v26, who in [      # 1996 takes the 2006 values
        ("swab_share_routine", (0.02, 0.10, 0.25), (0.20, 0.30, 0.40), (0.25, 0.40, 0.60),
         "among HIV-negative men not on PrEP, 41.5% reported an STI test in the past 12 months and 14.7% an extragenital one, 0.35 of those tested"),
        ("swab_share_prep_care", None, (0.45, 0.57, 0.70), (0.50, 0.70, 0.90),
         "among men who used PrEP in the past 12 months, 86.5% reported an STI test and 58.1% an extragenital one, 0.67 of those tested")]:
    if v06:      # nobody was in PrEP-style care in 2006 (quarterly_share is 0), so that row would never be read
        for _era in ("1996", "2006"):
            P(pid, G, "all", _era, "msm", "all", "pert", *v06, "share of men who test", "X", "", basis="assumed", notes=
              "Assumed: rectal and throat swabs were uncommon outside specialist clinics before the late 2000s. No measurement was found for this era.")
    P(pid, G, "all", "2016", "msm", "all", "pert", *v16, "share of men who test", "C", "devoux2019_amis", basis="derived", notes=_AMIS.format(who=who))
    P(pid, G, "all", "2026", "msm", "all", "pert", *v26, "share of men who test", "X", "devoux2019_amis", basis="extrapolated", notes=
      "Extrapolated upwards from the 2017 survey value: three-site testing has spread with PrEP care. No later measurement was looked for.")


def T(cohort, measure, pathogen, site, value, low="", high="", band=("", ""), recall="", sex="", source="", notes=""):
    TARGETS.append(dict(cohort=cohort, measure=measure, pathogen=pathogen, site=site, sex=sex, partners_low=band[0],
                        partners_high=band[1], recall_months=recall, value=value, low=low, high=high, source=source, notes=notes))


# PrEPX (Melbourne, 2016-18): 2,981 MSM on PrEP, 3,185 person-years, tested about quarterly. Table 2 and Table 3.
_S = "traeger2019_prepx"
for k, site, v, lo, hi in [("chlamydia", "rectal", 34.3, 32.3, 36.3), ("chlamydia", "urethral", 12.0, 10.8, 13.2),
                           ("chlamydia", "pharyngeal", 4.0, 3.3, 4.7), ("gonorrhea", "rectal", 22.6, 21.0, 24.3),
                           ("gonorrhea", "urethral", 7.3, 6.4, 8.3), ("gonorrhea", "pharyngeal", 19.7, 18.3, 21.3),
                           ("syphilis", "any", 8.0, 7.1, 9.0)]:
    T("prepx", "incidence_per_100py", k, site, v, lo, hi, source=_S, notes="Diagnoses per 100 person-years (Table 2).")
for band, v in [((1, 5), 45.3), ((6, 10), 25.3), ((11, 20), 17.6), ((21, 50), 9.5), ((51, ""), 2.4)]:
    T("prepx", "cohort_share", "", "", v, band=band, recall=6, source=_S, notes="Casual anal sex partners in the last 6 months, % of participants (Table 3).")
for band, v, lo, hi in [((6, 10), 1.54, 1.31, 1.82), ((11, 20), 2.19, 1.85, 2.58), ((21, 50), 2.32, 1.88, 2.86), ((51, ""), 2.47, 1.72, 3.55)]:
    T("prepx", "hazard_ratio", "chlamydia;gonorrhea;syphilis", "any", v, lo, hi, band=band, recall=6, source=_S,
      notes="Unadjusted hazard ratio for any STI vs 1-5 casual anal partners in the last 6 months (Table 3).")

# PrEPX: infections diagnosed at the enrolment visit (Table 1, n = 2,981). Not a test: most men were tested less often before enrolling
# than the cohort's quarterly schedule, so prevalence at enrolment is above what the model gives for that schedule. Prevalence divided
# by the diagnosis rate bounds how long an infection lasted (network appendix, Table A5.3).
for k, site, n in [("chlamydia", "rectal", 185), ("chlamydia", "urethral", 65), ("chlamydia", "pharyngeal", 16),
                   ("gonorrhea", "rectal", 100), ("gonorrhea", "urethral", 17), ("gonorrhea", "pharyngeal", 111)]:
    v = n / 2981
    half = 1.96 * (v * (1 - v) / 2981) ** 0.5
    T("prepx", "enrolment_prevalence_pct", k, site, round(100 * v, 2), round(100 * (v - half), 2), round(100 * (v + half), 2), source=_S,
      notes=f"{n} of 2,981 diagnosed at the enrolment visit (Table 1). Context, not a test: see the comment in build_dataset.py.")

# Health in Men (Sydney, 2001-07): 1,427 HIV-negative gay men; yearly NAAT screening plus self-reported diagnoses between visits.
# The paper gives each partner band's rate without an interval, but intervals for the hazard ratios between bands. Those depend on
# the number of cases in each band (the variance of a log hazard ratio is about 1/a + 1/b), and cases = rate x person-years, with
# the same person-years for all four infections. One set of five person-years reproduces all 15 published intervals to within 1%
# (tests/test_model.py), and its cases add up to fewer than each whole-cohort total, as they should (men without casual partners are
# in no band). The interval of each rate is then the exact Poisson one for that many cases (v0.37).
HIM_PERSON_YEARS = (182, 686, 454, 790, 179)        # 1, 2-5, 6-10, 11-50, 51+ casual partners in the last 6 months
# published 95% intervals of the unadjusted hazard ratios (Tables 2-5): (reference band, {band: (low, high)}). Table 3 prints 1 partner
# as the reference, but its ratios are the rates divided by the rate at 2-5 partners, so that is the reference used here.
HIM_HAZARD_RATIOS = {
    ("gonorrhea", "urethral"): (1, {2: (0.98, 3.46), 3: (1.33, 3.97), 4: (1.10, 4.95)}),
    ("chlamydia", "urethral"): (1, {0: (0.34, 1.55), 2: (0.92, 2.22), 3: (1.25, 2.63), 4: (1.69, 4.43)}),
    ("gonorrhea", "rectal"): (0, {1: (0.17, 1.47), 2: (0.56, 4.01), 3: (0.71, 4.58), 4: (0.39, 4.18)}),
    ("chlamydia", "rectal"): (0, {1: (0.54, 4.51), 2: (0.98, 8.00), 3: (1.26, 9.59), 4: (1.95, 16.59)})}


def poisson_interval(cases, person_years):
    """Exact 95% interval of a rate per 100 person-years, for a (possibly fractional) number of cases."""
    low = chi2.ppf(0.025, 2 * cases) / 2 if cases > 0 else 0.0
    return tuple(round(100 * x / person_years, 2) for x in (low, chi2.ppf(0.975, 2 * cases + 2) / 2))


_S = "jin2007_him"
for k, site, overall, bands in [
        ("gonorrhea", "urethral", (3.49, 2.86, 4.21), (0.00, 2.56, 4.68, 6.03, 6.10)),
        ("chlamydia", "urethral", (7.43, 6.52, 8.43), (4.39, 5.96, 8.50, 10.90, 15.95)),
        ("gonorrhea", "rectal", (2.96, 2.38, 3.62), (2.77, 1.42, 4.22, 4.98, 3.32)),
        ("chlamydia", "rectal", (4.98, 4.23, 5.82), (2.19, 3.40, 6.00, 7.47, 11.80))]:
    T("him", "incidence_per_100py", k, site, *overall, source=_S, notes="Combined interval and study-visit diagnoses per 100 person-years, whole cohort (Table 1).")
    for band, v, py in zip([(1, 1), (2, 5), (6, 10), (11, 50), (51, "")], bands, HIM_PERSON_YEARS):
        T("him", "incidence_per_100py", k, site, v, *poisson_interval(v * py / 100, py), band=band, recall=6, source=_S,
          notes=f"By casual partners in the past 6 months (Tables 2-5). Interval DERIVED: about {v * py / 100:.0f} cases in {py} person-years, "
                "worked out from the published hazard-ratio intervals (see HIM_PERSON_YEARS in build_dataset.py).")

# Health in Men, first test (2003, n=1,210): the cohort's own prevalence. The network model is re-calibrated to these for the comparison
# with this cohort (measure local_prevalence_pct), so that a Sydney cohort of 2001-07 is not judged against US prevalence of 2017.
for k, site, v, lo, hi in [("gonorrhea", "urethral", 0.33, 0.09, 0.85), ("gonorrhea", "rectal", 0.91, 0.46, 1.63),
                           ("chlamydia", "urethral", 0.92, 0.46, 1.64), ("chlamydia", "rectal", 4.36, 3.27, 5.68)]:
    T("him", "local_prevalence_pct", k, site, v, lo, hi, source=_S, notes="Prevalence at the first study test (Baseline findings). Used to calibrate the model for this cohort, not as a test.")

# ExGen (Seattle, 2016-18): 140 MSM at high risk, weekly self-collected swabs for up to 48 weeks, tested at the end: every infection is
# counted, whether or not it would have been diagnosed. Entry required an STI in the past year, drug use or many partners.
for k, site, v, lo, hi, _S in [("gonorrhea", "rectal", 30.3, 19.6, 47.0, "barbee2022_rectal_exgen"), ("chlamydia", "rectal", 46.8, 32.8, 66.3, "barbee2022_rectal_exgen"),
                               ("gonorrhea", "pharyngeal", 31.7, 20.7, 48.6, "barbee2021_pharyngeal_gc")]:
    T("exgen", "infections_per_100py", k, site, v, lo, hi, source=_S, notes="New infections per 100 person-years (two or more consecutive positive weekly swabs).")
for band in [(1, 4), (4, 6), (6, 12), (12, "")]:
    T("exgen", "cohort_share", "", "", 25.0, band=band, recall=2, source="barbee2022_rectal_exgen",
      notes="Quartile bands built from the reported median 6 (IQR 4-12) sexual partners in the past 2 months (Table 1).")

# NHBS 2014 (20 US cities, venue-recruited MSM, n=9,640): diagnoses in the past 12 months as the men reported them (Table 9). The same
# population as the model's chlamydia and gonorrhea prevalence targets, so this checks the step from prevalence to incidence.
for k, n in [("chlamydia", 512), ("gonorrhea", 689)]:
    v = 100 * n / 9640
    half = 196 * (v / 100 * (1 - v / 100) / 9640) ** 0.5
    T("nhbs_2014", "diagnosed_past_year_pct", k, "any", round(v, 1), round(v - half, 1), round(v + half, 1), source="nhbs_msm_2014",
      notes=f"{n} of 9,640 men reported a diagnosis in the past 12 months (Table 9). Self-reported: at one Los Angeles clinic, 51% of men "
            "with chlamydia and 56% of men with gonorrhea in the past year reported it as such, and 16% of men whose infection was older "
            "did (Cunningham 2017).")

# NHBS 2017 (5 cities, 2,075 venue-recruited MSM swabbed): rectal and pharyngeal prevalence by whether the man reported an STD test in
# the previous 12 months (1,371 tested, 698 not). The overall prevalence is what the 2016 MSM rows are calibrated to; the split by
# testing is not used anywhere, so the ratio tests how much the model lets testing lower prevalence.
for k, site, (a, alo, ahi), (b, blo, bhi) in [("chlamydia", "rectal", (7.1, 5.7, 8.5), (7.8, 5.8, 9.8)), ("gonorrhea", "rectal", (4.2, 3.1, 5.3), (5.0, 3.4, 6.6)),
                                              ("chlamydia", "pharyngeal", (1.2, 0.6, 1.7), (1.7, 0.8, 2.7)), ("gonorrhea", "pharyngeal", (4.5, 3.4, 5.6), (4.7, 3.2, 6.3))]:
    se = math.hypot((ahi - alo) / 3.92 / a, (bhi - blo) / 3.92 / b)      # of the log ratio, from the two reported intervals
    r = a / b
    T("nhbs_2017", "tested_prevalence_ratio", k, site, round(r, 2), round(r * math.exp(-1.96 * se), 2), round(r * math.exp(1.96 * se), 2),
      source="mmwr2019_extragenital_nhbs",
      notes=f"Prevalence among men tested for an STD in the previous 12 months, {a}% ({alo}-{ahi}), divided by that among men not tested, "
            f"{b}% ({blo}-{bhi}) (Table). Interval derived from the two reported intervals.")

# DoxyPEP trial (San Francisco and Seattle, 2020-22), standard-care arm of the PrEP cohort: 107 people, 257 quarterly visits.
_S = "luetkemeyer2023"
for k, v, lo, hi, n in [("gonorrhea", 20.2, 15.8, 25.6, 52), ("chlamydia", 12.1, 8.6, 16.6, 31), ("syphilis", 2.7, 1.3, 5.5, 7)]:
    T("doxypep_soc", "quarterly_share", k, "any", v, lo, hi, source=_S,
      notes=f"{n} of 257 quarterly visits with a diagnosis at any site. Interval: Wilson binomial computed here, ignoring repeat visits by one person.")
for band in [(1, 5), (5, 10), (10, 16.5), (16.5, "")]:
    T("doxypep_soc", "cohort_share", "", "", 25.0, band=band, recall=3, source=_S,
      notes="Quartile bands built from the reported median 10 (IQR 5-16.5) sexual partners in the past 3 months, standard-care PrEP arm (Table 1).")

# CDC's estimates of new infections in 2018, ages 15-39, per 100 people a year (Kreisel 2021 Table 3). A model's output, not an observation,
# and it shares the clearance times this dataset uses: a check that the heterosexual system's level is consistent with it, not a test.
for k, sex, v, q25, q75 in [("chlamydia", "f", 4343, 4126, 4570), ("chlamydia", "m", 2903, 2584, 3260),
                            ("gonorrhea", "f", 1574, 1397, 1775), ("gonorrhea", "m", 1248, 1107, 1426)]:
    half = 1.96 * (q75 - q25) / 1.349                    # 95% half-width from the quartiles, as if normal
    T("cdc_2018", "population_infections_per_100py", k, "genital", round(v / 1000, 2), round((v - half) / 1000, 2), round((v + half) / 1000, 2), sex=sex,
      source="kreisel2021_ctng", notes=f"CDC's modelled estimate: {v:,} new infections per 100,000 (25th-75th percentile {q25:,}-{q75:,}); the interval "
      "here is the 95% range those quartiles imply. Everyone aged 15-39, sexually active or not, men who have sex with men included.")
# The same for trichomoniasis (Lewis 2021 Table 3, ages 15-24 and 25-39 added; people from Table 1). It rests on the same few clearance data as the model's own durations.
for sex, (a1, a2), people in [("f", ((520, 411, 644), (1471, 1196, 1773)), 21_025.717 + 33_171.851), ("m", ((568, 411, 771), (1124, 839, 1469)), 22_076.120 + 33_757.505)]:
    v, iqr = a1[0] + a2[0], math.hypot(a1[2] - a1[1], a2[2] - a2[1])
    half = 1.96 * iqr / 1.349
    T("cdc_2018", "population_infections_per_100py", "trichomoniasis", "genital", round(100 * v / people, 2), round(100 * (v - half) / people, 2), round(100 * (v + half) / people, 2), sex=sex,
      source="lewis2021_tv", notes=f"CDC's modelled estimate: {v:,} thousand new infections in {people / 1000:.1f} million people aged 15-39, two age groups added; the interval is the 95% range their quartiles imply, "
      "taking the two as independent. Everyone in the age range, sexually active or not.")

# NHANES 2007-2012 (US, ages 14-39, urine NAAT), both sexes, among people who have ever had sex.
_S = "torrone2014_ct_nhanes"
T("nhanes_2007_2012", "prevalence_pct", "chlamydia", "genital", 1.4, 1.1, 1.7, band=(1, 1), recall=12, sex="both", source=_S, notes="One sex partner in the last year (n=3,727).")
T("nhanes_2007_2012", "prevalence_pct", "chlamydia", "genital", 3.2, 2.2, 4.2, band=(2, ""), recall=12, sex="both", source=_S, notes="Two or more sex partners in the last year (n=1,686).")

# NHANES 2013-2016 (US, ages 14-59, urine NAAT): trichomoniasis in women by partners in the past year (Flagg 2019 Table 2).
# A test of the heterosexual gradient for trichomoniasis, which until v0.35 had none. The criterion for counting it, set
# before the model's value was computed: a national probability sample, a nucleic-acid test, and partners counted over a
# stated period, so the bands can be mapped onto the model's activity classes. The same table's bands by LIFETIME partners
# (0-2 0.63%, 3-5 1.97%, 6+ 3.28%) are not entered: trichomoniasis clears, so a prevalent infection reflects recent partners,
# and the model has no counterpart for a lifetime count of a clearing infection (the measure used for HSV-2 serology assumes
# the infection lasts).
_S = "flagg2019"
T("nhanes_2013_2016", "prevalence_pct", "trichomoniasis", "genital", 1.44, 1.05, 1.97, band=(0, 1), recall=12, sex="f", source=_S,
  notes="Women reporting 0-1 sex partners in the past 12 months (n=3,381; Table 2).")
T("nhanes_2013_2016", "prevalence_pct", "trichomoniasis", "genital", 6.39, 4.33, 9.34, band=(2, ""), recall=12, sex="f", source=_S,
  notes="Women reporting 2 or more sex partners in the past 12 months (n=542; Table 2). The paper's prevalence ratio of 4.43 (3.04-6.47) is the ratio of these two crude figures.")

# Natsal-3 (Britain, 2010-12, ages 16-44, urine NAAT), Table 2.
_S = "sonnenberg2013_natsal3"
for sex, vals in [("f", [((0, 1), 1.1, 0.7, 1.6), ((2, 2), 3.2, 1.7, 5.7), ((3, ""), 3.7, 2.1, 6.3)]),
                  ("m", [((0, 1), 0.6, 0.4, 1.1), ((2, 2), 0.7, 0.2, 2.3), ((3, ""), 4.0, 2.2, 6.9)])]:
    for band, v, lo, hi in vals:
        T("natsal3", "prevalence_pct", "chlamydia", "genital", v, lo, hi, band=band, recall=12, sex=sex, source=_S,
          notes="By number of sexual partners in the past year (Table 2). Britain, not the US.")

# Heterosexual cohorts with chlamydia incidence by new partners (v0.29). The model's counterpart of each group is the mix of its
# activity classes that would report that count over the recall period (Equilibrium.reported), compared with the group reporting none.
_W = ("Unadjusted rate ratio for incident chlamydia, {n} since the last three-monthly questionnaire vs none: {a} vs 2.4 per 100 "
      "person-years (Table 1). Australian women aged 16-25 recruited in primary care; 47 incident infections in 1,056 person-years.")
T("walker2012", "incidence_ratio", "chlamydia", "genital", 3.2, 1.6, 6.8, band=(1, 1), recall=3, sex="f", source="walker2012_ct_incidence", notes=_W.format(n="one new partner", a="8.1"))
T("walker2012", "incidence_ratio", "chlamydia", "genital", 4.8, 2.4, 9.8, band=(2, ""), recall=3, sex="f", source="walker2012_ct_incidence", notes=_W.format(n="two or more new partners", a="14.3"))
T("aghaizu2014", "incidence_ratio", "chlamydia", "genital", 5.4, 2.4, 12.0, band=(1, ""), recall=12, sex="f", source="aghaizu2014_ct_incidence",
  notes="Relative risk of incident chlamydia, a new partner during 12 months of follow-up vs none: 35 of 435 vs 7 of 471 women positive at one "
        "repeat test a median of 16 months after recruitment (Table 2). Female students in London, 2004-06, aged 16-27.")

# NHANES 2005-08 (Xu 2010, Table): HSV-2 seroprevalence by lifetime sex partners, ages 14-49, people who have had sex (v0.31).
_X = "HSV-2 seroprevalence, NHANES 2005-08, ages 14-49, by number of lifetime sex partners, among people who had ever had sex (Table).{x}"
for sex, vals in [("f", [((1, 1), 5.4, 3.3, 8.8), ((2, 4), 18.8, 16.3, 21.5), ((5, 9), 21.8, 17.6, 26.7), ((10, ""), 37.1, 33.6, 40.8)]),
                  ("m", [((1, 1), 1.7, 0.7, 4.2), ((2, 4), 7.3, 5.3, 9.8), ((5, 9), 10.1, 7.6, 13.4), ((10, ""), 19.1, 15.2, 23.6)])]:
    for band, v, lo, hi in vals:
        T("nhanes_2005_2008", "lifetime_prevalence_pct", "hsv2", "any", v, lo, hi, band=band, sex=sex, source="xu_mmwr_2010",
          notes=_X.format(x=" Relative standard error above 30%." if v == 1.7 else ""))

# EXPLORE (six US cities, 1999-2003): 4,295 HIV-negative MSM seen every six months (v0.31). HIV: Koblin 2006, Table 1; HSV-2: Brown 2006, Table 1.
_K, _B = "koblin2006_explore", "brown2006_explore"
for band, v, lo, hi, n in [((2, 3), 1.58, 0.89, 2.81, 19), ((4, 9), 2.84, 1.72, 4.69, 73), ((10, ""), 5.23, 3.26, 8.40, 162)]:
    T("explore", "incidence_ratio", "hiv", "any", v, lo, hi, band=band, recall=6, source=_K,
      notes=f"Unadjusted hazard ratio for HIV infection vs none or one male partner in the last six months (5 infections); {n} infections (counts by partner number at baseline). "
            "Partners of any kind, main partners included. Adjusted for drug use, unprotected sex by partner's status and others: 1.58 for four to nine, 1.81 for ten or more.")
T("explore", "incidence_ratio", "hsv2", "any", 1.7, 1.3, 2.4, band=(6, ""), recall=6, source=_B,
  notes="Unadjusted hazard ratio for HSV-2 infection, six or more male partners in the last six months vs five or fewer: 94 infections in 4,077 person-years vs 66 in 4,658. Adjusted: 1.5 (1.1-2.1).")
T("explore", "incidence_per_100py", "hiv", "any", 2.1, 1.9, 2.4, source=_K, notes="Overall incidence. Men in a monogamous relationship of two years or more with an HIV-negative man were excluded.")
T("explore", "incidence_per_100py", "hsv2", "any", 1.9, 1.6, 2.2, source=_B, notes="Overall incidence among the men HSV-2 seronegative at enrolment (20.3% were seropositive). 167 infections.")
for band, n in [((0, 1), 324), ((2, 3), 714), ((4, 9), 1329), ((10, ""), 1743)]:
    T("explore", "cohort_share", "", "", round(100 * n / 4110, 1), band=band, recall=6, source=_K, notes=f"Share of men at baseline with this many male partners in the last six months: {n} of 4,110 (Table 1).")

# Natsal-3, Table 4: high-risk HPV in urine by partners in the past year (v0.19).
for sex, vals in [("f", [((0, 1), 12.1, 10.6, 13.7), ((2, 2), 26.1, 20.3, 32.9), ((3, ""), 41.2, 35.1, 47.7)]),
                  ("m", [((0, 1), 8.0, 6.1, 10.5), ((2, 2), 8.3, 5.2, 13.0), ((3, ""), 11.1, 7.6, 15.9)])]:
    for band, v, lo, hi in vals:
        T("natsal3", "prevalence_pct", "hpv9v;hpv_other", "genital", v, lo, hi, band=band, recall=12, sex=sex, source=_S,
          notes="High-risk HPV detected in urine, by number of sexual partners in the past year (Table 4). Britain, not the US; the "
                "type list differs slightly from the model's (no types 6 and 11), and urine detects less than a genital swab in men. "
                "Compare the gradient across partner bands, not the level.")

# ---- The fair test (docs/fair_test.md): cohorts and surveys the network model had not seen (v0.41). Every figure below was
# entered from the papers on 18 December 2026, before the model's value for any of them was computed, and the model
# (dataset v0.40, git tag fair-test-frozen) does not change in response to them. The cohorts carry `fair_test: true` in
# network.yaml, which keeps them out of the standing tally; the network appendix reports them on their own (section A8).
FAIR = "Fair test (docs/fair_test.md), entered before any comparison. "


def binomial_interval(k, n):
    """Exact (Clopper-Pearson) 95% interval of a share, in %."""
    return (round(100 * (beta.ppf(0.025, k, n - k + 1) if k else 0.0), 2), round(100 * beta.ppf(0.975, k + 1, n - k), 2))


def combined(parts):
    """A survey's bands merged into one: [(n, value, low, high), ...] -> (value, low, high), weighted by sample size, with the
    variance from each band's reported 95% interval. Used for the people with no partner and with one partner in the past
    year, whom the model has in one activity class."""
    n = sum(x[0] for x in parts)
    v = sum(x[0] * x[1] for x in parts) / n
    se = math.sqrt(sum((x[0] / n * (x[3] - x[2]) / 3.92) ** 2 for x in parts))
    return round(v, 1), round(v - 1.96 * se, 1), round(v + 1.96 * se, 1)


# Natsal-2 (Britain, 1999-2001; urine LCR, ages 18-44), Fenton 2001, Tables 2 and 3: C trachomatis by number of sexual partners in
# the past year. Unweighted bases 1034 / 291 / 95 men and 1671 / 265 / 56 women; 2.2% of 1,474 men and 1.5% of 2,055 women overall.
_S = "fenton2001_natsal2"
for sex, vals in [("m", [((0, 1), 1.1, 0.6, 2.1), ((2, 4), 4.3, 2.2, 8.1), ((5, ""), 8.7, 3.4, 20.6)]),
                  ("f", [((0, 1), 0.9, 0.6, 1.5), ((2, 4), 4.4, 2.6, 7.5), ((5, ""), 4.7, 1.7, 12.3)])]:
    for band, v, lo, hi in vals:
        T("natsal2", "prevalence_pct", "chlamydia", "genital", v, lo, hi, band=band, recall=12, sex=sex, source=_S,
          notes=FAIR + "By number of sexual partners in the past year (Tables 2 and 3). Britain, not the US, so the level is context; "
                       "the ratios between bands are the test.")

# NHANES 2003-06, women (Hariri 2011, Table 1): high-risk HPV (23 types, Linear Array on self-collected cervicovaginal swabs) by
# sex partners in the past 12 months, ages 18-59. Bands 0 and 1 are merged (see `combined`).
_S = "hariri2011_hpv_nhanes"
_HARIRI = [((0, 1), *combined([(308, 24.0, 18.6, 30.4), (2007, 27.1, 24.4, 30.1)])), ((2, 2), 49.4, 41.9, 56.9), ((3, ""), 54.1, 47.2, 60.8)]
for band, v, lo, hi in _HARIRI:
    T("nhanes_2003_2006", "prevalence_pct", "hpv9v;hpv_other", "genital", v, lo, hi, band=band, recall=12, sex="f", source=_S,
      notes=FAIR + "High-risk HPV by sex partners in the past 12 months (Table 1; n = 308 with none, 2,007 with one, 240 with two, 224 "
                   "with three or more)." + (" Merged here from the bands 0 (24.0%, 18.6-30.4) and 1 (27.1%, 24.4-30.1), weighted by sample size." if band == (0, 1) else "")
                   + " The survey counts 23 types as high-risk and the model's two groups hold 16, so the level is context; the ratios between bands are the test.")

# NHANES 2013-14, men (Gargano 2017, Table 1): high-risk HPV (14 types) on penile swabs by sex partners in the past 12 months, ages 14-59.
_S = "gargano2017_hpv_men"
for band, v, lo, hi in [((0, 1), *combined([(445, 9.6, 6.5, 14.1), (1057, 21.3, 18.6, 24.3)])), ((2, ""), 39.8, 34.8, 44.9)]:
    T("nhanes_2013_2014", "prevalence_pct", "hpv9v;hpv_other", "genital", v, lo, hi, band=band, recall=12, sex="m", source=_S,
      notes=FAIR + "High-risk HPV on penile swabs by sex partners in the past 12 months (Table 1; n = 445 with none, 1,057 with one, 402 "
                   "with two or more)." + (" Merged here from the bands 0 (9.6%, 6.5-14.1) and 1 (21.3%, 18.6-24.3), weighted by sample size." if band == (0, 1) else "")
                   + " The survey's 14 high-risk types are the model's two groups without types 6 and 11, so the level is context; the ratio between bands is the test.")

# AMPrEP (Amsterdam, 2015-18): 367 people starting PrEP (365 MSM, 2 transgender women), tested every 3 months at three sites;
# 681.7 person-years in the first two years (Hoornenborg 2019). The paper states four rates in its text; the others are its
# Table 2's positive tests over the person-years. Pharyngeal chlamydia (29 positive tests) is below the test's 30 and is not entered.
AMPREP_PY = 681.7
_S, _E = "hoornenborg2019_amprep", "vandenelshout2024_amprep"
_AMPREP = [("chlamydia", "rectal", 33.1, None), ("chlamydia", "urethral", None, 75),
           ("gonorrhea", "rectal", 34.1, None), ("gonorrhea", "urethral", None, 64), ("gonorrhea", "pharyngeal", 24.9, None)]
for cohort, extra in (("amprep", []), ("amprep_us", [("syphilis", "any", 12.2, None)])):
    for k, site, rate, tests in _AMPREP + extra:
        cases = tests if rate is None else rate * AMPREP_PY / 100
        v = round(100 * cases / AMPREP_PY, 1)
        T(cohort, "incidence_per_100py", k, site, v, *poisson_interval(cases, AMPREP_PY), source=_S,
          notes=FAIR + ("Diagnoses per 100 person-years in the first two years, as the paper's text gives it. " if tests is None else
                        f"DERIVED: {tests} positive tests (Table 2) in {AMPREP_PY} person-years; positive tests run a few percent above infections. ")
                + f"Interval DERIVED: exact Poisson for about {cases:.0f} events, too narrow where people were infected more than once."
                + (" Compared with a population calibrated to US surveys: shown, not scored." if cohort == "amprep_us" else ""))
    for band in [(1, 6), (6, 12), (12, 25), (25, "")]:
        T(cohort, "cohort_share", "", "", 25.0, band=band, recall=3, source=_E,
          notes=FAIR + "Quartile bands built from the reported median 12 (IQR 6-25) anal sex partners in the past 3 months at enrolment (Table 1).")
# AMPrEP at enrolment (van den Elshout 2024, Table 1). The fair test's rules, written before the papers were read, have a cohort
# outside the US calibrated to its own prevalence at enrolment, as Health in Men is. People starting PrEP carry more than their
# community does, so this should put the model too high (docs/fair_test.md says so before the comparison); `amprep_us` is the
# same cohort against US calibration.
for k, site, n, missing in [("chlamydia", "rectal", 24, 13), ("chlamydia", "urethral", 14, 11), ("chlamydia", "pharyngeal", 8, 13),
                            ("gonorrhea", "rectal", 24, 12), ("gonorrhea", "urethral", 3, 11), ("gonorrhea", "pharyngeal", 18, 12)]:
    T("amprep", "local_prevalence_pct", k, site, round(100 * n / (367 - missing), 2), *binomial_interval(n, 367 - missing), source=_E,
      notes=FAIR + f"{n} of {367 - missing} diagnosed at PrEP initiation (Table 1). Used to calibrate the model for this cohort, not as a test. Interval: exact binomial, computed here.")


# ---- Two more studies for the fair test, supplied after the first twelve rows were reported (v0.42). How each is compared was
# written into docs/fair_test.md before these rows were run.
FAIR2 = "Fair test (docs/fair_test.md), second batch, entered before its comparison. "


def rate_ratio_interval(k1, py1, k0, py0):
    """A rate ratio k1/py1 over k0/py0 with its exact 95% interval: given the total, the events in the first group are binomial."""
    low, high = (x / 100 for x in binomial_interval(k1, k1 + k0))
    return tuple(round(x, 2) for x in (k1 / py1 / (k0 / py0), low / (1 - low) * py0 / py1, high / (1 - high) * py0 / py1))


# InvolveMENt, Atlanta 2010-14 (Kelley 2015, Table 1: cases / person-years for black and for white men). The model has no race, so
# the two are pooled. Outcomes with fewer than 30 infections are not entered (urethral gonorrhea 9, syphilis 22).
_K, _S = "kelley2015_involvement", "sullivan2015_involvement"
for k, site, (cb, pb), (cw, pw) in [("hiv", "any", (24, 369.2), (8, 473.9)), ("chlamydia", "urethral", (17, 361.0), (14, 466.0)),
                                    ("chlamydia", "rectal", (34, 313.7), (22, 402.3)), ("gonorrhea", "rectal", (30, 319.3), (15, 407.3))]:
    cases, py = cb + cw, round(pb + pw, 1)
    T("involvement", "incidence_per_100py", k, site, round(100 * cases / py, 2), *poisson_interval(cases, py), source=_K,
      notes=FAIR2 + f"DERIVED by pooling: {cb} cases in {pb} person-years among black men and {cw} in {pw} among white men (Table 1). "
            "Half the cohort is black by design, and their rates are higher. Interval: exact Poisson, computed here.")
for band in [(1, 4), (4, 6), (6, 10), (10, "")]:
    T("involvement", "cohort_share", "", "", 25.0, band=band, recall=12, source=_S,
      notes=FAIR2 + "Quartile bands built from the reported median 6 (quartiles 4 and 10) male sex partners in the previous 12 months at baseline, 558 men (Table 1).")
for k, site, n, d in [("chlamydia", "urethral", 16, 561), ("chlamydia", "rectal", 19, 210), ("gonorrhea", "urethral", 6, 561), ("gonorrhea", "rectal", 11, 210)]:
    T("involvement", "enrolment_prevalence_pct", k, site, round(100 * n / d, 2), *binomial_interval(n, d), source=_S,
      notes=FAIR2 + f"{n} of {d} men positive at the baseline visit (Table 1). Context, not a test. Interval: exact binomial, computed here.")

# The Chlamydia Recall Study, England 2002-05 (Scott LaMontagne 2007, Table 3: women (infections) and rate per 100 person-years by
# new male partners per six months, in each of three settings). Settings are pooled; person-years = infections / rate. The clinic
# group with more than 3 new partners has 5 women, no infection and no rate: its person-years are the other settings' per woman.
_L = "lamontagne2007_recall"
_RECALL = {"none": [(4, 2.6), (3, 1.7), (4, 3.1)], "1-3": [(4, 8.1), (9, 9.1), (14, 14.5)], "more than 3": [(1, 58.5), (4, 134.0)]}
_recall_py = {b: sum(100 * n / r for n, r in rows) for b, rows in _RECALL.items()}
_recall_py["more than 3"] += 5 * _recall_py["more than 3"] / (3 + 5)        # 3 and 5 women in the two settings with a rate
_recall_n = {b: sum(n for n, _ in rows) for b, rows in _RECALL.items()}
for b, band in [("1-3", (1, 3)), ("more than 3", (4, ""))]:
    T("recall_study", "incidence_ratio", "chlamydia", "genital", *rate_ratio_interval(_recall_n[b], _recall_py[b], _recall_n["none"], _recall_py["none"]),
      band=band, recall=6, sex="f", source=_L,
      notes=FAIR2 + f"DERIVED: rate ratio for new chlamydia, {b} new male partners per six months vs none, pooled over general practice, family planning "
            f"and genitourinary medicine clinics: {_recall_n[b]} infections in about {_recall_py[b]:.0f} person-years vs {_recall_n['none']} in about "
            f"{_recall_py['none']:.0f} (Table 3; person-years = infections / reported rate). Interval: exact, computed here. Women aged 16-24, negative at baseline.")


SOURCES = [
    ("fenton2001_natsal2", "Fenton KA, et al. Sexual behaviour in Britain: reported sexually transmitted infections and prevalent genital Chlamydia trachomatis infection. Lancet 2001;358:1851-54.", "https://doi.org/10.1016/S0140-6736(01)06886-6"),
    ("hariri2011_hpv_nhanes", "Hariri S, Unger ER, Sternberg M, Dunne EF, Swan D, Patel S, Markowitz LE. Prevalence of genital human papillomavirus among females in the United States, the National Health and Nutrition Examination Survey, 2003-2006. J Infect Dis 2011;204:566-73.", "https://doi.org/10.1093/infdis/jir341"),
    ("gargano2017_hpv_men", "Gargano JW, Unger ER, Liu G, Steinau M, Meites E, Dunne E, Markowitz LE. Prevalence of genital human papillomavirus in males, United States, 2013-2014. J Infect Dis 2017;215:1070-79.", "https://doi.org/10.1093/infdis/jix057"),
    ("kelley2015_involvement", "Kelley CF, Vaughan AS, Luisi N, et al. The effect of high rates of bacterial sexually transmitted infections on HIV incidence in a cohort of black and white men who have sex with men in Atlanta, Georgia. AIDS Res Hum Retroviruses 2015;31:587-92.", "https://doi.org/10.1089/AID.2015.0013"),
    ("sullivan2015_involvement", "Sullivan PS, Rosenberg ES, Sanchez TH, et al. Explaining racial disparities in HIV incidence in black and white men who have sex with men in Atlanta, GA: a prospective observational cohort study. Ann Epidemiol 2015;25:445-54.", "https://doi.org/10.1016/j.annepidem.2015.03.006"),
    ("lamontagne2007_recall", "Scott LaMontagne D, Baster K, Emmett L, et al. Incidence and reinfection rates of genital chlamydial infection among women aged 16-24 years attending general practice, family planning and genitourinary medicine clinics in England: a prospective cohort study by the Chlamydia Recall Study Advisory Group. Sex Transm Infect 2007;83:292-303.", "https://doi.org/10.1136/sti.2006.022053"),
    ("hoornenborg2019_amprep", "Hoornenborg E, Coyer L, Achterbergh RCA, et al. Sexual behaviour and incidence of HIV and sexually transmitted infections among men who have sex with men using daily and event-driven pre-exposure prophylaxis in AMPrEP: 2 year results from a demonstration study. Lancet HIV 2019;6:e447-55.", "https://doi.org/10.1016/S2352-3018(19)30136-5"),
    ("vandenelshout2024_amprep", "van den Elshout MAM, et al. Sexual behaviour and incidence of sexually transmitted infections among men who have sex with men (MSM) using daily and event-driven pre-exposure prophylaxis (PrEP): four-year follow-up of the Amsterdam PrEP (AMPrEP) demonstration project cohort. PLoS Med 2024;21:e1004328.", "https://doi.org/10.1371/journal.pmed.1004328"),
    ("giuliano2011_him", "Giuliano AR, Lee JH, Fulp W, et al. Incidence and clearance of genital human papillomavirus infection in men (HIM): a cohort study. Lancet 2011;377:932-40.", "https://pubmed.ncbi.nlm.nih.gov/21367446/"),
    ("cdc_std_2018", "CDC. Sexually Transmitted Disease Surveillance 2018. Atlanta: US Department of Health and Human Services; 2019 (35,063 primary and secondary syphilis cases: 30,034 men, 4,995 women).", "https://stacks.cdc.gov/view/cdc/79370"),
    ("spicknall2021_syph", "Spicknall IH, Kreisel KM, Weinstock HS. Estimates of the prevalence and incidence of syphilis in the United States, 2018. Sex Transm Dis 2021;48:247-52.", "https://doi.org/10.1097/OLQ.0000000000001364"),
    ("spicknall2021_hsv", "Spicknall IH, Flagg EW, Torrone EA. Estimates of the prevalence and incidence of genital herpes, United States, 2018. Sex Transm Dis 2021;48:260-5.", "https://pubmed.ncbi.nlm.nih.gov/33492103/"),
    ("karon1996_hiv_prevalence", "Karon JM, Rosenberg PS, McQuillan G, et al. Prevalence of HIV infection in the United States, 1984 to 1992. JAMA 1996;276:126-31.", "https://pubmed.ncbi.nlm.nih.gov/8656504/"),
    ("hall2008_hiv_incidence", "Hall HI, Song R, Rhodes P, et al. Estimation of HIV incidence in the United States. JAMA 2008;300:520-9.", "https://pubmed.ncbi.nlm.nih.gov/18677024/"),
    ("dailey2017_hiv_delay", "Dailey AF, Hoots BE, Hall HI, et al. Vital Signs: human immunodeficiency virus testing and diagnosis delays - United States. MMWR 2017;66:1300-6.", "https://pubmed.ncbi.nlm.nih.gov/29190267/"),
    ("delaney2017_hiv_window", "Delaney KP, Hanson DL, Masciotra S, et al. Time until emergence of HIV test reactivity following infection with HIV-1. Clin Infect Dis 2017;64:53-9.", "https://pubmed.ncbi.nlm.nih.gov/27737954/"),
    ("definition", "Structural/definitional value (no empirical estimate needed).", ""),
    ("user_scenario", "Scenario input chosen for this project.", ""),
    ("fda_gardasil_2006", "FDA licensure of quadrivalent HPV vaccine (Gardasil), June 2006, for females aged 9-26.", ""),
    ("fda_gardasil9_2018", "FDA approval of Gardasil 9 for ages 27-45, October 2018.", ""),
    ("fda_gardasil9_2014", "FDA approval of Gardasil 9 (Dec 2014; males 16-26 added Dec 2015).", ""),
    ("li2019_hiv_continuum", "Li Z, et al. Vital Signs: HIV transmission along the continuum of care - United States, 2016. MMWR 2019;68:267-72 (14.5% undiagnosed).", "https://www.hiv.uw.edu/page/qb/question/prevention/prevention-positives/9"),
    ("cdc_vitalsigns_2019", "CDC Vital Signs, Dec 2019: ~154,000 (14%) unaware of HIV in 2017.", "https://www.aafp.org/news/health-of-the-public/20191211mmwrhiv.html"),
    ("trivedi2019_syph_women", "Trivedi S, et al. National trends and reported risk factors among pregnant women with syphilis in the United States, 2012-2016 (P&S rate in women 0.9 -> 1.9/100k).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6743074"),
    ("deSouza2017_syph_msw", "de Voux A, et al. State-specific rates of primary and secondary syphilis among MSM - United States, 2015. MMWR 2017;66(13):349-54 (MSM rate 106x MSW, 167.5x women).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5657910"),
    ("mmwr_2018_hsv_quickstats", "QuickStats: age-adjusted HSV-1 and HSV-2 prevalence, 14-49, 1999-2016. MMWR 2018;67(6):203 (HSV-2 2015-16: women 15.9%, men 8.2%).", "https://www.cdc.gov/mmwr/volumes/67/wr/mm6706a7.htm"),
    ("report_syph_serology", "Tuddenham 2020 / Park 2020, Clin Infect Dis 71 Suppl 1 (syphilis serology sensitivity; via prior research report).", ""),
    ("chesson2021_hpv_cost", "Chesson HW, et al. The estimated direct lifetime medical costs of HPV infections acquired in the United States in 2018 (Tables 2-3: lifetime attributable diagnosed cases). Sex Transm Dis 2021.", "https://stacks.cdc.gov/view/cdc/125200"),
    ("lewis2021_hpv_incidence", "Lewis RM, et al. Estimated prevalence and incidence of disease-associated HPV types among 15-59-year-olds in the United States. Sex Transm Dis 2021;48:273-7 (6.9M men, 6.1M women incident, 2018).", "https://pubmed.ncbi.nlm.nih.gov/33492097/"),
    ("chesson2020_hpv_adult_cea", "Chesson HW, et al. Cost-effectiveness of HPV vaccination for adults aged 27-45 in the US. Vaccine 2020;38:8032-9 (Table 2: QALYs lost per case).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10395540"),
    ("hall2022_hbv_cea", "Hall EW, et al. Assessing the cost-utility of universal hepatitis B vaccination among adults. J Infect Dis 2022;226:1041-51.", "https://doi.org/10.1093/infdis/jiac088"),
    ("hbv_china_model2025", "ANN-LMB modeling of hepatitis B transmission (Sci Rep 2025, in press), Table 1: per-contact transmission male->female 3.06e-3, citing its ref [59].", "https://www.nature.com/articles/s41598-025-31252-2_reference.pdf"),
    ("castellsague2011", "Castellsague X, et al. End-of-study safety, immunogenicity, and efficacy of quadrivalent HPV vaccine in adult women 24-45 years of age. Br J Cancer 2011;105:28-37.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3137403"),
    ("acip2019_hpv_adults", "Meites E, et al. Human papillomavirus vaccination for adults: updated recommendations of the ACIP. MMWR 2019;68(32):698-702.", "https://www.cdc.gov/mmwr/volumes/68/wr/mm6832a3.htm"),
    ("patel2014", "Patel P, et al. Estimating per-act HIV transmission risk: a systematic review. AIDS 2014;28:1509-19.", "https://doi.org/10.1097/QAD.0000000000000298"),
    ("boily2009", "Boily MC, et al. Heterosexual risk of HIV-1 infection per sexual act: systematic review and meta-analysis. Lancet Infect Dis 2009;9:118-29.", "https://doi.org/10.1016/S1473-3099(09)70021-0"),
    ("wald2001", "Wald A, et al. Effect of condoms on reducing the transmission of HSV-2 from men to women. JAMA 2001;285:3100-6.", "https://doi.org/10.1001/jama.285.24.3100"),
    ("magaret2016", "Magaret AS, et al. Effect of condom use on per-act HSV-2 transmission risk in HIV-1, HSV-2-discordant couples. Clin Infect Dis 2016;62:456-61.", ""),
    ("martin2009_hsv", "Martin ET, et al. A pooled analysis of the effect of condoms in preventing HSV-2 acquisition. Arch Intern Med 2009;169:1233-40.", "https://doi.org/10.1001/archinternmed.2009.177"),
    ("weller_davis2002", "Weller S, Davis K. Condom effectiveness in reducing heterosexual HIV transmission. Cochrane Database Syst Rev 2002;(1):CD003255.", ""),
    ("warner2004", "Warner L, et al. Condom effectiveness for reducing transmission of gonorrhea and chlamydia: the importance of assessing partner infection status. Am J Epidemiol 2004;159:242-51.", "https://doi.org/10.1093/aje/kwh044"),
    ("warner2008", "Warner L, et al. Problems with condom use among patients attending STD clinics: prevalence, predictors, and relation to incident gonorrhea and chlamydia. Am J Epidemiol 2008;167:341-9.", ""),
    ("koss2009", "Koss CA, Dunne EF, Warner L. A systematic review of epidemiologic studies assessing condom use and risk of syphilis. Sex Transm Dis 2009;36:401-5.", "https://doi.org/10.1097/OLQ.0b013e3181a396eb"),
    ("holmes2004", "Holmes KK, Levine R, Weaver M. Effectiveness of condoms in preventing sexually transmitted infections. Bull World Health Organ 2004;82:454-61.", "https://pubmed.ncbi.nlm.nih.gov/15356939/"),
    ("winer2006", "Winer RL, et al. Condom use and the risk of genital HPV infection in young women. N Engl J Med 2006;354:2645-54.", ""),
    ("kirkcaldy2019", "Kirkcaldy RD, et al. Epidemiology of gonorrhoea: a global perspective. Sex Health 2019;16:401-11.", "https://doi.org/10.1071/SH19061"),
    ("hooper1978", "Hooper RR, et al. Cohort study of venereal disease. I: the risk of gonorrhea transmission from infected women to men. Am J Epidemiol 1978;108:136-44.", "https://doi.org/10.1093/oxfordjournals.aje.a112597"),
    ("platt1983", "Platt R, Rice PA, McCormack WM. Risk of acquiring gonorrhea and prevalence of abnormal adnexal findings among women recently exposed to gonorrhea. JAMA 1983;250:3205-9.", "https://pubmed.ncbi.nlm.nih.gov/6417362/"),
    ("lewis2021_ct", "Lewis J, White PJ, Price MJ. Per-partnership transmission probabilities for Chlamydia trachomatis infection: evidence synthesis of population-based survey data. Int J Epidemiol 2021;50:510-17.", "https://doi.org/10.1093/ije/dyaa202"),
    ("davies2014", "Davies B, et al. How robust are the natural history parameters used in chlamydia transmission dynamic models? Theor Biol Med Model 2014;11:8.", "https://link.springer.com/article/10.1186/1742-4682-11-8"),
    ("quinn1996", "Quinn TC, et al. Epidemiologic and microbiologic correlates of Chlamydia trachomatis infection in sexual partnerships. JAMA 1996 (NIAID press release 3 Dec 1996).", "https://webarchive.library.unt.edu/eot2008/20090117194508/http://www.hhs.gov/news/press/1996pres/961203a.html"),
    ("lewis2017_ct_clear", "Lewis J, et al. Genital Chlamydia trachomatis infections clear more slowly in men than women, but are less likely to become established. J Infect Dis 2017;216:237-44.", "https://doi.org/10.1093/infdis/jix283"),
    ("stoltey2015", "Stoltey JE, Cohen SE. Syphilis transmission: a review of the current evidence. Sex Health 2015;12:103-9.", "https://pubmed.ncbi.nlm.nih.gov/25702043/"),
    ("schober1983", "Schober PC, et al. How infectious is syphilis? Br J Vener Dis 1983;59:217-9.", "https://sti.bmj.com/content/59/4/217.abstract"),
    ("garnett1997", "Garnett GP, Aral SO, Hoyle DV, Cates W Jr, Anderson RM. The natural history of syphilis: implications for the transmission dynamics and control of infection. Sex Transm Dis 1997;24:185-200.", "https://doi.org/10.1097/00007435-199704000-00002"),
    ("gray2010", "Gray RT, Hoare A, Prestage GP, Donovan B, Kaldor JM, Wilson DP. Frequent testing of highly sexually active gay men is required to control syphilis. Sex Transm Dis 2010;37:298-305.", "https://doi.org/10.1097/OLQ.0b013e3181ca3c0a"),
    ("althaus2011_abstract", "Althaus C, Low N. P1-S5.02 Towards more robust estimates of the per sex act transmission probability of Chlamydia trachomatis. Sex Transm Infect 2011;87(Suppl 1):A175.", "https://doi.org/10.1136/sextrans-2011-050108.180"),
    ("althaus2012", "Althaus CL, Heijne JCM, Low N. Towards more robust estimates of the transmissibility of Chlamydia trachomatis. Sex Transm Dis 2012;39:402-4.", "https://doi.org/10.1097/OLQ.0b013e318248a550"),
    ("haaland2024", "Haaland RE, Fountain J, Edwards TE, et al. Pharmacokinetics of single dose doxycycline in the rectum, vagina, and urethra: implications for prevention of bacterial sexually transmitted infections. eBioMedicine 2024;101:105037.", "https://doi.org/10.1016/j.ebiom.2024.105037"),
    ("hoerger2013", "Hoerger TJ, Schillie S, Wittenborn JS, et al. Cost-effectiveness of hepatitis B vaccination in adults with diagnosed diabetes. Diabetes Care 2013;36:63-9.", "https://doi.org/10.2337/dc12-0759"),
    ("grant2014_iprex_ole", "Grant RM, Anderson PL, McMahan V, et al. Uptake of pre-exposure prophylaxis, sexual practices, and HIV incidence in men and transgender women who have sex with men: a cohort study. Lancet Infect Dis 2014;14:820-9.", "https://doi.org/10.1016/S1473-3099(14)70847-3"),
    ("uspstf2020_hbv", "US Preventive Services Task Force. Screening for hepatitis B virus infection in adolescents and adults: recommendation statement. JAMA 2020;324:2415-22.", "https://doi.org/10.1001/jama.2020.22980"),
    ("sena2007", "Sena AC, et al. Trichomonas vaginalis infection in male sexual partners. Clin Infect Dis 2007;44:13-22.", "https://doi.org/10.1086/511144"),
    ("burchell2006", "Burchell AN, et al. Chapter 6: Epidemiology and transmission dynamics of genital HPV infection. Vaccine 2006;24 Suppl 3:S52-61.", ""),
    ("burchell2010_hpv_couples", "Burchell AN, Tellier PP, Hanley J, Coutlee F, Franco EL. Human papillomavirus infections among couples in new sexual relationships. Epidemiology 2010;21:31-37.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8313299"),
    ("zou2015_hyper", "Zou H, Tabrizi SN, Grulich AE, Hocking JS, Bradshaw CS, Cornall AM, Morrow A, Prestage G, Law MG, Garland SM, Chen MY, Fairley CK. Site-specific human papillomavirus infection in adolescent men who have sex with men (HYPER): an observational cohort study. Lancet Infect Dis 2015;15:65-73.", "https://doi.org/10.1016/S1473-3099(14)70994-6"),
    ("zou2014_hyper", "Zou H, Tabrizi SN, Grulich AE, Garland SM, Hocking JS, Bradshaw CS, Morrow A, Prestage G, Cornall AM, Fairley CK, Chen MY. Early acquisition of anogenital human papillomavirus among teenage men who have sex with men. J Infect Dis 2014;209:642-651.", "https://doi.org/10.1093/infdis/jit626"),
    ("malagon2021_hpv", "Malagon T, MacCosham A, Burchell AN, El-Zein M, Tellier PP, Coutlee F, Franco EL. Sex- and type-specific genital human papillomavirus transmission rates between heterosexual partners: a Bayesian reanalysis of the HITCH cohort. Epidemiology 2021;32:368-377.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8012224"),
    ("burchell2011", "Burchell AN, et al. Genital transmission of HPV in recently formed heterosexual couples. J Infect Dis 2011;204:1723-9.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3203235"),
    ("chesson2014_hpv", "Chesson HW, et al. The estimated lifetime probability of acquiring HPV in the United States. Sex Transm Dis 2014;41:660-4.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6745688"),
    ("datta2007", "Datta SD, et al. Gonorrhea and chlamydia in the United States among persons 14 to 39 years of age, 1999 to 2002. Ann Intern Med 2007;147:89-96.", ""),
    ("torrone_ng_1999_2008", "Torrone EA, et al. Prevalence of Neisseria gonorrhoeae among persons 14 to 39 years of age, United States, 1999 to 2008. Sex Transm Dis 2013.", "https://stacks.cdc.gov/view/cdc/83372"),
    # Women who have sex with women (v0.21)
    ("xu2010_wsw", "Xu F, Sternberg MR, Markowitz LE. Women who have sex with women in the United States: prevalence, sexual behavior and prevalence of herpes simplex virus type 2 infection: results from National Health and Nutrition Examination Survey 2001-2006. Sex Transm Dis 2010;37:407-13.", "https://doi.org/10.1097/OLQ.0b013e3181db2e18"),
    ("bailey2003_wsw", "Bailey JV, Farquhar C, Owen C, Whittaker D. Sexual behaviour of lesbians and bisexual women. Sex Transm Infect 2003;79:147-50.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1744617"),
    ("schick2012_wsw", "Schick V, Rosenberger JG, Herbenick D, Reece M. Sexual behaviour and risk reduction strategies among a multinational sample of women who have sex with women. Sex Transm Infect 2012;88:407-12.", "https://doi.org/10.1136/sextrans-2011-050404"),
    ("singh2011_ct_wsw", "Singh D, Fine DN, Marrazzo JM. Chlamydia trachomatis infection among women reporting sexual activity with women screened in family planning clinics in the Pacific Northwest, 1997 to 2005. Am J Public Health 2011;101:1284-90.", "https://doi.org/10.2105/AJPH.2009.169631"),
    ("marrazzo2001_hpv_wsw", "Marrazzo JM, Koutsky LA, Kiviat NB, Kuypers JM, Stine K. Papanicolaou test screening and prevalence of genital human papillomavirus among women who have sex with women. Am J Public Health 2001;91:947-52.", "https://doi.org/10.2105/AJPH.91.6.947"),
    ("marrazzo2005_wsw", "Marrazzo JM, Coffey P, Bingham A. Sexual practices, risk perception and knowledge of sexually transmitted disease risk among lesbian and bisexual women. Perspect Sex Reprod Health 2005;37:6-12.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1350985"),
    ("copen2016_nsfg", "Copen CE, Chandra A, Febo-Vazquez I. Sexual behavior, sexual attraction, and sexual orientation among adults aged 18-44 in the United States: data from the 2011-2013 National Survey of Family Growth. Natl Health Stat Report 2016;(88):1-14.", "https://www.cdc.gov/nchs/data/nhsr/nhsr088.pdf"),
    ("branstetter2017_hpv_smw", "Branstetter AJ, McRee AL, Reiter PL. Correlates of human papillomavirus infection among a national sample of sexual minority women. J Womens Health 2017;26:1004-11.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5646741"),
    ("reiter2017_hpv_smw", "Reiter PL, McRee AL. HPV infection among a population-based sample of sexual minority women from USA. Sex Transm Infect 2017;93:25-31.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5664198"),
    ("gore2026_syph_wsw", "Gore DJ, Torrone E, Grey JA, Rushmore J, Jackson DA. Early syphilis cases among women by sex of sex partners, United States, 2014-2023. Sex Transm Dis 2026;53:308-11.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC12629514"),
    ("paris2025_ct_sero", "Paris KS, Khosropour CM, Balkus JE, Waters MB, Kreisel KM, Manhart LE. Comparison of Chlamydia trachomatis seroprevalence and risk factors for infection among women by gender/sex of sex partner, United States, 2013-2016. Sex Transm Dis 2025;52:325-32.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC12184838"),
    ("norman1996_wsw", "Norman AD, Perry MJ, Stevenson LY, Kelly JA, Roffman RA. Lesbian and bisexual women in small cities: at risk for HIV? Public Health Rep 1996;111:347-52.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1381880"),
    ("muzny2012_trich_wsw", "Muzny CA, Rivers CA, Mena LA, Schwebke JR. Genotypic characterization of Trichomonas vaginalis isolates among women who have sex with women in sexual partnerships. Sex Transm Dis 2012;39:556-8.", "https://doi.org/10.1097/OLQ.0b013e31824f1c49"),
    ("kreisel2021_sti", "Kreisel KM, Spicknall IH, Gargano JW, Lewis FMT, Lewis RM, Markowitz LE, Roberts H, Johnson AS, Song R, St. Cyr SB, Weston EJ, Torrone EA, Weinstock HS. Sexually transmitted infections among US women and men: prevalence and incidence estimates, 2018. Sex Transm Dis 2021;48:208-14.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10245608"),
    ("kreisel2021_ctng","Kreisel KM, et al. Estimates of the prevalence and incidence of chlamydia and gonorrhea among US men and women, 2018. Sex Transm Dis 2021;48:222-31.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10153658"),
    ("flagg2019", "Flagg EW, et al. Prevalence of Trichomonas vaginalis among civilian, noninstitutionalized male and female population aged 14 to 59 years: United States, 2013 to 2016. Am J Public Health 2019.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6924265"),
    ("cdc_trich_stats", "CDC. Trichomoniasis statistics (NHANES 2013-2016: women 2.1%, men 0.5%).", "https://www.cdc.gov/std/trichomonas/stats.htm"),
    ("fleming1997", "Fleming DT, et al. Herpes simplex virus type 2 in the United States, 1976 to 1994. N Engl J Med 1997;337:1105-11.", ""),
    ("xu_mmwr_2010", "CDC. Seroprevalence of HSV-2 among persons aged 14-49 years, United States, 2005-2008. MMWR 2010;59(15):456-9.", "https://pubmed.ncbi.nlm.nih.gov/20414188/"),
    ("fanfair2013", "Fanfair RN, Zaidi A, Taylor LD, Xu F, Gottlieb S, Markowitz L. Trends in seroprevalence of herpes simplex virus type 2 among non-Hispanic blacks and non-Hispanic whites aged 14 to 49 years - United States, 1988 to 2010. Sex Transm Dis 2013;40:860-4.", "https://doi.org/10.1097/OLQ.0000000000000043"),
    ("nhanes_hiv_db4", "McQuillan GM, Kruszon-Moran D. HIV infection in the United States household population aged 18-49 years: results from 1999-2006. NCHS Data Brief 4, 2008.", "https://www.cdc.gov/nchs/products/databriefs/db04.htm"),
    ("nhanes_hiv_1999_2018", "Prevalence and trends in HIV infection and testing among adults in the United States: NHANES 1999-2018.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7933054"),
    ("cdc_hiv_facts_2022", "CDC. Fast facts: HIV in the United States (2022 incidence by transmission category).", "https://www.cdc.gov/hiv/data-research/facts-stats/"),
    ("cdc_mmwr_2006_hiv", "CDC. Epidemiology of HIV/AIDS - United States, 1981-2005. MMWR 2006;55(21) (24-27% unaware, 2003).", "https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5521a2.htm"),
    ("cdc_hiv_2006_npr", "CDC estimates for 2006 (21% unaware), as reported by NPR, 24 Nov 2008. Primary: Campsmith et al. JAIDS 2010.", "https://www.npr.org/2008/11/24/97315837/many-americans-with-hiv-dont-know-they-have-it"),
    ("kff_hiv_basics", "KFF. The HIV/AIDS epidemic in the United States: the basics (2024; 13% unaware, 57% suppressed in 2022).", "https://www.kff.org/hiv-aids/the-hiv-aids-epidemic-in-the-united-states-the-basics/"),
    ("han2017_hpv_men", "Han JJ, et al. Prevalence of genital HPV infection and HPV vaccination rates among US adult men: NHANES 2013-2014. JAMA Oncol 2017.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5540044"),
    ("rositch2021_hpv_ltsp", "Rositch AF, Patel EU, Petersen MR, Quinn TC, Gravitt PE, Tobian AAR. Importance of lifetime sexual history on the prevalence of genital human papillomavirus (HPV) among unvaccinated adults in the National Health and Nutrition Examination Surveys: implications for adult HPV vaccination. Clin Infect Dis 2021;72:e272-9.", "https://doi.org/10.1093/cid/ciaa1050"),
    ("liu2016_hpv_sero", "Liu G, et al. Seroprevalence of 9 HPV types in the United States, 2005-2006. J Infect Dis 2016.", "https://stacks.cdc.gov/view/cdc/160682"),
    ("rosenblum2022_hpv", "Rosenblum HG, Lewis RM, Gargano JW, Querec TD, Unger ER, Markowitz LE. Human papillomavirus vaccine impact and effectiveness through 12 years after vaccine introduction in the United States, 2003 to 2018. Ann Intern Med 2022;175:918-26.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC11614147"),
    ("joura2015", "Joura EA, et al. A 9-valent HPV vaccine against infection and intraepithelial neoplasia in women. N Engl J Med 2015;372:711-23.", ""),
    ("hbv_db361", "Kruszon-Moran D, et al. Prevalence and trends in hepatitis B virus infection in the United States, 2015-2018. NCHS Data Brief 361, 2020.", "https://www.cdc.gov/nchs/products/databriefs/db361.htm"),
    ("conners2023_hbv", "Conners EE, et al. Screening and testing for hepatitis B virus infection: CDC recommendations - United States, 2023. MMWR Recomm Rep 2023;72(1).", "https://www.cdc.gov/mmwr/volumes/72/rr/rr7201a1.htm"),
    ("report_hbv_vaccine", "HBV vaccine efficacy >90% seroprotection (via prior research report; verify against ACIP).", ""),
    ("baeten2012", "Baeten JM, et al. Antiretroviral prophylaxis for HIV prevention in heterosexual men and women. N Engl J Med 2012;367:399-410.", "https://doi.org/10.1056/NEJMoa1108524"),
    ("bekker2024", "Bekker LG, et al. Twice-yearly lenacapavir or daily F/TAF for HIV prevention in cisgender women. N Engl J Med 2024;391:1179-92.", "https://doi.org/10.1056/NEJMoa2407001"),
    ("kelley2024", "Kelley CF, et al. Twice-yearly lenacapavir for HIV prevention in men and gender-diverse persons (PURPOSE 2). N Engl J Med 2024.", "https://doi.org/10.1056/NEJMoa2411858"),
    ("luetkemeyer2023", "Luetkemeyer AF, et al. Postexposure doxycycline to prevent bacterial sexually transmitted infections. N Engl J Med 2023;388:1296-1306.", "https://doi.org/10.1056/NEJMoa2211934"),
    ("stewart2023", "Stewart J, et al. Doxycycline prophylaxis to prevent sexually transmitted infections in women. N Engl J Med 2023;389:2331-40.", "https://doi.org/10.1056/NEJMoa2304007"),
    ("menza2026", "Menza TW, Berzkalns A, Cannon CA, et al. The population-level impact of doxycycline postexposure prophylaxis on syphilis in King County, WA: an interrupted time series analysis. Clin Infect Dis 2026;83:267-73.", "https://doi.org/10.1093/cid/ciag209"),
    ("bankole1999", "Bankole A, Darroch JE, Singh S. Determinants of trends in condom use in the United States, 1988-1995. Fam Plann Perspect 1999;31:264-71.", "https://www.guttmacher.org/node/13720"),
    ("nasrullah2017", "Nasrullah M, et al. Factors associated with condom use among sexually active US adults, NSFG 2006-2010 and 2011-2013. J Sex Med 2017;14:541-50.", "https://pubmed.ncbi.nlm.nih.gov/28364979/"),
    ("copen2017", "Copen CE. Condom use during sexual intercourse among women and men aged 15-44 in the United States: 2011-2015 NSFG. NHSR 105, 2017.", "https://www.cdc.gov/nchs/data/nhsr/nhsr105.pdf"),
    ("nsfg_puf_2006_2019", "National Center for Health Statistics. National Survey of Family Growth, public-use data files 2006-2010, 2011-2013, 2013-2015, 2015-2017 and 2017-2019 (female and male respondent files). Analysed by scripts/derive_nsfg.py.", "https://ftp.cdc.gov/pub/Health_Statistics/NCHS/Datasets/NSFG/"),
    ("nsfg_2011_2019_behaviors", "Sexual behaviors with opposite-sex partners, NSFG 2011-2013 to 2017-2019 (Tables 1-2).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10581427"),
    ("ridgway1996_lcr", "Ridgway GL, et al. Comparison of the ligase chain reaction with cell culture for the diagnosis of C. trachomatis infection in women. J Clin Pathol 1996.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC500342"),
    ("lcr_military_1998", "Use of LCR with urine versus cervical culture for detection of C. trachomatis in an asymptomatic military population. J Clin Microbiol.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC104818"),
    ("lunny2015", "Lunny C, et al. Self-collected versus clinician-collected sampling for chlamydia and gonorrhea screening: a systematic review and meta-analysis. PLoS ONE 2015;10:e0132776.", "https://doi.org/10.1371/journal.pone.0132776"),
    ("taylor2015_window", "Taylor D, et al. Probability of a false-negative HIV antibody test result during the window period. Int J STD AIDS 2015;26:215-24.", "https://pubmed.ncbi.nlm.nih.gov/25033879/"),
    ("alexander2016_hivtests", "Alexander TS. Human immunodeficiency virus diagnostic testing: 30 years of evolution. Clin Vaccine Immunol 2016.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4820517"),
    ("report_cdc_windows", "CDC/HIV.gov window periods: NAT 10-33 d, lab Ag/Ab 18-45 d (via prior research report).", ""),
    ("chesson2021_cost", "Chesson HW, et al. The estimated lifetime medical cost of chlamydia, gonorrhea, and trichomoniasis in the United States, 2018. Sex Transm Dis 2021;48:238-46 (Table 1).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10440745"),
    ("li2023_qaly", "Li Y, et al. The estimated lifetime QALYs lost due to chlamydia, gonorrhea, and trichomoniasis in the United States in 2018. J Infect Dis 2023;227:1007-18.", "https://doi.org/10.1093/infdis/jiad047"),
    ("lee2022_syph_qaly", "Lee K, et al. Estimation of the lifetime QALYs lost due to syphilis acquired in the United States in 2018. Clin Infect Dis 2022;76:e810-9.", "https://doi.org/10.1093/cid/ciac427"),
    ("you2023_gh_qaly", "You S, et al. Lifetime QALYs lost due to genital herpes acquired in the United States in 2018. Lancet Reg Health Am 2023;19:100427.", "https://doi.org/10.1016/j.lana.2023.100427"),
    ("chesson2016_syph_cea", "Chesson HW, Kidd S, Bernstein KT, Fanfair RN, Gift TL. The cost-effectiveness of syphilis screening among men who have sex with men: an exploratory modeling analysis. Sex Transm Dis 2016;43:429-32 (input: lifetime QALYs lost per HIV infection 5.8, 4.4-8.0, from Farnham 2013).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6745685"),
    ("cdc_nnds_1996", "CDC. Summary of notifiable diseases, United States, 1996. MMWR Morb Mortal Wkly Rep 1997;45(53):1-87.", "https://pubmed.ncbi.nlm.nih.gov/9385877/"),
    ("cdc_std_1997", "CDC Division of STD Prevention. Sexually Transmitted Disease Surveillance, 1997. Atlanta: CDC, September 1998.", "https://www.cdc.gov/sti-statistics/archive/index.html"),
    ("cdc_std_2006", "CDC. Sexually Transmitted Disease Surveillance, 2006.", ""),
    ("cdc_sti_2024", "CDC. Sexually Transmitted Infections Surveillance, 2024 (Provisional).", "https://cdc.gov/sti-statistics/annual/index.html"),
    ("odphp_syph_women", "Healthy People 2030 STI-03: P&S syphilis 17.7 per 100,000 females aged 15-44 (2023).", "https://odphp.health.gov/healthypeople/objectives-and-data/browse-objectives/sexually-transmitted-infections/reduce-syphilis-rate-females-sti-03"),
    ("catania2001_umhs", "Catania JA, et al. The continuing HIV epidemic among men who have sex with men. Am J Public Health 2001;91:907-14 (Urban Men's Health Study, 1997-98: 17%).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1446467"),
    ("nhbs_20city_2008_2011", "HIV infection and awareness among men who have sex with men - 20 cities, United States, 2008 and 2011 (NHBS; prevalence 19% and 18%). PLoS One 2013.", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC3806782/"),
    ("nhbs_2008_mmwr", "CDC. Prevalence and awareness of HIV infection among men who have sex with men - 21 cities, United States, 2008. MMWR 2010;59(37):1201-7 (44% unaware).", "https://www.cdc.gov/mmwr/preview/mmwrhtml/mm5937a2.htm"),
    ("msm_hiv_rates_2012", "Rates of prevalent HIV infection, prevalent diagnoses, and new diagnoses among MSM in US states, MSAs, and counties, 2012-2013. JMIR Public Health Surveill 2016 (15.0% = 666,900/4.45M).", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4887662/"),
    ("cdc_hiv_surv_2021_msm", "CDC. Estimated HIV incidence and prevalence in the United States, 2017-2021. HIV Surveillance Supplemental Report 28(3) (716,900 MSM with HIV, 85.8% diagnosed).", "https://www.cdc.gov/hiv/library/reports/hiv-surveillance/vol-28-no-3/content/special-focus-profiles.html"),
    ("cdc_msm_fastfacts", "CDC. Fast facts: HIV and gay and bisexual men (86 of every 100 knew their status).", "https://www.cdc.gov/hiv/data-research/facts-stats/gay-bisexual-men.html"),
    ("heffelfinger2007", "Heffelfinger JD, et al. Trends in primary and secondary syphilis among men who have sex with men in the United States. Am J Public Health 2007;97:1076-83.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1874206"),
    ("cdc_sti_2023_msm", "CDC. Sexually Transmitted Infections Surveillance, 2023: MSM accounted for 32.7% of P&S syphilis; MSM cases fell 13.4% 2022-23.", "https://www.cdc.gov/sti-statistics/annual/index.html"),
    ("mmwr2019_extragenital_nhbs", "CDC. Extragenital chlamydia and gonorrhea among community venue-attending men who have sex with men - five cities, United States, 2017. MMWR 2019;68(14).", "https://www.cdc.gov/mmwr/volumes/68/wr/mm6814a1.htm"),
    ("nhbs_msm_2008", "Finlayson TJ, Le B, Smith A, et al. HIV risk, prevention, and testing behaviors among men who have sex with men - National HIV Behavioral Surveillance System, 21 U.S. cities, United States, 2008. MMWR Surveill Summ 2011;60(14):1-34 (Table 3).", "https://pubmed.ncbi.nlm.nih.gov/22031280/"),
    ("nhbs_msm_2014", "CDC. HIV infection risk, prevention, and testing behaviors among men who have sex with men - National HIV Behavioral Surveillance, 20 U.S. cities, 2014. HIV Surveillance Special Report 15, January 2016 (Table 7).", "https://stacks.cdc.gov/view/cdc/149103"),
    ("nhbs_msm_2023", "CDC. HIV infection risk, prevention, and testing behaviors among men who have sex with men - National HIV Behavioral Surveillance, 19 U.S. cities, 2023. HIV Surveillance Special Report 37, September 2024 (Table 6).", "https://stacks.cdc.gov/view/cdc/162349"),
    ("niccolai2005", "Niccolai LM, Rowhani-Rahbar A, Jenkins H, Green S, Dunne DW. Condom effectiveness for prevention of Chlamydia trachomatis infection. Sex Transm Infect 2005;81:323-5.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1745001"),
    ("paz_bailey2016_msm_condoms", "Paz-Bailey G, et al. Trends in condom use among MSM in the United States: the role of antiretroviral therapy and seroadaptive strategies. AIDS 2016;30:1985-90 (NHBS 2005-2014).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC5838316"),
    ("grant2010_iprex", "Grant RM, et al. Preexposure chemoprophylaxis for HIV prevention in men who have sex with men. N Engl J Med 2010;363:2587-99 (ITT efficacy 44%, 95% CI 15-63%).", "https://doi.org/10.1056/NEJMoa1011205"),
    ("mmwr_adult_vax_2018", "Surveillance of vaccination coverage among adult populations - United States, 2018. MMWR Surveill Summ 2021;70(3) (HPV >=1 dose: women 19-26 52.8%, men 19-26 26.3%; HBV adults >=19 30.0%).", "https://www.cdc.gov/mmwr/volumes/70/ss/ss7003a1.htm"),
    ("nis_teen_2018", "National Immunization Survey-Teen 2018: HPV >=1 dose coverage among adolescents 13-17 (~68% overall). Figures from memory of the MMWR series; verify.", ""),
    ("nis_hbv_coverage", "National Immunization Survey: 3-dose hepatitis B coverage ~90% among children 19-35 months since the early 2000s. Figures from memory of the NIS series; verify.", ""),
    ("traeger2019_prepx", "Traeger MW, et al. Association of HIV preexposure prophylaxis with incidence of sexually transmitted infections among individuals at high risk of HIV infection. JAMA 2019;321:1380-90 (PrEPX: 91.9 STIs per 100 PY).", "https://doi.org/10.1001/jama.2019.2947"),
    ("herpevac_control_2013", "Epidemiology, clinical presentation, and antibody response to primary infection with HSV-1 and HSV-2 in young women (Herpevac Trial for Women control arm). Clin Infect Dis 2013;56:344-51 (HSV-2 1.1 per 100 PY).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3540038"),
    ("popi_chlamydia_cohort", "Incidence of Chlamydia trachomatis infection in a community-based cohort of sexually active young women (POPI trial), England. Sex Transm Infect (3.4 per 100 PY; 6.6 in teenagers).", "https://openaccess.sgul.ac.uk/107366/"),
    ("kent2005_msm_sites", "Kent CK, et al. Prevalence of rectal, urethral, and pharyngeal chlamydia and gonorrhea detected in 2 clinical settings among men who have sex with men: San Francisco, 2003. Clin Infect Dis 2005;41:67-74 (~85% of rectal infections asymptomatic).", "https://pubmed.ncbi.nlm.nih.gov/15937765/"),
    ("devoux2019_amis", "de Voux A, Bernstein KT, Kirkcaldy RD, Zlotorzynska M, Sanchez T. Self-reported extragenital chlamydia and gonorrhea testing in the past 12 months among men who have sex with men in the United States - American Men's Internet Survey, 2017. Sex Transm Dis 2019;46:563-70.", "https://doi.org/10.1097/OLQ.0000000000001032"),
    ("cunningham2017_selfreport", "Cunningham NJ, Beymer MR, Javanbakht M, Shover CL, Bolan RK. Concordance between self-reported STI history and biomedical results among men who have sex with men in Los Angeles, California. Sex Transm Infect 2017;93:514-9.", "https://doi.org/10.1136/sextrans-2016-052933"),
    ("barbee2022_rectal_exgen", "Barbee LA, et al. The natural history of rectal gonococcal and chlamydial infections: the ExGen study. Clin Infect Dis 2022;74:1549-56 (rectal gonorrhea median 9 weeks; rectal chlamydia 13 weeks).", "https://doi.org/10.1093/cid/ciab680"),
    ("chow2016_extragenital_duration", "Chow EPF, et al. Duration of gonorrhoea and chlamydia infection at the pharynx and rectum among men who have sex with men: a systematic review. Sex Health 2016;13:199-204.", "https://doi.org/10.1071/SH15175"),
    ("barbee2021_pharyngeal_gc", "Barbee LA, et al. The duration of pharyngeal gonorrhea: a natural history study. Clin Infect Dis 2021;73:575-82 (median 16.3 weeks).", "https://pubmed.ncbi.nlm.nih.gov/33513222/"),
    ("bachmann2020_extragenital_naat", "Bachmann LH, et al. Extragenital NAAT performance for Chlamydia trachomatis and Neisseria gonorrhoeae (multi-assay evaluation leading to FDA clearance, 2019). Details from abstract.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7393578"),
    ("ccdr2020_extragenital_naat", "Nucleic acid amplification testing for gonorrhea and chlamydia at extragenital sites. Canada Communicable Disease Report 2020;46(9) (culture detected 13% of pharyngeal GC and 38% of rectal CT found by NAAT).", "https://www.canada.ca/en/public-health/services/reports-publications/canada-communicable-disease-report-ccdr/monthly-issue/2020-46/issue-9-september-3-2020/nucleic-acid-amplification-testing-gonorrhea-chlamydia.html"),
    ("review2016_extragenital", "Extragenital infections caused by Chlamydia trachomatis and Neisseria gonorrhoeae: a review of the literature (2016). MSM medians: rectal GC 5.9%, pharyngeal GC 4.6%, rectal CT 8.9%, pharyngeal CT 1.7%.", "https://www.ncbi.nlm.nih.gov/pmc/articles/PMC4913006/"),
    ("prep_demo_sites", "US PrEP Demonstration Project and SPARK (NYC): site distribution of incident CT/NG in MSM on PrEP (rectal > pharyngeal > urethral), via aidsmap.", "https://aidsmap.com/news/high-sexually-transmitted-infection-rates-among-men-prep-supports-more-frequent/"),
    ("lee1985_gg2", "Lee FK, Coleman RM, Pereira L, et al. Detection of herpes simplex virus type 2-specific antibody with glycoprotein G. J Clin Microbiol 1985 (0 of 631 HSV-2-negative sera reactive).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC268483"),
    ("nhanes_hsv_lab", "NHANES 2015-2016 laboratory procedure manual: Herpes Simplex Virus Type 1 and 2 (solid-phase enzymatic immunodot, gG-1/gG-2, Emory University).", "https://wwwn.cdc.gov/nchs/data/nhanes/public/2015/labmethods/HSV_I_MET.pdf"),
    ("ashley1988_gg", "Ashley R, et al. Comparison of Western blot and glycoprotein G-specific immunodot enzyme assay for detecting antibodies to HSV-1 and HSV-2. J Clin Microbiol 1988 (no mistyping in 137 culture-proven sera). Details from abstract.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC266403"),
    ("safrin1992_gg2", "Safrin S, et al. HSV-2 seroprevalence in AIDS patients: Western blot 77% vs gG-2 immunoassay 44%; 8 of 16 culture-proven HSV-2 detected by gG-2. J Clin Microbiol. Details from abstract.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC265273"),
    ("tronstein2011", "Tronstein E, et al. Genital shedding of herpes simplex virus among symptomatic and asymptomatic persons with HSV-2 infection. JAMA 2011;305:1441-9 (shedding 20.1% vs 10.2% of days; subclinical 13.1% vs 8.8%).", "https://pubmed.ncbi.nlm.nih.gov/21486977/"),
    ("involvement_hsv2", "Okafor N. Herpes simplex virus-2 infection in black and white HIV-negative men who have sex with men. MPH thesis, Emory University, 2013 (InvolveMENt cohort, Atlanta, 2010-12: 77 of 394 seropositive, 19.5%).", "https://etd.library.emory.edu/downloads/r494vk55x?locale=en"),
    ("mmwr2019_hpv_cancers", "Human papillomavirus-attributable cancers - United States, 2012-2016. MMWR 2019;68:724-8 (Table 1: 9v-targeted vs other HPV types by cancer site).", "https://www.cdc.gov/mmwr/volumes/68/wr/mm6833a3.htm"),
    ("cebp2015_cin_attribution", "HPV type attribution in high-grade cervical lesions: assessing the potential benefits of vaccines in a population-based evaluation in the United States. Cancer Epidemiol Biomarkers Prev 2015;24:393-9 (HPV-IMPACT: ~50% of CIN2+ attributable to HPV 16/18, ~25% to 31/33/45/52/58).", "https://pubmed.ncbi.nlm.nih.gov/25416715/"),
    ("goldstone2011_msm_hpv", "Goldstone S, et al. Prevalence of and risk factors for HPV infection among HIV-seronegative men who have sex with men. J Infect Dis 2011;203:66-74 (type-specific anal-canal DNA, Table 3).", "https://pubmed.ncbi.nlm.nih.gov/21148498"),
    ("kahn2019_hpv_msm_hiv", "Kahn JA, Belzer M, Chi X, et al. Pre-vaccination prevalence of anogenital and oral human papillomavirus in young HIV-infected men who have sex with men. Papillomavirus Res 2019;7:52-61 (N = 145, 2012-2015; 93% anal HPV, 70% a 9v type).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6356116"),
    ("ymhp_anal", "Meites E, Gorbach PM, Gratzer B, et al. Monitoring for human papillomavirus vaccine impact among gay, bisexual, and other men who have sex with men - United States, 2012-2014. J Infect Dis 2016;214:689-96 (any anal HPV 69.4% of 834 without HIV).", "https://doi.org/10.1093/infdis/jiw232"),
    ("ymhp_oral", "Young Men's HPV study: oral HPV among young MSM, Chicago and Los Angeles 2012-14 (9v types 4.0%).", "https://stacks.cdc.gov/view/cdc/59153/cdc_59153_DS1.pdf"),
    ("smith2015_condom_msm", "Smith DK, et al. Condom effectiveness for HIV prevention by consistency of use among MSM in the United States. JAIDS 2015;68:337-44.", "https://pubmed.ncbi.nlm.nih.gov/25469526/"),
    ("johnson2018_condom_msm", "Johnson WD, O'Leary A, Flores SA. Per-partner condom effectiveness against HIV for men who have sex with men. AIDS 2018;32:1499-505.", "https://doi.org/10.1097/QAD.0000000000001832"),
    ("kissinger2016_azithro_failure", "Kissinger PJ, White S, Manhart LE, Schwebke J, Taylor SN, Mena L, Khosropour CM, Wilcox L, Schmidt N, Martin DH. Azithromycin treatment failure for Chlamydia trachomatis among heterosexual men with nongonococcal urethritis. Sex Transm Dis 2016;43:599-602.", "https://doi.org/10.1097/OLQ.0000000000000489"),
    ("batteiger2010_ct_repeat", "Batteiger BE, Tu W, Ofner S, Van Der Pol B, Stothard DR, Orr DP, Katz BP, Fortenberry JD. Repeated Chlamydia trachomatis genital infections in adolescent women. J Infect Dis 2010;201:42-51.", "https://doi.org/10.1086/648734"),
    ("geisler2015_ct_trial", "Geisler WM, Uniyal A, Lee JY, Lensing SY, Johnson S, Perry RCW, Kadrnka CM, Kerndt PR. Azithromycin versus doxycycline for urogenital Chlamydia trachomatis infection. N Engl J Med 2015;373:2512-21.", "https://doi.org/10.1056/NEJMoa1502599"),
    ("tu2011_ct_markov", "Tu W, Ghosh P, Katz BP. A stochastic model for assessing Chlamydia trachomatis transmission risk using longitudinal observational data. J R Stat Soc Ser A Stat Soc 2011;174:975-89.", "https://doi.org/10.1111/j.1467-985X.2011.00691.x"),
    ("howe2017_tv_meta", "Howe K, Kissinger PJ. Single-dose compared with multidose metronidazole for the treatment of trichomoniasis in women: a meta-analysis. Sex Transm Dis 2017;44:29-34.", "https://doi.org/10.1097/OLQ.0000000000000537"),
    ("cdc_sti_tx_2021", "Workowski KA, Bachmann LH, Chan PA, Johnston CM, Muzny CA, Park I, Reno H, Zenilman JM, Bolan GA. Sexually Transmitted Infections Treatment Guidelines, 2021. MMWR Recomm Rep 2021;70(4):1-187.", "https://doi.org/10.15585/mmwr.rr7004a1"),
    ("cdc_std_tx_2006", "CDC. Sexually transmitted diseases treatment guidelines, 2006. MMWR 2006;55(RR-11): MSM screening at least annually; every 3-6 months with multiple or anonymous partners.", "https://cdc.gov/MMWr/preview/mmwrhtml/rr5511a1.htm"),
    ("cdc_prep_2014", "US Public Health Service. Preexposure prophylaxis for the prevention of HIV infection in the United States - 2014 clinical practice guideline (HIV test every 3 months; STI screening 3-6 months).", "https://stacks.cdc.gov/view/cdc/23109"),
    ("anderson2012_prep", "Anderson PL, et al. Emtricitabine-tenofovir concentrations and pre-exposure prophylaxis efficacy in men who have sex with men. Sci Transl Med 2012;4:151ra125.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3721979"),
    ("acip_hbv_adults_2006", "ACIP. A comprehensive immunization strategy to eliminate transmission of HBV, part II: adults. MMWR 2006;55(RR-16) (HBV vaccine recommended for MSM since 1982).", "https://cdc.gov/mmwr/preview/mmwrhtml/rr5516a1.htm"),
    ("weiss2020_artnet", "Weiss KM, et al. Egocentric sexual networks of men who have sex with men in the United States: results from the ARTnet study. Epidemics 2020;30:100386 (one-time partnership rate 0.163/week; quartiles 0.000, 0.038, 0.154).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC7089812"),
    ("chandra2011_nsfg", "Chandra A, et al. Sexual behavior, sexual attraction, and sexual identity in the United States: data from the 2006-2008 National Survey of Family Growth. Natl Health Stat Report 2011;(36) (Tables 1-2: opposite-sex partners in the last 12 months).", "https://www.cdc.gov/nchs/data/nhsr/nhsr036.pdf"),
    ("nsfg_keystats_2015_2019", "NSFG Key Statistics, 2015-2019: STD/HIV risk-related behaviors in the last 12 months, ages 15-49 (five or more opposite-sex partners: women 2.0%, men 2.9%).", "https://www.cdc.gov/nchs/nsfg/key-statistics/s.html"),
    ("torrone2014_ct_nhanes", "Torrone E, Papp J, Weinstock H. Prevalence of Chlamydia trachomatis genital infection among persons aged 14-39 years - United States, 2007-2012. MMWR 2014;63(38):834-8.", "https://www.cdc.gov/MMWR/preview/mmwrhtml/mm6338a3.htm"),
    ("sonnenberg2013_natsal3", "Sonnenberg P, et al. Prevalence, risk factors, and uptake of interventions for sexually transmitted infections in Britain: findings from the National Surveys of Sexual Attitudes and Lifestyles (Natsal). Lancet 2013;382:1795-806 (Tables 2-3).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3899025/"),
    ("jin2007_him", "Jin F, et al. Incidence and risk factors for urethral and anal gonorrhoea and chlamydia in a cohort of HIV-negative homosexual men: the Health in Men Study. Sex Transm Infect 2007;83:113-9.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC2598603/"),
    ("amis2019", "Abara WE, Kirkcaldy RD, Bernstein KT, Zlotorzynska M, Sanchez T. Acceptability of a gonococcal vaccine among sexually active men who have sex with men. Sex Transm Dis 2022;49:76-80 (American Men's Internet Survey 2019: STI testing in the past 12 months 47.5%; PrEP use in the past 12 months 20.3%).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10207945/"),
    ("woodhall2015_natsal3", "Woodhall SC, Soldan K, Sonnenberg P, et al. Is chlamydia screening and testing in Britain reaching young adults at risk of infection? Findings from the third National Survey of Sexual Attitudes and Lifestyles (Natsal-3). Sex Transm Infect 2016;92:218-27.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4853535"),
    ("amis2017_extragenital", "de Voux A, Bernstein KT, Kirkcaldy RD, Zlotorzynska M, Sanchez T. Self-reported extragenital chlamydia and gonorrhea testing in the past 12 months among men who have sex with men in the United States - American Men's Internet Survey, 2017. Sex Transm Dis 2019;46:563-70 (42% any STI test in the past 12 months; 16% extragenital).", "https://pmc.ncbi.nlm.nih.gov/articles/PMC6702959"),
    ("mizushima2023_prep_hbv", "Mizushima D, Takano M, Aoki T, et al. Effect of tenofovir-based HIV pre-exposure prophylaxis against HBV infection in men who have sex with men. Hepatology 2023;77:2084-92.", "https://pubmed.ncbi.nlm.nih.gov/36960800/"),
    ("falade2015_macs_hbv", "Falade-Nwulia O, Seaberg EC, Snider AE, et al. Incident hepatitis B virus infection in HIV-infected and HIV-uninfected men who have sex with men from pre-HAART to HAART periods: a cohort study. Ann Intern Med 2015;163:673-80.", "https://pubmed.ncbi.nlm.nih.gov/26457744/"),
    ("wu2025_croprep_hbv", "Wu ZH, Zhu YY, Huang XJ, et al. The role of tenofovir-based HIV pre-exposure prophylaxis in preventing HBV infection among men who have sex with men: insights from China. Infect Dis Poverty 2025;14:31.", "https://pubmed.ncbi.nlm.nih.gov/40287745/"),
    ("shilaih2016_hbv", "Shilaih M, Marzel A, Scherrer AU, et al. Dually active HIV/HBV antiretrovirals as protection against incident hepatitis B infections: potential for prophylaxis. J Infect Dis 2016;214:599-606.", "https://pubmed.ncbi.nlm.nih.gov/27190182/"),
    ("heuft2014_hbv", "Heuft MM, Houba SM, van den Berk GE, et al. Protective effect of hepatitis B virus-active antiretroviral therapy against primary hepatitis B virus infection. AIDS 2014;28:999-1005.", "https://pubmed.ncbi.nlm.nih.gov/24685742/"),
    ("gatanaga2013_hbv", "Gatanaga H, Hayashida T, Tanuma J, et al. Prophylactic effect of antiretroviral therapy on hepatitis B virus infection. Clin Infect Dis 2013;56:1812-9.", "https://pubmed.ncbi.nlm.nih.gov/23487374/"),
    ("lee2026_hbv_tdf_sparing", "Lee TH, Bhattacharya D, Kim HN. Don't drop the B: risk of hepatitis B virus infection and reactivation in the era of tenofovir-sparing regimens for treatment and prevention of HIV. Clin Infect Dis 2026;83:729-36.", "https://pubmed.ncbi.nlm.nih.gov/42200461/"),
    # v0.27: the literature on why risk rises slowly with partner count (no parameter rows: the values are tried as NetOptions in the network appendix, §A2)
    ("althaus2015_sex_acts", "Althaus CL, Choisy M, Alizon S, CSF group. How sex acts scale with the number of sex partners: evidence from Chlamydia trachomatis data and implications for control. PeerJ PrePrints 2015;3:e940v2 (Natsal-2, n = 2,824: heterosexual sex acts in the last 4 weeks = 6.64 (6.20-7.09) + 0.17 (0.01-0.33) x new partners in the last year).", "https://doi.org/10.7287/peerj.preprints.940v2"),
    ("nordvik2006_encounters", "Nordvik MK, Liljeros F. Number of sexual encounters involving intercourse and the transmission of sexually transmitted infections. Sex Transm Dis 2006;33:342-9.", "https://doi.org/10.1097/01.olq.0000194601.25488.b8"),
    ("althaus2012_ct_models", "Althaus CL, Turner KME, Schmid BV, Heijne JCM, Kretzschmar M, Low N. Transmission of Chlamydia trachomatis through sexual partnerships: a comparison between three individual-based models and empirical data. J R Soc Interface 2012;9:136-46.", "https://doi.org/10.1098/rsif.2011.0131"),
    ("jenness2017_sti_prep", "Jenness SM, Weiss KM, Goodreau SM, et al. Incidence of gonorrhea and chlamydia following human immunodeficiency virus preexposure prophylaxis among men who have sex with men: a modeling study. Clin Infect Dis 2017;65:712-8.", "https://doi.org/10.1093/cid/cix439"),
    ("johnson2016_frameworks", "Johnson LF, Geffen N. A comparison of two mathematical modeling frameworks for evaluating sexually transmitted infection epidemiology. Sex Transm Dis 2016;43:139-46.", "https://doi.org/10.1097/OLQ.0000000000000412"),
    ("spicknall2019_ng_sites", "Spicknall IH, Mayer KH, Aral SO, Romero-Severson EO. Assessing uncertainty in an anatomical site-specific gonorrhea transmission model of men who have sex with men. Sex Transm Dis 2019;46:321-8.", "https://doi.org/10.1097/OLQ.0000000000000953"),
    ("whittles2017_ng", "Whittles LK, White PJ, Didelot X. Estimating the fitness cost and benefit of cefixime resistance in Neisseria gonorrhoeae to inform prescription policy: a modelling study. PLoS Med 2017;14:e1002416.", "https://doi.org/10.1371/journal.pmed.1002416"),
    ("jenness2022_partner_services", "Jenness SM, Le Guillou A, Lyles C, Bernstein KT, Krupinsky K, Enns EA, Sullivan PS, Delaney KP. The role of HIV partner services in the modern biomedical HIV prevention era: a network modeling study. Sex Transm Dis 2022;49:801-7.", "https://doi.org/10.1097/OLQ.0000000000001711"),
    ("jenness2022_partner_services_app", "Jenness SM, et al. Supplementary technical appendix to: The role of HIV partner services in the modern biomedical HIV prevention era (Sex Transm Dis 2022). ARTnet: ongoing main and casual partners (Section 3.1.1, Supplemental Table 1), one-time anal-sex contacts a week by quintile and by number of ongoing partners (Section 3.1.6-3.1.7, Supplemental Table 4), Poisson model of anal acts a year in main and casual partnerships (Section 4.1, Supplemental Table 5).", "https://cdn-links.lww.com/permalink/olq/a/olq_00_00_2022_09_18_jenness_std220373_sdc1.pdf"),
    ("goodreau2017_disparities", "Goodreau SM, Rosenberg ES, Jenness SM, et al. Sources of racial disparities in HIV prevalence in men who have sex with men in Atlanta, GA, USA: a modelling study. Lancet HIV 2017;4:e311-20.", "https://doi.org/10.1016/S2352-3018(17)30067-X"),
    ("goodreau2017_disparities_app", "Goodreau SM, et al. Supplementary technical appendix to: Sources of racial disparities in HIV prevalence in men who have sex with men in Atlanta (Lancet HIV 2017). Involvement and MAN Project, Atlanta 2010-14 (999 men aged 18-40): main x casual degree (Section 3.1.1), one-time contacts by degree and quintile (3.1.2-3.1.3), anal acts a week in main and casual partnerships (4.2).", "https://epimodel.github.io/sismid/0_nme_prep/pdf/Goodreau-LancetHIV-RacialDisparities-App.pdf"),
    # v0.29: heterosexual cohorts with chlamydia incidence by new partners (validation targets), the first incidence data for that system
    ("walker2012_ct_incidence", "Walker J, Tabrizi SN, Fairley CK, et al. Chlamydia trachomatis incidence and re-infection among young women - behavioural and microbiological characteristics. PLoS One 2012;7(5):e37778.", "https://doi.org/10.1371/journal.pone.0037778"),
    ("aghaizu2014_ct_incidence", "Aghaizu A, Reid F, Kerry S, et al. Frequency and risk factors for incident and redetected Chlamydia trachomatis infection in sexually active, young, multi-ethnic women: a community based cohort study. Sex Transm Infect 2014;90:524-8.", "https://doi.org/10.1136/sextrans-2014-051607"),
    # v0.31: condoms against HSV-2, incidence of HIV and HSV-2 among MSM by partner count, and how long people stay in a high-activity group
    ("stanaway2012_hsv_condoms", "Stanaway JD, Wald A, Martin ET, Gottlieb SL, Magaret AS. Case-crossover analysis of condom use and herpes simplex virus type 2 acquisition. Sex Transm Dis 2012;39(5):388-93.", "https://pubmed.ncbi.nlm.nih.gov/22504606/"),
    ("wald2005_hsv_condoms", "Wald A, Langenberg AG, Krantz E, et al. The relationship between condom use and herpes simplex virus acquisition. Ann Intern Med 2005;143(10):707-13.", "https://doi.org/10.7326/0003-4819-143-10-200511150-00007"),
    ("gallo2008_hsv", "Gallo MF, Warner L, Macaluso M, et al. Risk factors for incident herpes simplex type 2 virus infection among women attending a sexually transmitted disease clinic. Sex Transm Dis 2008;35(7):679-85.", "https://doi.org/10.1097/OLQ.0b013e31816fcaf8"),
    ("corey2004_valacyclovir", "Corey L, Wald A, Patel R, et al. Once-daily valacyclovir to reduce the risk of transmission of genital herpes. N Engl J Med 2004;350(1):11-20.", "https://doi.org/10.1056/NEJMoa035144"),
    ("gottlieb2004_hsv", "Gottlieb SL, Douglas JM, Foster M, et al. Incidence of herpes simplex virus type 2 infection in 5 sexually transmitted disease (STD) clinics and the effect of HIV/STD risk-reduction counseling. J Infect Dis 2004;190(6):1059-67.", "https://doi.org/10.1086/423323"),
    ("noell2001", "Noell J, Rohde P, Ochs L, et al. Incidence and prevalence of chlamydia, herpes, and viral hepatitis in a homeless adolescent population. Sex Transm Dis 2001;28(1):4-10.", "https://doi.org/10.1097/00007435-200101000-00003"),
    ("koblin2006_explore", "Koblin BA, Husnik MJ, Colfax G, et al. Risk factors for HIV infection among men who have sex with men. AIDS 2006;20(5):731-9.", "https://pubmed.ncbi.nlm.nih.gov/16514304/"),
    ("brown2006_explore", "Brown EL, Wald A, Hughes JP, et al. High risk of human immunodeficiency virus in men who have sex with men with herpes simplex virus type 2 in the EXPLORE study. Am J Epidemiol 2006;164(8):733-41.", "https://doi.org/10.1093/aje/kwj270"),
    ("humblet2003_core", "Humblet O, Paul C, Dickson N. Core group evolution over time: high-risk sexual behavior in a birth cohort between sexual debut and age 26. Sex Transm Dis 2003;30(11):818-24.", "https://doi.org/10.1097/01.OLQ.0000097102.42149.11"),
    # v0.32: trichomoniasis: how long it lasts untreated, the share with symptoms, condoms
    ("lewis2021_tv", "Lewis FMT, Spicknall IH, Flagg EW, Papp JR, Kreisel KM. Incidence and prevalence of Trichomonas vaginalis infection among persons aged 15 to 59 years: United States, 2018. Sex Transm Dis 2021;48(4):232-7.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC10240849"),
    ("vanderpol2005_tv", "Van Der Pol B, Williams JA, Orr DP, Batteiger BE, Fortenberry JD. Prevalence, incidence, natural history, and response to treatment of Trichomonas vaginalis infection among adolescent women. J Infect Dis 2005;192(12):2039-44.", "https://doi.org/10.1086/498217"),
    ("hernandez2021_tv", "Hernandez-Buelvas L, Camargo M, Sanchez R, Patarroyo ME, Patarroyo MA. Trichomonas vaginalis follow-up and persistence in Colombian women. Sci Rep 2021;11:22597.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC8604905"),
    ("krieger1993_tv", "Krieger JN, Verdon M, Siegel N, Holmes KK. Natural history of urogenital trichomoniasis in men. J Urol 1993;149(6):1455-8.", "https://doi.org/10.1016/S0022-5347(17)36414-5"),
    ("vangerwen2024_tv", "Van Gerwen OT, Aaron KJ, Schroeder J, Kissinger PJ, Muzny CA. Spontaneous resolution of Trichomonas vaginalis infection in men. Sex Transm Infect 2024;100(7):450-3.", "https://doi.org/10.1136/sextrans-2024-056160"),
    ("meites2013_tv_clinics", "Meites E, Llata E, Braxton J, Schwebke JR, Bernstein KT, Pathela P, Asbel LE, Kerani RP, Mettenbrink CJ, Weinstock HS. Trichomonas vaginalis in selected US sexually transmitted disease clinics: testing, screening, and prevalence. Sex Transm Dis 2013;40(11):865-9.", "https://doi.org/10.1097/OLQ.0000000000000038"),
    ("baron2026_sti_testing", "Baron JM, LaMarche Heaney D. Real world patterns of sexually transmitted infection testing in the US reveal substantial under testing and wide geographic and inter-provider variation. Sex Transm Dis 2026;53(10):746-53.", "https://doi.org/10.1097/OLQ.0000000000002364"),
    ("macaluso2007_semen", "Macaluso M, Blackwell R, Jamieson DJ, Kulczycki A, Chen MP, Akers R, et al. Efficacy of the male latex condom and of the female polyurethane condom as barriers to semen during intercourse: a randomized clinical trial. Am J Epidemiol 2007;166(1):88-96.", ""),
    ("duerr2011_condoms", "Duerr A, Gallo MF, Warner L, Jamieson DJ, Kulczycki A, Macaluso M. Assessing male condom failure and incorrect use. Sex Transm Dis 2011;38(7):580-6.", ""),
    ("rose2009_ychrom", "Rose E, DiClemente RJ, Wingood GM, Sales JM, Latham TP, Crosby RA, et al. The validity of teens' and young adults' self-reported condom use. Arch Pediatr Adolesc Med 2009;163(1):61-4.", ""),
    ("rosenbaum2014_ychrom", "Rosenbaum JE, Zenilman J, Melendez J, Rose E, Wingood G, DiClemente R. Telling truth from Ys: an evaluation of whether the accuracy of self-reported semen exposure assessed by a semen Y-chromosome biomarker predicts pregnancy in a longitudinal cohort study of pregnancy. Sex Transm Infect 2014;90(6):479-84.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4929791"),
    ("jadack2006_ychrom", "Jadack RA, Yuenger J, Ghanem KG, Zenilman J. Polymerase chain reaction detection of Y-chromosome sequences in vaginal fluid of women accessing a sexually transmitted disease clinic. Sex Transm Dis 2006;33(1):22-5.", ""),
    ("mose2013_psa", "Mose F, Newman LP, Njunguna R, Tamooh H, John-Stewart G, Farquhar C, Kiarie J. Biomarker evaluation of self-reported condom use among women in HIV-discordant couples. Int J STD AIDS 2013;24(7):537-40.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC4006961"),
    ("warner2005_crossover", "Warner L, Macaluso M, Austin HD, Kleinbaum DK, Artz L, Fleenor ME, et al. Application of the case-crossover design to reduce unmeasured confounding in studies of condom effectiveness. Am J Epidemiol 2005;161(8):765-73.", ""),
    ("ahmed2001_condoms", "Ahmed S, Lutalo T, Wawer M, Serwadda D, Sewankambo NK, Nalugoda F, et al. HIV incidence and sexually transmitted disease prevalence associated with condom use: a population study in Rakai, Uganda. AIDS 2001;15(16):2171-9.", ""),
    ("pazbailey2005_condoms", "Paz-Bailey G, Koumans EH, Sternberg M, Pierce A, Papp J, Unger ER, et al. The effect of correct and consistent condom use on chlamydial and gonococcal infection among urban adolescents. Arch Pediatr Adolesc Med 2005;159(6):536-42.", ""),
    ("sanchez2003_condoms", "Sanchez J, Campos PE, Courtois B, Gutierrez L, Carrillo C, Alarcon J, et al. Prevention of sexually transmitted diseases (STDs) in female sex workers: prospective evaluation of condom promotion and strengthened STD services. Sex Transm Dis 2003;30(4):273-9.", ""),
    ("crosby2003_condoms", "Crosby RA, DiClemente RJ, Wingood GM, Lang D, Harrington KF. Value of consistent condom use: a study of sexually transmitted disease prevention among African American adolescent females. Am J Public Health 2003;93(6):901-2.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC1447864"),
    ("crosby2012_condoms", "Crosby RA, Charnigo RA, Weathers C, Caliendo AM, Shrier LA. Condom effectiveness against non-viral sexually transmitted infections: a prospective study using electronic daily diaries. Sex Transm Infect 2012;88(7):484-9.", "https://pmc.ncbi.nlm.nih.gov/articles/PMC3502658"),
    ("gallo2007_condoms", "Gallo MF, Steiner MJ, Warner L, et al. Self-reported condom use is associated with reduced risk of chlamydia, gonorrhea, and trichomoniasis. Sex Transm Dis 2007;34(10):829-33.", "https://doi.org/10.1097/OLQ.0b013e318073bd71"),
    # v0.35: trichomoniasis transmission per act, from concordance within couples
    ("bochner2017", "Bochner AF, Baeten JM, Rustagi AS, Nakku-Joloba E, Lingappa JR, Mugo NR, et al. A cross-sectional analysis of Trichomonas vaginalis infection among heterosexual HIV-1 serodiscordant African couples. Sex Transm Infect 2017;93(7):520-9.", ""),
    # v0.38: urethral chlamydia among MSM, and papers that are only in EXCLUDED_REFERENCES.md or the network appendix's Table A5.6
    ("liu2026_weekly", "Liu Y, She B, Hu Y, Zhang L, Li G, Lu F, et al. Incidence and clearance of Neisseria gonorrhoea and Chlamydia trachomatis at various anatomical sites among men who have sex with men and association with sexual acts: a 12-week prospective cohort study. J Infect Public Health 2026;19:103221.", "https://doi.org/10.1016/j.jiph.2026.103221"),
    ("mcmillan2005_coinfection", "McMillan A, Manavi K, Young H. Concurrent gonococcal and chlamydial infections among men attending a sexually transmitted diseases clinic. Int J STD AIDS 2005;16:357-61.", ""),
    ("khaw2012_coinfection", "Khaw C, Li B, Waddell R. Epidemiological treatment for chlamydia co-infection in men who have sex with men (MSM) with a presumptive diagnosis of urethral gonorrhoea in South Australia. Sex Transm Infect 2012 (letter, online 6 July 2012).", ""),
    ("helms2008_tv", "Helms DJ, Mosure DJ, Metcalf CA, Douglas JM Jr, Malotte CK, Paul SM, Peterman TA. Risk factors for prevalent and incident Trichomonas vaginalis among women attending three sexually transmitted disease clinics. Sex Transm Dis 2008;35(5):484-8.", ""),
    # v0.47: a partner known to have herpes or HIV
    ("rodger2019_partner2", "Rodger AJ, Cambiano V, Bruun T, et al. Risk of HIV transmission through condomless sex in serodifferent gay couples with the HIV-positive partner taking suppressive antiretroviral therapy (PARTNER): final results of a multicentre, prospective, observational study. Lancet 2019;393(10189):2428-38.", "https://doi.org/10.1016/S0140-6736(19)30418-0"),
    ("rodger2016_partner", "Rodger AJ, Cambiano V, Bruun T, et al. Sexual activity without condoms and risk of HIV transmission in serodifferent couples when the HIV-positive partner is using suppressive antiretroviral therapy. JAMA 2016;316(2):171-81.", "https://doi.org/10.1001/jama.2016.5148"),
    ("bavinton2018_opposites", "Bavinton BR, Pinto AN, Phanuphak N, et al. Viral suppression and HIV transmission in serodiscordant male couples: an international, prospective, observational, cohort study. Lancet HIV 2018;5(8):e438-47.", "https://doi.org/10.1016/S2352-3018(18)30132-2"),
    ("cohen2016_hptn052", "Cohen MS, Chen YQ, McCauley M, et al. Antiretroviral therapy for the prevention of HIV-1 transmission. N Engl J Med 2016;375(9):830-9.", "https://doi.org/10.1056/NEJMoa1600693"),
    ("cdc_nhss_care_2024", "CDC. National HIV Prevention and Care Objectives (National HIV Surveillance System: people with diagnosed HIV who received care and had viral suppression in 2024).", "https://www.cdc.gov/hiv-data/nhss/national-hiv-prevention-and-care-objectives.html"),
    ("cdc_mmp_2024", "CDC. Behavioral and clinical characteristics of people with HIV (Medical Monitoring Project, 2024 cycle, June 2024 to May 2025).", "https://www.cdc.gov/hiv-data/mmp/behavioral-clinical-characteristics-pwh.html"),
    ("cdc_nhss_care_2024_tables", "CDC. National HIV Prevention and Care Objectives, 2024: data release tables (National HIV Surveillance System; workbook).", "https://www.cdc.gov/hiv-data/media/files/2026/04/national_hiv_prevention_care_objectives_data_release_tables_2024.xlsx"),
    ("cdc_mmp_2024_tables", "CDC. Behavioral and clinical characteristics of people with HIV, 2024 cycle: data tables (Medical Monitoring Project; workbook).", "https://www.cdc.gov/hiv-data/media/files/2026/08/2024-MMP-Tables.xlsx"),
    # v0.48: how many partners men with and without a main partner have (background to the scenario model's partner counts; no row rests on it)
    ("rosenberg2011_msm_partners", "Rosenberg ES, Sullivan PS, DiNenno EA, Salazar LF, Sanchez TH. Number of casual male sexual partners and associated factors among men who have sex with men: results from the National HIV Behavioral Surveillance system. BMC Public Health 2011;11:189.", "https://doi.org/10.1186/1471-2458-11-189"),
    # v0.49: studies of couples that the scenario model is tested on (data/couple_targets.yaml). No parameter rests on any of them, and none may rest on
    # one that is a test: a study behind an input can't count as evidence (docs/scenario_tests.md, rule 8)
    ("schillinger2016_ct_couples", "Schillinger JA, Katz BP, Markowitz LE, et al. Genotype-Specific Concordance of Chlamydia trachomatis Genital Infection Within Heterosexual Partnerships. Sex Transm Dis 2016;43(12):741-749. Chlamydia in both partners, 128 couples.", "https://doi.org/10.1097/olq.0000000000000525"),
    ("lin1998_urethritis", "Lin JS, Donegan SP, Heeren TC, et al. Transmission of Chlamydia trachomatis and Neisseria gonorrhoeae among men with urethritis and their female sex partners. J Infect Dis 1998;178(6):1707-12. Chlamydia and gonorrhea in the partners of men with urethritis; listed, 16% of the partners examined.", "https://doi.org/10.1086/314485"),
    ("lycke1980_gc", "Lycke E, Löwhagen GB, Hallhagen G, et al. The risk of transmission of genital Chlamydia trachomatis infection is less than that of genital Neisseria gonorrhoeae infection. Sex Transm Dis 1980;7(1):6-10. Gonorrhea and chlamydia by culture in patients and their partners.", "https://doi.org/10.1097/00007435-198001000-00002"),
    ("cornelisse2017_ct_couples", "Cornelisse VJ, Sherman CJ, Hocking JS, et al. Concordance of chlamydia infections of the rectum and urethra in same-sex male partnerships: a cross-sectional analysis. BMC Infect Dis 2017;17(1):22. Chlamydia by body site in 473 male couples; listed.", "https://doi.org/10.1186/s12879-016-2141-7"),
    ("cornelisse2017_ct_couples_app", "Cornelisse VJ, Sherman CJ, Hocking JS, et al. Additional file 1 of: Concordance of chlamydia infections of the rectum and urethra in same-sex male partnerships (BMC Infect Dis 2017;17:22). Figure S1, who was included; Tables S1a and S1b, urethral and rectal chlamydia in the 416 couples without urethral symptoms.", "https://doi.org/10.1186/s12879-016-2141-7"),
    ("mertz1992_hsv", "Mertz GJ, Benedetti J, Ashley R, et al. Risk factors for the sexual transmission of genital herpes. Ann Intern Med 1992;116(3):197-202. Herpes in the partners of people who have it; listed, 14 infections.", "https://doi.org/10.7326/0003-4819-116-3-197"),
    ("mujugira2013_acyclovir", "Mujugira A, Magaret AS, Celum C, et al. Daily acyclovir to decrease herpes simplex virus type 2 (HSV-2) transmission from HSV-2/HIV-1 coinfected persons: a randomized controlled trial. J Infect Dis 2013;208(9):1366-74. Herpes from a partner on daily therapy; a consistency check (the couples are those of Magaret 2016).", "https://doi.org/10.1093/infdis/jit333"),
    ("golden2005_ept", "Golden MR, Whittington WL, Handsfield HH, et al. Effect of expedited treatment of sex partners on recurrent or persistent gonorrhea or chlamydial infection. N Engl J Med 2005;352(7):676-85. Trial of treating partners without an examination, chlamydia and gonorrhea.", "https://doi.org/10.1056/nejmoa041681"),
    ("schillinger2003_pdpt", "Schillinger JA, Kissinger P, Calvet H, et al. Patient-delivered partner treatment with azithromycin to prevent repeated Chlamydia trachomatis infection among women: a randomized, controlled trial. Sex Transm Dis 2003;30(1):49-56. Trial of women taking treatment to their partners, chlamydia; repeat infection by treatment (listed) and by new partners.", "https://doi.org/10.1097/00007435-200301000-00011"),
    ("kissinger2006_tv", "Kissinger P, Schmidt N, Mohammed H, et al. Patient-delivered partner treatment for Trichomonas vaginalis infection: a randomized controlled trial. Sex Transm Dis 2006;33(7):445-50. Trial of partner treatment, trichomoniasis.", "https://doi.org/10.1097/01.olq.0000204511.84485.4c"),
    ("schwebke2010_tv", "Schwebke JR, Desmond RA. A randomized controlled trial of partner notification methods for prevention of trichomoniasis in women. Sex Transm Dis 2010;37(6):392-6. Trial of partner treatment, trichomoniasis.", "https://doi.org/10.1097/olq.0b013e3181dd1691"),
    ("whittington2001_ct", "Whittington WL, Kent C, Kissinger P, et al. Determinants of persistent and recurrent Chlamydia trachomatis infection in young women: results of a multicenter cohort study. Sex Transm Dis 2001;28(2):117-23. Repeat chlamydia by whether the partners were treated.", "https://doi.org/10.1097/00007435-200102000-00011"),
    ("niccolai2011_ct_repeat", "Niccolai LM, Livingston KA, Laufer AS, et al. Behavioural sources of repeat Chlamydia trachomatis infections: importance of different sex partners. Sex Transm Infect 2011;87(3):248-53. Repeat chlamydia by sex with an untreated partner and with new partners.", "https://doi.org/10.1136/sti.2010.045484"),
    ("gray2025_opposites", "Gray J, Jin F, Phanuphak N, et al. Diagnoses of sexually transmissible infections in HIV-serodiscordant male couples in Australia, Brazil and Thailand. Sex Health 2025;22:SH24208. Opposites Attract: new chlamydia, gonorrhea and syphilis by outside partners.", "https://doi.org/10.1071/sh24208"),
    ("kenyon2017_tv", "Kenyon CR, Buyze J, Klebanoff M, et al. Incident Trichomonas vaginalis Is Associated With Partnership Concurrency: A Longitudinal Cohort Study. Sex Transm Dis 2017;44(11):695-699. New trichomoniasis by whether the partner has others.", "https://doi.org/10.1097/olq.0000000000000668"),
    ("drumright2004_concurrency", "Drumright LN, Gorbach PM, Holmes KK. Do people really know their sex partners? Concurrency, knowledge of partner behavior, and sexually transmitted infections within partnerships. Sex Transm Dis 2004;31(7):437-42. Curable infections in new couples by outside partners.", "https://doi.org/10.1097/01.olq.0000129949.30114.37"),
    ("weir2015_jamaica", "Weir SS, Figueroa JP, Byfield LL, et al. \"Do you think your main partner has other sex partners?\" A simple question provides insight into sexual risk in Jamaica. Int J STD AIDS 2015;26(1):37-41. Infections by whether the main partner is thought to have others; listed, the body sites sampled are not given.", "https://doi.org/10.1177/0956462414529096"),
    ("jennings2004_concurrency", "Jennings J, Glass B, Parham P, et al. Sex partner concurrency, geographic context, and adolescent sexually transmitted infections. Sex Transm Dis 2004;31(12):734-9. Chlamydia and gonorrhea in young women by outside partners.", "https://doi.org/10.1097/01.olq.0000145850.12858.87"),
    # v0.50: partners notifying each other about a positive test
    ("braun2018_pn_lima", "Braun HM, Segura ER, Lake JE, et al. Individual and partnership factors associated with anticipated versus actual partner notification following STI diagnosis among men who have sex with men and/or with transgender women in Lima, Peru. Sex Transm Infect 2018;94(8):607-10.", "https://doi.org/10.1136/sextrans-2017-053292"),
    ("charoen2017_pn_bangkok", "Charoenwatanachokchai A, Marin N, Phonrat B, Dhitavat J. Partner notification outcomes among male gonorrhea patients at Bangrak Hospital, Bangkok, Thailand. Southeast Asian J Trop Med Public Health 2017;48(2):367-75.", "https://pubmed.ncbi.nlm.nih.gov/29642299/"),
    ("wang2020_pn_shenzhen", "Wang C, Zhao P, Tang W, et al. Partner notification among persons with early syphilis in Shenzhen, China, 2011-2017: implications for practice and policy. Sex Transm Dis 2020;47(4):232-7.", "https://doi.org/10.1097/OLQ.0000000000001135"),
    ("vanaar2012_pn_msm", "van Aar F, Schreuder I, van Weert Y, et al. Current practices of partner notification among MSM with HIV, gonorrhoea and syphilis in the Netherlands: an urgent need for improvement. BMC Infect Dis 2012;12:114.", "https://doi.org/10.1186/1471-2334-12-114"),
    ("mcmahon2025_pn_types", "McMahon BL, Buitendam E, Symonds M, et al. Use of a five-category partner-type classification within a chlamydia and gonorrhoea service evaluation highlights opportunities for targeted partner notification to improve STI control. Sex Transm Infect 2025;101(1):55-8.", "https://doi.org/10.1136/sextrans-2024-056108"),
    ("estcourt2022_lustrum", "Estcourt CS, Stirrup O, Copas A, et al. Accelerated partner therapy contact tracing for people with chlamydia (LUSTRUM): a crossover cluster-randomised controlled trial. Lancet Public Health 2022;7(10):e853-65.", "https://doi.org/10.1016/S2468-2667(22)00204-3"),
    ("estcourt2015_apt_pilot", "Estcourt CS, Sutcliffe LJ, Copas A, et al. Developing and testing accelerated partner therapy for partner notification for people with genital Chlamydia trachomatis diagnosed in primary care: a pilot randomised controlled trial. Sex Transm Infect 2015;91(8):548-54.", "https://doi.org/10.1136/sextrans-2014-051994"),
    ("rowlinson2020_epi_tx", "Rowlinson E, Golden MR, Berzkalns A, Thibault C, Barbee LA. Epidemiologic treatment for contacts to Neisseria gonorrhoeae and Chlamydia trachomatis infection in sexually transmitted disease clinic patients in Seattle, WA; 1994 to 2018. Sex Transm Dis 2020;47(10):665-71.", "https://doi.org/10.1097/OLQ.0000000000001234"),
    ("teker2026_pn_amsterdam", "Teker B, Schim van der Loeff MF, Deden L, et al. Evaluating a new partner management strategy for bacterial sexually transmitted infections after a change in 2020 in Amsterdam, the Netherlands, 2017 to 2023. Euro Surveill 2026;31(22).", "https://doi.org/10.2807/1560-7917.ES.2026.31.22.2500754"),
    ("hall2025_pn_sydney", "Hall K, Lu H, Wong A, McNulty A, Bourne C. Factors associated with time to presentation to Sydney Sexual Health Centre, Australia, after STI contact notification. Sex Health 2025;22:SH24230. Read as an abstract only.", "https://doi.org/10.1071/SH24230"),
    ("althaus2014_hta", "Althaus CL, Turner KME, Mercer CH, et al. Effectiveness and cost-effectiveness of traditional and new partner notification technologies for curable sexually transmitted infections: observational study, systematic reviews and mathematical modelling. Health Technol Assess 2014;18(2).", "https://doi.org/10.3310/hta18020"),
    # v0.50: what the studies of couples are given for routine tests and for notification (couple_targets.yaml)
    ("hammar1972_tracing", "Hammar H, Ljungberg L. Factors affecting contact tracing of gonorrhoea. Acta Derm Venereol 1972;52:233-40. Tracing by Swedish law, Uppsala 1969.", "https://doi.org/10.2340/0001555552233240"),
    ("ramstedt1991_thesis", "Ramstedt K. An epidemiological approach to sexually transmitted diseases, with special reference to contact tracing and screening. Thesis, University of Gothenburg. Acta Derm Venereol Suppl 1991;157:1-45.", "https://pubmed.ncbi.nlm.nih.gov/1927207/"),
    ("mmwr2009_ct_screening", "CDC. Chlamydia screening among sexually active young female enrollees of health plans: United States, 2000-2007. MMWR 2009;58(14):362-5.", "https://pubmed.ncbi.nlm.nih.gov/19373196/"),
    ("holt2014_msm_sti_tests", "Holt M, Hull P, Lea T, et al. Comprehensive testing for, and diagnosis of, sexually transmissible infections among Australian gay and bisexual men: findings from repeated, cross-sectional behavioural surveillance, 2003-2012. Sex Transm Infect 2014;90(3):208-15.", "https://doi.org/10.1136/sextrans-2013-051294"),
    ("taleghani2019_pn_africa", "Taleghani S, Joseph-Davey D, West SB, et al. Acceptability and efficacy of partner notification for curable sexually transmitted infections in sub-Saharan Africa: a systematic review. Int J STD AIDS 2019;30(3):292-303.", "https://doi.org/10.1177/0956462418803983"),
]


def infer_basis(r):
    n = r["notes"].lower()
    src = r["sources"]
    if "user_scenario" in src:
        return "scenario"
    if src in ("definition",) or r["param_id"].startswith(("hpv_vaccine_available", "hpv_vaccine_licensed", "hpv_vaccine_type_coverage")) and r["quality"] == "A":
        return "definitional"
    if any(k in n for k in ("extrapolat", "carried", "proxy", "msm model", "msm/tgw", "pooled mostly msm", "as 1996", "assumed similar", "assumed near", "assumed >=", "from memory")):
        return "extrapolated"
    if "derived" in n or "scaled" in n:
        return "derived"
    if r["quality"] == "X":
        return "assumed"
    return "measured"


_bad = []
for r in rows:
    if not r["basis"]:
        r["basis"] = infer_basis(r)
    if r["basis"] in ("extrapolated", "derived") and len(r["notes"]) < 40:
        _bad.append(f"{r['param_id']} {r['pathogen']} {r['era']} {r['population']} {r['host']} {r['act']}: {r['basis']} row needs a note saying what it comes from: {r['notes']!r}")
if _bad:
    raise SystemExit("\n".join(_bad))

with open(ROOT / "data" / "parameters.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=COLS)
    w.writeheader()
    w.writerows(rows)

# Identifiers and open full-text links found by scripts/fetch_sources.py (committed; hand edits kept)
LINK_COLS = ["doi", "pmid", "pmcid", "fulltext_url"]
_links = {}
if (ROOT / "data" / "source_links.csv").exists():
    with open(ROOT / "data" / "source_links.csv", newline="") as f:
        _links = {r["source_id"]: r for r in csv.DictReader(f)}
_known = {sid for sid, *_ in SOURCES}
_stale = sorted(set(_links) - _known)
if _stale:
    raise SystemExit(f"data/source_links.csv has rows for unknown sources: {_stale}")
with open(ROOT / "data" / "sources.csv", "w", newline="") as f:
    w = csv.writer(f)
    w.writerow(["source_id", "citation", "url"] + LINK_COLS)
    for sid, citation, url in SOURCES:
        link = _links.get(sid, {})
        w.writerow([sid, citation, url] + [link.get(c, "") for c in LINK_COLS])
_unlinked = [sid for sid in _known if sid not in _links]
if _unlinked:
    print(f"{len(_unlinked)} sources not yet in data/source_links.csv: run scripts/fetch_sources.py")

for t in TARGETS:
    if t["source"] not in _known:
        raise SystemExit(f"validation target {t['cohort']} cites unknown source {t['source']!r}")
with open(ROOT / "data" / "validation_targets.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=TARGET_COLS)
    w.writeheader()
    w.writerows(TARGETS)

print(f"wrote {len(rows)} parameter rows, {len(SOURCES)} sources, {len(TARGETS)} validation targets")
