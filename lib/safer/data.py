"""Load, validate and sample the parameter dataset.

The dataset lives outside this package (default: ``<repo>/safer-dataset``) and is
expected to be replaced as the project evolves, so everything here reads only the
documented file layout:

    data/parameters.csv   one row per parameter x pathogen x era x pool x host x act
    data/sources.csv      bibliography (source_id, citation, url, doi, pmid, pmcid, fulltext_url)
    data/strategies.yaml  strategies, era availability, act profiles, scenario grid
    data/network.yaml     network model: systems, activity classes, behaviours, cohorts (optional)
    data/condom_studies.yaml  studies of infection among consistent condom users, which the model has to reproduce (optional)
    data/validation_targets.csv  cohort results by number of partners (optional)
"""

from __future__ import annotations

import copy
import csv
import hashlib
import math
import pathlib
from dataclasses import dataclass, field

import numpy as np
import yaml
from scipy import stats

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DEFAULT_DATASET = REPO_ROOT / "safer-dataset"

QUALITY = ("A", "B", "C", "X")
BASIS = ("measured", "derived", "extrapolated", "assumed", "scenario", "definitional")
POPULATIONS = ("all", "msw", "wsm", "msm", "wsw")
HOSTS = ("all", "f", "m")
DISTS = ("point", "uniform", "pert", "lognormal", "inverse_gamma")
KEY_FIELDS = ("pathogen", "era", "population", "host", "act")


@dataclass
class Dataset:
    root: pathlib.Path
    rows: list[dict]
    sources: dict[str, dict]
    config: dict
    _by_param: dict[str, list[int]] = field(default_factory=dict, repr=False)
    targets: list[dict] = field(default_factory=list, repr=False)   # validation_targets.csv rows (network model)

    @classmethod
    def load(cls, root: str | pathlib.Path | None = None, validate: bool = True) -> "Dataset":
        root = pathlib.Path(root) if root else DEFAULT_DATASET
        with open(root / "data" / "parameters.csv", newline="") as f:
            rows = list(csv.DictReader(f))
        with open(root / "data" / "sources.csv", newline="") as f:
            sources = {r["source_id"]: r for r in csv.DictReader(f)}
        with open(root / "data" / "strategies.yaml") as f:
            config = yaml.safe_load(f)
        config["strategies"] = expand_strategies(config)
        if (root / "data" / "network.yaml").exists():
            with open(root / "data" / "network.yaml") as f:
                config["network"] = yaml.safe_load(f)
        if (root / "data" / "condom_studies.yaml").exists():
            with open(root / "data" / "condom_studies.yaml") as f:
                config["condom_studies"] = yaml.safe_load(f)
        targets = []
        if (root / "data" / "validation_targets.csv").exists():
            with open(root / "data" / "validation_targets.csv", newline="") as f:
                targets = list(csv.DictReader(f))
        ds = cls(root, rows, sources, config, targets=targets)
        for i, r in enumerate(rows):
            ds._by_param.setdefault(r["param_id"], []).append(i)
        if validate:
            errors = ds.validate()
            if errors:
                raise ValueError("dataset validation failed:\n  " + "\n  ".join(errors))
        return ds

    def with_strategies(self, extra: dict[str, dict]) -> "Dataset":
        """A copy with additional (or replaced) strategies, for what-if runs that should not
        touch the dataset files. Each entry may set `base` to inherit from an existing strategy."""
        cfg = copy.deepcopy(self.config)
        for name, spec in extra.items():
            spec = dict(spec)
            base = copy.deepcopy(cfg["strategies"][spec.pop("base")]) if "base" in spec else {}
            base.update(spec)
            cfg["strategies"][name] = base
        cfg["strategies"] = expand_strategies(cfg)
        return Dataset(self.root, self.rows, self.sources, cfg, self._by_param, self.targets)

    def with_rows(self, edits: list[tuple[dict, dict]]) -> "Dataset":
        """A copy with some parameter rows changed, for what-if runs that should not touch the
        dataset files. Each edit is (fields a row must match, fields to set); it must match at
        least one row. Changed rows get their own draws (a row's stream is seeded by its key, and
        cached by its contents)."""
        rows = copy.deepcopy(self.rows)
        for match, change in edits:
            hit = [r for r in rows if all(r[k] == v for k, v in match.items())]
            if not hit:
                raise LookupError(f"with_rows: no row matches {match}")
            for r in hit:
                r.update({k: str(v) for k, v in change.items()})
        return Dataset(self.root, rows, self.sources, self.config, self._by_param, self.targets)

    # ------------------------------------------------------------ vocabulary
    @property
    def eras(self) -> list[str]:
        return list(self.config["availability"])

    @property
    def acts(self) -> list[str]:
        return [a for acts in self.config["condom_act_groups"].values() for a in acts]

    @property
    def pathogens(self) -> list[str]:
        seen = []
        for r in self.rows:
            for p in r["pathogen"].split(";"):
                if p != "all" and p not in seen:
                    seen.append(p)
        return seen

    def row_label(self, i: int) -> str:
        """Short human label. Act lists that are exactly a partner source site (site-specific
        prevalence rows) are shown as that site."""
        r = self.rows[i]
        sites = {frozenset(acts): site for site, acts in self.config.get("partner_source_sites", {}).items()}
        parts = [r["param_id"]]
        for k in KEY_FIELDS:
            v = r[k]
            if v == "all":
                continue
            if k == "act" and r["param_id"] == "prevalence" and frozenset(v.split(";")) in sites:
                v = f"partner {sites[frozenset(v.split(';'))]}"
            parts.append(v)
        return " | ".join(parts)

    PARAM_TEXT = {
        "acts_per_partnership": "Encounters per partner", "anal_acts_fraction": "Share of encounters with anal sex",
        "oral_acts_fraction": "Share of encounters with oral sex", "p_partnership_includes_anal": "Partnerships with anal sex",
        "p_partnership_includes_oral": "Partnerships with oral sex", "bacterial_test_sensitivity": "Test sensitivity",
        "syphilis_test_sensitivity": "Test sensitivity", "trich_test_sensitivity": "Test sensitivity",
        "trich_test_share": "Routine tests that look for it",
        "condom_effectiveness": "Condom effectiveness", "condom_use_prob_realistic": "Realistic condom use",
        "days_to_treatment_if_symptomatic": "Days to treatment if symptomatic",
        "diagnosed_relative_transmission": "Transmission by diagnosed partners", "doxypep_efficacy": "DoxyPEP efficacy",
        "focal_age_at_hpv_vaccination": "Age at HPV vaccination", "hpv_prior_exposure_fraction_le18": "Prior exposure, vaccinated ≤18",
        "hpv_prior_exposure_fraction_19_26": "Prior exposure, vaccinated 19–26",
        "hpv_prior_exposure_fraction_27_45": "Prior exposure, vaccinated 27–45",
        "hpv_vaccine_efficacy_naive": "HPV vaccine efficacy", "hpv_vaccine_type_coverage": "HPV vaccine type coverage",
        "p_symptomatic": "Share symptomatic", "per_act": "Per-act transmission",
        "prep_efficacy_lenacapavir": "Lenacapavir efficacy", "prep_efficacy_oral_high_adherence": "PrEP efficacy (high adherence)",
        "prep_efficacy_oral_typical": "PrEP efficacy (typical)", "prevalence": "Partner prevalence",
        "syphilis_diagnosis_rate_per_100k": "Syphilis diagnoses a year", "qaly_loss_per_infection": "QALYs lost per infection",
        "serology_sensitivity": "Serology sensitivity", "serology_specificity": "Serology specificity",
        "syphilis_infections_per_diagnosis": "Syphilis infections per counted diagnosis", "undiagnosed_fraction": "Share undiagnosed",
        "undiagnosed_infectivity_multiplier": "Infectiousness if undiagnosed",
        "untreated_duration_years": "Untreated duration", "vaccination_coverage": "Cohort vaccine coverage",
        "vaccine_efficacy": "Vaccine efficacy",
        "mixing_assortativity": "Like-with-like mixing by partner count", "screened_share": "Share screening yearly or more",
        "quarterly_share": "Share screening quarterly", "doxypep_share_of_quarterly": "DoxyPEP use among quarterly screeners",
        "screening_class_or": "Screening odds per activity class", "ongoing_encounters_per_year": "Encounters a year with an ongoing partner",
        "new_partner_encounters_per_year": "Encounters a year shared among new partners",
        "encounters_per_new_partner": "Further encounters with each new partner",
        "new_partner_encounters_log_sd": "Inequality of encounters between new partners",
        "prevalent_years_per_infection": "Years an infection stays in prevalence",
        "hiv_diagnosed_unsuppressed_share": "Share of diagnosed not virally suppressed",
        "hiv_unsuppressed_relative_transmission": "Transmission from diagnosed, unsuppressed people (relative)",
        "hiv_years_to_diagnosis_unscreened": "Years to diagnosis without routine testing",
        "hiv_test_window_days": "Test window (days)",
        "subgroup_prevalence_ratio": "Prevalence ratio to the parent pool", "digital_acts_fraction": "Share of encounters with fingering",
        "p_partnership_includes_genital_contact": "Partnerships with vulva-to-vulva contact",
        "genital_contact_acts_fraction": "Share of encounters with vulva-to-vulva contact",
        "p_partnership_includes_shared_toys": "Partnerships sharing toys", "shared_toys_acts_fraction": "Share of encounters sharing toys",
    }
    ACT_TEXT = {"digital_genital": "fingers", "genital_genital": "vulva to vulva", "toy_shared": "shared toy"}
    CLASS_PARAMS = {"activity_share_": "Share with {} partners a year", "new_partners_per_year_": "New partners a year, class {}"}

    @staticmethod
    def class_text(cls: str) -> str:
        """'p2_4' -> '2–4', 'p50plus' -> '50+'."""
        t = cls[1:] if cls.startswith("p") else cls
        return t.replace("plus", "+").replace("_", "–")
    PATHOGEN_TEXT = {"hiv": "HIV", "hsv2": "HSV-2", "hbv": "hepatitis B", "hpv9v": "9v HPV", "hpv_other": "other HPV",
                     "chlamydia": "chlamydia", "gonorrhea": "gonorrhea", "syphilis": "syphilis",
                     "trichomoniasis": "trichomoniasis"}
    POOL_TEXT = {"msm": "MSM pool", "msw": "MSW pool", "wsm": "WSM pool", "wsw": "WSW pool"}
    HOST_TEXT = {"m": "men", "f": "women"}

    def _acts_text(self, param_id: str, v: str) -> str:
        groups = self.config["condom_act_groups"]
        if v in groups:
            return f"{v} sex"
        acts = set(v.split(";"))
        if param_id in ("prevalence", "syphilis_diagnosis_rate_per_100k"):
            for site, a in self.config.get("partner_source_sites", {}).items():
                if set(a) == acts:
                    return f"partner {site}"
        parts = [a.split("_") for a in v.split(";")]        # (kind, role)
        if len(acts) == 1 and v in self.ACT_TEXT:
            return self.ACT_TEXT[v]
        if len(acts) == 1:
            kind, role = parts[0]
            return f"{role} {kind}" if kind in ("vaginal", "anal") else f"{kind} {role}"
        sites = self.config["exposure_sites"]
        for mapping, suffix in ((groups, " sex"), (sites, "")):
            covered = [k for k, a in mapping.items() if set(a) <= acts]
            if covered and set().union(*(set(mapping[k]) for k in covered)) == acts:
                return "/".join(covered) + suffix
        kinds, roles = [k for k, _ in parts], {r for _, r in parts}
        if len(roles) == 1:
            role = roles.pop()
            return f"{role} {'/'.join(kinds)}" if role in ("receptive", "insertive") else f"{'/'.join(kinds)} {role}"
        if len(set(kinds)) == 1:
            return f"{kinds[0]}, either role"
        # a site's natural history and doxyPEP are looked up with its first act, so a row listing that act
        # (and only others at the same site) stands for the whole site
        by_site = {site: acts & set(a) for site, a in sites.items() if acts & set(a)}
        if set().union(*by_site.values()) == acts and all(sites[site][0] in hit for site, hit in by_site.items()):
            return "/".join(by_site)
        return f"{len(acts)} act types"

    def describe(self, fields: dict) -> str:
        """Plain-language label for a row (or a collapsed group of era rows, `era` joined by ';'):
        what the parameter is, then pathogen, act or site, era, pool and host where they are keyed."""
        pid = fields["param_id"]
        name = self.PARAM_TEXT.get(pid, pid.replace("_", " ").capitalize())
        for prefix, text in self.CLASS_PARAMS.items():
            if pid.startswith(prefix):
                name = text.format(self.class_text(pid[len(prefix):]))
        ctx = []
        if fields["pathogen"] != "all":
            ks = fields["pathogen"].split(";")
            ctx.append("/".join(self.PATHOGEN_TEXT.get(k, k) for k in ks) if len(ks) <= 3 else f"{len(ks)} pathogens")
        if fields["act"] != "all":
            ctx.append(self._acts_text(pid, fields["act"]))
        eras = fields["era"].split(";")
        if fields["era"] != "all" and len(eras) < len(self.eras):
            ctx.append(eras[0] if len(eras) == 1 else f"{eras[0]}–{eras[-1]}")
        if fields["population"] != "all":
            ctx.append(self.POOL_TEXT.get(fields["population"], fields["population"]))
        if fields["host"] != "all":
            ctx.append(self.HOST_TEXT.get(fields["host"], fields["host"]))
        return name + (": " + ", ".join(ctx) if ctx else "")

    # ------------------------------------------------------------ validation
    def validate(self) -> list[str]:
        """Return a list of problems (empty if the dataset is usable)."""
        errors = []
        act_vocab = {"all", *self.config["condom_act_groups"], *self.acts}
        eras = set(self.eras) | {"all"}
        for i, r in enumerate(self.rows):
            tag = f"row {i} {self.row_label(i)}"
            for s in filter(None, r["sources"].split(";")):
                if s.rstrip("+") not in self.sources:
                    errors.append(f"{tag}: unknown source {s}")
            if r["quality"] not in QUALITY:
                errors.append(f"{tag}: bad quality {r['quality']}")
            if r["basis"] not in BASIS:
                errors.append(f"{tag}: bad basis {r['basis']}")
            if r["basis"] in {"derived", "extrapolated", "assumed"} and len(r["notes"]) < 40:
                errors.append(f"{tag}: {r['basis']} row without an explanatory note")
            if r["quality"] in {"A", "B"} and not r["sources"]:
                errors.append(f"{tag}: graded {r['quality']} with no source")
            if r["basis"] == "measured" and not r["sources"]:
                errors.append(f"{tag}: basis 'measured' needs a source (use assumed/extrapolated otherwise)")
            for a in r["act"].split(";"):
                if a not in act_vocab:
                    errors.append(f"{tag}: unknown act {a}")
            if r["population"] not in POPULATIONS or r["host"] not in HOSTS:
                errors.append(f"{tag}: bad population/host")
            if r["era"] not in eras:
                errors.append(f"{tag}: bad era {r['era']}")
            if r["dist"] not in DISTS:
                errors.append(f"{tag}: unknown dist {r['dist']}")
            elif r["dist"] == "pert":
                lo, mo, hi = float(r["low"]), float(r["mode"]), float(r["high"])
                if not (lo <= mo <= hi) or lo == hi:
                    errors.append(f"{tag}: bad pert {lo},{mo},{hi}")
            elif r["dist"] == "lognormal":
                if not (0 < float(r["low"]) < float(r["mode"]) < float(r["high"])):
                    errors.append(f"{tag}: bad lognormal")
                else:
                    implied_low = float(r["mode"]) ** 2 / float(r["high"])   # median^2 / p97.5 = p2.5
                    if abs(float(r["low"]) - implied_low) > 0.1 * implied_low:
                        errors.append(f"{tag}: lognormal low {r['low']} is inconsistent with median and 97.5th "
                                      f"percentile (implied 2.5th percentile {implied_low:.3g})")
            elif r["dist"] == "inverse_gamma":
                if not (0 < float(r["low"]) < float(r["mode"]) < float(r["high"])):
                    errors.append(f"{tag}: bad inverse_gamma")
                else:
                    implied_low = inverse_gamma_quantile(r, 0.025)
                    if abs(float(r["low"]) - implied_low) > 0.1 * implied_low:
                        errors.append(f"{tag}: inverse_gamma low {r['low']} is inconsistent with median and 97.5th "
                                      f"percentile (implied 2.5th percentile {implied_low:.3g})")
            elif r["dist"] == "uniform" and not float(r["low"]) < float(r["high"]):
                errors.append(f"{tag}: bad uniform")
        errors += self._overlaps()
        errors += self._validate_config()
        errors += self._validate_condom_studies()
        errors += self._validate_network()
        return errors

    def _validate_condom_studies(self) -> list[str]:
        """Check condom_studies.yaml: ranges are ordered, infections and acts resolve to per-act rows, sources exist."""
        cfg = self.config.get("condom_studies")
        if cfg is None:
            return []
        errors = []
        known = lambda src: all(x.rstrip("+") in self.sources for x in src.split(";") if x)
        ordered = lambda r: len(r) == 3 and r[0] <= r[1] <= r[2] and r[0] < r[2]
        for name, r in cfg["reporting"].items():
            if not ordered(r["pert"]) or not known(r["source"]):
                errors.append(f"condom_studies reporting {name}: needs an ordered pert range and known sources")
        for name, st in cfg["studies"].items():
            tag, e = f"condom study {name}", st["effect"]
            if set(st["design"]) != {"known_exposure", "new_infections", "same_period"} or not all(isinstance(v, bool) for v in st["design"].values()):
                errors.append(f"{tag}: design needs known_exposure, new_infections and same_period, each true or false")
            if not st["source"] or not known(st["source"]):
                errors.append(f"{tag}: unknown source {st['source']!r}")
            if e["measure"] not in ("RR", "OR") or (e["measure"] == "OR") != ("baseline" in e) or not 0 < e["low"] < e["value"] < e["high"]:
                errors.append(f"{tag}: effect needs measure RR or OR, a baseline for an OR only, and low < value < high")
            for f_ in ("encounters", "comparison_encounters", "comparison_unprotected"):
                if f_ in st and not ordered(st[f_]):
                    errors.append(f"{tag}: {f_} must be [low, mode, high]")
            for key in st["mix"]:
                k, host, *act = key.split("|")
                if host not in ("f", "m") or self.match("per_act", k, act=act[0] if act else {"f": "vaginal_receptive"}.get(host, "vaginal_insertive")) is None:
                    errors.append(f"{tag}: mix entry {key!r} has no per_act row")
        return errors

    def _validate_network(self) -> list[str]:
        """Check network.yaml and validation_targets.csv: every class has its share and rate rows,
        behaviours are well formed, cohorts and targets refer to things that exist."""
        net = self.config.get("network")
        if net is None:
            return [f"validation target without network.yaml: {t['cohort']}" for t in self.targets[:1]]
        errors = []
        acts_profiles = self.config["act_profiles"]
        for name, b in net["behaviours"].items():
            if set(b) != {"label", "testing_interval_days", "swabs", "condoms", "doxypep", "prep"}:
                errors.append(f"network behaviour {name}: needs exactly label, testing_interval_days, swabs, condoms, doxypep, prep")
            elif (b["swabs"] is None) != (b["testing_interval_days"] is None):
                errors.append(f"network behaviour {name}: swabs must be null exactly when there is no routine testing")
            elif b["condoms"] not in ("realistic", "none") or not isinstance(b["doxypep"], bool):
                errors.append(f"network behaviour {name}: condoms must be realistic|none and doxypep true|false")
            elif b["prep"] != "none" and self.match(f"prep_efficacy_{b['prep']}", "hiv", "2026") is None:
                errors.append(f"network behaviour {name}: no row prep_efficacy_{b['prep']}")
        for era in net["eras"]:
            if era not in self.eras:
                errors.append(f"network era {era!r} is not an era")
        for k in net["pathogens"]:
            if k not in self.pathogens:
                errors.append(f"network pathogen {k!r} is not in the dataset")
        for sname, sysm in net["systems"].items():
            for k in sysm["pathogens"]:
                if k not in net["pathogens"]:
                    errors.append(f"network system {sname}: unknown pathogen {k!r}")
            for field_ in ("site_pathogens", "imported", "venue_surveyed", "caught_once"):
                for k in sysm.get(field_, []):
                    if k not in sysm["pathogens"]:
                        errors.append(f"network system {sname}: {field_} entry {k!r} is not one of its pathogens")
            if sysm.get("class_turnover") and self.match("activity_class_turnover_per_year", population=next(iter(sysm["sides"].values()))["population"]) is None:
                errors.append(f"network system {sname}: class_turnover needs a row activity_class_turnover_per_year")
            rule = sysm.get("new_partner_encounters")
            if rule not in (None, "by_partner_count") and not isinstance(rule, (int, float)):
                errors.append(f"network system {sname}: new_partner_encounters must be a number or by_partner_count, not {rule!r}")
            if sysm.get("overlap") and sysm.get("exclusive_class") not in sysm["classes"]:
                errors.append(f"network system {sname}: overlap needs exclusive_class, one of its classes")
            for kind in sysm.get("ongoing", []) + sysm.get("overlap", []):
                for pid in [f"ongoing_partners_{kind}_{cls}" for cls in sysm["classes"]] + [f"{kind}_partnership_encounters_per_year"]:
                    if any(self.match(pid, population=sd["population"]) is None for sd in sysm["sides"].values()):
                        errors.append(f"network system {sname}: no row {pid}")
            if "site_pathogens" not in sysm:
                errors.append(f"network system {sname}: needs site_pathogens (may be empty)")
            if set(sysm.get("site_pathogens", [])) & set(sysm.get("imported", [])):
                errors.append(f"network system {sname}: an imported infection cannot be tracked by site")
            uppers = [c.get("upper") for c in sysm["classes"].values()]
            if uppers[-1] is not None or any(u is None for u in uppers[:-1]) or uppers[:-1] != sorted(uppers[:-1]):
                errors.append(f"network system {sname}: class `upper` bounds must increase, with null only on the last class")
            for side, sd in sysm["sides"].items():
                if sd["partner_side"] not in sysm["sides"]:
                    errors.append(f"network system {sname}.{side}: partner_side {sd['partner_side']!r} is not a side")
                if sd["profile"] not in acts_profiles:
                    errors.append(f"network system {sname}.{side}: profile {sd['profile']!r} is not an act profile")
                for pop in (sd["population"], sd["partner_pool"]):
                    if pop not in set(POPULATIONS) - {"all"}:
                        errors.append(f"network system {sname}.{side}: unknown population {pop!r}")
                for cls in sysm["classes"]:
                    for pid in (f"activity_share_{cls}", f"new_partners_per_year_{cls}"):
                        if self.match(pid, population=sd["population"]) is None:
                            errors.append(f"network system {sname}.{side}: no row {pid} for {sd['population']}")
        for cname, c in net["cohorts"].items():
            if c["system"] not in net["systems"] or c["era"] not in net["eras"]:
                errors.append(f"network cohort {cname}: unknown system or era")
            elif "behaviour" in c and (c["behaviour"] not in net["behaviours"] or c.get("side") not in net["systems"][c["system"]]["sides"]):
                errors.append(f"network cohort {cname}: unknown behaviour or side")
            if c.get("hazard_ratio_counts", "visits") != "visits":
                errors.append(f"network cohort {cname}: hazard_ratio_counts must be `visits` (or absent: diagnosis rates)")
            if any(x["cohort"] == cname and x["measure"] == "incidence_ratio" for x in self.targets) and \
                    not ("behaviour" in c and all(isinstance(b, list) and len(b) == 2 for b in (
                        c["ratio_reference"].values() if isinstance(c.get("ratio_reference"), dict) else [c.get("ratio_reference")]))):
                errors.append(f"network cohort {cname}: incidence_ratio targets need behaviour, side and ratio_reference: [low, high] (or one per infection)")
            if any(x["cohort"] == cname and x["measure"] == "lifetime_prevalence_pct" for x in self.targets) and "years_active" not in c:
                errors.append(f"network cohort {cname}: lifetime_prevalence_pct targets need years_active")
        measures = {"incidence_per_100py", "prevalence_pct", "hazard_ratio", "quarterly_share", "cohort_share",
                    "infections_per_100py", "diagnosed_past_year_pct", "local_prevalence_pct",
                    "population_infections_per_100py", "enrolment_prevalence_pct", "tested_prevalence_ratio", "incidence_ratio", "lifetime_prevalence_pct"}
        for i, t in enumerate(self.targets):
            tag = f"validation target {i} ({t['cohort']})"
            if t["cohort"] not in net["cohorts"]:
                errors.append(f"{tag}: cohort is not in network.yaml")
            if t["measure"] not in measures:
                errors.append(f"{tag}: unknown measure {t['measure']!r}")
            if t["source"].rstrip("+") not in self.sources:
                errors.append(f"{tag}: unknown source {t['source']!r}")
            if (t["partners_low"] or t["partners_high"]) and not t["recall_months"] and t["measure"] != "lifetime_prevalence_pct":
                errors.append(f"{tag}: a partner band needs recall_months")
        return errors

    def _validate_config(self) -> list[str]:
        """Check strategies.yaml: strategy fields and values, act profiles, site maps, scenarios."""
        cfg, errors = self.config, []
        acts = set(self.acts)
        groups = set(cfg["condom_act_groups"])
        params = set(self._by_param)
        condom_modes = {"none", "always", "realistic"}
        prep_modes = {"none"} | {k[len("prep_efficacy_"):] for k in params if k.startswith("prep_efficacy_")}
        for mode in sorted(prep_modes - {"none"}):     # PrEP acts on HBV too: every product must say how much (0 if none)
            for pth in ("hiv", "hbv"):
                if not any(pth in self.rows[i]["pathogen"].split(";") for i in self._by_param[f"prep_efficacy_{mode}"]):
                    errors.append(f"prep_efficacy_{mode}: no {pth} row (give 0 for a product with no activity)")
        for name, st in cfg["strategies"].items():
            tag = f"strategy {name}"
            required = {"label", "native_era", "condoms", "vaccines", "testing_interval_days", "prep", "doxypep"}
            missing = required - set(st)
            if missing:
                errors.append(f"{tag}: missing {sorted(missing)}")
                continue
            if set(st["condoms"]) != groups:
                errors.append(f"{tag}: condoms must cover exactly the act groups {sorted(groups)}")
            for g_, mode in st["condoms"].items():
                if mode not in condom_modes:
                    errors.append(f"{tag}: condoms.{g_} = {mode!r}; expected one of {sorted(condom_modes)}")
            if st["prep"] not in prep_modes:
                errors.append(f"{tag}: prep {st['prep']!r} has no prep_efficacy_* row; expected one of {sorted(prep_modes)}")
            vac = st["vaccines"]
            if not (vac == "cohort" or (isinstance(vac, list) and set(vac) <= {"hbv", "hpv"})):
                errors.append(f"{tag}: vaccines must be 'cohort' or a list drawn from [hbv, hpv], got {vac!r}")
            if not isinstance(st["doxypep"], bool):
                errors.append(f"{tag}: doxypep must be true/false")
            if st["testing_interval_days"] is not None and not (isinstance(st["testing_interval_days"], (int, float)) and st["testing_interval_days"] > 0):
                errors.append(f"{tag}: testing_interval_days must be null or a positive number")
            asked = st.get("trich_test_interval_days")
            if asked is not None and not (isinstance(asked, (int, float)) and asked > 0):
                errors.append(f"{tag}: trich_test_interval_days must be null or a positive number")
            if st["native_era"] is not None and str(st["native_era"]) not in self.eras:
                errors.append(f"{tag}: native_era {st['native_era']!r} is not an era")
            for pool in st.get("pools", []):
                if pool not in set(POPULATIONS) - {"all"}:
                    errors.append(f"{tag}: unknown pool {pool!r}")
            if "status_disclosure" in st and not isinstance(st["status_disclosure"], bool):
                errors.append(f"{tag}: status_disclosure must be true/false")
        for name, prof in cfg["act_profiles"].items():
            tag = f"act profile {name}"
            if prof.get("host") not in set(HOSTS) - {"all"}:
                errors.append(f"{tag}: host must be f or m")
            main = prof["main"] if isinstance(prof["main"], dict) else {prof["main"]: 1.0}
            for a in main:
                if a not in acts:
                    errors.append(f"{tag}: unknown main act {a!r}")
            for gname, grp in prof.get("groups", {}).items():
                for a in grp.get("acts", []):
                    if a not in acts:
                        errors.append(f"{tag}: group {gname} has unknown act {a!r}")
                for key in ("p_include", "frac"):
                    v = grp.get(key)
                    if isinstance(v, str) and v not in params:
                        errors.append(f"{tag}: group {gname} {key} = {v!r} is not a parameter")
        for mapname in ("exposure_sites", "partner_source_sites"):
            seen = {}
            for site, site_acts in cfg.get(mapname, {}).items():
                for a in site_acts:
                    if a not in acts:
                        errors.append(f"{mapname}.{site}: unknown act {a!r}")
                    if a in seen:
                        errors.append(f"{mapname}: act {a!r} listed under both {seen[a]} and {site}")
                    seen[a] = site
            if mapname in cfg and set(seen) != acts:
                errors.append(f"{mapname} must cover every act exactly once; missing {sorted(acts - set(seen))}")
        for sc in cfg["scenarios"]["profiles"]:
            if sc["profile"] not in cfg["act_profiles"]:
                errors.append(f"scenario profile {sc['profile']!r} is not an act profile")
            if sc["partner_pool"] not in set(POPULATIONS) - {"all"}:
                errors.append(f"scenario pool {sc['partner_pool']!r} is unknown")
        for pool, sub in cfg.get("subgroup_pools", {}).items():
            if pool not in POPULATIONS or sub.get("parent") not in POPULATIONS or set(sub) != {"parent", "inherits", "prevalence_ratio"}:
                errors.append(f"subgroup pool {pool}: needs a known parent, `inherits` and `prevalence_ratio`")
                continue
            for pid in sub["inherits"] + [sub["prevalence_ratio"]]:
                if pid not in params:
                    errors.append(f"subgroup pool {pool}: {pid!r} is not a parameter")
            for pid in sub["inherits"]:
                if any(self.rows[i]["population"] == pool for i in self._by_param.get(pid, ())):
                    errors.append(f"subgroup pool {pool}: inherits {pid} but also has its own rows for it")
        for level, spec in cfg.get("adherence_levels", {}).items():
            if spec.get("condoms") not in condom_modes or spec.get("prep_oral") not in prep_modes:
                errors.append(f"adherence level {level}: condoms must be a condom mode and prep_oral a prep_efficacy row")
        return errors

    def _overlaps(self) -> list[str]:
        """Two rows with the same param_id that cover an identical key cell are ambiguous:
        the lookup would silently pick whichever comes first."""
        errors = []
        for pid, idxs in self._by_param.items():
            seen = {}
            for i in idxs:
                r = self.rows[i]
                for p in r["pathogen"].split(";"):
                    for a in r["act"].split(";"):
                        k = (p, r["era"], r["population"], r["host"], a)
                        if k in seen:
                            errors.append(f"rows {seen[k]} and {i} both define {pid} for {k}")
                        seen[k] = i
        return errors

    # ------------------------------------------------------------ lookup
    def match(self, pid, pathogen="all", era="all", population="all", host="all", act="all") -> int | None:
        """Index of the most specific row matching the query, or None.

        A row matches if each key equals the query or is 'all' (pathogen and act may list
        several values separated by ';'). Each exact match on a key scores 1; the highest
        score wins. Ties between different rows raise, because the answer would depend on
        row order."""
        population = self.parent_pool(population, pid)
        best, best_score, tied = None, -1, False
        for i in self._by_param.get(pid, ()):
            r = self.rows[i]
            paths, acts = r["pathogen"].split(";"), r["act"].split(";")
            if pathogen not in paths and "all" not in paths:
                continue
            if act not in acts and "all" not in acts:
                continue
            if r["era"] not in (era, "all") or r["population"] not in (population, "all") \
                    or r["host"] not in (host, "all"):
                continue
            score = ((pathogen in paths) + (r["era"] == era) + (r["population"] == population)
                     + (r["host"] == host) + (act in acts))
            if score > best_score:
                best, best_score, tied = i, score, False
            elif score == best_score:
                tied = True
        if tied:
            raise LookupError(f"ambiguous lookup {(pid, pathogen, era, population, host, act)}")
        return best

    def parent_pool(self, population: str, pid: str) -> str:
        """The pool whose rows `population` uses for parameter `pid`: its parent, if it is a
        subgroup pool that inherits `pid` (strategies.yaml `subgroup_pools`), else itself."""
        sub = self.config.get("subgroup_pools", {}).get(population)
        return sub["parent"] if sub and pid in sub["inherits"] else population


def expand_strategies(cfg: dict) -> dict:
    """Expand abstract strategy specs into concrete ones, one per adherence level.

    A spec with an `adherence` list is written with abstract components: `condoms` as booleans
    per act group and `prep` as none | oral | lenacapavir. For each level in the list a concrete
    strategy is produced with `condoms` modes (always | realistic | none), `prep` resolved to an
    efficacy row name, and `base` / `adherence` fields. A single-level spec keeps its name;
    otherwise the name gets a `_<level>` suffix. Specs without `adherence` are already concrete
    (e.g. what-if variants built from an expanded strategy) and pass through unchanged."""
    levels = cfg.get("adherence_levels", {})
    out = {}
    for name, st in cfg["strategies"].items():
        if "adherence" not in st or not isinstance(st["adherence"], list):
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


# ---------------------------------------------------------------- sampling
def _inverse_cdf(r: dict, u: np.ndarray) -> np.ndarray:
    d = r["dist"]
    if d == "point":
        return np.full(u.shape, float(r["mode"]))
    lo = float(r["low"]) if r["low"] else None
    hi = float(r["high"]) if r["high"] else None
    if d == "uniform":
        return lo + u * (hi - lo)
    if d == "pert":
        mo = float(r["mode"])
        a = 1 + 4 * (mo - lo) / (hi - lo)
        b = 1 + 4 * (hi - mo) / (hi - lo)
        return lo + stats.beta.ppf(u, a, b) * (hi - lo)
    if d == "lognormal":
        mu, sigma = lognormal_params(r)
        return np.exp(mu + sigma * stats.norm.ppf(u))
    if d == "inverse_gamma":
        return inverse_gamma_quantile(r, u)
    raise ValueError(d)


def lognormal_params(r: dict) -> tuple[float, float]:
    """Dataset convention: `mode` column holds the median, `high` the 97.5th percentile."""
    med, hi = float(r["mode"]), float(r["high"])
    return math.log(med), math.log(hi / med) / 1.96


def inverse_gamma_params(r: dict) -> tuple[float, float]:
    """For a duration whose *rate* (1 / duration) is Gamma-distributed, as when a clearance rate
    is estimated from follow-up data. Dataset convention, as for lognormal: `mode` holds the
    median duration and `high` the 97.5th percentile; `low` (the 2.5th) must agree. Returns
    the Gamma shape and scale of the rate."""
    med, hi = float(r["mode"]), float(r["high"])
    ratio = hi / med                                   # = rate median / rate 2.5th percentile
    from scipy.optimize import brentq
    shape = brentq(lambda a: stats.gamma.ppf(0.5, a) / stats.gamma.ppf(0.025, a) - ratio, 0.05, 1000.0)
    return shape, (1.0 / med) / stats.gamma.ppf(0.5, shape)


def inverse_gamma_quantile(r: dict, u):
    """Duration quantile at probability u: the reciprocal of the rate's (1 - u) quantile."""
    shape, scale = inverse_gamma_params(r)
    return 1.0 / (stats.gamma.ppf(1.0 - np.asarray(u, float), shape) * scale)


def _stable_seed(*parts: str) -> int:
    return int.from_bytes(hashlib.sha256("\x1f".join(parts).encode()).digest()[:8], "little")


_ROW_CACHE: dict[tuple, np.ndarray] = {}   # Draws.row results, keyed by row contents and sampling settings


class Draws:
    """Parameter-uncertainty draws, one array of length ``n`` per dataset row.

    * Each row gets its own RNG stream seeded from (seed, row key), so adding or
      reordering rows does not change other rows' draws.
    * ``lhs=True`` uses Latin hypercube sampling per row (stratified uniforms,
      independently permuted), which converges faster than plain Monte Carlo.
    * ``era_coupling="comonotonic"`` shares the uniform across rows that differ only
      in era, i.e. assumes era estimates share their systematic error. Default
      ``"independent"`` treats each era's estimate as a separate measurement.
    * ``overrides`` maps a param_id to a constant that replaces every row of that
      parameter (for scenario inputs such as age at vaccination).

    Every row actually consulted is recorded in ``used`` for sensitivity analysis.
    """

    def __init__(self, ds: Dataset, n: int = 20000, seed: int = 20261124, lhs: bool = True,
                 era_coupling: str = "independent", overrides: dict | None = None):
        if era_coupling not in ("independent", "comonotonic"):
            raise ValueError(era_coupling)
        self.ds, self.n, self.seed, self.lhs = ds, n, seed, lhs
        self.era_coupling = era_coupling
        self.overrides = dict(overrides or {})
        self.used: dict[int, np.ndarray] = {}

    def _uniform(self, i: int) -> np.ndarray:
        r = self.ds.rows[i]
        key = [r["param_id"]] + [r[k] for k in KEY_FIELDS if not (k == "era" and self.era_coupling == "comonotonic")]
        rng = np.random.default_rng([self.seed, _stable_seed(*key)])
        if self.lhs:
            u = (rng.permutation(self.n) + rng.random(self.n)) / self.n
        else:
            u = rng.random(self.n)
        return np.clip(u, 1e-12, 1 - 1e-12)

    def _cache_key(self, i: int) -> tuple:
        r = self.ds.rows[i]
        return (self.seed, self.n, self.lhs, self.era_coupling, r["param_id"],
                *(r[k] for k in KEY_FIELDS), r["dist"], r["low"], r["mode"], r["high"])

    def row(self, i: int) -> np.ndarray:
        if i not in self.used:
            # A row's draws depend only on its contents and the sampling settings, so they are shared
            # by every Draws object (variant models re-use them instead of recomputing the inverse CDF).
            k = self._cache_key(i)
            if k not in _ROW_CACHE:
                x = _inverse_cdf(self.ds.rows[i], self._uniform(i))
                x.flags.writeable = False          # shared between models: never modify in place
                _ROW_CACHE[k] = x
            self.used[i] = _ROW_CACHE[k]
        return self.used[i]

    def get(self, pid, pathogen="all", era="all", population="all", host="all", act="all") -> np.ndarray:
        """Draws for the most specific row matching the query. Raises KeyError if no row matches:
        there are no silent defaults, so a missing or mistyped row cannot quietly remove an effect."""
        if pid in self.overrides:
            return np.full(self.n, float(self.overrides[pid]))
        i = self.ds.match(pid, pathogen, era, population, host, act)
        if i is None:
            raise KeyError((pid, pathogen, era, population, host, act))
        return self.row(i)

    def scalar(self, pid, **kw) -> float:
        """For point-valued scenario inputs."""
        return float(self.get(pid, **kw)[0])
