# The prevention strategy model: how it works, its limitations, and open questions

This is the prose companion to two notebooks. [prevention_strategy.ipynb](../prevention_strategy.ipynb) has the results; its sections, tables and figures are numbered 1, 2, …. [prevention_strategy_appendix.ipynb](../prevention_strategy_appendix.ipynb) has the analysis behind them, numbered A1, A2, …. The inputs and every assumption behind them are documented in [safer-dataset/README.md](../safer-dataset/README.md), and what changed between dataset versions in [safer-dataset/CHANGELOG.md](../safer-dataset/CHANGELOG.md).

## How the model works

This is a Monte Carlo model of *one person's* risk over a year with *N* new partners. It covers eight sexually transmitted infections, with HPV split into the types the 9-valent vaccine covers and the other high-risk types. Each input is a row of the dataset: a distribution with an evidence grade and a source. Population parameters are held fixed, so one person's choices do not change anyone else's risk.

**Scenarios and strategies** are tabulated in §2 of the main notebook. A scenario pairs an act profile, defined only by acts and roles, with a partner pool. A strategy is a decade's "responsible" ideal for that pool, run at perfect and at realistic adherence.

- *MSM ideals* follow MSM guidance in each era: hepatitis B vaccine since 1982, testing every 3–6 months from 2006, PrEP from 2016.
- *WSW ideals* are the heterosexual ones without condoms. Dental dams, gloves and condoms on shared toys were promoted from the 1990s, but surveys find few women used them, so no ideal includes barriers. The WSW pool is women who report female partners. Its prevalence is that of women with male partners times a ratio from surveys that compare the two: measured for HPV and chlamydia (about 1.35), derived for syphilis (1.6), assumed for the rest. Every per-act value for fingers, vulva-to-vulva contact or a shared toy is the receptive vaginal value times an assumed factor.
- *DoxyPEP and testing* are the same at both adherence levels.

**Who counts as a partner.** Every strategy includes a sexual-health conversation, so a partner who knows they have an infection says so and is excluded. Only partners *unaware* of an infection count. The no-prevention baseline has no conversation: there, diagnosed partners with HSV-2 or hepatitis B are added, at about their usual infectiousness. People with HIV are assumed always to disclose. Nobody has sex while symptomatic, and symptomatic curable infections get treated, so diagnosed curable infections add nothing.

**Transmission.** For each infection and one new partner, each act carries a per-act transmission probability, reduced by condoms and PrEP.

- *Condoms.* Effectiveness measured per person (consistent users against non-users over months) is converted to the per-act value that reproduces it over a partnership's encounters. That way condoms keep their measured protection against infections that saturate within a few acts, such as gonorrhea.
- *PrEP* cuts per-act risk of HIV (by route) and, for oral PrEP, of hepatitis B: both its drugs, tenofovir and emtricitabine, are active against hepatitis B. Lenacapavir is not.
- *DoxyPEP* acts on the exposed site of the person who takes it.
- *Vaccines* (hepatitis B, HPV) protect per person: a share of vaccinees cannot be infected. The HPV outcome is a *new* vaccine-type infection, so the vaccine works at its efficacy in people who have not had the type (appendix §A6a).
- *Body sites.* Which of the partner's sites an act draws on matters when prevalence differs by site. In the MSM pool, chlamydia, gonorrhea and HPV prevalence differ sharply by site: receptive anal sex exposes you to the partner's urethra, insertive anal sex to their rectum. There the partner's sites are treated as separate infections. In the heterosexual pools a partner has one infection at any site.

Annual risk is $(1-VE_k)\,[1-(1-P_k)^N]$ for infection *k*, where $P_k$ is the chance one new partner transmits it and $VE_k$ the share protected by vaccination.

**Testing** never changes the chance of acquiring an infection. For the four curable infections it shortens the time spent infected and untreated, which is the untreated-days output.

**Method.**

- Encounters per partner vary between partners, and are integrated over.
- Every strategy uses the same parameter draws, so comparisons are paired.
- Untreated days are exact expectations.
- Sampling is Latin hypercube, with a separate stable random stream for each dataset row, so adding a row does not disturb the others.
- A sensitivity analysis reports each input's evidence grade beside its influence (appendix §A5).
- In reference mode the code reproduces the original reference simulation for the heterosexual scenarios (appendix §A7).

## The infections

The model covers eight sexually transmitted infections. HPV is split in two: the nine types in the 9-valent vaccine, and the seven other high-risk types that no vaccine covers. Low-risk non-vaccine HPV types are left out: they cause few warts and mostly low-grade cervical changes. "Prevention in the model" lists what reduces the chance of *acquiring* each one. Testing never changes acquisition: for the four curable infections it shortens time spent infected and untreated (the untreated-days output).

| Pathogen | Kind | Curable? | What the QALY loss counts | Prevention in the model | Notes |
|---|---|---|---|---|---|
| **HIV** | virus | No; lifelong treatment | Lifetime QALYs lost per infection. Set per era, falling from 1996 to 2026 as treatment improved. | Condoms; PrEP | Per-act risk is far highest for receptive anal sex. Dominates the MSM burden. The 2026 QALY value is assumed (grade X). |
| **Syphilis** | bacterium | Yes | Average QALYs lost per case | Condoms; doxyPEP; testing | No survey measures prevalence. New infections a year are diagnoses (reported primary and secondary cases for the heterosexual pools, diagnoses MSM report in NHBS for the MSM pool) times an assumed number of infections per diagnosis; prevalence is that rate times the untreated time. Per-act risk is derived from a per-partnership rate (9–48%). |
| **Gonorrhea** | bacterium | Yes | Lifetime sequelae, mainly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP (weaker than for the others); testing | MSM prevalence is by site: rectal, throat, urethral. |
| **Chlamydia** | bacterium | Yes | As gonorrhea: mostly pelvic inflammatory disease in women; small for men | Condoms; doxyPEP; testing | Usually asymptomatic. MSM prevalence is by site. |
| **Trichomoniasis** | parasite (protozoan) | Yes | Small; mostly sequelae in women | Condoms; testing (doxyPEP has no effect) | Only genital contact transmits it in the model (vaginal sex; between women, fingers, vulva-to-vulva contact and shared toys), so it is zero in the anal scenarios. |
| **HSV-2** | virus | No; lifelong | Genital herpes outbreaks | Condoms (they protect the receptive partner more) | No vaccine. Genital HSV-1 is not modelled. Most infected people (~87%) have never been diagnosed. Partners unaware of their infection are ~0.8× as infectious per act as the recognized-herpes partners the per-act values come from. Survey seroprevalence is corrected for assay error. |
| **Hepatitis B** | virus | Adult infections usually clear; a few percent become chronic | The acute infection plus downstream chronic disease (cirrhosis, liver cancer) | Condoms; HBV vaccine; oral PrEP | Vaccine is in the MSM ideals from 1996 and the heterosexual ideals from 2016. Oral PrEP protects people the vaccine has not. |
| **HPV** (9v types) | virus | Infection usually clears on its own; no treatment for the infection | Genital warts, precancers and cancers caused by the nine vaccine types | Condoms; HPV vaccine (4-valent from 2006, 9-valent from 2016) | Only the nine vaccine types are counted, and only *new* infections: the vaccine protects at type-naive efficacy (~89%), with no discount for types acquired before vaccination. HPV dominates P(any), so results are given with and without it ("excl. HPV" leaves out both HPV rows), and the notebook shows HPV as its own group. |
| **HPV** (other high-risk types) | virus | As for 9v types | Their share of HPV disease: about 11% of HPV-attributable cervical cancers and roughly a quarter of high-grade cervical precancers (CIN2/3), but few other cancers and no warts. Per infection, about 15% of a 9v-type infection's harm (women) | Condoms only | Types 35, 39, 51, 56, 59, 66 and 68. No vaccine covers them, so they are unchanged by vaccination. Partner prevalence (~12%) is derived from NHANES (grade C), and the MSM anal value is assumed. |

QALY losses are discounted lifetime values per infection, fixed per pathogen and host. They do not depend on how long an infection goes untreated (appendix §A6c has a conjectural variant).

The results notebook groups the infections the way people tend to think of them: **curable** (chlamydia, gonorrhea, syphilis, trichomoniasis), **herpes** (HSV-2), **HIV and hepatitis B**, and **HPV** (both kinds). The charts show HIV and hepatitis B separately: hepatitis B is the commoner of the two in the heterosexual pools and far less harmful per infection, so the chance of either would mostly follow hepatitis B and hide what PrEP does for HIV. Each measure is the chance of acquiring at least one of the group's infections in the year, with infections combined as independent, as for P(any). All but HPV together are P(any excl. HPV). The groups describe what happens after infection, not severity: per infection, chlamydia in a woman costs about as many QALYs as herpes, and syphilis more than either (appendix Table A1.3).

## Limitations

The main notebook's §9 is a short version.

- **Oral sex.** No strategy uses barriers for oral sex, in any era. The heterosexual pools have a single any-site prevalence, with no separate throat prevalence, and kissing and oral–anal sex are not modelled. Oral-route bacterial STIs are probably understated, most of all in the heterosexual pools.
- **Known-positive partners and the sexual-health conversation.** The conversation surfaces positive status from outbreaks and from testing (HIV, bacterial STIs, hepatitis B, HSV-2), but the model credits it only for HSV-2 and hepatitis B: HIV disclosure is assumed to happen regardless, and partners who tested positive for a bacterial STI are assumed to abstain until treated in every strategy. Its measured value (appendix Table A6.5) is therefore a lower bound. Within that, the extra risk from diagnosed HSV-2 partners is small (~17% in 2026), because about 87% of people with HSV-2 have never been diagnosed. Suppressive HSV therapy and HBV antivirals in diagnosed partners are only roughly allowed for (grade X).
- **Independence.** Interventions combine multiplicatively and independently. Two kinds of clustering are not modelled:
  - **Site clustering (MSM pool).** A partner's urethral, rectal and pharyngeal infections are independent in the model; in reality they cluster: someone with rectal gonorrhea is more likely to have it in the throat too. A one-off check, not in the notebooks, held each site's prevalence fixed and clustered the infections (a mix of independent and fully nested site states). At 40% clustering it lowered MSM gonorrhea risk by 3–8%; at full clustering by 8–20%. Chlamydia and HPV moved less, QALYs by under 2%, and the bio-vs-2016 QALY ratios not at all to two decimals. Independence slightly overstates bacterial risk in the MSM scenarios but doesn't change the comparisons.
  - **Co-infection across pathogens.** A partner with gonorrhea is more likely to have chlamydia too. This overstates P(any) and P(any excl. HPV); expected infections and QALYs add over pathogens and are unaffected.
- **Per-act inputs** for HPV, HBV, trichomoniasis and syphilis are close to guesses. Syphilis transmission is observed only per partnership (about 60%), so its per-act value (9–48%, mode 26%) is derived with this model's encounters per new partner, a grade-X input; partnerships with more encounters would mean lower per-act values. HSV-2 per-act transmission has been measured twice, about 30-fold apart (US couples who knew of the infection; HIV-1/HSV-2-discordant African couples), and the model spans both. Appendix §A5 shows how much each matters.
- **MSM partner pool.**
  - Chlamydia and gonorrhea site prevalence rests on one community-venue survey (NHBS 2017, 5 cities). Urethral prevalence is assumed, and pre-2016 eras are scaled.
  - Anal 9v-HPV prevalence is one two-city sample of men aged 18–26 (45.7%; Meites 2016). Anal non-vaccine HPV prevalence and chronic HBV prevalence in MSM are grade X.
  - Realistic condom use is the share of most-recent anal encounters with a condom in NHBS venue surveys (58% in 2008, 44% in 2014, 20% in 2023), standing in for per-act use with new partners.
  - The pool is MSM in general, not specifically men seeking new partners.
- **PrEP efficacy** at the perfect level uses drug-level estimates (per route); at the realistic level it uses trial intention-to-treat efficacy, which bundles adherence with the trial populations' behaviour.
- **PrEP against hepatitis B** (0.88 at high adherence) rests on one PrEP cohort, MSM in Tokyo, with one infection on PrEP (hazard ratio 0.13, 95% CI 0.017–0.94), and on cohorts of people with HIV taking tenofovir-containing treatment. No study measured it at trial-typical adherence: the realistic value scales the high-adherence one by how much of PrEP's HIV effect trial-typical adherence keeps (derived, grade X). Nothing has measured it for tenofovir alafenamide (F/TAF); the model treats both oral products alike. It matters little for heterosexual people, among whom hepatitis B is rare, and moves no headline QALY ratio by more than 0.02 (appendix Table A6.4, variant "PrEP on HIV only").
- **HPV vaccine.** The model counts new vaccine-type infections in a type-naive person. It ignores natural immunity after a cleared infection and reinfection with the same type. The prior-exposure variant in appendix §A6a shows the effect of vaccinating someone who may already have had some types.
- **Consistent-use condom effectiveness** for chlamydia and gonorrhea (aOR 0.42) is a per-person estimate applied here per act.
- **DoxyPEP at the cervicovaginal site** is extrapolated, with a lower bound of zero.
- **Testing** affects only untreated days, not acquisition or burden, except in the conjectural testing-linked QALY variant.
- **What QALYs leave out.** The harm measure counts infections' own health consequences. It omits the burdens of the strategies themselves (PrEP and doxyPEP side effects and monitoring, antimicrobial resistance from doxyPEP, the cost and hassle of quarterly testing), stigma and disclosure burden from lifelong infections, and harm to partners.
- **Shared encounters.** All pathogens share a partnership's encounter count and which acts it includes, which correlates them. The model combines pathogens as independent after averaging over these. An exact one-off check, averaging jointly and with per-person vaccine immunity, moved P(any) by at most 1.1% (versatile anal, no prevention) and P(any excl. HPV) by under 0.5%. The shortcut stays; expected infections and QALYs are unaffected.
- **One kind of partner.** Every partner is new, each year; there are no ongoing or repeat partners, no concurrency, and the partner count is held fixed across strategies (no risk compensation).
- **Absolute incidence is low against high-partner-number cohorts (§8).** The model needs 31–57 new partners a year to reproduce the chlamydia, gonorrhea and HIV incidence seen in PrEP cohorts and trial control arms (syphilis needs about 9), so for people with many partners it probably understates risk several-fold. The comparisons between strategies may survive this (they are ratios on the same inputs). The network model suggests a riskier partner pool closes only a small part of the gap (network appendix, Tables A3.1 and A3.3); transmission per partnership and ongoing partners are the likelier fixes, and the network model, which now has ongoing partners among MSM and more encounters per partnership for heterosexual people, still needs a multiplier on acquisition.
- **No network effects.** 2026 partner-pool prevalence partly reflects everyone else's choices, and partners here are average people, not people weighted by how many partners they have. The network model (`network.ipynb`) addresses the second point for the curable infections.

## Open questions

Research questions and model weaknesses, the most important first. Things the project's owner has decided to do are in [TODO.md](../TODO.md).

1. **Absolute levels for people with many partners.** The model needs 31–57 new partners a year to reproduce chlamydia, gonorrhea and HIV incidence in cohorts of people with many partners (§8). The network model shows that a riskier partner pool is not the main fix: there, partners of the most active MSM have only 1.2–1.6 times the average prevalence (among heterosexual people about 2–6 times for the curable infections), and cohort levels are reached only through a multiplier on acquisition of the curable infections, about 2–16 among MSM (network appendix, Tables A3.1 and A3.3). Likely fixes: per-act values for new partners in place of values from steady couples, more encounters per new partner, repeat and ongoing partners, co-infection. Offering the network model's partner prevalence by activity class as partner pools here is the planned route. Ratios between strategies may survive; absolute levels will not.
2. **Weak inputs that decide results** (appendix §A5).
   - HPV transmission per act: the couple studies cited imply far less than the value used.
   - HSV-2 transmission per act: two measurements thirty-fold apart, and the values for anal sex are extrapolated.
   - Syphilis, which leads the MSM comparison at perfect adherence: QALYs lost per infection, untreated duration, infections per diagnosis, the diagnosis rate MSM report themselves, and per-act transmission, which is derived from encounters per new partner.
   - QALYs lost per HIV infection by era; how often partnerships include oral sex; encounters per partnership; adherence to doxyPEP and to testing (no inputs yet); test sensitivity before nucleic-acid tests; duration of genital gonorrhea (women's from one study of 16 women, men's assumed) and of urethral chlamydia in men; realistic condom use among MSM.
   - For the heterosexual comparisons: doxyPEP efficacy at the cervix and vagina, condom effectiveness against chlamydia and trichomoniasis, and trichomoniasis prevalence.
3. **The MSM partner pool.** Urethral chlamydia and gonorrhea prevalence is measured in other populations; syphilis comes from self-reported diagnoses; site prevalence before 2016 is scaled from later surveys; anal non-vaccine HPV and chronic hepatitis B prevalence are assumed, as are QALYs lost per HIV infection in 2026.
4. **Non-vaccine HPV.** Type-specific US prevalence was not retrieved (it is derived from NHANES disease-associated types minus the vaccine types); the anal value for MSM is assumed; the split of cervical precancer by type is approximate. Its annual risk inherits the assumed per-act values.
5. **Anal-specific HPV values for MSM**: prior exposure and QALYs lost.
6. **The plausibility check** (§8) is a table against seven cohorts, not a calibration. Next: more cohorts (the Amsterdam Cohort, Health in Men, DISCOVER), partner counts for each cohort, and repeat infections.
7. **Linking testing to harm.** Testing changes only untreated days; the testing-linked QALY variant (appendix §A6c) is a conjectural upper bound.
8. **Oral sex.** Add throat prevalence of chlamydia and gonorrhea (and syphilis and HPV where data exist) for the heterosexual pools. Kissing and oral–anal sex are not modelled; kissing is a proposed route for throat gonorrhea among MSM. Per-act values for oral sex are weak (gonorrhea when giving fellatio: 30–80%).
9. **Co-infection within a partner**, and clustering of a partner's infections across body sites.
10. **Sex between women.** Every per-act and act-frequency input is an assumption, and nothing checks the results against incidence. Papers still to obtain are listed in the dataset README.
11. **How well does PrEP protect against hepatitis B in practice?** The model's value rests on one PrEP cohort with a single infection on PrEP and on HIV treatment cohorts; the realistic-adherence value is derived. Needed: incidence among non-immune PrEP users at ordinary adherence, on F/TAF and on event-driven dosing, and how often people on PrEP are left unprotected by the vaccine.
