# The network model: how it works, its limitations, and open questions

This is the prose companion to two notebooks. [network.ipynb](../network.ipynb) has the results; its sections, tables and figures are numbered 1, 2, …. [network_appendix.ipynb](../network_appendix.ipynb) has the analysis behind them, numbered A1, A2, …. The inputs and every assumption behind them are documented in [safer-dataset/README.md](../safer-dataset/README.md), and what changed between dataset versions in [safer-dataset/CHANGELOG.md](../safer-dataset/CHANGELOG.md).

## How the model works

The strategy model gives every new partner the survey prevalence of an average *person*. But partners are not average people: someone with twenty partners a year is far more likely to be your partner than someone with one, and more likely to be infected. Here people are grouped into **types**: side (men who have sex with men, MSM; women and men who partner with each other; or women who have sex with women, WSW) × number of partners × behaviour (screening, condoms, PrEP, doxyPEP). For each infection the model solves for the prevalence in every type that is consistent with that type's own acquisition rate, and calibrates the level to the survey prevalence the strategy model uses. A person's risk is then read off from who their partners are. Transmission per partnership, natural history and screening come from the strategy model's library and dataset, so both models share their inputs.

For each infection and each parameter draw:

- **Exposure.** Someone with *N* new partners a year has the exposure of *N*^γ standard partnerships (the strategy model's partnership: a median of three encounters). γ is about 0.28, fitted to one cohort and compared with four other data sets (appendix §A2); γ = 1 would make every partner count equally. It is a pattern between people, with no mechanism behind it.
- **Mixing.** A share ε of partnerships form within one's own activity class (like with like); the rest are drawn in proportion to the exposure each class offers. ε is an assumption with a wide range (0 to 0.7).
- **Acquisition.** A type's acquisition rate at each body site = κ × its exposure × the chance that one standard partnership with a random partner infects that site. That chance uses the partner type's prevalence at each of *their* sites and the strategy model's per-partnership transmission (acts, encounter counts, condoms, doxyPEP).
- **Prevalence.** A type's prevalence at a site follows from its acquisition rate and how long an infection there lasts. For curable infections that is the time untreated, given how often that type screens; among MSM only some of those screens include rectal and throat swabs (appendix §A5). For the others it is the time an infection stays counted in a survey: about two years for HPV, and for HSV-2 and HIV the number of people living with the infection divided by the number who acquire it each year (about 33 and 37 years).
- **Solve.** Acquisition depends on partners' prevalence and prevalence depends on acquisition, so the two are solved together.
- **Calibrate.** κ multiplies the acquisition rate. There is one κ for every body site and sex that has a survey value, set in every draw so that the model's prevalence there equals that draw's survey prevalence (NHANES for the heterosexual system; the NHBS venue survey, by site, for MSM). Appendix §A3 compares this with a single κ per infection. Syphilis has no prevalence survey, so its κ is set to reproduce new infections a year, estimated from diagnoses, and its prevalence is an output.

In the WSW system the bacterial infections, HIV and hepatitis B are imported (see "The three populations" below); a partnership is fingers on most encounters, with oral sex, vulva-to-vulva contact and shared toys in some partnerships, as in the strategy notebook.

Chlamydia and gonorrhea are tracked per site: urethra, rectum, throat, cervix/vagina. So is HPV among MSM, where surveys give anal, penile and oral prevalence. The other infections are one per person. A partnership's condom use is the average of the two people's; doxyPEP and PrEP protect the person who takes them.

Three things are specific to the infections that last:

- **Vaccination** (HPV vaccine types, hepatitis B) protects a share of people completely. For the population that share is the vaccine coverage of each birth cohort, averaged over ages 15–49; for a person it is whatever their own strategy says.
- **Who can transmit.** Most people with HIV know it, and most of those are virally suppressed and cannot transmit. In the population's own dynamics, HIV is passed on by people who do not know and by diagnosed people who are not suppressed (at 0.73 of the rate, a CDC model estimate). HSV-2 and hepatitis B are passed on by people who know and people who do not. A *person* whose risk the notebook reports is assumed to ask, so they meet only partners who do not know they carry HIV, HSV-2 or hepatitis B: the same assumption as the strategy notebook.
- **HIV and testing.** The share of people with HIV who are undiagnosed comes from surveillance. The model spreads it across testing habits in proportion to how long each takes to find an infection: years without routine testing, months with yearly tests, weeks in quarterly care.

Partnerships are instantaneous in this model. Appendix §A7 uses a simulation of individual people to check the maths and to see what changes when partnerships take time.

### The three populations

- **MSM.** Activity classes are new partners a year, from the ARTnet study (a quarter of men have none, half have two or fewer, a quarter have eight or more; the mean is 8.5).
- **Heterosexual women and men.** Classes are the categories of the National Survey of Family Growth, partners in the last 12 months, with an assumed number of *new* partners for each. Men report more partners than women, so both are scaled to meet in the middle. HIV and hepatitis B are not spread mainly by sex within this population, so they are not solved: every partner gets the survey prevalence.
- **WSW.** Women partnering with each other. Many also have male partners, who are outside the system, so the bacterial infections, HIV and hepatitis B are not solved there either; trichomoniasis, HPV and HSV-2 are. The classes count female partners in the last 12 months and their shares are assumed. Transmission by fingers, vulva-to-vulva contact and shared toys has never been measured.

Screening rises with activity. Most of the shares of each class in each behaviour are assumptions (appendix Table A1.1).

## Limitations

Grouped, with the ones that matter most first. The main notebook's §6 is a short version.

### What the results rest on

- **The exposure elasticity is a pattern between people, not a mechanism.** It was fitted to one cohort and agrees with three other data sets, but the model does not know *why* exposure rises slowly with partner count. Fewer encounters per partner, less risky sex per partner, ongoing partners among people with few new ones, and misreported counts would all produce it. It does not tell one person what adding partners would do. It was fitted on curable infections and is applied unchanged to the others; the one check available for a lasting infection, HPV among women in Natsal-3, agrees with it (Table A2.2).
- **κ has no clean reading.** It is a fitted constant, about 4–17 for the curable infections, sensitive to γ, to how long infections last and to structure (Table A3.1, §A7). Per-partnership risk for one new partner is therefore several times the strategy notebook's, and the two notebooks' absolute levels should not be mixed.
- **The populations sit close to the point where an infection can only just sustain itself**, as any model calibrated to prevalence of a few percent does. Prevalence then responds more than tenfold to small changes in transmission (Table A7.2), so the model would predict large community effects from modest changes in behaviour. That is untested.
- **The levels fit because inputs were corrected after seeing the misfit** (§A5). Each correction replaces an assumption with a published figure, and none was tuned to a cohort, but the choice of which inputs to revisit was guided by where the model failed, on two occasions. The 47 tests are therefore weaker evidence than they would be for a model specified in advance. New cohorts would be a fair test.

### Where the model is unchecked, or fails its checks

- **Health in Men is still missed** for urethral chlamydia (0.26–0.37 of observed) and partly for rectal gonorrhea (§A5, Table A5.3). Most of its diagnoses were reported by the men between study visits. The model has no route to diagnosis except symptoms and the scheduled test: testing elsewhere, treatment as a partner's contact and treatment without a positive test are left out. No measurement of how long urethral chlamydia lasts among MSM was found.
- **Who tests.** Men who test carry more rectal and throat infection than men who do not in the model, and slightly less in NHBS 2017 (§A5). The shares of each activity class that test are assumed.
- **The heterosexual level has no cohort behind it.** The only check is CDC's own model of new infections; this model has 0.63 of CDC's chlamydia figure for women and 0.83 for men (Table A4.1), and gonorrhea agrees because prevalence and duration both come from that source.
- **Nothing checks the lasting infections against cohorts.** There are no validation targets for HIV, HSV-2 or hepatitis B incidence by partner number, and the HPV targets (Natsal-3) measure a somewhat different thing (§A4).
- **The syphilis target for MSM is self-reported.** NHBS asks men whether they were diagnosed with syphilis in the past year. The model takes that as the diagnosis rate, with an assumed number of infections per diagnosis and an assumed share brought to care by symptoms. When MSM's self-reports were checked against health-department records (Cunningham 2017), about half of men with syphilis in the past year reported it as such, and 16% of men whose syphilis was older placed it in the past year: errors in both directions, of similar size, so self-report is unbiased only roughly. Syphilis in HIV-negative and HIV-positive MSM is not separated; syphilis is commoner among men with HIV.
- **Countries and periods differ.** PrEPX, Health in Men and Natsal-3 are Australian or British, and the populations are calibrated to US surveys. Where a cohort reported its own prevalence (Health in Men) the model is calibrated to that, and the difference was large (Table A5.1). PrEPX reported none, and is compared with a population calibrated to US prevalence of the same years. Survey levels from another country are shown and not counted (§A4).
- **Cohorts select people.** Men enrol in a PrEP study or a doxyPEP trial because of recent risk or recent infections. The model represents a cohort by its members' partner counts and testing schedule only. That it now reproduces PrEP-cohort levels without any selection term may mean selection matters little beyond partner count, or that errors cancel.

### People and structure left out

- **People do not change activity class.** HSV-2 or HIV acquired in a busy period stays for life, so real prevalence is spread more evenly across current partner counts than the model's. The model's gradient of prevalence by partner count is probably too steep for these infections.
- **The lasting infections are solved as if the epidemic were steady.** HIV incidence has fallen for years while the number of people living with HIV has grown; HPV prevalence is falling as vaccinated cohorts age. The "years in prevalence" inputs (Table A3.4) fold that history into one number per era. They set the level, which is then calibrated; the pattern across activity classes is the model's.
- **HIV among heterosexual people and hepatitis B are imported**, not solved: every partner has the survey prevalence, whatever their partner count or testing. Their risk rises with partner count only through exposure. Oral PrEP protects its user against hepatitis B as in the strategy model, but because hepatitis B is imported, PrEP use in the population does not change its prevalence.
- **No age structure**, no geography, no race or ethnicity, and one mixing parameter. Chlamydia is concentrated in the young; the classes mix ages. Age was considered as a cause of the misfit and not tested: the cohorts that failed were adult MSM, where age matters least. It matters most for the heterosexual chlamydia level, which has no cohort to test it.
- **Heterosexual data stop at "five or more" partners.** There is no validation target for heterosexual people with many partners, and the upper classes rest on assumptions.
- **MSM activity comes from an online convenience sample** (ARTnet), which reports quartiles and a mean but not the upper tail.
- **The MSM survey is a venue sample** and probably over-represents men with many partners, but its prevalence is applied to all MSM, including the 38% with at most one new partner a year. Absolute risk for MSM with few partners is probably too high. Weighting the model's classes the way a venue survey would sample them was tried and changes the fit little (Table A5.2); the size of the over-sampling is not known.
- **Syphilis and trichomoniasis in the heterosexual system** are calibrated to very low levels; the model treats them as sustained within the heterosexual classes, when in reality bridging from other networks matters.
- **WSW: every input that sets transmission between women is assumed.** Per-act values for fingers, vulva-to-vulva contact and shared toys are fractions of the receptive vaginal value (grade X); how often each act happens is assumed; the activity classes are assumed. Prevalence comes from surveys of women who report female partners, most of whom also have male partners. The bacterial infections, HIV and hepatitis B are imported, so their WSW risk rises with partner count only through exposure, with the calibration multiplier borrowed from the solved infections. For trichomoniasis and HSV-2 κ is about 5 (Table A3.1), as for the curable infections in the heterosexual system: with the assumed per-act values, sex between women does not sustain them unaided, and partners outside the system, or transmission the inputs understate, carry the rest. No cohort checks any WSW result.

### How people behave and are tested

- **Behaviour by activity class is mostly assumed**: screening shares, the PrEP-style quarterly share, doxyPEP uptake and the screening gradient are grade X or C.
- **Swab coverage is measured once.** The share of tests that include rectal and throat swabs comes from one internet survey (2017); the 2006 and 2026 values are assumed. It is applied to MSM only: the heterosexual and WSW systems still have every test cover every site.
- **PrEP in the population** is oral, at typical adherence, for everyone in quarterly care and nobody else.
- **Vaccination is all-or-nothing and averaged over ages 15–49** for the population. A person's own protection in §1–§3 of the main notebook is that of a 25-year-old of the era unless their strategy includes the vaccines.
- **Diagnosed partners.** A person in §1–§3 is assumed to ask, and partners who know they carry HIV, HSV-2 or hepatitis B are assumed to say so. Someone who does not ask faces more HSV-2 risk than shown.
- **Condom use in a partnership is the mean of the two people's**, and realistic condom use is the pool-wide survey value, which already includes people who never use them.
- **Testing changes how long an infection lasts, and through that everyone's prevalence**, but the person's own acquisition risk in §1 of the main notebook does not depend on their own testing. Its benefit to the person (less time infected, earlier HIV treatment) is in the strategy notebook, not here.

### How transmission is represented

- **A κ for every site fits the surveys without explaining them.** The site κ values differ more than tenfold (Table A3.2: for MSM chlamydia, about 4 at the urethra and 46 at the rectum), so the inputs for acquisition at each site are off by different amounts: anal and oral per-act values, routes not modelled (oral–anal sex, saliva). The urethral values for MSM are measurements from Sydney (2001–07) and San Francisco (2003), not from the survey the other sites come from.
- **Partnerships are instantaneous** in the solved model. The simulation shows that partnership timing changes how much transmission the inputs produce by a large factor, which the calibration absorbs, and tilts the class pattern somewhat (§A7).
- **Body sites within a person are independent** in the solved population model, and treatment at one site does not clear the others. The simulation finds this matters little once κ is re-fitted (§A7).

## Open questions

Research questions and model weaknesses, roughly in order. Things the project's owner has decided to do are in [TODO.md](../TODO.md).

1. **Urethral chlamydia.** Find a measurement of how long it lasts in men, and in MSM in particular (Table A5.3 bounds it at about six weeks in Health in Men; the model has about three months for a man tested yearly). Also check what Health in Men's self-reported urethral diagnoses were: laboratory-confirmed chlamydia, or urethritis treated on suspicion.
2. **Firm up the syphilis target.** Infections per diagnosis, the share of infections that symptoms bring to care, and untreated duration are assumed. Check the NHBS self-reports against clinic or surveillance data for the same cities, and separate men with and without HIV.
3. **Can the model be simpler?** (Also in [TODO.md](../TODO.md).) With the corrected inputs, one multiplier per infection, sorting and venue weighting all score the same against the tests (Table A5.2). Per-site multipliers are kept because they reproduce the surveys site by site, but several options in the code are now unused.
4. **Why the sites need different multipliers** (Table A3.2). Add oral–anal transmission and revisit the anal and oral per-act values, then see whether one κ per infection can reproduce the site split.
5. **A fair test.** Cohorts not yet looked at: US MSM cohorts with site-specific incidence, the Amsterdam cohort, heterosexual clinic cohorts with many partners. The inputs were revised with the present cohorts in view.
6. **People who change activity class.** Lasting infections acquired in a busy period persist into a quiet one. This flattens the prevalence gradient for HSV-2, HIV and HPV, and is one candidate mechanism for the exposure elasticity.
7. **An importation term** for every infection (partners outside the modelled population: travel, other networks), in place of the all-or-nothing "imported" switch. It would also take the near-threshold edge off the calibration.
8. **A mechanism for the exposure elasticity.** Replace N^γ with something that can be checked: encounters per partner that fall with partner count (a sex-act budget), ongoing partners in the population model, and reporting error in partner counts. The simulation in §A7 is the place to test each. γ may differ by infection.
9. **Feed this back into the strategy model.** Offer class-specific partner prevalence as partner pools there, so its absolute risks stop being too low for people with many partners.
10. **Validation targets for the lasting infections**: HIV incidence by partner number (EXPLORE, the Amsterdam cohort, iPrEx placebo arm), HSV-2 seroprevalence by lifetime partners (NHANES), HPV by partner number in US data. Also the partner-count spread for Health in Men.
11. **A time-varying HIV epidemic**, or at least era-specific incidence targets, in place of the steady-state "years in prevalence".
12. **Replace assumed behaviour inputs**: screening and PrEP use by partner count (AMIS, NHBS), doxyPEP uptake, heterosexual screening coverage, and the tail of the MSM partner distribution. NHBS 2017 suggests testing is less concentrated among the most active men than assumed (§A5). Swab coverage has one measurement (2017); look for 2008–10 and post-2020 values, and for other routes to diagnosis (partner notification).
13. **Age structure**, at least young and older adults, for chlamydia and for the vaccines. CDC's chlamydia incidence for ages 15–24 against 25–39 would test it.
14. **Simulation follow-ups**: lasting infections and per-site multipliers in the simulation; re-fit across several draws and for chlamydia; ongoing partnerships with concurrency; whole-person treatment in the solved model if it proves to matter.
15. **Community-level questions** the solved model can already pose: what happens to everyone's risk if more people test quarterly, use doxyPEP or take PrEP.
16. **WSW**: validation targets (STI incidence or prevalence by number of female partners), a US distribution of female partners per year, partners of both sexes (a bridge between the WSW and heterosexual systems instead of importing), and the full texts behind the assumed per-act and behaviour inputs (Xu 2010 for HSV-2 by partner sex, Schick 2012, Marrazzo 2005).
17. **Fit γ and ε jointly**, with weights on the draws, once there are more gradient targets; γ may differ between the MSM and heterosexual systems.
