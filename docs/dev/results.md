# Where the results stand (dataset v0.45)

Working notes for Claude and anyone changing the code. `CLAUDE.md` at the repo root is the starting point and points here. One place for the current headline numbers of both models, so that nobody has to piece them together from the changelog.

**Update these in place when results move**; `CLAUDE.md` carries no results, so this is the only copy outside the notebooks and `docs/*.md`. Each is from the notebooks named; quote from the notebooks, not from here, when a number matters. How to report them is under "Reporting results" in `CLAUDE.md`; the caveats that go with any network headline are at the end of this file.

**Strategy comparison: 2026 biomedical ÷ 2016 ideal, QALYs, each in its own decade** (strategy notebook Tables 2.1, 7.1; appendix A6.4, A7.1). Network calculation, simple calculation in brackets.

- Realistic adherence: 0.54–0.74 in every scenario and every draw. Biomedical does less harm for everyone.
- Perfect adherence: receptive vaginal 1.23 (1.39), the 2016 ideal ahead in 80% of draws; insertive vaginal 1.25 (1.36), 93%; receptive anal 1.04 (1.01), biomedical ahead in 43%; versatile 0.82 (0.75), 80%; insertive anal 0.49 (0.37); WSW 0.56 (0.52).
- The two calculations agree on direction. They differ most for receptive and versatile MSM at realistic adherence.
- At 2 and 15 new partners a year every comparison comes out the same way as at 5 (Table 2.2). Only women with male partners at perfect adherence move much: 1.12, 1.23 and 1.36 at 2, 5 and 15, the 2016 ideal ahead in 68%, 80% and 90% of draws. The strategy notebook no longer has curves against partner count; the network notebook's §1 covers them.
- What could still turn the result for women: condom failure at 24% of uses (0.97) and crediting testing in QALYs (0.67, biomedical ahead in 97% of draws; 0.77 and 87% at v0.44, when biomedical's tests looked for trichomoniasis only for the population's share). Twice the encounters does not (1.10).
- **The curable infections split in two** (Table 2.1, perfect adherence, biomedical ÷ 2016 ideal). Chlamydia, gonorrhea and syphilis together: women 1.10 (0.81–1.51), men 0.59 (0.44–0.81), receptive MSM 1.03, versatile 0.87, insertive 0.58, WSW 0.47. Trichomoniasis: 4.1 for women and 4.0 for men (about 6% a year to 23–25%; Table 3.1). So "curable infection" at 1.76 and 1.75 for heterosexual people is trichomoniasis. At realistic adherence: bacterial 0.69 women, 0.36 men; trichomoniasis 1.2.
- **Trichomoniasis testing.** A routine test looks for it for 34% of women and 22% of men who test in 2026 (the same people every time; v0.44). The two 2026 ideals ask for it at every routine test (v0.45, the user's decision); the earlier ideals get the population's share. Untreated days, biomedical ÷ 2016 ideal at perfect adherence: women 0.63 (0.44–0.97), biomedical lower in 96% of draws; men 0.70 (0.46–1.09), 91%; WSW 0.19 (appendix Table A3.1; 1.82 and 0.97 at v0.44, when biomedical did not ask). Women under biomedical: 17 days a year with an untreated curable infection, 10 of them trichomoniasis. On the routine panel alone: 4.2 times the trichomoniasis days (2.9–6.0; 41 days); with a test asked for once a year as well, 2.2 times (21 days); men 1.5 and 1.4 times (appendix Tables A6.3, A6.3b). Acquisition and the headline QALYs do not depend on it.
- MSM with one-time partners only: receptive 0.95, versatile 0.67; with main partners as well 1.16 and 0.97.
- Encounters with each of five new partners a year (heterosexual, WSW): mean 13, median 3.
- Condom studies (appendix Tables A7.3–A7.6): the model is inside the observed interval of nine of the ten strong and fair studies; the miss is Crosby 2003. Five of ten if every report of condom use is believed.
- A per-act vaccine would protect receptive MSM half as well as the per-person default.
- HIV among MSM is about half of EXPLORE's in the model; more would move the MSM perfect-adherence ratios towards the 2016 ideal.

**Network model: risk at 5 new partners a year** (network notebook Table 1.1).

- Any infection: MSM in quarterly care 64%, women 60%, men 59%, WSW 40%. Any except HPV: 41%, 41%, 36%, 16%.
- For MSM that is five one-time partners plus the usual casual ones; with the one-time partners alone 20%, with main partners as well 57% (any except HPV).
- 20 ÷ 2 partners, any except HPV: about twice (1.8 MSM, 2.4 women, 2.5 men, 2.2 WSW).
- A partner's negative test a week ago (Table 2.1; expected infections except HPV ÷ the usual mix): 0.25 for MSM, 0.47 for women, 0.44 for men, 0.51 for WSW. Before v0.44 the heterosexual and WSW values were 0.11–0.20: the test now clears trichomoniasis only for the share of partners whose panel includes it. The test on joining a closed group likewise (Table 3.1): a woman's risk from a male member 7.5% untested, 1.2% tested (0.6% before); a man's from a female member 16% and 5.3% (1.2% before).
- The heterosexual γ is 0.59 (0.48–0.73), fitted to nine chlamydia prevalence ratios in three surveys (NHANES 2007–12, Natsal-3, Natsal-2; appendix Table A2.2). The surveys disagree: alone they prefer 0.45, 0.62 and 0.72. Fitted without each survey in turn, the model comes within 2× on 7 of its 9 left-out ratios. Until v0.43 it was 0.53 (0.38–0.70) from the first two; the refit, its rules and what it moved are in `docs/fair_test.md`, "After the test".
- For MSM the partners of the most active carry only 1.2–1.6 times the average prevalence (appendix Table A3.3).

**Standing tests** (network notebook Table 5.1; appendix Tables A4.1, A5.5, A5.6): 52 of 58 within 2×, and the model's interval overlaps the observed one in 55 of 58. The six misses are **three problems; describe them that way:**

1. Health in Men urethral chlamydia (three bands; surprising). Its self-reported urethral chlamydia diagnoses are eight times its own urine-test diagnoses and imply a six-week infection; reports that were not laboratory-confirmed could cover nearly all of the gap, and no paper found says whether they were checked.
2. Health in Men rectal gonorrhea (two bands; expected: no testing between yearly visits in the model).
3. NHANES herpes among men with one lifetime partner (2.4×; women are just inside at 2.0×; expected, partly *N*^γ below one partner a year).

- EXPLORE passes all six of its tests, low on level (HIV incidence 0.56 of observed, HSV-2 0.67).
- Structural versions, each at its own best γ: the model as used 52; without ongoing partners 53, `caught_once` 52, one multiplier per infection 52, none of the three additions 51, levelling-off curve 51, sorting 51, established partners 50, standard new partnerships 49, venue weighting 48, nobody changes class 47. **Of the three additions only movement is asked for by the tests**; the MSM additions change the multipliers and the make-up of a man's risk, not the fit.
- The diagnoses fit and the tested ÷ untested prevalence ratio (NHBS 2017) cannot both be met: who tests, by activity class, is assumed and probably too concentrated among the most active.

**The fair test** (network appendix Tables A8.1, A8.2, Figure A8.1; `docs/fair_test.md`). The model was frozen at git tag `fair-test-frozen` (v0.40); each batch's observed figures were committed (`ba601b7`, `70fb32c`) before any model value was computed; one run each. **13 of 18 tests within 2×, 16 of 18 intervals overlap** (without the Recall Study 12 of 16 and 14 of 16). Model ÷ observed:

- Natsal-2 chlamydia ratios by partners 0.44–0.69: all four low, one miss (men with 5+ partners).
- NHANES HPV ratios 0.98, 1.03 (women 2003–06), 0.84 (men 2013–14): all pass.
- AMPrEP, calibrated to its own enrolment prevalence: rectal chlamydia 1.08, rectal gonorrhea 1.53, pharyngeal gonorrhea 1.17; urethral chlamydia 4.08 and urethral gonorrhea 2.45 miss. All five high.
- InvolveMENt (Kelley 2015; black and white MSM in Atlanta): HIV incidence **0.18**, the largest miss, intervals not overlapping (the cohort is 57% black men, whose incidence was 6.5 per 100 person-years; the model's MSM HIV comes from a national prevalence and one γ). Urethral chlamydia 1.80, rectal chlamydia 1.53, rectal gonorrhea 1.49: pass, all high.
- Chlamydia Recall Study (Scott LaMontagne 2007): 1–3 new partners against none 0.60 (pass), more than 3 against none 0.23 (miss; a wide observed interval).
- **After the test, the heterosexual γ was refitted with Natsal-2 added** (v0.43; the user's decision, by rules written before the refit; appendix Table A8.3). Frozen → refitted, model ÷ observed: Natsal-2 0.44–0.69 → 0.58–0.90 (all four now within 2×, and now fitted rows, not tests); NHANES HPV 0.84–1.03 → 0.92–1.16; Recall Study 0.60 → 0.70 and 0.23 → 0.32 (still a miss). All six chlamydia ratios are still below observed. The 13 of 18 stands for the frozen model, which the appendix reproduces as the current dataset with the old γ row put back; the MSM rows are the same under both.
- **These rows are a fair test only of the model as frozen.** Any later change to the heterosexual γ, the MSM urethral inputs or anything else they bear on is a change made after the test: say so, and don't count the rows as independent evidence for the changed model. Later `lib/` changes for speed have to leave every output identical.
- Hechter 2022 has no copy yet (`TODO.md`): judge it by the same criteria and run it against the same frozen model. No WSW study met the criteria; nothing in the test covers herpes, syphilis, trichomoniasis or the heterosexual level. Candidates that failed the criteria: `EXCLUDED_REFERENCES.md`, section 7.

**Multipliers (κ), a cost to report** (network appendix Tables A3.1, A3.2). Heterosexual: chlamydia 3.5, gonorrhea 7.4, syphilis 3.7, trichomoniasis 8.8 (women 14, men 5.8), HSV-2 2.1, HPV about 4–6. MSM: HPV 4–9 over the sites, vaccine types 25 at the rectum, 16 at the throat, 1.7 at the urethra. WSW HPV 3–6. Imported infections: heterosexual 4.3–4.5, MSM hepatitis B 4.5–4.7, WSW 3.1–3.4. Transmission between new couples as HITCH measured it does not sustain survey HPV prevalence in this model. Established partners alongside new ones would halve women's gonorrhea and trichomoniasis multipliers.

## What to report alongside any network headline

Where validation fails and what the model rests on. Keep this in step with the results above.

- On the studies it had not seen, 13 of 18 tests pass (the model as frozen, before the heterosexual γ was refitted) against 52 of 58 for the ones it was built with. Give the fair test by study and direction, not only the count: HIV among MSM in InvolveMENt is five times the model's; chlamydia in Natsal-2 and the Chlamydia Recall Study rises faster with partners than the model's (eight of the nine heterosexual chlamydia ratios, standing and fair, were below observed in the frozen model; refitting γ with Natsal-2 narrowed the gap and did not close it: the Recall Study's top band is still 0.32); every MSM chlamydia and gonorrhea level in the fair test is high (1.1–4.1), urethral infections in AMPrEP two to four times; HPV is level.
- The urethra among MSM is wrong in both directions (Health in Men about half, PrEPX level, AMPrEP two to four times too high). The urethral chlamydia duration among MSM is an extrapolation adopted after seeing the misfit and accounts for three of the passes.
- Part of Health in Men's rectal gonorrhea; men who test carry more than men who don't, against NHBS 2017; herpes in people with one lifetime partner is put too high.
- HIV among MSM has two cohorts, and the model's incidence is about half of EXPLORE's and a fifth of InvolveMENt's. Nothing checks HBV or heterosexual HIV. The heterosexual level has no cohort, its survey gradient data set γ (all three surveys now, so no survey of chlamydia by partners is left to test it), and only two small cohorts and the Recall Study test its gradient; the three surveys want different values (0.45, 0.62, 0.72).
- The inputs and structure were corrected after seeing the misfit.
- The heterosexual risk gradient depends on a movement rate measured in one cohort aged 18–26.
- Gonorrhea and trichomoniasis need large multipliers among heterosexual people, and HPV needs one too, since its per-act values came from couples and from one cohort of young men. Imported infections borrow the mean multiplier of the fitted ones and so move with unrelated inputs.
- Ongoing partners did not improve the fit.
- The γ caveats: no mechanism, a pattern between people, nothing certain about one person adding partners (`CLAUDE.md`, "Claude's choices the user has not reviewed").
