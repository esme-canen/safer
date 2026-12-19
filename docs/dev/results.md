# Where the results stand (dataset v0.42)

Working notes for Claude and anyone changing the code. `CLAUDE.md` at the repo root is the starting point and points here. One place for the current headline numbers of both models, so that nobody has to piece them together from the changelog.

**Update these in place when results move**, along with the few repeated under "Results in brief" in `CLAUDE.md`. Each is from the notebooks named; quote from the notebooks, not from here, when a number matters. How to report them, and the caveats that go with any network headline, are under "Reporting results" in `CLAUDE.md`.

**Strategy comparison: 2026 biomedical ÷ 2016 ideal, QALYs, each in its own decade** (strategy notebook Tables 1.1, 1.2; appendix A6.4, A7.1). Network calculation, simple calculation in brackets.

- Realistic adherence: 0.54–0.73 in every scenario and every draw. Biomedical does less harm for everyone.
- Perfect adherence: receptive vaginal 1.24 (1.39), the 2016 ideal ahead in 81% of draws; insertive vaginal 1.23 (1.36), 92%; receptive anal 1.04 (1.01), biomedical ahead in 43%; versatile 0.82 (0.75), 80%; insertive anal 0.49 (0.37); WSW 0.55 (0.52).
- The two calculations agree on direction. They differ most for receptive and versatile MSM at realistic adherence.
- What could still turn the result for women: condom failure at 24% of uses (0.98) and crediting testing in QALYs (0.68). Twice the encounters does not (1.11).
- MSM with one-time partners only: receptive 0.95, versatile 0.67; with main partners as well 1.16 and 0.97.
- Encounters with each of five new partners a year (heterosexual, WSW): mean 13, median 3.
- Condom studies (appendix Tables A7.3–A7.6): the model is inside the observed interval of nine of the ten strong and fair studies; the miss is Crosby 2003. Five of ten if every report of condom use is believed.
- A per-act vaccine would protect receptive MSM half as well as the per-person default.
- HIV among MSM is about half of EXPLORE's in the model; more would move the MSM perfect-adherence ratios towards the 2016 ideal.

**Network model: risk at 5 new partners a year** (network notebook Table 1.1).

- Any infection: MSM in quarterly care 64%, women 54%, men 52%, WSW 38%. Any except HPV: 41%, 36%, 32%, 16%.
- For MSM that is five one-time partners plus the usual casual ones; with the one-time partners alone 20%, with main partners as well 57% (any except HPV).
- 20 ÷ 2 partners, any except HPV: about twice (1.8 MSM, 2.1 heterosexual).
- For MSM the partners of the most active carry only 1.2–1.6 times the average prevalence (appendix Table A3.3).

**Standing tests** (network notebook Table 5.1; appendix Tables A4.1, A5.5, A5.6): 51 of 58 within 2×, and the model's interval overlaps the observed one in 55 of 58. The seven misses are **three problems; describe them that way:**

1. Health in Men urethral chlamydia (three bands; surprising). Its self-reported urethral chlamydia diagnoses are eight times its own urine-test diagnoses and imply a six-week infection; reports that were not laboratory-confirmed could cover nearly all of the gap, and no paper found says whether they were checked.
2. Health in Men rectal gonorrhea (two bands; expected: no testing between yearly visits in the model).
3. NHANES herpes with one lifetime partner (both sexes; expected, partly *N*^γ below one partner a year).

- EXPLORE passes all six of its tests, low on level (HIV incidence 0.56 of observed, HSV-2 0.67).
- Structural versions, each at its own best γ: without ongoing partners 52, none of the three additions 52, `caught_once` 52, one multiplier per infection 51, levelling-off curve 51, established partners 49, standard new partnerships 49, sorting 49, nobody changes class 47, venue weighting 47. **Of the three additions only movement is asked for by the tests**; the MSM additions change the multipliers and the make-up of a man's risk, not the fit.
- The diagnoses fit and the tested ÷ untested prevalence ratio (NHBS 2017) cannot both be met: who tests, by activity class, is assumed and probably too concentrated among the most active.

**The fair test** (network appendix Tables A8.1, A8.2, Figure A8.1; `docs/fair_test.md`). The model was frozen at git tag `fair-test-frozen` (v0.40); each batch's observed figures were committed (`ba601b7`, `70fb32c`) before any model value was computed; one run each. **13 of 18 tests within 2×, 16 of 18 intervals overlap** (without the Recall Study 12 of 16 and 14 of 16). Model ÷ observed:

- Natsal-2 chlamydia ratios by partners 0.44–0.69: all four low, one miss (men with 5+ partners).
- NHANES HPV ratios 0.98, 1.03 (women 2003–06), 0.84 (men 2013–14): all pass.
- AMPrEP, calibrated to its own enrolment prevalence: rectal chlamydia 1.08, rectal gonorrhea 1.53, pharyngeal gonorrhea 1.17; urethral chlamydia 4.08 and urethral gonorrhea 2.45 miss. All five high.
- InvolveMENt (Kelley 2015; black and white MSM in Atlanta): HIV incidence **0.18**, the largest miss, intervals not overlapping (the cohort is 57% black men, whose incidence was 6.5 per 100 person-years; the model's MSM HIV comes from a national prevalence and one γ). Urethral chlamydia 1.80, rectal chlamydia 1.53, rectal gonorrhea 1.49: pass, all high.
- Chlamydia Recall Study (Scott LaMontagne 2007): 1–3 new partners against none 0.60 (pass), more than 3 against none 0.23 (miss; a wide observed interval).
- **These rows are a fair test only of the model as frozen.** Any later change to the heterosexual γ, the MSM urethral inputs or anything else they bear on is a change made after the test: say so, and don't count the rows as independent evidence for the changed model. Later `lib/` changes for speed have to leave every output identical.
- Hechter 2022 has no copy yet (`TODO.md`): judge it by the same criteria and run it against the same frozen model. No WSW study met the criteria; nothing in the test covers herpes, syphilis, trichomoniasis or the heterosexual level. Candidates that failed the criteria: `EXCLUDED_REFERENCES.md`, section 7.

**Multipliers (κ), a cost to report** (network appendix Tables A3.1, A3.2). Heterosexual: chlamydia 3.7, gonorrhea 8.3, syphilis 4.3, trichomoniasis 11, HSV-2 1.9, HPV about 4–6. MSM: HPV 4–9 over the sites, vaccine types 25 at the rectum, 16 at the throat, 1.7 at the urethra. WSW HPV 3–6. Imported infections: heterosexual 4.6–4.8, MSM hepatitis B 4.5–4.7, WSW 3.3–3.6. Transmission between new couples as HITCH measured it does not sustain survey HPV prevalence in this model. Established partners alongside new ones would halve women's gonorrhea and trichomoniasis multipliers.
