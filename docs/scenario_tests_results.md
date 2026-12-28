# The scenario model against observed couples: the figures

Written by `scripts/compare_couple_studies.py` on 28 December 2026 from `couple_targets.yaml`. The rules are in `docs/scenario_tests.md`. Commit 590e3f9f236cdc74ce9198feed9ebb71ff5cec3d; the freeze began with 689635a. 4000 draws, seed 20261124, 2026 populations (het converged: yes, msm converged: yes). Settings of the run: calibrated=True, below_one=linear, couple_budget=5.0, lasting=history, backdate=True, treats=site, couples_differ=False.

## Tests counted (rule 30)

There is no pass mark. Comparisons from one study are not independent. Set apart in the last rows, the outcome is certain, whatever the model's figures: kissinger2006_trial; it is an inference whom the study's figure is about: gray2025_hiv_positive_own; something close to the model's value was seen before the entry was final: gray2025_hiv_negative_own, gray2025_hiv_positive_own, kenyon2017_partner_others.

| by | which | status | comparisons | studies | agree | overlap | too high | too low | not computed | depend |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| all | all tests |  | 20 | 12 | 11 | 14 | 8 | 1 | 0 | 9 |
| kind | A | untested | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| kind | B |  | 4 | 2 | 3 | 2 | 1 | 0 | 0 | 3 |
| kind | C |  | 7 | 5 | 3 | 5 | 3 | 1 | 0 | 3 |
| kind | D |  | 7 | 6 | 5 | 6 | 2 | 0 | 0 | 3 |
| kind | E |  | 2 | 2 | 0 | 1 | 2 | 0 | 0 | 0 |
| kind | F | untested | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| place | MSM |  | 2 | 1 | 1 | 1 | 1 | 0 | 0 | 2 |
| place | men with female partners |  | 3 | 3 | 2 | 1 | 1 | 0 | 0 | 3 |
| place | women with male partners |  | 12 | 10 | 7 | 9 | 5 | 0 | 0 | 4 |
| place | women with male partners and men with female partners |  | 3 | 2 | 1 | 3 | 1 | 1 | 0 | 0 |
| batch | 1 |  | 20 | 12 | 11 | 14 | 8 | 1 | 0 | 9 |
| without | the outcome is certain, whatever the model's figures |  | 19 | 12 | 10 | 13 | 8 | 1 | 0 | 9 |
| without | it is an inference whom the study's figure is about |  | 19 | 12 | 10 | 13 | 8 | 1 | 0 | 8 |
| without | something close to the model's value was seen before the entry was final |  | 17 | 10 | 9 | 12 | 7 | 1 | 0 | 6 |
| without | any of these |  | 16 | 10 | 8 | 11 | 7 | 1 | 0 | 6 |

## Tests

The network calculation counts (rule 29). Agreement: rules 24 to 28.

| comparison | kind | place | batch | infections | quantity | study (95%) | model (90%) | agrees | intervals overlap | simple calculation | marks |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| schillinger2016_women_to_men | B | women with male partners | 1 | chlamydia | concordance | 0.729 (0.629 to 0.815) | 0.88 (0.793 to 0.924) | yes | yes | 0.887 (0.795 to 0.933); agrees: yes |  |
| schillinger2016_men_to_women | B | men with female partners | 1 | chlamydia | concordance | 0.686 (0.587 to 0.774) | 0.905 (0.854 to 0.931) | no: too high | no | 0.9 (0.841 to 0.93); agrees: yes | depends on an assumed value |
| lycke1980_gc_men_to_women | B | men with female partners | 1 | gonorrhea | concordance | 0.723 (0.631 to 0.804) | 0.901 (0.83 to 0.943) | yes | no | 0.877 (0.785 to 0.93); agrees: yes | depends on an assumed value |
| lycke1980_gc_women_to_men | B | women with male partners | 1 | gonorrhea | concordance | 0.786 (0.687 to 0.866) | 0.627 (0.507 to 0.743) | yes | yes | 0.661 (0.539 to 0.771); agrees: yes | depends on an assumed value |
| golden2005_ct_women | C | women with male partners | 1 | chlamydia | difference | 0.0184 (-0.0171 to 0.054) | 0.0521 (0.0387 to 0.0635) | no: too high | yes | 0.0544 (0.0407 to 0.0659); agrees: no | depends on an assumed value |
| golden2005_ct_men | C | men with female partners | 1 | chlamydia | difference | 0.0502 (-0.0238 to 0.125) | 0.0444 (0.0281 to 0.0565) | yes | yes | 0.0454 (0.0293 to 0.0573); agrees: yes | depends on an assumed value |
| golden2005_gc_both | C | women with male partners and men with female partners | 1 | gonorrhea | difference | 0.0726 (0.0197 to 0.129) | 0.022 (0.0116 to 0.0348) | no: too low | yes | 0.0227 (0.0121 to 0.0358); agrees: no |  |
| golden2005_own_new_partner | D | women with male partners and men with female partners | 1 | chlamydia, gonorrhea | ratio | 1.2 (0.9 to 1.6) | 1.06 (1.04 to 1.09) | yes | yes | 1.01 (1.01 to 1.01); agrees: yes |  |
| schillinger2003_own_new_partner | D | women with male partners | 1 | chlamydia | ratio | 0.91 (0.67 to 1.24) | 1.15 (1.1 to 1.23) | no: too high, on the other side of 1 | yes | 1.02 (1.02 to 1.03); agrees: no |  |
| kissinger2006_trial | C | women with male partners | 1 | trichomoniasis | difference | -0.0303 (-0.1 to 0.0388) | 0.0117 (0.00292 to 0.0253) | yes | yes | 0.0122 (0.00312 to 0.0258); agrees: yes | set apart: certain |
| kissinger2006_own_new_partner | D | women with male partners | 1 | trichomoniasis | ratio | 1.66 (0.43 to 6.3) | 1.12 (1.04 to 1.47) | yes | yes | 1 (1 to 1.01); agrees: yes |  |
| schwebke2010_trial | C | women with male partners | 1 | trichomoniasis | difference | -0.0494 (-0.166 to 0.0673) | 0.014 (0.00243 to 0.0486) | yes | yes | 0.0159 (0.00257 to 0.0537); agrees: yes |  |
| whittington2001_partner_treated | C | women with male partners | 1 | chlamydia | difference | 0.033 (-0.0364 to 0.123) | 0.502 (0.37 to 0.617) | no: too high | no | 0.534 (0.399 to 0.654); agrees: no |  |
| niccolai2011_untreated_partner | C | women with male partners | 1 | chlamydia | difference | 0.167 (0.0387 to 0.328) | 0.58 (0.463 to 0.674) | no: too high | no | 0.609 (0.489 to 0.704); agrees: no | depends on an assumed value |
| niccolai2011_own_new_partner | D | women with male partners | 1 | chlamydia | ratio | 1.69 (0.8 to 3.23) | 1.15 (1.1 to 1.23) | yes | yes | 1.02 (1.01 to 1.03); agrees: yes |  |
| gray2025_hiv_negative_own | D | MSM | 1 | chlamydia, gonorrhea, syphilis | ratio | 2.42 (1.35 to 4.34) | 5.92 (4.48 to 8.36) | no: too high | no | 4.72 (4.12 to 5.75); agrees: yes | depends on an assumed value; set apart: seen |
| gray2025_hiv_positive_own | D | MSM | 1 | chlamydia, gonorrhea, syphilis | ratio | 2.87 (1.96 to 4.21) | 4.87 (3.75 to 6.77) | yes | yes | 3.52 (3.1 to 4.21); agrees: yes | depends on an assumed value; set apart: whose_report; set apart: seen |
| kenyon2017_partner_others | D | women with male partners | 1 | trichomoniasis | ratio | 4.77 (3.42 to 6.6) | 5.18 (2.92 to 9.84) | yes | yes | 18 (9.05 to 29.6); agrees: no | depends on an assumed value; set apart: seen |
| drumright2004_own | E | women with male partners and men with female partners | 1 | chlamydia, trichomoniasis | ratio | 0.56 (0.18 to 1.61) | 1.15 (1.12 to 1.19) | no: too high, on the other side of 1 | yes | 1.05 (1.04 to 1.06); agrees: no |  |
| jennings2004_own | E | women with male partners | 1 | chlamydia, gonorrhea | ratio | 0.97 (0.57 to 1.47) | 2.94 (2.53 to 3.52) | no: too high, on the other side of 1 | no | 1.84 (1.62 to 2.1); agrees: no |  |

## Consistency checks

Never added to the count of tests.

| comparison | kind | place | batch | infections | quantity | study (95%) | model (90%) | agrees | intervals overlap | simple calculation | marks |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| quinn1996_women_to_men | B | women with male partners | 1 | chlamydia | concordance | 0.679 (0.564 to 0.781) | 0.822 (0.713 to 0.885) | yes | yes | 0.836 (0.72 to 0.901); agrees: yes |  |
| quinn1996_men_to_women | B | men with female partners | 1 | chlamydia | concordance | 0.697 (0.581 to 0.797) | 0.859 (0.793 to 0.897) | yes | yes | 0.86 (0.787 to 0.899); agrees: yes |  |
| sena2007_women_to_men | B | women with male partners | 1 | trichomoniasis | concordance | 0.717 (0.66 to 0.773) | 0.619 (0.371 to 0.791) | yes | yes | 0.637 (0.388 to 0.802); agrees: yes |  |
| bochner2017_women_to_men | B | women with male partners | 1 | trichomoniasis | concordance | 0.228 (0.2 to 0.257) | 0.427 (0.232 to 0.621) | no: too high | yes | 0.442 (0.247 to 0.629); agrees: no | depends on an assumed value |
| bochner2017_men_to_women | B | men with female partners | 1 | trichomoniasis | concordance | 0.611 (0.555 to 0.665) | 0.63 (0.314 to 0.828) | yes | yes | 0.607 (0.284 to 0.823); agrees: yes | depends on an assumed value |
| schober1983_msm | B | MSM | 1 | syphilis | concordance | 0.49 (0.387 to 0.593) | 0.907 (0.823 to 0.947) | no: too high | no | 0.907 (0.823 to 0.947); agrees: no |  |
| schober1983_het | B | women with male partners and men with female partners | 1 | syphilis | concordance | 0.586 (0.389 to 0.765) | 0.939 (0.874 to 0.968) | no: too high | no | 0.94 (0.875 to 0.968); agrees: no |  |
| corey2004_placebo_women | A | women with male partners | 1 | hsv2 | share | 0.0738 (0.0443 to 0.114) | 0.173 (0.0543 to 0.532) | no: too high | yes | 0.173 (0.0543 to 0.532); agrees: no |  |
| corey2004_placebo_men | A | men with female partners | 1 | hsv2 | share | 0.0181 (0.0083 to 0.0341) | 0.0242 (0.012 to 0.0539) | yes | yes | 0.0242 (0.012 to 0.0539); agrees: yes |  |
| corey2004_therapy_women | A | women with male partners | 1 | hsv2 | share | 0.0328 (0.0143 to 0.0636) | 0.108 (0.0297 to 0.382) | no: too high | yes | 0.108 (0.0297 to 0.382); agrees: no |  |
| corey2004_therapy_men | A | men with female partners | 1 | hsv2 | share | 0.012 (0.0044 to 0.026) | 0.0145 (0.00593 to 0.0374) | yes | yes | 0.0145 (0.00593 to 0.0374); agrees: yes |  |
| wald2001_women | A | women with male partners | 1 | hsv2 | rate | 8.6 (5.62 to 12.6) | 45.3 (13.4 to 181) | no: too high | no | 45.3 (13.4 to 181); agrees: no |  |
| wald2001_men | A | men with female partners | 1 | hsv2 | rate | 1.5 (0.49 to 3.5) | 6.06 (2.96 to 13.9) | no: too high | yes | 6.06 (2.96 to 13.9); agrees: no |  |
| magaret2016_women | A | women with male partners | 1 | hsv2 | rate | 10.4 (4.8 to 22.6) | 13.9 (4.19 to 57.5) | yes | yes | 13.9 (4.19 to 57.5); agrees: yes |  |
| magaret2016_men | A | men with female partners | 1 | hsv2 | rate | 3.9 (2.4 to 6.5) | 2.28 (1.13 to 4.92) | yes | yes | 2.28 (1.13 to 4.92); agrees: yes |  |
| mujugira2013_therapy | A | women with male partners and men with female partners | 1 | hsv2 | rate | 5.9 (4.21 to 8.03) | 2.32 (0.967 to 6.37) | no: too low | yes | 2.32 (0.967 to 6.37); agrees: no |  |
| partner1_het_men | A | men with female partners | 1 | hiv | rate | 0 (0 to 0.88) | 0 (0 to 0) | yes | yes | 0 (0 to 0); agrees: yes |  |
| partner1_het_women | A | women with male partners | 1 | hiv | rate | 0 (0 to 0.97) | 0 (0 to 0) | yes | yes | 0 (0 to 0); agrees: yes |  |
| partner2_msm | A | MSM | 1 | hiv | rate | 0 (0 to 0.23) | 0 (0 to 0) | yes | yes | 0 (0 to 0); agrees: yes |  |
| bavinton2018_msm | A | MSM | 1 | hiv | rate | 0 (0 to 1.59) | 0 (0 to 0) | yes | yes | 0 (0 to 0); agrees: yes |  |

## Listed

Shown with the reason they don't count. Whether the model agrees is not said for them.

| comparison | kind | place | batch | infections | quantity | study (95%) | model (90%) | simple calculation | reason |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| lin1998_ct_men_to_women | B | men with female partners | 1 | chlamydia | concordance | 0.692 (0.549 to 0.813) | 0.783 (0.686 to 0.84) | 0.806 (0.718 to 0.857) | completeness: 97 of 603 named partners = 16% |
| lin1998_gc_men_to_women | B | men with female partners | 1 | gonorrhea | concordance | 0.727 (0.604 to 0.83) | 0.733 (0.585 to 0.834) | 0.727 (0.574 to 0.83) | completeness, as above |
| lycke1980_ct_men_to_women | B | men with female partners | 1 | chlamydia | concordance | 0.464 (0.39 to 0.54) | 0.902 (0.85 to 0.93) | 0.906 (0.853 to 0.933) | diagnosis: chlamydia by culture |
| lycke1980_ct_women_to_men | B | women with male partners | 1 | chlamydia | concordance | 0.254 (0.177 to 0.344) | 0.854 (0.751 to 0.91) | 0.87 (0.768 to 0.923) | diagnosis: chlamydia by culture |
| cornelisse2017_any_site | B | MSM | 1 | chlamydia | concordance | none | 0.384 (0.241 to 0.532) | 0.431 (0.285 to 0.567) | the paper gives concordance by body site only, and its supplement does not settle the figure for any site. The counts bound it (below); the bounds are shown and nothing is counted |
| mertz1992_women | A | women with male partners | 1 | hsv2 | rate | 18.9 (9.43 to 33.8) | 51.6 (15.2 to 209) | 51.6 (15.2 to 209) | size: 14 infections, 12 of them HSV-2. The figures by sex count HSV-1 too |
| mertz1992_men | A | men with female partners | 1 | hsv2 | rate | 4.5 (0.93 to 13.2) | 6.35 (3.08 to 14.8) | 6.35 (3.08 to 14.8) | the same |
| partner1_msm | A | MSM | 1 | hiv | rate | 0 (0 to 0.84) | 0 (0 to 0) | 0 (0 to 0) | these couples are also in PARTNER2, and rule 10 counts a comparison or the total that contains it, never both |
| golden2005_partner_others | D | women with male partners and men with female partners | 1 | chlamydia, gonorrhea | ratio | 1.4 (1.1 to 1.8) | 1.06 (1.04 to 1.1) | 1.03 (1.02 to 1.04) | like with like: unadjusted for the patient's own partners. Not in the document's table |
| whittington2001_own_new_partner | D | women with male partners | 1 | chlamydia | ratio | 1.3 (0.7 to 2.6) | 1.21 (1.14 to 1.34) | 1.03 (1.02 to 1.04) | completeness: the second visit, the only one with this figure, has 505 of 1,194 women = 42% |
| niccolai2011_partner_others | D | women with male partners | 1 | chlamydia | ratio | 0.78 (0.33 to 1.7) | 1.09 (1.06 to 1.15) | 1.04 (1.03 to 1.05) | like with like: unadjusted, and a third had two or more partners |
| gray2025_b_chlamydia | B | MSM | 1 | chlamydia | concordance | 0.193 (0.125 to 0.278) | 0.209 (0.121 to 0.308) | 0.251 (0.156 to 0.353) | diagnosis: visits without a test count as uninfected. The counts are of visits, not people |
| gray2025_b_gonorrhea | B | MSM | 1 | gonorrhea | concordance | 0.235 (0.128 to 0.375) | 0.226 (0.135 to 0.337) | 0.367 (0.254 to 0.475) | diagnosis: visits without a test count as uninfected. The counts are of visits, not people |
| gray2025_b_syphilis | B | MSM | 1 | syphilis | concordance | 0.173 (0.0978 to 0.273) | 0.874 (0.769 to 0.927) | 0.875 (0.771 to 0.927) | diagnosis: visits without a test count as uninfected. The counts are of visits, not people |
| drumright2004_partner_others | E | women with male partners and men with female partners | 1 | chlamydia, trichomoniasis | ratio | 2.94 (1.14 to 6.03) | 1.02 (1.01 to 1.03) | 1.01 (1 to 1.01) | like with like: model 2 is adjusted for the partner's number of partners, not your own (note to Table 3) |
| jennings2004_partner_others | E | women with male partners | 1 | chlamydia, gonorrhea | ratio | 1.28 (0.66 to 2.5) | 1.58 (1.43 to 1.74) | 1.53 (1.38 to 1.69) | like with like: unadjusted, and a third had more than one partner |
| fenton2001_men_own | E | men with female partners | 1 | chlamydia | ratio | 2.75 (1.2 to 6.16) | 1.61 (1.42 to 1.83) | 1.49 (1.35 to 1.66) | design: the comparison group is everyone without overlapping partners, people with no partner among them, and not couples. It could at most be a consistency check, because the network model is fitted to this survey |
| fenton2001_women_own | E | women with male partners | 1 | chlamydia | ratio | 1.12 (0.41 to 3) | 2.14 (1.92 to 2.46) | 1.61 (1.45 to 1.78) | the same |

## The levels behind the ratios and differences (rule 12)

Context, not counted.

| comparison | model, group | model, against | study's counts |
| --- | --- | --- | --- |
| golden2005_ct_women | usual referral: 0.261 (0.199 to 0.313) | expedited: 0.209 (0.16 to 0.25) | fewer_treated: 88; 663; more_treated: 76; 665 |
| golden2005_ct_men | usual referral: 0.22 (0.145 to 0.276) | expedited: 0.175 (0.117 to 0.219) | fewer_treated: 17; 135; more_treated: 10; 132 |
| golden2005_gc_both | usual referral: 0.11 (0.0623 to 0.167) | expedited: 0.0877 (0.0508 to 0.133) | fewer_treated: 19; 179; more_treated: 6; 179 |
| golden2005_own_new_partner | a new partner since treatment: 0.2 (0.156 to 0.24) | none: 0.189 (0.144 to 0.229) | group: 70; 14%; against: 112; 12% |
| golden2005_partner_others | has others: 0.21 (0.165 to 0.249) | has none: 0.198 (0.152 to 0.238) | group: 73; 14%; against: 130; 10% |
| schillinger2003_own_new_partner | a new partner since treatment: 0.163 (0.136 to 0.185) | none: 0.141 (0.115 to 0.16) | group: 46; 368; against: 149; 1086 |
| kissinger2006_trial | she tells him (PR): 0.0612 (0.0182 to 0.128) | medicine for him (PDPT): 0.0497 (0.0154 to 0.102) | fewer_treated: 8; 126; more_treated: 12; 128 |
| kissinger2006_own_new_partner | a new partner since treatment: 0.0694 (0.0231 to 0.14) | none: 0.0619 (0.0157 to 0.133) | group: 13.3%; against: 8.1%; infected_in_all: 31 |
| schwebke2010_trial | she tells him (PR): 0.046 (0.0225 to 0.101) | medicine for him (PDPT): 0.0322 (0.0188 to 0.0541) | first_visit: fewer: 9; 92; more: 6; 104; second_visit: fewer: 3; 60; more: 10; 70 |
| whittington2001_partner_treated | not all partners said they were treated: 0.529 (0.397 to 0.646) | all did: 0.027 (0.0188 to 0.0371) | first_visit: fewer: 10; 119; more: 27; 476; second_visit: fewer: 6; 75; more: 24; 335 |
| whittington2001_own_new_partner | a new partner since treatment: 0.131 (0.102 to 0.157) | none: 0.108 (0.0803 to 0.132) | group: 15; 213; against: 20; 286 |
| niccolai2011_untreated_partner | went on having sex with a partner not known to be treated: 0.615 (0.498 to 0.708) | everyone else: 0.0338 (0.0231 to 0.048) | fewer_treated: 10; 38; more_treated: 14; 145 |
| niccolai2011_partner_others | a partner not known to be monogamous: 0.16 (0.133 to 0.184) | none such: 0.146 (0.119 to 0.17) | group: 7; 63; against: 17; 120 |
| niccolai2011_own_new_partner | a new partner since treatment: 0.151 (0.124 to 0.172) | none: 0.131 (0.105 to 0.151) | group: 12; 68; against: 12; 115 |
| gray2025_hiv_negative_own | has others: 0.12 (0.084 to 0.177) | has none: 0.0203 (0.0133 to 0.0308) | group: 72; 375.7; against: 17; 222.7 |
| gray2025_hiv_positive_own | has others: 0.125 (0.0881 to 0.184) | has none: 0.0257 (0.017 to 0.0386) | group: 85; 243.9; against: 48; 330.5 |
| kenyon2017_partner_others | yes, definitely: 0.0513 (0.0284 to 0.0869) | definitely not: 0.00975 (0.00639 to 0.0146) | group: 74; 504; against: 119; 3932 |
| drumright2004_partner_others | has others: 0.133 (0.0991 to 0.18) | has none: 0.13 (0.0972 to 0.176) | group: 11; 61; against: 11; 131 |
| drumright2004_own | has others: 0.121 (0.0907 to 0.162) | has none: 0.105 (0.0772 to 0.143) | group: 6; 61; against: 16; 131 |
| jennings2004_partner_others | has others: 0.121 (0.0901 to 0.16) | has none: 0.0765 (0.0565 to 0.103) | group: 20; 73; against: not printed |
| jennings2004_own | has others: 0.119 (0.0882 to 0.157) | has none: 0.0401 (0.0288 to 0.0554) | group: 16; 53; against: 49; 155 |
| fenton2001_men_own | overlapping partners in the past year: 0.147 (0.105 to 0.197) | none: 0.0913 (0.0632 to 0.129) |  |
| fenton2001_women_own | overlapping partners in the past year: 0.162 (0.118 to 0.215) | none: 0.0748 (0.0542 to 0.102) |  |

## Other figures of a study for the same quantity

Held against the model's main run. Not counted.

| comparison | figure | study (95%) | model (90%) | agrees | intervals overlap |
| --- | --- | --- | --- | --- | --- |
| schillinger2016_women_to_men | both sexes together, each couple once: 70/128 | 0.547 (0.457 to 0.635) | 0.88 (0.793 to 0.924) | no: too high | no |
| schillinger2016_men_to_women | both sexes together, each couple once: 70/128 | 0.547 (0.457 to 0.635) | 0.905 (0.854 to 0.931) | no: too high | no |

## A known partner: from anyone, not only from them (kind A)

Not counted.

| comparison | from the partner | from anyone |
| --- | --- | --- |
| corey2004_placebo_women | 0.173 (0.0543 to 0.532) | 0.173 (0.0543 to 0.532) |
| corey2004_placebo_men | 0.0242 (0.012 to 0.0539) | 0.0242 (0.012 to 0.0539) |
| corey2004_therapy_women | 0.108 (0.0297 to 0.382) | 0.108 (0.0297 to 0.382) |
| corey2004_therapy_men | 0.0145 (0.00593 to 0.0374) | 0.0145 (0.00593 to 0.0374) |
| wald2001_women | 45.3 (13.4 to 181) | 45.3 (13.4 to 181) |
| wald2001_men | 6.06 (2.96 to 13.9) | 6.06 (2.96 to 13.9) |
| magaret2016_women | 13.9 (4.19 to 57.5) | 14.1 (4.38 to 57.8) |
| magaret2016_men | 2.28 (1.13 to 4.92) | 2.36 (1.21 to 5.01) |
| mertz1992_women | 51.6 (15.2 to 209) | 51.6 (15.2 to 209) |
| mertz1992_men | 6.35 (3.08 to 14.8) | 6.35 (3.08 to 14.8) |
| mujugira2013_therapy | 2.32 (0.967 to 6.37) | 2.42 (1.06 to 6.47) |
| partner1_msm | 0 (0 to 0) | 0.0279 (0.0201 to 0.0385) |
| partner1_het_men | 0 (0 to 0) | 1.83e-05 (7.36e-06 to 4.38e-05) |
| partner1_het_women | 0 (0 to 0) | 9.37e-05 (3.56e-05 to 0.000224) |
| partner2_msm | 0 (0 to 0) | 0.0314 (0.0226 to 0.0433) |
| bavinton2018_msm | 0 (0 to 0) | 0.0456 (0.0332 to 0.062) |

## Comparisons that depend on an assumed value (rule 18)

| comparison | role | agrees | changed by |
| --- | --- | --- | --- |
| schillinger2016_men_to_women | test | no: too high | condoms_others_none, condoms_others_half, notification_poor, testing_365 |
| lycke1980_gc_men_to_women | test | yes | encounters_high |
| lycke1980_gc_women_to_men | test | yes | encounters_low |
| bochner2017_women_to_men | consistency check | no: too high | partners_high, condoms_others_none, condoms_others_half |
| bochner2017_men_to_women | consistency check | yes | condoms_others_half |
| golden2005_ct_women | test | no: too high | encounters_low |
| golden2005_ct_men | test | yes | encounters_low |
| niccolai2011_untreated_partner | test | no: too high | condoms_others_half |
| gray2025_hiv_negative_own | test | no: too high | partners_high |
| gray2025_hiv_positive_own | test | yes | partners_low |
| kenyon2017_partner_others | test | yes | partners_high |

## Every repeat (rules 18 and 19)

Not counted.

| comparison | run | model (90%) | agrees | changes the answer |
| --- | --- | --- | --- | --- |
| schillinger2016_women_to_men | partners_low | 0.881 (0.795 to 0.925) | yes | no |
| schillinger2016_women_to_men | partners_high | 0.876 (0.787 to 0.921) | yes | no |
| schillinger2016_women_to_men | before_low | 0.878 (0.791 to 0.923) | yes | no |
| schillinger2016_women_to_men | before_high | 0.881 (0.795 to 0.925) | yes | no |
| schillinger2016_women_to_men | condoms_others_none | 0.863 (0.77 to 0.912) | yes | no |
| schillinger2016_women_to_men | condoms_others_half | 0.805 (0.695 to 0.869) | yes | no |
| schillinger2016_women_to_men | notification_poor | 0.89 (0.809 to 0.931) | yes | no |
| schillinger2016_women_to_men | notification_perfect | 0.874 (0.784 to 0.919) | yes | no |
| schillinger2016_women_to_men | testing_none | 0.893 (0.811 to 0.934) | yes | no |
| schillinger2016_women_to_men | testing_365 | 0.839 (0.74 to 0.894) | yes | no |
| schillinger2016_men_to_women | partners_low | 0.904 (0.852 to 0.931) | no: too high | no |
| schillinger2016_men_to_women | partners_high | 0.907 (0.858 to 0.934) | no: too high | no |
| schillinger2016_men_to_women | before_low | 0.903 (0.852 to 0.931) | no: too high | no |
| schillinger2016_men_to_women | before_high | 0.906 (0.855 to 0.932) | no: too high | no |
| schillinger2016_men_to_women | condoms_others_none | 0.89 (0.833 to 0.92) | yes | yes |
| schillinger2016_men_to_women | condoms_others_half | 0.836 (0.762 to 0.879) | yes | yes |
| schillinger2016_men_to_women | notification_poor | 0.899 (0.846 to 0.927) | yes | yes |
| schillinger2016_men_to_women | notification_perfect | 0.909 (0.86 to 0.936) | no: too high | no |
| schillinger2016_men_to_women | testing_none | 0.923 (0.88 to 0.945) | no: too high | no |
| schillinger2016_men_to_women | testing_365 | 0.839 (0.762 to 0.883) | yes | yes |
| lin1998_ct_men_to_women | partners_low | 0.798 (0.707 to 0.853) | listed | listed |
| lin1998_ct_men_to_women | partners_high | 0.769 (0.669 to 0.83) | listed | listed |
| lin1998_ct_men_to_women | before_low | 0.759 (0.654 to 0.821) | listed | listed |
| lin1998_ct_men_to_women | before_high | 0.798 (0.704 to 0.853) | listed | listed |
| lin1998_ct_men_to_women | notification_poor | 0.784 (0.689 to 0.841) | listed | listed |
| lin1998_ct_men_to_women | notification_perfect | 0.78 (0.682 to 0.84) | listed | listed |
| lin1998_gc_men_to_women | partners_low | 0.734 (0.585 to 0.834) | listed | listed |
| lin1998_gc_men_to_women | partners_high | 0.733 (0.585 to 0.833) | listed | listed |
| lin1998_gc_men_to_women | before_low | 0.733 (0.584 to 0.833) | listed | listed |
| lin1998_gc_men_to_women | before_high | 0.734 (0.585 to 0.834) | listed | listed |
| lin1998_gc_men_to_women | notification_poor | 0.76 (0.622 to 0.852) | listed | listed |
| lin1998_gc_men_to_women | notification_perfect | 0.701 (0.547 to 0.812) | listed | listed |
| lycke1980_gc_men_to_women | encounters_low | 0.81 (0.707 to 0.881) | yes | no |
| lycke1980_gc_men_to_women | encounters_high | 0.956 (0.917 to 0.976) | no: too high | yes |
| lycke1980_gc_men_to_women | partners_low | 0.901 (0.829 to 0.943) | yes | no |
| lycke1980_gc_men_to_women | partners_high | 0.9 (0.826 to 0.942) | yes | no |
| lycke1980_gc_men_to_women | before_low | 0.901 (0.83 to 0.943) | yes | no |
| lycke1980_gc_men_to_women | before_high | 0.901 (0.83 to 0.943) | yes | no |
| lycke1980_gc_men_to_women | notification_usual | 0.906 (0.839 to 0.946) | yes | no |
| lycke1980_gc_men_to_women | notification_poor | 0.916 (0.855 to 0.952) | yes | no |
| lycke1980_gc_men_to_women | notification_perfect | 0.898 (0.821 to 0.942) | yes | no |
| lycke1980_gc_men_to_women | testing_365 | 0.885 (0.808 to 0.931) | yes | no |
| lycke1980_gc_women_to_men | encounters_low | 0.475 (0.355 to 0.61) | no: too low | yes |
| lycke1980_gc_women_to_men | encounters_high | 0.746 (0.645 to 0.832) | yes | no |
| lycke1980_gc_women_to_men | partners_low | 0.627 (0.506 to 0.742) | yes | no |
| lycke1980_gc_women_to_men | partners_high | 0.632 (0.513 to 0.745) | yes | no |
| lycke1980_gc_women_to_men | before_low | 0.627 (0.507 to 0.742) | yes | no |
| lycke1980_gc_women_to_men | before_high | 0.627 (0.507 to 0.743) | yes | no |
| lycke1980_gc_women_to_men | notification_usual | 0.628 (0.506 to 0.746) | yes | no |
| lycke1980_gc_women_to_men | notification_poor | 0.63 (0.501 to 0.749) | yes | no |
| lycke1980_gc_women_to_men | notification_perfect | 0.641 (0.52 to 0.755) | yes | no |
| lycke1980_gc_women_to_men | testing_365 | 0.595 (0.485 to 0.709) | yes | no |
| lycke1980_ct_men_to_women | encounters_low | 0.826 (0.752 to 0.871) | listed | listed |
| lycke1980_ct_men_to_women | encounters_high | 0.947 (0.916 to 0.963) | listed | listed |
| lycke1980_ct_men_to_women | partners_low | 0.905 (0.854 to 0.933) | listed | listed |
| lycke1980_ct_men_to_women | partners_high | 0.898 (0.845 to 0.927) | listed | listed |
| lycke1980_ct_men_to_women | before_low | 0.897 (0.844 to 0.927) | listed | listed |
| lycke1980_ct_men_to_women | before_high | 0.905 (0.854 to 0.933) | listed | listed |
| lycke1980_ct_men_to_women | notification_poor | 0.899 (0.846 to 0.928) | listed | listed |
| lycke1980_ct_men_to_women | notification_perfect | 0.906 (0.856 to 0.934) | listed | listed |
| lycke1980_ct_men_to_women | testing_365 | 0.798 (0.707 to 0.853) | listed | listed |
| lycke1980_ct_women_to_men | encounters_low | 0.75 (0.615 to 0.833) | listed | listed |
| lycke1980_ct_women_to_men | encounters_high | 0.921 (0.854 to 0.952) | listed | listed |
| lycke1980_ct_women_to_men | partners_low | 0.862 (0.761 to 0.915) | listed | listed |
| lycke1980_ct_women_to_men | partners_high | 0.853 (0.75 to 0.908) | listed | listed |
| lycke1980_ct_women_to_men | before_low | 0.845 (0.737 to 0.903) | listed | listed |
| lycke1980_ct_women_to_men | before_high | 0.86 (0.758 to 0.914) | listed | listed |
| lycke1980_ct_women_to_men | notification_poor | 0.857 (0.755 to 0.912) | listed | listed |
| lycke1980_ct_women_to_men | notification_perfect | 0.852 (0.746 to 0.908) | listed | listed |
| lycke1980_ct_women_to_men | testing_365 | 0.782 (0.661 to 0.851) | listed | listed |
| quinn1996_women_to_men | partners_low | 0.826 (0.717 to 0.889) | yes | no |
| quinn1996_women_to_men | partners_high | 0.812 (0.697 to 0.877) | yes | no |
| quinn1996_women_to_men | before_low | 0.816 (0.705 to 0.88) | yes | no |
| quinn1996_women_to_men | before_high | 0.827 (0.718 to 0.89) | yes | no |
| quinn1996_women_to_men | condoms_as_reported | 0.818 (0.708 to 0.882) | yes | shown only (rule 19) |
| quinn1996_women_to_men | notification_poor | 0.824 (0.715 to 0.887) | yes | no |
| quinn1996_women_to_men | notification_perfect | 0.823 (0.713 to 0.885) | yes | no |
| quinn1996_men_to_women | partners_low | 0.862 (0.796 to 0.899) | yes | no |
| quinn1996_men_to_women | partners_high | 0.867 (0.805 to 0.903) | yes | no |
| quinn1996_men_to_women | before_low | 0.853 (0.785 to 0.893) | yes | no |
| quinn1996_men_to_women | before_high | 0.864 (0.798 to 0.901) | yes | no |
| quinn1996_men_to_women | condoms_as_reported | 0.856 (0.788 to 0.894) | yes | shown only (rule 19) |
| quinn1996_men_to_women | notification_poor | 0.858 (0.79 to 0.896) | yes | no |
| quinn1996_men_to_women | notification_perfect | 0.862 (0.795 to 0.9) | yes | no |
| sena2007_women_to_men | partners_low | 0.62 (0.37 to 0.792) | yes | no |
| sena2007_women_to_men | partners_high | 0.62 (0.376 to 0.791) | yes | no |
| sena2007_women_to_men | before_low | 0.619 (0.371 to 0.791) | yes | no |
| sena2007_women_to_men | before_high | 0.62 (0.372 to 0.792) | yes | no |
| sena2007_women_to_men | condoms_as_reported | 0.609 (0.361 to 0.784) | yes | shown only (rule 19) |
| sena2007_women_to_men | notification_poor | 0.618 (0.369 to 0.79) | yes | no |
| sena2007_women_to_men | notification_perfect | 0.621 (0.372 to 0.793) | yes | no |
| bochner2017_women_to_men | partners_low | 0.427 (0.233 to 0.621) | no: too high | no |
| bochner2017_women_to_men | partners_high | 0.388 (0.195 to 0.597) | yes | yes |
| bochner2017_women_to_men | before_low | 0.427 (0.232 to 0.621) | no: too high | no |
| bochner2017_women_to_men | before_high | 0.427 (0.232 to 0.621) | no: too high | no |
| bochner2017_women_to_men | condoms_others_none | 0.287 (0.147 to 0.455) | yes | yes |
| bochner2017_women_to_men | condoms_others_half | 0.239 (0.119 to 0.391) | yes | yes |
| bochner2017_women_to_men | notification_usual | 0.432 (0.237 to 0.627) | no: too high | no |
| bochner2017_women_to_men | notification_perfect | 0.438 (0.239 to 0.633) | no: too high | no |
| bochner2017_men_to_women | partners_low | 0.629 (0.311 to 0.829) | yes | no |
| bochner2017_men_to_women | partners_high | 0.771 (0.551 to 0.881) | yes | no |
| bochner2017_men_to_women | before_low | 0.63 (0.314 to 0.827) | yes | no |
| bochner2017_men_to_women | before_high | 0.631 (0.314 to 0.829) | yes | no |
| bochner2017_men_to_women | condoms_others_none | 0.392 (0.155 to 0.639) | yes | no |
| bochner2017_men_to_women | condoms_others_half | 0.302 (0.113 to 0.542) | no: too low | yes |
| bochner2017_men_to_women | notification_usual | 0.617 (0.306 to 0.816) | yes | no |
| bochner2017_men_to_women | notification_perfect | 0.605 (0.301 to 0.804) | yes | no |
| schober1983_msm | encounters_low | 0.824 (0.7 to 0.891) | no: too high | no |
| schober1983_msm | encounters_high | 0.949 (0.903 to 0.97) | no: too high | no |
| schober1983_msm | partners_low | 0.907 (0.823 to 0.947) | no: too high | no |
| schober1983_msm | partners_high | 0.907 (0.823 to 0.947) | no: too high | no |
| schober1983_msm | before_low | 0.907 (0.823 to 0.947) | no: too high | no |
| schober1983_msm | before_high | 0.907 (0.823 to 0.947) | no: too high | no |
| schober1983_msm | notification_poor | 0.907 (0.823 to 0.947) | no: too high | no |
| schober1983_msm | notification_perfect | 0.907 (0.823 to 0.946) | no: too high | no |
| schober1983_msm | testing_none | 0.939 (0.871 to 0.969) | no: too high | no |
| schober1983_het | encounters_low | 0.886 (0.78 to 0.938) | no: too high | no |
| schober1983_het | encounters_high | 0.969 (0.934 to 0.984) | no: too high | no |
| schober1983_het | partners_low | 0.939 (0.875 to 0.968) | no: too high | no |
| schober1983_het | partners_high | 0.939 (0.874 to 0.968) | no: too high | no |
| schober1983_het | before_low | 0.939 (0.874 to 0.968) | no: too high | no |
| schober1983_het | before_high | 0.94 (0.875 to 0.968) | no: too high | no |
| schober1983_het | notification_poor | 0.939 (0.874 to 0.967) | no: too high | no |
| schober1983_het | notification_perfect | 0.939 (0.875 to 0.968) | no: too high | no |
| cornelisse2017_any_site | encounters_low | 0.24 (0.143 to 0.35) | listed | listed |
| cornelisse2017_any_site | encounters_high | 0.55 (0.378 to 0.68) | listed | listed |
| cornelisse2017_any_site | partners_low | 0.382 (0.237 to 0.531) | listed | listed |
| cornelisse2017_any_site | partners_high | 0.382 (0.237 to 0.531) | listed | listed |
| cornelisse2017_any_site | before_low | 0.383 (0.241 to 0.532) | listed | listed |
| cornelisse2017_any_site | before_high | 0.385 (0.241 to 0.533) | listed | listed |
| cornelisse2017_any_site | condoms_others_none | 0.307 (0.187 to 0.445) | listed | listed |
| cornelisse2017_any_site | condoms_others_half | 0.233 (0.139 to 0.354) | listed | listed |
| cornelisse2017_any_site | notification_poor | 0.388 (0.243 to 0.537) | listed | listed |
| cornelisse2017_any_site | notification_perfect | 0.382 (0.238 to 0.529) | listed | listed |
| cornelisse2017_any_site | testing_none | 0.429 (0.265 to 0.594) | listed | listed |
| cornelisse2017_any_site | testing_365 | 0.318 (0.195 to 0.443) | listed | listed |
| corey2004_placebo_women | before_low | 0.173 (0.0543 to 0.532) | no: too high | no |
| corey2004_placebo_women | before_high | 0.173 (0.0543 to 0.532) | no: too high | no |
| corey2004_placebo_women | condoms_as_reported | 0.166 (0.0521 to 0.518) | no: too high | shown only (rule 19) |
| corey2004_placebo_men | before_low | 0.0242 (0.012 to 0.0539) | yes | no |
| corey2004_placebo_men | before_high | 0.0242 (0.012 to 0.0539) | yes | no |
| corey2004_placebo_men | condoms_as_reported | 0.0234 (0.0116 to 0.0513) | yes | shown only (rule 19) |
| corey2004_therapy_women | before_low | 0.108 (0.0297 to 0.382) | no: too high | no |
| corey2004_therapy_women | before_high | 0.108 (0.0297 to 0.382) | no: too high | no |
| corey2004_therapy_women | condoms_as_reported | 0.103 (0.0286 to 0.367) | no: too high | shown only (rule 19) |
| corey2004_therapy_men | before_low | 0.0145 (0.00593 to 0.0374) | yes | no |
| corey2004_therapy_men | before_high | 0.0145 (0.00593 to 0.0374) | yes | no |
| corey2004_therapy_men | condoms_as_reported | 0.014 (0.00574 to 0.036) | yes | shown only (rule 19) |
| wald2001_women | before_low | 45.3 (13.4 to 181) | no: too high | no |
| wald2001_women | before_high | 45.3 (13.4 to 181) | no: too high | no |
| wald2001_women | condoms_as_reported | 43.7 (12.9 to 175) | no: too high | shown only (rule 19) |
| wald2001_men | before_low | 6.06 (2.96 to 13.9) | no: too high | no |
| wald2001_men | before_high | 6.06 (2.96 to 13.9) | no: too high | no |
| wald2001_men | condoms_as_reported | 5.97 (2.91 to 13.7) | no: too high | shown only (rule 19) |
| magaret2016_women | partners_low | 13.9 (4.19 to 57.5) | yes | no |
| magaret2016_women | partners_high | 13.9 (4.19 to 57.5) | yes | no |
| magaret2016_women | before_low | 13.9 (4.19 to 57.5) | yes | no |
| magaret2016_women | before_high | 13.9 (4.19 to 57.5) | yes | no |
| magaret2016_women | condoms_as_reported | 11.2 (3.34 to 47.4) | yes | shown only (rule 19) |
| magaret2016_men | partners_low | 2.28 (1.13 to 4.92) | yes | no |
| magaret2016_men | partners_high | 2.28 (1.13 to 4.92) | yes | no |
| magaret2016_men | before_low | 2.28 (1.13 to 4.92) | yes | no |
| magaret2016_men | before_high | 2.28 (1.13 to 4.92) | yes | no |
| magaret2016_men | condoms_as_reported | 2 (0.997 to 4.31) | yes | shown only (rule 19) |
| mertz1992_women | before_low | 51.6 (15.2 to 209) | listed | listed |
| mertz1992_women | before_high | 51.6 (15.2 to 209) | listed | listed |
| mertz1992_women | condoms_others_none | 47.8 (14.1 to 192) | listed | listed |
| mertz1992_women | condoms_others_half | 36.3 (10.7 to 146) | listed | listed |
| mertz1992_men | before_low | 6.35 (3.08 to 14.8) | listed | listed |
| mertz1992_men | before_high | 6.35 (3.08 to 14.8) | listed | listed |
| mertz1992_men | condoms_others_none | 5.97 (2.91 to 13.8) | listed | listed |
| mertz1992_men | condoms_others_half | 4.83 (2.39 to 10.7) | listed | listed |
| mujugira2013_therapy | partners_low | 2.32 (0.967 to 6.37) | no: too low | no |
| mujugira2013_therapy | partners_high | 2.32 (0.967 to 6.37) | no: too low | no |
| mujugira2013_therapy | before_low | 2.32 (0.967 to 6.37) | no: too low | no |
| mujugira2013_therapy | before_high | 2.32 (0.967 to 6.37) | no: too low | no |
| mujugira2013_therapy | condoms_as_reported | 1.95 (0.79 to 5.49) | no: too low | shown only (rule 19) |
| partner1_msm | partners_low | 0 (0 to 0) | listed | listed |
| partner1_msm | partners_high | 0 (0 to 0) | listed | listed |
| partner1_msm | before_low | 0 (0 to 0) | listed | listed |
| partner1_msm | before_high | 0 (0 to 0) | listed | listed |
| partner1_het_men | partners_low | 0 (0 to 0) | yes | no |
| partner1_het_men | partners_high | 0 (0 to 0) | yes | no |
| partner1_het_men | before_low | 0 (0 to 0) | yes | no |
| partner1_het_men | before_high | 0 (0 to 0) | yes | no |
| partner1_het_women | partners_low | 0 (0 to 0) | yes | no |
| partner1_het_women | partners_high | 0 (0 to 0) | yes | no |
| partner1_het_women | before_low | 0 (0 to 0) | yes | no |
| partner1_het_women | before_high | 0 (0 to 0) | yes | no |
| partner2_msm | partners_low | 0 (0 to 0) | yes | no |
| partner2_msm | partners_high | 0 (0 to 0) | yes | no |
| partner2_msm | before_low | 0 (0 to 0) | yes | no |
| partner2_msm | before_high | 0 (0 to 0) | yes | no |
| bavinton2018_msm | partners_low | 0 (0 to 0) | yes | no |
| bavinton2018_msm | partners_high | 0 (0 to 0) | yes | no |
| bavinton2018_msm | before_low | 0 (0 to 0) | yes | no |
| bavinton2018_msm | before_high | 0 (0 to 0) | yes | no |
| golden2005_ct_women | encounters_low | 0.0293 (0.019 to 0.0401) | yes | yes |
| golden2005_ct_women | encounters_high | 0.0723 (0.0621 to 0.0797) | no: too high | no |
| golden2005_ct_women | partners_low | 0.0528 (0.0391 to 0.0644) | no: too high | no |
| golden2005_ct_women | partners_high | 0.0525 (0.0397 to 0.0635) | no: too high | no |
| golden2005_ct_women | before_low | 0.0516 (0.0383 to 0.0631) | no: too high | no |
| golden2005_ct_women | before_high | 0.0525 (0.039 to 0.064) | no: too high | no |
| golden2005_ct_women | condoms_as_reported | 0.0504 (0.037 to 0.0619) | no: too high | shown only (rule 19) |
| golden2005_ct_women | notification_usual | 0.0517 (0.0383 to 0.0632) | no: too high | no |
| golden2005_ct_women | notification_poor | 0.0538 (0.0401 to 0.0654) | no: too high | no |
| golden2005_ct_women | notification_perfect | 0.0489 (0.0362 to 0.06) | no: too high | no |
| golden2005_ct_women | testing_none | 0.0537 (0.0401 to 0.0651) | no: too high | no |
| golden2005_ct_women | testing_365 | 0.0474 (0.0346 to 0.0588) | no: too high | no |
| golden2005_ct_men | encounters_low | 0.024 (0.0133 to 0.0343) | no: too low | yes |
| golden2005_ct_men | encounters_high | 0.0654 (0.0497 to 0.0736) | yes | no |
| golden2005_ct_men | partners_low | 0.0449 (0.0285 to 0.0571) | yes | no |
| golden2005_ct_men | partners_high | 0.0444 (0.0282 to 0.056) | yes | no |
| golden2005_ct_men | before_low | 0.0441 (0.0279 to 0.0562) | yes | no |
| golden2005_ct_men | before_high | 0.0446 (0.0282 to 0.0567) | yes | no |
| golden2005_ct_men | condoms_as_reported | 0.0427 (0.0268 to 0.0548) | yes | shown only (rule 19) |
| golden2005_ct_men | notification_usual | 0.0441 (0.0279 to 0.0558) | yes | no |
| golden2005_ct_men | notification_poor | 0.0457 (0.0289 to 0.0581) | yes | no |
| golden2005_ct_men | notification_perfect | 0.0412 (0.0261 to 0.0521) | yes | no |
| golden2005_ct_men | testing_none | 0.0499 (0.032 to 0.0628) | yes | no |
| golden2005_ct_men | testing_365 | 0.0289 (0.0177 to 0.0384) | yes | no |
| golden2005_gc_both | encounters_low | 0.0113 (0.00549 to 0.02) | no: too low | no |
| golden2005_gc_both | encounters_high | 0.0357 (0.0201 to 0.0507) | no: too low | no |
| golden2005_gc_both | partners_low | 0.0221 (0.0117 to 0.0351) | no: too low | no |
| golden2005_gc_both | partners_high | 0.0219 (0.0118 to 0.0345) | no: too low | no |
| golden2005_gc_both | before_low | 0.022 (0.0116 to 0.0347) | no: too low | no |
| golden2005_gc_both | before_high | 0.022 (0.0116 to 0.0348) | no: too low | no |
| golden2005_gc_both | condoms_as_reported | 0.0214 (0.0113 to 0.034) | no: too low | shown only (rule 19) |
| golden2005_gc_both | notification_usual | 0.0204 (0.0101 to 0.0334) | no: too low | no |
| golden2005_gc_both | notification_poor | 0.0291 (0.0171 to 0.0431) | no: too low | no |
| golden2005_gc_both | notification_perfect | 0.0106 (0.00409 to 0.0197) | no: too low | no |
| golden2005_gc_both | testing_none | 0.0227 (0.012 to 0.0358) | no: too low | no |
| golden2005_gc_both | testing_365 | 0.0195 (0.0102 to 0.0313) | no: too low | no |
| golden2005_own_new_partner | encounters_low | 1.12 (1.07 to 1.2) | yes | no |
| golden2005_own_new_partner | encounters_high | 1.04 (1.03 to 1.06) | yes | no |
| golden2005_own_new_partner | partners_low | 1.04 (1.03 to 1.06) | yes | no |
| golden2005_own_new_partner | partners_high | 1.1 (1.07 to 1.17) | yes | no |
| golden2005_own_new_partner | before_low | 1.06 (1.04 to 1.1) | yes | no |
| golden2005_own_new_partner | before_high | 1.06 (1.04 to 1.09) | yes | no |
| golden2005_own_new_partner | condoms_as_reported | 1.06 (1.04 to 1.1) | yes | shown only (rule 19) |
| golden2005_own_new_partner | notification_usual | 1.06 (1.04 to 1.1) | yes | no |
| golden2005_own_new_partner | notification_poor | 1.06 (1.04 to 1.09) | yes | no |
| golden2005_own_new_partner | notification_perfect | 1.07 (1.04 to 1.11) | yes | no |
| golden2005_own_new_partner | testing_none | 1.06 (1.04 to 1.09) | yes | no |
| golden2005_own_new_partner | testing_365 | 1.07 (1.05 to 1.11) | yes | no |
| golden2005_partner_others | encounters_low | 1.1 (1.07 to 1.17) | listed | listed |
| golden2005_partner_others | encounters_high | 1.04 (1.03 to 1.05) | listed | listed |
| golden2005_partner_others | partners_low | 1.04 (1.03 to 1.08) | listed | listed |
| golden2005_partner_others | partners_high | 1.09 (1.06 to 1.14) | listed | listed |
| golden2005_partner_others | before_low | 1.07 (1.04 to 1.11) | listed | listed |
| golden2005_partner_others | before_high | 1.05 (1.04 to 1.09) | listed | listed |
| golden2005_partner_others | condoms_as_reported | 1.06 (1.04 to 1.1) | listed | listed |
| golden2005_partner_others | notification_usual | 1.06 (1.04 to 1.1) | listed | listed |
| golden2005_partner_others | notification_poor | 1.05 (1.03 to 1.08) | listed | listed |
| golden2005_partner_others | notification_perfect | 1.08 (1.05 to 1.12) | listed | listed |
| golden2005_partner_others | testing_none | 1.05 (1.03 to 1.07) | listed | listed |
| golden2005_partner_others | testing_365 | 1.1 (1.07 to 1.17) | listed | listed |
| schillinger2003_own_new_partner | encounters_low | 1.24 (1.15 to 1.39) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | encounters_high | 1.13 (1.09 to 1.18) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | partners_low | 1.1 (1.07 to 1.14) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | partners_high | 1.25 (1.16 to 1.37) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | treated_other | 1.04 (1.02 to 1.06) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | before_low | 1.16 (1.11 to 1.23) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | before_high | 1.15 (1.1 to 1.23) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | notification_usual | 1.16 (1.1 to 1.23) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | notification_poor | 1.15 (1.1 to 1.22) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | notification_perfect | 1.16 (1.11 to 1.24) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | testing_none | 1.15 (1.1 to 1.22) | no: too high, on the other side of 1 | no |
| schillinger2003_own_new_partner | testing_365 | 1.17 (1.11 to 1.25) | no: too high, on the other side of 1 | no |
| kissinger2006_trial | encounters_low | 0.00464 (0.000942 to 0.0129) | yes | no |
| kissinger2006_trial | encounters_high | 0.0234 (0.00809 to 0.038) | yes | no |
| kissinger2006_trial | partners_low | 0.0117 (0.00291 to 0.0254) | yes | no |
| kissinger2006_trial | partners_high | 0.0114 (0.00293 to 0.0247) | yes | no |
| kissinger2006_trial | before_low | 0.0117 (0.00292 to 0.0253) | yes | no |
| kissinger2006_trial | before_high | 0.0117 (0.00292 to 0.0253) | yes | no |
| kissinger2006_trial | condoms_others_none | 0.00527 (0.00112 to 0.0139) | yes | no |
| kissinger2006_trial | condoms_others_half | 0.00312 (0.000615 to 0.00914) | yes | no |
| kissinger2006_trial | notification_usual | 0.0117 (0.00292 to 0.0254) | yes | no |
| kissinger2006_trial | notification_poor | 0.0118 (0.00294 to 0.0256) | yes | no |
| kissinger2006_trial | notification_perfect | 0.0116 (0.0029 to 0.0251) | yes | no |
| kissinger2006_own_new_partner | encounters_low | 1.3 (1.1 to 2.45) | yes | no |
| kissinger2006_own_new_partner | encounters_high | 1.06 (1.03 to 1.17) | yes | no |
| kissinger2006_own_new_partner | partners_low | 1.07 (1.03 to 1.29) | yes | no |
| kissinger2006_own_new_partner | partners_high | 1.23 (1.08 to 1.84) | yes | no |
| kissinger2006_own_new_partner | before_low | 1.12 (1.04 to 1.47) | yes | no |
| kissinger2006_own_new_partner | before_high | 1.12 (1.04 to 1.47) | yes | no |
| kissinger2006_own_new_partner | condoms_others_none | 1.27 (1.09 to 2.22) | yes | no |
| kissinger2006_own_new_partner | condoms_others_half | 1.46 (1.14 to 3.2) | yes | no |
| kissinger2006_own_new_partner | notification_usual | 1.12 (1.04 to 1.47) | yes | no |
| kissinger2006_own_new_partner | notification_poor | 1.12 (1.04 to 1.46) | yes | no |
| kissinger2006_own_new_partner | notification_perfect | 1.12 (1.04 to 1.47) | yes | no |
| schwebke2010_trial | partners_low | 0.014 (0.00236 to 0.0486) | yes | no |
| schwebke2010_trial | partners_high | 0.0145 (0.00279 to 0.0475) | yes | no |
| schwebke2010_trial | before_low | 0.014 (0.00243 to 0.0485) | yes | no |
| schwebke2010_trial | before_high | 0.0141 (0.00243 to 0.0487) | yes | no |
| schwebke2010_trial | condoms_as_reported | 0.013 (0.00222 to 0.0453) | yes | shown only (rule 19) |
| schwebke2010_trial | notification_usual | 0.0139 (0.00237 to 0.0479) | yes | no |
| schwebke2010_trial | notification_poor | 0.0141 (0.00243 to 0.0486) | yes | no |
| schwebke2010_trial | notification_perfect | 0.0137 (0.00234 to 0.0472) | yes | no |
| whittington2001_partner_treated | encounters_low | 0.278 (0.179 to 0.383) | no: too high | no |
| whittington2001_partner_treated | encounters_high | 0.713 (0.604 to 0.793) | no: too high | no |
| whittington2001_partner_treated | partners_low | 0.511 (0.376 to 0.629) | no: too high | no |
| whittington2001_partner_treated | partners_high | 0.489 (0.365 to 0.6) | no: too high | no |
| whittington2001_partner_treated | treated_other | 0.251 (0.185 to 0.309) | no: too high | no |
| whittington2001_partner_treated | before_low | 0.495 (0.365 to 0.61) | no: too high | no |
| whittington2001_partner_treated | before_high | 0.507 (0.374 to 0.623) | no: too high | no |
| whittington2001_partner_treated | condoms_as_reported | 0.458 (0.329 to 0.575) | no: too high | shown only (rule 19) |
| whittington2001_partner_treated | notification_usual | 0.503 (0.369 to 0.621) | no: too high | no |
| whittington2001_partner_treated | notification_poor | 0.521 (0.385 to 0.638) | no: too high | no |
| whittington2001_partner_treated | notification_perfect | 0.48 (0.352 to 0.593) | no: too high | no |
| whittington2001_partner_treated | testing_none | 0.52 (0.385 to 0.638) | no: too high | no |
| whittington2001_partner_treated | testing_365 | 0.451 (0.328 to 0.562) | no: too high | no |
| whittington2001_own_new_partner | encounters_low | 1.41 (1.24 to 1.69) | listed | listed |
| whittington2001_own_new_partner | encounters_high | 1.15 (1.1 to 1.21) | listed | listed |
| whittington2001_own_new_partner | partners_low | 1.14 (1.09 to 1.21) | listed | listed |
| whittington2001_own_new_partner | partners_high | 1.34 (1.22 to 1.54) | listed | listed |
| whittington2001_own_new_partner | before_low | 1.22 (1.14 to 1.34) | listed | listed |
| whittington2001_own_new_partner | before_high | 1.21 (1.14 to 1.33) | listed | listed |
| whittington2001_own_new_partner | condoms_as_reported | 1.24 (1.15 to 1.38) | listed | listed |
| whittington2001_own_new_partner | notification_usual | 1.22 (1.14 to 1.34) | listed | listed |
| whittington2001_own_new_partner | notification_poor | 1.21 (1.14 to 1.32) | listed | listed |
| whittington2001_own_new_partner | notification_perfect | 1.22 (1.15 to 1.35) | listed | listed |
| whittington2001_own_new_partner | testing_none | 1.21 (1.14 to 1.32) | listed | listed |
| whittington2001_own_new_partner | testing_365 | 1.24 (1.15 to 1.38) | listed | listed |
| niccolai2011_untreated_partner | encounters_low | 0.381 (0.265 to 0.494) | no: too high | no |
| niccolai2011_untreated_partner | encounters_high | 0.719 (0.638 to 0.782) | no: too high | no |
| niccolai2011_untreated_partner | partners_low | 0.589 (0.469 to 0.684) | no: too high | no |
| niccolai2011_untreated_partner | partners_high | 0.572 (0.463 to 0.662) | no: too high | no |
| niccolai2011_untreated_partner | before_low | 0.576 (0.459 to 0.67) | no: too high | no |
| niccolai2011_untreated_partner | before_high | 0.583 (0.466 to 0.677) | no: too high | no |
| niccolai2011_untreated_partner | condoms_others_none | 0.433 (0.313 to 0.542) | no: too high | no |
| niccolai2011_untreated_partner | condoms_others_half | 0.327 (0.22 to 0.436) | yes | yes |
| niccolai2011_untreated_partner | notification_poor | 0.614 (0.495 to 0.708) | no: too high | no |
| niccolai2011_untreated_partner | notification_perfect | 0.536 (0.424 to 0.626) | no: too high | no |
| niccolai2011_untreated_partner | testing_none | 0.606 (0.49 to 0.697) | no: too high | no |
| niccolai2011_untreated_partner | testing_365 | 0.542 (0.424 to 0.639) | no: too high | no |
| niccolai2011_partner_others | encounters_low | 1.13 (1.08 to 1.22) | listed | listed |
| niccolai2011_partner_others | encounters_high | 1.08 (1.05 to 1.11) | listed | listed |
| niccolai2011_partner_others | partners_low | 1.07 (1.04 to 1.11) | listed | listed |
| niccolai2011_partner_others | partners_high | 1.15 (1.09 to 1.22) | listed | listed |
| niccolai2011_partner_others | before_low | 1.1 (1.06 to 1.16) | listed | listed |
| niccolai2011_partner_others | before_high | 1.09 (1.06 to 1.14) | listed | listed |
| niccolai2011_partner_others | condoms_others_none | 1.12 (1.07 to 1.19) | listed | listed |
| niccolai2011_partner_others | condoms_others_half | 1.14 (1.09 to 1.22) | listed | listed |
| niccolai2011_partner_others | notification_poor | 1.08 (1.05 to 1.13) | listed | listed |
| niccolai2011_partner_others | notification_perfect | 1.12 (1.07 to 1.18) | listed | listed |
| niccolai2011_partner_others | testing_none | 1.07 (1.05 to 1.11) | listed | listed |
| niccolai2011_partner_others | testing_365 | 1.13 (1.08 to 1.21) | listed | listed |
| niccolai2011_own_new_partner | encounters_low | 1.24 (1.15 to 1.39) | yes | no |
| niccolai2011_own_new_partner | encounters_high | 1.12 (1.08 to 1.18) | yes | no |
| niccolai2011_own_new_partner | partners_low | 1.1 (1.07 to 1.14) | yes | no |
| niccolai2011_own_new_partner | partners_high | 1.24 (1.16 to 1.37) | yes | no |
| niccolai2011_own_new_partner | treated_other | 1.04 (1.02 to 1.06) | yes | no |
| niccolai2011_own_new_partner | before_low | 1.16 (1.1 to 1.23) | yes | no |
| niccolai2011_own_new_partner | before_high | 1.15 (1.1 to 1.23) | yes | no |
| niccolai2011_own_new_partner | condoms_others_none | 1.21 (1.14 to 1.34) | yes | no |
| niccolai2011_own_new_partner | condoms_others_half | 1.28 (1.18 to 1.47) | yes | no |
| niccolai2011_own_new_partner | notification_poor | 1.15 (1.1 to 1.22) | yes | no |
| niccolai2011_own_new_partner | notification_perfect | 1.16 (1.11 to 1.25) | yes | no |
| niccolai2011_own_new_partner | testing_none | 1.15 (1.1 to 1.22) | yes | no |
| niccolai2011_own_new_partner | testing_365 | 1.17 (1.11 to 1.25) | yes | no |
| gray2025_hiv_negative_own | partners_low | 8.92 (6.64 to 12.7) | no: too high | no |
| gray2025_hiv_negative_own | partners_high | 4.34 (3.38 to 5.95) | yes | yes |
| gray2025_hiv_negative_own | before_low | 5.92 (4.48 to 8.36) | no: too high | no |
| gray2025_hiv_negative_own | before_high | 5.92 (4.48 to 8.36) | no: too high | no |
| gray2025_hiv_negative_own | condoms_as_reported | 6.06 (4.55 to 8.61) | no: too high | shown only (rule 19) |
| gray2025_hiv_negative_own | notification_poor | 5.55 (4.2 to 7.76) | no: too high | no |
| gray2025_hiv_negative_own | notification_perfect | 6.36 (4.77 to 9.04) | no: too high | no |
| gray2025_hiv_negative_own | testing_none | 5.9 (4.47 to 8.31) | no: too high | no |
| gray2025_hiv_negative_own | testing_365 | 5.94 (4.49 to 8.38) | no: too high | no |
| gray2025_hiv_positive_own | partners_low | 6.34 (4.8 to 8.89) | no: too high | yes |
| gray2025_hiv_positive_own | partners_high | 4.33 (3.37 to 5.93) | yes | no |
| gray2025_hiv_positive_own | before_low | 4.87 (3.75 to 6.77) | yes | no |
| gray2025_hiv_positive_own | before_high | 4.87 (3.75 to 6.77) | yes | no |
| gray2025_hiv_positive_own | condoms_as_reported | 4.98 (3.81 to 6.97) | yes | shown only (rule 19) |
| gray2025_hiv_positive_own | notification_poor | 4.57 (3.54 to 6.31) | yes | no |
| gray2025_hiv_positive_own | notification_perfect | 5.22 (3.99 to 7.32) | yes | no |
| gray2025_hiv_positive_own | testing_none | 4.86 (3.74 to 6.74) | yes | no |
| gray2025_hiv_positive_own | testing_365 | 4.9 (3.77 to 6.81) | yes | no |
| gray2025_b_chlamydia | partners_low | 0.211 (0.121 to 0.313) | listed | listed |
| gray2025_b_chlamydia | partners_high | 0.208 (0.123 to 0.305) | listed | listed |
| gray2025_b_chlamydia | before_low | 0.209 (0.121 to 0.308) | listed | listed |
| gray2025_b_chlamydia | before_high | 0.209 (0.121 to 0.309) | listed | listed |
| gray2025_b_chlamydia | condoms_as_reported | 0.193 (0.112 to 0.288) | listed | listed |
| gray2025_b_chlamydia | notification_poor | 0.21 (0.121 to 0.311) | listed | listed |
| gray2025_b_chlamydia | notification_perfect | 0.208 (0.12 to 0.306) | listed | listed |
| gray2025_b_chlamydia | testing_none | 0.243 (0.136 to 0.372) | listed | listed |
| gray2025_b_chlamydia | testing_365 | 0.171 (0.0993 to 0.249) | listed | listed |
| gray2025_b_gonorrhea | partners_low | 0.224 (0.132 to 0.336) | listed | listed |
| gray2025_b_gonorrhea | partners_high | 0.231 (0.141 to 0.341) | listed | listed |
| gray2025_b_gonorrhea | before_low | 0.226 (0.135 to 0.337) | listed | listed |
| gray2025_b_gonorrhea | before_high | 0.226 (0.135 to 0.338) | listed | listed |
| gray2025_b_gonorrhea | condoms_as_reported | 0.214 (0.126 to 0.322) | listed | listed |
| gray2025_b_gonorrhea | notification_poor | 0.24 (0.144 to 0.356) | listed | listed |
| gray2025_b_gonorrhea | notification_perfect | 0.215 (0.127 to 0.326) | listed | listed |
| gray2025_b_gonorrhea | testing_none | 0.246 (0.146 to 0.366) | listed | listed |
| gray2025_b_gonorrhea | testing_365 | 0.205 (0.122 to 0.307) | listed | listed |
| gray2025_b_syphilis | partners_low | 0.875 (0.771 to 0.927) | listed | listed |
| gray2025_b_syphilis | partners_high | 0.873 (0.766 to 0.926) | listed | listed |
| gray2025_b_syphilis | before_low | 0.874 (0.769 to 0.927) | listed | listed |
| gray2025_b_syphilis | before_high | 0.874 (0.769 to 0.927) | listed | listed |
| gray2025_b_syphilis | condoms_as_reported | 0.87 (0.763 to 0.925) | listed | listed |
| gray2025_b_syphilis | notification_poor | 0.874 (0.769 to 0.927) | listed | listed |
| gray2025_b_syphilis | notification_perfect | 0.874 (0.77 to 0.927) | listed | listed |
| gray2025_b_syphilis | testing_none | 0.896 (0.797 to 0.943) | listed | listed |
| gray2025_b_syphilis | testing_365 | 0.845 (0.73 to 0.905) | listed | listed |
| kenyon2017_partner_others | partners_low | 5.74 (3.08 to 11.1) | yes | no |
| kenyon2017_partner_others | partners_high | 1.44 (1.2 to 1.94) | no: too low | yes |
| kenyon2017_partner_others | before_low | 5.21 (2.92 to 9.92) | yes | no |
| kenyon2017_partner_others | before_high | 5.15 (2.91 to 9.76) | yes | no |
| kenyon2017_partner_others | condoms_as_reported | 5.08 (2.87 to 9.66) | yes | shown only (rule 19) |
| kenyon2017_partner_others | notification_none | 5.25 (2.96 to 9.94) | yes | no |
| kenyon2017_partner_others | notification_poor | 5.23 (2.95 to 9.91) | yes | no |
| kenyon2017_partner_others | notification_perfect | 5.14 (2.89 to 9.8) | yes | no |
| drumright2004_partner_others | encounters_low | 1.01 (1.01 to 1.02) | listed | listed |
| drumright2004_partner_others | encounters_high | 1.03 (1.02 to 1.04) | listed | listed |
| drumright2004_partner_others | partners_low | 1.01 (1.01 to 1.02) | listed | listed |
| drumright2004_partner_others | partners_high | 1.04 (1.02 to 1.07) | listed | listed |
| drumright2004_partner_others | condoms_as_reported | 1.02 (1.01 to 1.03) | listed | listed |
| drumright2004_partner_others | notification_poor | 1.02 (1.01 to 1.03) | listed | listed |
| drumright2004_partner_others | notification_perfect | 1.02 (1.01 to 1.03) | listed | listed |
| drumright2004_partner_others | testing_none | 1.02 (1.01 to 1.03) | listed | listed |
| drumright2004_partner_others | testing_365 | 1.02 (1.01 to 1.03) | listed | listed |
| drumright2004_own | encounters_low | 1.17 (1.14 to 1.22) | no: too high, on the other side of 1 | no |
| drumright2004_own | encounters_high | 1.13 (1.1 to 1.16) | no: too high, on the other side of 1 | no |
| drumright2004_own | partners_low | 1.09 (1.07 to 1.12) | no: too high, on the other side of 1 | no |
| drumright2004_own | partners_high | 1.29 (1.23 to 1.38) | no: too high, on the other side of 1 | no |
| drumright2004_own | condoms_as_reported | 1.15 (1.12 to 1.2) | no: too high, on the other side of 1 | shown only (rule 19) |
| drumright2004_own | notification_poor | 1.15 (1.11 to 1.19) | no: too high, on the other side of 1 | no |
| drumright2004_own | notification_perfect | 1.15 (1.12 to 1.2) | no: too high, on the other side of 1 | no |
| drumright2004_own | testing_none | 1.12 (1.09 to 1.15) | no: too high, on the other side of 1 | no |
| drumright2004_own | testing_365 | 1.15 (1.12 to 1.2) | no: too high, on the other side of 1 | no |
| jennings2004_partner_others | encounters_low | 1.52 (1.38 to 1.67) | listed | listed |
| jennings2004_partner_others | encounters_high | 1.59 (1.44 to 1.76) | listed | listed |
| jennings2004_partner_others | partners_low | 1.54 (1.38 to 1.72) | listed | listed |
| jennings2004_partner_others | partners_high | 1.45 (1.33 to 1.58) | listed | listed |
| jennings2004_partner_others | before_low | 1.68 (1.5 to 1.87) | listed | listed |
| jennings2004_partner_others | before_high | 1.51 (1.37 to 1.66) | listed | listed |
| jennings2004_partner_others | condoms_as_reported | 1.58 (1.42 to 1.74) | listed | listed |
| jennings2004_partner_others | notification_poor | 1.56 (1.42 to 1.72) | listed | listed |
| jennings2004_partner_others | notification_perfect | 1.6 (1.44 to 1.78) | listed | listed |
| jennings2004_partner_others | testing_none | 1.47 (1.34 to 1.61) | listed | listed |
| jennings2004_partner_others | testing_365 | 1.73 (1.54 to 1.93) | listed | listed |
| jennings2004_own | encounters_low | 3.3 (2.82 to 4.01) | no: too high, on the other side of 1 | no |
| jennings2004_own | encounters_high | 2.75 (2.36 to 3.28) | no: too high, on the other side of 1 | no |
| jennings2004_own | partners_low | 2.81 (2.48 to 3.23) | no: too high, on the other side of 1 | no |
| jennings2004_own | partners_high | 2.14 (1.89 to 2.48) | no: too high, on the other side of 1 | no |
| jennings2004_own | before_low | 3.66 (3.01 to 4.65) | no: too high, on the other side of 1 | no |
| jennings2004_own | before_high | 2.54 (2.26 to 2.91) | no: too high, on the other side of 1 | no |
| jennings2004_own | condoms_as_reported | 2.97 (2.56 to 3.55) | no: too high, on the other side of 1 | shown only (rule 19) |
| jennings2004_own | notification_poor | 2.72 (2.38 to 3.19) | no: too high, on the other side of 1 | no |
| jennings2004_own | notification_perfect | 3.42 (2.88 to 4.17) | no: too high, on the other side of 1 | no |
| jennings2004_own | testing_none | 2.42 (2.15 to 2.8) | no: too high, on the other side of 1 | no |
| jennings2004_own | testing_365 | 3.66 (3.02 to 4.64) | no: too high, on the other side of 1 | no |
| fenton2001_men_own | encounters_low | 1.72 (1.48 to 2.02) | listed | listed |
| fenton2001_men_own | encounters_high | 1.55 (1.38 to 1.73) | listed | listed |
| fenton2001_men_own | partners_low | 1.5 (1.33 to 1.71) | listed | listed |
| fenton2001_men_own | partners_high | 1.5 (1.35 to 1.68) | listed | listed |
| fenton2001_men_own | before_low | 1.88 (1.6 to 2.19) | listed | listed |
| fenton2001_men_own | before_high | 1.46 (1.31 to 1.65) | listed | listed |
| fenton2001_men_own | notification_poor | 1.57 (1.39 to 1.77) | listed | listed |
| fenton2001_men_own | notification_perfect | 1.69 (1.47 to 1.95) | listed | listed |
| fenton2001_women_own | encounters_low | 2.3 (2.05 to 2.67) | listed | listed |
| fenton2001_women_own | encounters_high | 2.05 (1.83 to 2.35) | listed | listed |
| fenton2001_women_own | partners_low | 1.97 (1.8 to 2.18) | listed | listed |
| fenton2001_women_own | partners_high | 1.89 (1.7 to 2.16) | listed | listed |
| fenton2001_women_own | before_low | 2.86 (2.39 to 3.57) | listed | listed |
| fenton2001_women_own | before_high | 1.81 (1.67 to 1.99) | listed | listed |
| fenton2001_women_own | notification_poor | 2.05 (1.85 to 2.32) | listed | listed |
| fenton2001_women_own | notification_perfect | 2.34 (2.06 to 2.74) | listed | listed |

## Not computed

Rule 28: a ratio without any risk in more than one draw in ten. Otherwise the reason is in the study, or the run stopped with an error.

| comparison | role | study (95%) | why |
| --- | --- | --- | --- |
| schillinger2003_trial | listed | 0.0293 (-0.0058 to 0.0644) | the share of partners treated is not in the paper (rule 16) |
| weir2015_one_partner | listed | 1.3 (1.1 to 1.9) | the study's sites are not known, or not in the model (rule 32) |

## Figures without a comparison

| study | role | reason | figures |
| --- | --- | --- | --- |
| Markos 2005, Sex Health 2 | not read | The paper could not be obtained (27 December 2026), so it has no role (rule 6). |  |
| Krieger 1993, Ann Intern Med 118:844 | not read | The candidate's own paper was not obtained, so it has no role (rule 6). | what: The companion paper on the same men gives a figure, and rule 10 treats papers on the same participants as one study. So the comparison could be read from it, as a consistency check (rule 8). Not done here: the men's outer genitals were cultured too, which the model has no site for (rule 32), and the paper does not split the 33 men by site.; observed: value: 0.2245; low: 0.1598; high: 0.3006; interval: exact binomial; counts: infected: 33; found_first: 147; arithmetic: 33/147; sites: urethra, first urine, outer genitals; method: culture |
| Platt 1983, JAMA 250; Hooper 1978, Am J Epidemiol 108 | listed | Rule 7: the chance of infection after one or a few acts is not something the model gives. Transmission per act was taken from them. | platt1983: 19 of 26 women exposed to a man with gonorrhea were infected; 6 of 12 after one exposure, 13 of 14 after more; hooper1978: 0.19 (white men) and 0.53 (Black men) per exposure to an infected woman, 537 men |
| Towns 2018, Sex Transm Infect | not read | Not obtained. By the notes fewer than 20 couples had both infected. |  |
| Cornelisse 2018, BMC Infect Dis 18 | listed | Rule 7: by body site only (urethra, throat, rectum), and nothing in the paper bounds the any-site figure closely. The urethra was tested only in men with symptoms. Culture. | by_site: 33 men with urethral infection: partner throat 11, rectum 22, urethra 2. 26 with throat infection: urethra 11, rectum 11, throat 6. 48 with rectal infection: urethra 22, throat 11, rectum 16. 495 couples |
| HITCH: Burchell 2010, Epidemiology 21; Burchell 2011, J Infect Dis 204 | listed | Rule 7: it counts only types the partner carried. HPV transmission per act was derived from it. | 2011: new detections per 100 person-months of a type the partner had: to women 3.5 (2.7 to 4.5), 46 events; to men 4.0 (3.0 to 5.5); 179 couples; 2010: 263 couples about four months together: both partners HPV-positive 125, man only 22, woman only 22. So any-type concordance is 125/147 = 85% each way. No kind in rule 11 reads HPV concordance, so it stays listed; it would be a consistency check otherwise |
| Bryson 1993, J Infect Dis 167:942 | not read | Not obtained. By the notes it is too small to count. |  |
| HPTN 052, Cohen 2016, N Engl J Med 375:830 | listed | Rule 7: the paper has no rate for partners whose virus was suppressed. Its early-treatment group includes the time before suppression and after treatment failed, and it gives no couple-years under suppression. It is one of the studies behind the input for suppressed HIV, which is zero by the project owner's decision, so with such a figure it would be a consistency check that agrees by construction. | early treatment: 3 linked infections in 4,324.6 couple-years = 0.07 per 100 (0.01 to 0.2); delayed treatment, before May 2011: 36 in 1,731.1 = 2.08 (1.46 to 2.88); under suppression: none, as the paper says, with no couple-years |
| Lyng 1981, Acta Obstet Gynecol Scand | not read | Not obtained. By the notes it has fewer than 20 repeat infections. |  |
| Kissinger 2005, Clin Infect Dis 41:623 | not read | Not obtained. By the notes under half were tested again. |  |
| Batteiger 2010, J Infect Dis 201:42 | not read | Not read. The model does not give the share of repeat infections that come from the same partner (rule 7), so nothing in it could be compared. |  |
| Staras 2009, Sex Transm Dis 36 | not read | Not read. By the notes the outcome includes genital warts, which the model does not have, and herpes (rule 11). |  |
| Janulis 2023, Int J STD AIDS | not read | Not read. By its abstract it gives a change in odds for each additional partner, which the model does not (rule 7). |  |
| Wilkinson 2017, Am J Epidemiol 185:627 | not read | Not obtained. By the notes its groups are built from several behaviours at once (rule 9, Design). |  |
| Andersson 2021, Int J STD AIDS | not read | Not read. By the notes it gives a level that depends on outside partners (rule 12), and fewer than 20 infections. |  |
| Spauwen 2015; Dukers-Muijrers 2010; Dukers-Muijrers 2017 | not read | None of the three was read. By the notes they give levels, not a comparison of couples (rule 12). |  |
| Lehmiller 2015; Platteau 2017 | not read | Neither was obtained. By the notes the infections are those that people reported (rule 9, Diagnosis). |  |
| Nyitray 2014, J Infect Dis 209:1007 | listed | Rules 7 and 11: the figures by time together (Figure 2B) are for 65 couples and count only types that the partner carried at the start. All the men came from the HPV in Men study, behind the model's duration of HPV, so it could at most be a consistency check. Kind F therefore has no comparison, and is untested (rule 30). | share with a new detection in 12 months, any type: men, together 2 years or less: 0.89; 0.76; 1.0; men, over 2 years: 0.09; 0.01; 0.17; women, 2 years or less: 0.34; 0.05; 0.63; women, over 2 years: 0.02; 0.0; 0.05; events: 27: 17 in men, 10 in women |
| Hernandez 2008; Widdice 2013; Mbulawa 2013; Nyitray 2012 | not read | None of the four was read for this test. They count the types that a partner carried, and the model cannot describe that partner (rule 7). |  |
| Roumeliotou-Karayannis 1985; Redeker 1975; Szmuness 1975; Perrillo 1979; Inaba 1979; Ko 1989; Papaevangelou 1983 | not read | None of the seven was read. The model has no description of a partner known to carry hepatitis B (rule 7). |  |
| partner2_outside | listed | HIV caught from outside the couple is a level that depends on outside partners | 15 infections, none linked to the partner, in 1,593 couple-years = 0.94 per 100 (0.53 to 1.55, exact Poisson) |

## Where the studies' figures come from, and what the papers give beside them

Context, not counted.

| study or comparison | interval | figure | beside it |
| --- | --- | --- | --- |
| Schober 1983, Br J Vener Dis 59:217 |  |  | everyone: 65/127 = 51.2% (42.2 to 60.1); primary 33/57, secondary 32/70 |
| Corey 2004, N Engl J Med 350:11 |  |  | placebo, together under 2.5 years 21/409 = 5.1%, longer 6/326 = 1.8% (context, `scenario_tests.md`) |
| PARTNER, Rodger 2016, JAMA 316:171 |  |  | all couples: 0 in 1,238 couple-years, upper limit 0.30 |
| Golden 2005, N Engl J Med 352:676 |  |  | sex with a partner not believed treated: 40 (25%) against 156 (10%), relative risk 2.6 (1.9 to 3.5). Rule 17 covers it. It asks what the trial asks (kind C), for the same infections and people, so only one of the two can be the comparison, and the trial is, because its groups were drawn by lot; p. 684: 22 of 289 women with chlamydia who reported no sex after treatment were still positive, and 0 of 57 men. The model's treatment always works.; 1,436 of 1,827 had had sex since treatment |
| Kissinger 2006, Sex Transm Dis 33 |  |  | 43.0% had gone back to sex with the partner by the test; 30 of the 31 who tested positive reported no new exposure; the authors think most were infections that had not gone away |
| Whittington 2001, Sex Transm Dis 28:117 |  |  | 511 of 783 had gone back to sex by the first visit; 33 of 790 had not taken all the medicine |
| Niccolai 2011, Sex Transm Infect 87 |  |  | 154 of 183 had had sex since treatment |
| schillinger2016_women_to_men | exact binomial | 70/96 | woman positive by culture: 66/84 = 78.6%; by DNA or RNA test alone: 4/12 = 33.3%; The model would agree with this figure from 48% to 93%, and with the 70/128 of both sexes together from 33% to 79% |
| schillinger2016_men_to_women | exact binomial | 70/102 | man positive by culture: 57/74 = 77.0%; by DNA or RNA test alone: 13/28 = 46.4%; The model would agree with this figure from 44% to 90%, and with the 70/128 of both sexes together from 33% to 79% |
| lin1998_ct_men_to_women | exact binomial | 36/52 |  |
| lin1998_gc_men_to_women | exact binomial | 48/66 |  |
| lycke1980_gc_men_to_women | exact binomial | 81/112; The counts are partners, not patients: 112 partners of 99 men with gonorrhea. Partners of one person are not independent, so the interval is slightly too narrow |  |
| lycke1980_gc_women_to_men | exact binomial | 70/89; The counts are partners, not patients: 89 partners of 88 women with gonorrhea. Partners of one person are not independent, so the interval is slightly too narrow |  |
| lycke1980_ct_men_to_women | exact binomial | 84/181; The counts are partners, not patients: 181 partners of 160 men with chlamydia. Partners of one person are not independent, so the interval is slightly too narrow |  |
| lycke1980_ct_women_to_men | exact binomial | 29/114; The counts are partners, not patients: 114 partners of 115 women with chlamydia. Partners of one person are not independent, so the interval is slightly too narrow |  |
| quinn1996_women_to_men | exact binomial | 53/78 | by culture 27/64 = 42.2% |
| quinn1996_men_to_women | exact binomial | 53/76 | by culture 27/47 = 57.4% |
| sena2007_women_to_men | the paper's own 95% | 177/247 | the abstract prints 177 (71.7%) of 256; 177/256 is 69.1%, and 71.7% is 177/247, the men with all three specimens |
| bochner2017_women_to_men | exact binomial | 195/857 |  |
| bochner2017_men_to_women | exact binomial | 195/319 |  |
| schober1983_msm | exact binomial | 48/98 |  |
| schober1983_het | exact binomial | 17/29 |  |
| cornelisse2017_any_site | none: only bounds | For the 416 couples in which neither man had urethral symptoms, from Tables S1a and S1b with the counts of men in Tables 2 and 3. Both infected: 1 couple urethra only, 2 rectum only, and 7 to 9 of the 9 couples with an infected urethra and an infected rectum between them. Rule 21: 20/51 = 39.2% to 24/53 = 45.3%. All 473 couples: 32/70 = 45.7% to 40/70 = 57.1%; wider, because the supplement leaves out the 57 couples with symptoms; 0.3922; 0.4528 | urethra-positive men with a rectum-positive partner 14/30 = 46.7%; the other way 14/46 = 30.4% |
| corey2004_placebo_women | exact binomial | 18/244 in eight months |  |
| corey2004_placebo_men | exact binomial | 9/497 in eight months |  |
| corey2004_therapy_women | exact binomial | 8/244 in eight months |  |
| corey2004_therapy_men | exact binomial | 6/499 in eight months |  |
| wald2001_women | exact Poisson | the paper prints 26 infections and a rate of 8.6; couple-years = 26/0.086 | 26/267 = 9.7% (6.5 to 13.9) |
| wald2001_men | exact Poisson | the paper prints 5 infections and a rate of 1.5; couple-years = 5/0.015 | 5/261 = 1.9% (0.6 to 4.4) |
| magaret2016_women | the paper's own 95% |  | 17/112 = 15.2% of all couples |
| magaret2016_men | the paper's own 95% |  | 51/799 = 6.4% of all couples |
| mertz1992_women | exact Poisson | the paper prints 11 infections and a rate of 18.9; couple-years = 11/0.189 | 11/65 = 16.9% (8.8 to 28.3) |
| mertz1992_men | exact Poisson | the paper prints 3 infections and a rate of 4.5; couple-years = 3/0.045 | 3/79 = 3.8% (0.8 to 10.7) |
| mujugira2013_therapy | exact Poisson | The paper prints no person-years by group, only 1,335 for both. 678 is 40 / 0.059; anything from 672 to 684 gives the printed rate, and moves the interval's ends by under 0.1 | placebo: 28 infections, 4.3 per 100 couple-years. Hazard ratio 1.35 (0.83 to 2.20); to men 1.37 (0.78 to 2.41), to women 1.31 (0.48 to 3.58); both groups: to women 10.7 (17 infections), to men 4.3 (51) |
| partner1_msm | exact Poisson | 0 linked infections in 439 couple-years; upper limit 0.84 |  |
| partner1_het_men | exact Poisson | 0 linked infections in 418 couple-years; upper limit 0.88 |  |
| partner1_het_women | exact Poisson | 0 linked infections in 381 couple-years; upper limit 0.97 |  |
| partner2_msm | exact Poisson | 0 linked infections in 1593 couple-years; upper limit 0.23 |  |
| bavinton2018_msm | exact Poisson | 0 linked infections in 232.2 couple-years; upper limit 1.59 | all time with a viral load under 200: 0 in 560.0, upper limit 0.66 |
| golden2005_ct_women | Newcombe | 88/663 - 76/665 |  |
| golden2005_ct_men | Newcombe | 17/135 - 10/132 |  |
| golden2005_gc_both | Newcombe | 19/179 - 6/179 | women 11/94 - 3/107 = +8.9 points (1.7 to 17.2); men 8/85 - 3/72 = +5.3 points (-3.4 to 13.8); either infection, everyone 121/931 - 92/929 = +3.1 points (0.2 to 6.0) |
| golden2005_own_new_partner | the paper's own 95% | Table 4, unadjusted relative risk. Rounded percentages only, so the denominators (about 500 and 930) are not printed |  |
| golden2005_partner_others | the paper's own 95% |  |  |
| schillinger2003_trial | Newcombe | 108/726 - 87/728 | relative risk 0.80 (0.62 to 1.05) |
| schillinger2003_own_new_partner | standard error of the logarithm of the ratio | (46/368) / (149/1086) |  |
| kissinger2006_trial | Newcombe | 8/126 - 12/128 | BEPR - PDPT: 11/122 - 12/128 = -0.4 points (-7.8 to 7.2), shares treated 57.6% and 76.5%; sex with an untreated partner: 5.6% against 8.5%, ratio 0.66 (0.09 to 4.54). Rule 17 covers it. It asks what the trial asks (kind C), so only one of the two can be the comparison, and the trial is, because its groups were drawn by lot |
| kissinger2006_own_new_partner | the paper's own 95% | Table 3, unadjusted; no counts printed |  |
| schwebke2010_trial | Newcombe, with the sample sizes that match the variance of the chained shares | 1 - (1 - 9/92)(1 - 3/60) = 14.29%; 1 - (1 - 6/104)(1 - 10/70) = 19.23%; Rule 23 has no line for a chained share. The plain standard error gives -16.4 to 6.6 points | first visit alone: 9/92 - 6/104 = +4.0 points (-3.7 to 12.4), 15 infections; second visit alone: 3/60 - 10/70 = -9.3 points (-19.9 to 1.5), 13 infections; 40% of the women; DIS - PDPT at 1 month: 15/100 - 6/104 = +9.2 points (0.8 to 18.1); PR and DIS - PDPT at 1 month: 24/192 - 6/104 = +6.7 points (-0.7 to 13.0) |
| whittington2001_partner_treated | Newcombe, with the sample sizes that match the variance of the chained shares | 1 - (1 - 10/119)(1 - 6/75) = 15.73%; 1 - (1 - 27/476)(1 - 24/335) = 12.43%; Rule 23 has no line for a chained share. The plain standard error gives -4.7 to 11.3 points | first visit alone +2.7 points (-1.8 to 9.3); second visit alone +0.8 points (-4.6 to 9.5) |
| whittington2001_own_new_partner | the paper's own 95% | multivariate relative risk at the second visit | crude ratio 1.01 (0.53 to 1.92) |
| niccolai2011_untreated_partner | Newcombe | 10/38 - 14/145 | adjusted odds ratio 3.37 (1.33 to 8.57) |
| niccolai2011_partner_others | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | the table prints 1.32 (0.52 to 3.38) for `no` against `yes`; inverted 0.76 (0.30 to 1.92) | from the counts 0.78 (0.34 to 1.79) |
| niccolai2011_own_new_partner | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | unadjusted odds ratio 1.84 (0.78 to 4.36); b = 12/115 | from the counts 1.69 (0.81 to 3.55) |
| gray2025_hiv_negative_own | the paper's own 95% | adjusted hazard ratio, Table 4; a hazard ratio is not converted. Rates 19.2 and 7.6 per 100 person-years | unadjusted 2.54 (1.50 to 4.31) |
| gray2025_hiv_positive_own | the paper's own 95% | adjusted hazard ratio, Table 5. Rates 34.9 and 14.5 | unadjusted 2.40 (1.69 to 3.42) |
| gray2025_b_chlamydia | exact binomial; too narrow, because each couple is counted twice | rule 21: 2 x 11 / (39 + 75) |  |
| gray2025_b_gonorrhea | exact binomial; too narrow, because each couple is counted twice | rule 21: 2 x 6 / (26 + 25) |  |
| gray2025_b_syphilis | exact binomial; too narrow, because each couple is counted twice | rule 21: 2 x 7 / (31 + 50) |  |
| kenyon2017_partner_others | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | 5.4 / (1 - 0.0303 + 0.0303 x 5.4); b = 119/3932 per visit | from the counts 4.85 (3.69 to 6.39); possibly, against definitely not: odds ratio 3.4 (2.2 to 5.1) |
| drumright2004_partner_others | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | adjusted odds ratio, Table 3, model 2; b = 11/131 | from the counts 2.15 (0.99 to 4.68); among people with no others themselves (Figure 1): 22% of 37 against 9% of 94, 16 infections, too few |
| drumright2004_own | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | adjusted odds ratio, Table 3, model 1; b = 16/131 | from the counts 0.81 (0.33 to 1.96) |
| weir2015_one_partner | the paper's own 95% | prevalence ratio among people with one partner in 12 months | everyone: 36.8% against 30.2%, ratio 1.2 (1.1 to 1.4) |
| jennings2004_partner_others | the paper's own 95%, an odds ratio, not converted | Table 3, unadjusted. Probably printed upside down: 20 of 73 is 27%, below the 31% of everyone | turned round: 0.78 (0.40 to 1.52) |
| jennings2004_own | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | unadjusted odds ratio, Table 3; b = (65 - 16)/(208 - 53), if all 208 answered | from the counts 0.95 (0.60 to 1.53) |
| fenton2001_men_own | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | odds ratio adjusted for age, region, marital status and class, Table 2a; b = 1.7% | 6.2% (3.1 to 11.9) against 1.7% (1.0 to 2.9) |
| fenton2001_women_own | the paper's own 95% interval of the odds ratio, both ends converted (rule 22) | the same, Table 2b; b = 1.2% | 2.2% (1.0 to 5.1) against 1.2% (0.8 to 1.9) |
