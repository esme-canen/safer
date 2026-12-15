# Things to add in the future

- Perfect vs realistic adherence for doxypep
- Once we have a model that validates against the real-world data, look to whether there are unnecessary parameters and it can be simplified
  - Candidates noted for that pass (Claude's notes, counts as at dataset v0.30; the evidence and table references are in docs/network_model.md, open question 3):
    - MSM: one encounter per one-time partner, and ongoing main and casual partners (14 rows). One more test passes without ongoing partners (41 of 45 against 40).
    - Heterosexual and WSW: the sex-act budget (2 rows). Brings the multipliers nearer 1; with standard partnerships in every population 38 tests pass against 40.
    - Movement between activity classes against the heterosexual γ: they trade off, so one could be fixed. Two small cohorts favour keeping some movement.
    - Two γ values against one levelling-off exposure curve for every population: fits about as well, one fitted number in place of two.
    - One multiplier per body site against one per infection: 40 tests pass either way, on different rows.
    - Options that are switched off (sorting by behaviour, venue-survey weighting) and like-with-like mixing, which no data inform.
- more complex network model that accounts for immediate positive test disclosure within a relationship network, and staggered test periods for different members
- grop prevalence model. We have a model that accounts for individual behaviors, but a global network model is pretty limited, since community dynamics play such an important role. I think the next step is to come up with some model of community decision-making, and how risk works within communities. Some examples: gay club scene, monogamous partnerships with occasional cheating (low on testing), without cheating, queer polyamorous communities, folks in their 20s who are "dating around", college students, and there are probably some more common scenarios too. Is it possible to make a clear model of some of these, and compare the relative risk within them, or to compare how risk changes within them if they adopt strategies as a group?
- Network model improvements to try before simplifying it (decided December 2026), to see whether more of the remaining tests can pass. Done or tried at dataset v0.30 (Claude's notes; details in safer-dataset/CHANGELOG.md and docs/network_model.md): short recall in the MSM cohorts (no effect), urethral chlamydia among MSM (partner notification does little; a shorter duration adopted, 40 of 45 tests now pass), the rectal multipliers (halved for chlamydia by that change; nothing added for the rest). Still open:
  - pin down movement between activity classes against γ for heterosexual people (needs papers with no open copy)
  - tests for what nothing checks yet (HIV, HSV-2 by partner number; cohorts not yet looked at) (needs papers with no open copy)
  - last, once the network model is as good as it can be made: feed its partner prevalence by activity class back into the strategy model. For MSM partner prevalence differs little by activity class, so this needs a decision on what to feed back
