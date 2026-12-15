# Things to add in the future

- Perfect vs realistic adherence for doxypep
- Once we have a model that validates against the real-world data, look to whether there are unnecessary parameters and it can be simplified
  - Candidates noted for that pass (Claude's notes at dataset v0.29; the evidence and table references are in docs/network_model.md, open question 3):
    - MSM: one encounter per one-time partner, and ongoing main and casual partners (14 rows). Same number of tests passed with or without.
    - Heterosexual and WSW: the sex-act budget (2 rows). Brings the multipliers nearer 1; the tests pass with or without it once people can change activity class.
    - Movement between activity classes against the heterosexual γ: they trade off, so one could be fixed. Two small cohorts favour keeping some movement.
    - Two γ values against one levelling-off exposure curve for every population: fits about as well, one fitted number in place of two.
    - One multiplier per body site against one per infection.
    - Options that are switched off (sorting by behaviour, venue-survey weighting) and like-with-like mixing, which no data inform.
- more complex network model that accounts for immediate positive test disclosure within a relationship network, and staggered test periods for different members
- grop prevalence model. We have a model that accounts for individual behaviors, but a global network model is pretty limited, since community dynamics play such an important role. I think the next step is to come up with some model of community decision-making, and how risk works within communities. Some examples: gay club scene, monogamous partnerships with occasional cheating (low on testing), without cheating, queer polyamorous communities, folks in their 20s who are "dating around", college students, and there are probably some more common scenarios too. Is it possible to make a clear model of some of these, and compare the relative risk within them, or to compare how risk changes within them if they adopt strategies as a group?
