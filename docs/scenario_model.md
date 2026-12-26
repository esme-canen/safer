# The scenario model: how it works, its limitations, and open questions

The scenario model gives one person's risk of each infection over the coming year, from a described situation. The situation is a small group of people described one by one: you, your ongoing partners and their ongoing partners, at most six people. For each person it says how many partners they have outside the group and what they do about prevention. For each pair it says how often they have sex, whether they use condoms and how long they have been together. It can also say what is known about a partner's status. Partners outside the group come from the 2026 populations the [network model](network_model.md) has already solved, which this model does not change. Its results are comparisons between situations, never a personal percentage.

The limit of six keeps the arithmetic small: it follows every combination of who in the group is infected, and six people have 64 of them. No scenario below has more than four people.

The sections on how the model works, its limitations and its open questions will be written when the model is built, alongside its two notebooks (`scenarios.ipynb` for results, `scenarios_appendix.ipynb` for the analysis behind them). The section below was written and committed before any scenario had been evaluated, so that the rules for reading the results could not be shaped by the results. When it was committed, the only code of this model that existed was the arithmetic for a group, which had been run on made-up rates and never on the solved populations.

The commit that fixed these rules is the one that added this file (`git log --diff-filter=A -- docs/scenario_model.md`). Commit in which the notebooks were first executed: (to be filled in then).

## Rules fixed before the numbers

Unless a line says it is the owner's decision, every rule, threshold, scenario field and level in this section is Claude's choice, and none of them has been reviewed by the project's owner.

### The model in outline

The full description of the model comes later. The rules below need only these terms.

A scenario describes up to six people one by one: **you**, and the **named people**, who are your ongoing partners and their ongoing partners. Together they are the **group**. A person **joined** the group on the day their earliest partnership with another person in the group began. In the scenario `newpartner_has_partner`, where you start seeing someone who has a partner of ten years, those two joined ten years ago and you join today.

A partnership in the group is **new** if it starts today and **established** if it did not (in these scenarios an established partnership is 2 or 10 years old).

**Outside partners** are the new partners a person in the group has outside it. They are not described one by one. They come from the population the network model has solved for 2026. **Unnamed ongoing partners** are the main and casual partners the network model gives MSM. A scenario can give them to a man in the group without describing them.

An infection **enters** the group when a named person catches it from an outside partner, or carried it on the day they joined. Its **reach** is the chance that it gets to you through the group's partnerships before it is treated or clears.

Infections are followed through the group in two ways. The first takes one entering infection at a time and gives its reach. The second, the **joint chain**, follows the whole group at once, you included, with each person either infected or not at any moment. A **simulation** of the same group, person by person and event by event, checks both. It shares their inputs and none of their arithmetic, and it is the only one of the three in which a test has a date.

### What is being compared, and the two calculations

Every result is a ratio between two situations, taken draw by draw on the same parameter draws: a **scenario** against its **reference**, which is another scenario. Unless the scenario table names another, the reference is a person who is dating, with five new partners a year. Five is the middle of the project's three partner counts (2, 5 and 15); the choice is Claude's. For MSM, "dating" means having casual partners and no main partner, which is the owner's decision for the headline MSM person.

Each scenario is evaluated in up to four **places**. A place is the population you belong to: MSM, women with male partners, men with female partners, or WSW. It sets which solved population the outside partners come from, and what a person there does about prevention unless the scenario says otherwise. In the tables, `place` in a cell means "the place's own value".

Every scenario is computed twice, as in the strategy notebook. Keeping a simple calculation as a check is the owner's decision. The **network calculation** takes everything outside the group from the network model's solved population, with its multipliers κ and its exposure elasticity γ. The **simple calculation** uses the same arithmetic inside the group. Outside the group it gives every partner the survey prevalence and counts every partner equally, with no κ and no γ.

The count of infections to lead with is the **main count**: any infection except HPV and trichomoniasis, with those two shown beside it (the owner's decision, as in the other notebooks).

Each scenario has one **measure**, fixed in the scenario table. All measures but one are the number of infections you can expect in the year, where each infection that enters the group and reaches you counts once. The number is taken over the infections of the main count (`infections_ex_hpv_trich`), over every infection (`infections`), or over one infection (`infections_hsv2`, `infections_hiv`, `infections_hpv9v`). The exception is days infected (`days_infected_ex_trich`, defined below), which only the input rule uses. Counts are used because a probability levels off near 1: tripling exposure can move a probability that is already high by a few percent.

Every ratio, verdict and input rule uses the measure. The reading gap alone uses a probability, because the first-passage reading is one: the chance of at least one infection of the kinds the measure counts. Below, "headline" means the measure in the reach reading, and "headline probability" the probability that goes with it.

**Symbols.** A subscript d means "in draw d", and median_d is the median over draws.

| Symbol | What it is | Defined under |
|---|---|---|
| c(x) | A probability x turned into a cumulative hazard, so that it does not level off near 1 | The two readings of risk |
| head, fp_head | The headline probability in the reach reading, and the same probability in the first-passage reading | The two readings of risk |
| g | The factor between the two readings of one scenario's risk | The two readings of risk |
| E | The reading gap: the factor by which a scenario's ratio to its reference would change under the first-passage reading | The two readings of risk |
| l, E_lump | The part of g, and of E, that comes from averaging body sites | The two readings of risk |
| F | The effect of an input: the largest factor between two of its levels | Which inputs a tool would offer |
| W | The width of the 90% interval on a scenario's ratio to its reference: upper end ÷ lower end | Which inputs a tool would offer |
| D | The factor between the network and the simple calculation for that ratio | Which inputs a tool would offer |
| T | The larger of W and D: the threshold that E and F are compared with | Which inputs a tool would offer |

### The two readings of risk, and the reading-gap rule

For an infection you can catch again, "your risk this year" can be read in two ways. Those infections are the four curable ones (chlamydia, gonorrhea, syphilis and trichomoniasis) and HPV, which clears. Both readings are computed for every scenario. They are described here for the curable infections; HPV follows.

**The reach reading** is the headline. It takes the infections that enter the group, asks of each one what the chance is that it reaches you through the group before it is treated or clears, and adds these chances up. Each entering infection counts once for you. Which entering infections are counted depends on how old the partnerships are:

- *In the coming year*: every infection a named person catches from an outside partner during the year. For a group whose partnerships are all established, this is the whole count. An infection that entered before today and is still in the group is not counted itself. It is covered because the count runs both ways: as many of the coming year's infections reach you after the year ends as earlier ones reach you during it.
- *On the day a new partnership begins*: an infection carried by a person who joins that day. Where the new partnership links you to people who were already together, what those people hold between them on that day is counted too.

The network model already computes this for one ongoing partner and for a member of a closed group. The scenario model must give the same figures in those two cases, and its tests check that it does.

**The first-passage reading** is shown beside it. It asks: given that you are not infected today, what is the chance that you are infected at least once within a year? It comes from the joint chain. This follows the whole group at once, you included, through the year, with everyone's outside partners bringing infections in throughout. The year starts from the states the group is likely to be in today, given that you are not infected. Unlike the reach reading, it includes being reinfected by a partner you infected yourself.

The joint chain gives two more outputs. **Infections per year** (curable infections) counts your infections in a year, reinfections included. It is never a headline. **Days infected** (curable infections and HPV) is the number of days a year you would spend infected if the group carried on as described for many years: 365 times the long-run share of time you are infected. It is a long-run figure even where the scenario's partnership is new. The measure `days_infected_ex_trich` adds it up over chlamydia, gonorrhea and syphilis, the curable infections of the main count.

For HSV-2, HIV and hepatitis B the two readings are the same number, because nobody returns to being uninfected. For these three and for HPV, the headline follows the group from the day each partnership began. It is your risk in the coming year, given that you have not caught the infection from the group so far. HPV clears, so for HPV that is not the same as being uninfected today, and its two readings differ: its headline is its reach reading, and its first-passage reading comes from the joint chain, as for the curable infections.

What the reach reading leaves out was known before any number:

- **Reinfection by the partner you infected.** How much that matters depends on how long an infection lasts compared with one year. In a group of three or more it also leaves out that an infection can keep passing between the others and come back to you. So for a group whose partnerships are all established, the reach reading is expected to be below the first-passage reading.
- **For a new partnership it counts "ever", not "within the year".** An infection someone brings is counted if it reaches you at any time before it clears, even after the year ends. Where the new partner keeps catching infections outside, the reach reading is expected to be above the first-passage reading.

So a comparison between an established group and a new one mixes the two directions. The size expected of each is under "What is expected beforehand".

**The rule.** For every scenario shown in a figure of the results notebook, and every place:

```text
c(x)     = −ln(1 − x)                                   a probability turned into a cumulative hazard, so that it does not level off
head     = the headline probability that goes with the scenario's measure:
             any infection except HPV and trichomoniasis    when the measure is the main count
             that one infection                             when the measure is the count of one infection
             any infection at all                           when the measure is the count of every infection
fp_head  = the same probability in the first-passage reading
g_d(S)   = c(fp_head_d(S)) / c(head_d(S))               the two readings of scenario S's own risk, in draw d
E(S, p)  = exp(| ln median_d( g_d(S) / g_d(Ref) ) |)    network calculation; S against its reference Ref, in place p
```

**E** is the reading gap: by what factor the scenario's ratio to its reference would change if the first-passage reading replaced the reach reading, with both readings taken as headline probabilities turned into cumulative hazards. It is always 1 or more. Where the reference has no named people (the dating person), its two readings are the same and E is the gap in the scenario's own risk. Where the reference is another group, both have a gap and E is the factor between the two gaps.

E is compared with **T**. T is the larger of two factors: the width of the 90% interval on the scenario's ratio, and the gap between the two calculations for it (both defined under "Which inputs a tool would offer"). It is computed for the same scenario against the same reference, on the scenario's own measure. T is how uncertain that ratio already is, so the rule asks whether the choice of reading moves the ratio by more than that. **If E is greater than T, that is reported as a finding** (in the results notebook's section on how far to trust it, in the appendix table that shows both readings for every scenario, and in `docs/dev/results.md`), **and the choice of headline reading is put to the owner.** Until the owner decides, the headline stays the reach reading.

Guards:

- A draw is left out if g_d(S) ÷ g_d(Ref) is not a finite number.
- If both readings are zero in every draw for the scenario, E is 1. That can happen only for a closed, established group on a measure of curable infections alone. No scenario in the table has such a measure, so this guard is there for completeness.
- Otherwise, if fewer than 90% of draws are left, E is reported as "not computed" and the scenario is listed with the findings. It does not count as having met the rule. The 90% is a round figure, with no derivation behind it.

**How much of the gap comes from averaging body sites: E_lump.** Chlamydia and gonorrhea are tracked by body site. The reach reading keeps the site of the infection that enters the group. The joint chain does not: it treats each person as infected or not, with the sites averaged. That averaging is called lumping here. It changes the answer whichever reading is used. To measure it, the headline probability is recomputed in the reach reading with the entering infection lumped in the same way:

```text
head_lump     = the headline probability with every curable infection's reach computed for a person whose sites are lumped
l_d(S)        = c(head_lump_d(S)) / c(head_d(S))
E_lump(S, p)  = exp(| ln median_d( l_d(S) / l_d(Ref) ) |)
```

**E_lump** is the part of the reading gap that lumping alone would produce. For an infection with a single site per person it is exactly 1. **The rule above still compares E with T, not E ÷ E_lump.** The tables show E_lump and E ÷ E_lump beside E, and a finding put to the owner says how much of the gap is lumping. E_lump describes the gap and corrects nothing: no joint chain by body site is built. For an HPV measure no lumped headline is computed and E_lump is reported as "not computed" (HPV among MSM is the one infection outside the curable four that is tracked by site).

### The verdict rule

Every comparison of a scenario A with a scenario B, on a measure (A's own unless stated), gets a verdict in words.

Each calculation gives the median over draws of the per-draw ratio A ÷ B, with its 5th and 95th percentiles (the 90% interval). Draws in which the ratio is not finite are left out. Each calculation then gets a direction from its median ratio: **lower** if the ratio is below 1 ÷ 1.1 (0.91), **higher** if it is above 1.1, otherwise **same**.

| Network calculation | Simple calculation | Verdict |
|---|---|---|
| same | same | about the same |
| lower | lower | lower, if both 90% intervals lie below 1; otherwise likely lower |
| higher | higher | higher, if both 90% intervals lie above 1; otherwise likely higher |
| lower | higher (or the reverse) | cannot say |
| same | lower (or the reverse) | lower or about the same |
| same | higher (or the reverse) | higher or about the same |

Without the band of 1.1, a network ratio of 1.02 beside a simple ratio of 0.98 would count as opposite directions and read "cannot say". With it they read "about the same", and "cannot say" is kept for two calculations that each differ from 1 by more than a factor of 1.1, in opposite directions. The 1.1 is a round figure, with no derivation behind it.

**The like-for-like reference.** The owner's reference man among MSM has casual partners. The simple calculation has no ongoing partners of that kind. Against him, every network ratio is therefore lower by one and the same factor, which the simple ratio does not have, whatever the scenario. So wherever scenario B's "you" has unnamed ongoing partners, the verdict takes both the network direction and the network 90% interval from A against **B without those partners**. That is the person the simple calculation compares with. The ratio shown as the headline stays against the owner's reference, and each MSM figure says which reference its verdict used. Outside MSM nothing changes.

Guards:

- A calculation with no finite ratio in any draw gets no numbers. If that is the network calculation, the verdict is "not applicable".
- If only the simple calculation has none (it gives zero where there is no survey value), the verdict rests on the network calculation alone and is marked "network only".
- Where scenario A itself has unnamed ongoing partners (`couple_yours_2_casual` only), the simple calculation lacks what the scenario adds, and the verdict is likewise "network only".
- A verdict from the network calculation alone uses its own direction and interval: lower, likely lower, about the same, likely higher, higher.

What the verdict can detect is limited. The two calculations share everything inside the group. So "cannot say" shows only that a result depends on κ, γ and the activity classes, and agreement between them says nothing about the risk inside a named partnership. Nothing here checks that risk.

### The flags

Two conditions mark a scenario in every table and figure. Each is tested infection by infection. A scenario carries the mark if any infection meets the condition, and the table names those infections. A flagged scenario is shown, not refused, and its headline is not changed.

**Several at once** (in the code, the flag `overlap`). The reach reading follows the infections that enter a group one at a time, as if no two were there together. The **crowding index** says how far that holds for one infection. It is the odds that the infection is somewhere in the group at a random moment, taken from the joint chain: the share of time someone has it ÷ the share of time nobody has. **A scenario is flagged "several at once" for an infection when the median of the index over draws is above 0.2.** At 0.2 the infection is present one sixth of the time. The 0.2 is a round figure, with no derivation behind it. The word "overlap" is kept for overlapping relationships, as in the network model.

**Carries more than the population** (in the code, the flag `entry floored`). For a lasting infection the population gives *p*, the share of people like a named person who carry it today. Taking *p* as what the person carried on joining, and then adding what they caught since, would count the same infections twice. So for a person whose past is not stated, the share on joining is worked backwards from *p*. It is the share from which the person would arrive at *p* today, given *f*, the rate at which they catch the infection from outside partners (a year), and *ρ*, the rate at which it stops counting (a year). *ρ* is zero for HSV-2 and hepatitis B, the clearance rate for HPV, and the rate of diagnosis for HIV. The share on joining cannot be below 0 or above *p*. A person whose past is stated carries on joining what the population gives someone with that past, and nothing is worked backwards. Nothing is worked backwards for a partner with a known status either.

```text
a          = years since the person joined
grow       = a                             if ρ = 0;     (exp(min(ρ a, 700)) − 1) / ρ                    otherwise
on joining = p − (f − ρ p) × grow,         but not below 0 and not above p
carried    = on joining + f a              if ρ = 0;     on joining × exp(−ρ a) + f (1 − exp(−ρ a)) / ρ  otherwise
```

"Carried" is what this arithmetic makes the person carry today. The cap of 700 on the exponent only prevents overflow. Where the share on joining would be below 0 it is set to 0. Outside partners alone then give more than *p*: the person joined uninfected and still carries more than the population figure today. **A scenario is flagged "carries more than the population" for an infection when, for some named person (and body site, where the infection is tracked by site), the median of carried ÷ *p* is above 1.25**, over the draws in which *p* is above 0. The 1.25 is a round figure, with no derivation behind it. If the excess proves large, whether to correct it is the owner's to decide once the flag has been seen.

### The scenarios

Forty-two scenarios in five families, numbered from 0 as the scenario file numbers them: dating (family 0), a couple with outside partners (1), several ongoing partners (2), a partner with a known status or a recent test (3), and a new couple settling down (4).

**The places.**

| Place | Who | What a person there does unless the scenario says otherwise | Sex a year in a couple |
|---|---|---|---|
| `msm` | MSM | The network model's `quarterly` behaviour: no condoms, oral PrEP, tests every 91 days. When dating, casual ongoing partners as the population has them | The dataset's figure for a main partner (about 79 times, anal sex) |
| `het_women` | Women with male partners | The network model's `unscreened` behaviour: condoms as people use them, no routine tests | The dataset's figure for an established couple (about 86 times) |
| `het_men` | Men with female partners | As for women | As for women |
| `wsw` | WSW | As for women | As for women, by assumption |

In the scenario table, `place` in a cell means the value in this table. The routines are those of the network notebook's person, so that the dating scenarios reproduce the network notebook.

**The routines.** A named routine says what a person does with outside partners. It is made of five parts: condoms, PrEP, doxyPEP, vaccines and testing. "Condoms as people use them" is the survey rate for 2026. Vaccination is that of a 25-year-old of 2026 unless the routine names the vaccines. For MSM every routine but `prep_off` and `prep_high` keeps oral PrEP at typical adherence, so `tests_none` there means "on PrEP, no routine tests": a level for comparison, not a routine anyone follows.

Some names describe the same routine. They are kept apart so that each input names its own levels. For MSM, `affair` and `outside_bare` are both the place's routine, and `tests_quarterly`, `doxy_off` and `prep_typical` are one routine. In the other places `tests_quarterly`, `doxy_off` and `prep_off` are one routine. In every place `tests_quarterly_doxy` and `doxy_on` are one routine. `tests_none` is also the level "vaccinated only as a 25-year-old of 2026 is".

| Routine | MSM | The other three places |
|---|---|---|
| `tests_none` | Condoms as people use them, oral PrEP, no routine tests | Condoms as people use them, no routine tests |
| `tests_yearly` | The same, with tests every 365 days | The same, with tests every 365 days |
| `tests_quarterly` | The same, with tests every 91 days | The same, with tests every 91 days |
| `tests_quarterly_doxy` | `tests_quarterly` with doxyPEP | `tests_quarterly` with doxyPEP |
| `affair` | No condoms, oral PrEP, tests every 91 days | No condoms, no routine tests |
| `outside_bare` | No condoms, oral PrEP, tests every 91 days | No condoms, tests every 91 days |
| `outside_always` | Condoms always, oral PrEP, tests every 91 days | Condoms always, tests every 91 days |
| `prep_off` | Condoms as people use them, tests every 91 days, no PrEP | The same as for MSM |
| `prep_typical` | `prep_off` with oral PrEP at typical adherence | The same as for MSM |
| `prep_high` | `prep_off` with oral PrEP at high adherence | The same as for MSM |
| `doxy_off` | Condoms as people use them, oral PrEP, tests every 91 days | Condoms as people use them, tests every 91 days |
| `doxy_on` | `doxy_off` with doxyPEP | `doxy_off` with doxyPEP |
| `vaccinated` | Condoms as people use them, oral PrEP, hepatitis B and HPV vaccines, no routine tests | Condoms as people use them, hepatitis B and HPV vaccines, no routine tests |

Two rules make each comparison of routines change one thing only. First, "you" keep the place's routine in every scenario that is not about your own routine, so the ratio to the reference shows the effect of the group and not of your routine. Second, a comparison of routines uses named routines on both sides, never the place's routine against a named one. `tests_none`, `tests_yearly` and `tests_quarterly` differ only in the interval between tests. `outside_bare`, `tests_quarterly` and `outside_always` differ only in condoms with outside partners.

**How to read the table.**

- *Places*: "all" is the four places; "not WSW" is the first three.
- *You*, and each of the *Named people*: outside partners a year, then the routine, then anything known about the person's status. "(before: 5)" means five partners a year until they joined the group. A person with no "before" has an unstated past, which is taken to be like their present, and what they carried on joining is worked backwards (see "The flags").
- *Partnerships*: who, then sex a year, condoms, and how long together.
  - Sex a year is `place` (the place's figure for a couple, above) or `ongoing`: the dataset's assumed figure for an ongoing partner, about weekly (50 times a year, range 20 to 100). `ongoing` is used in every place, MSM included. It is not the network model's figure of 28 for an MSM casual partner.
  - Condoms are "none", or a share of acts.
  - Together is "new" (starting today), "2 y" or "10 y". These stand for "we have just met", "a couple of years" and "many years". In the scenario file they are `new`, `years` and `long`.
- A partnership is one of two kinds, which differ only in how often the pair has sex: a **couple** (`place`) or an **ongoing partner who is not a main partner** (`ongoing`). "Ongoing partners" with nothing added means both kinds.
- *Group*:
  - "Closed" means nobody in the group, you included, has had outside partners since the day they joined, and nobody will in the coming year. What each person carries comes from before that day. "Open" means each person has the outside partners the row gives them, since the day they joined and in the coming year.
  - "Tested on joining" means every named person had a negative routine test panel on the day they joined. It does not apply to you: every headline is for someone who does not carry the infection.
  - "People tell" means that when one person in the group is diagnosed, everyone in the group is treated the same day. It is on in one scenario, marked in bold, and off in all the others.
- *Status, in the Named people column*: what a named partner is known to carry. For herpes: positive with nothing said about therapy, or positive on daily suppressive therapy. For HIV: suppressed, on treatment (suppression not known) or untreated. "Tested negative N days ago" is a negative routine panel that long before today. It can be given only to a partner whose partnerships all start today: what such a partner carries is read from the population, and a negative test changes that figure. For a partner of some time the model has no defined way to apply a dated test.
- *Measure*: "main" is the measure over the main count, `infections_ex_hpv_trich`.
- *Reference*: the scenario that its ratios, its verdict and its reading gap are taken against.
- For MSM, "you" have no unnamed ongoing partners in any scenario with a partnership except `couple_yours_2_casual`, and casual ones (`place`) in family 0.
- *Outside partnerships of someone in a couple* (heterosexual people and WSW): each has as many encounters as a new partnership of someone who is dating with five new partners a year (about 13 on average), or with the person's own count if that is more than five. The population's own figure would give someone with one new partner a year 53 encounters with that partner. For a person in a couple that would be a second relationship beside the couple's 86 encounters a year, and no survey measures the outside partners of people in couples. Input 20 varies this. Among MSM a new partnership is one encounter in every case.
- *Fewer than one outside partner a year* (the 0.5 of input 3): the rate is that at one partner a year, times the number. Someone with one outside partner every two years has, in half of years, the year of someone with one.

| Family | Name | Places | You | Named people | Partnerships | Group | Measure | Reference |
|---|---|---|---|---|---|---|---|---|
| 0 | `dating_2` | all | 2; `place`; unnamed ongoing partners: `place` | none | none | n/a | main | `dating_5` |
| 0 | `dating_5` | all | 5; `place`; unnamed ongoing partners: `place` | none | none | n/a | main | none: it is the reference |
| 0 | `dating_15` | all | 15; `place`; unnamed ongoing partners: `place` | none | none | n/a | main | `dating_5` |
| 1 | `couple_exclusive` | all | 0; `place` | partner: 0; `place` | you–partner: `place`, none, 10 y | closed | main | `dating_5` |
| 1 | `couple_yours_1` | all | 1; `place` | partner: 0; `place` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_yours_2` | all | 2; `place` | partner: 0; `place` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_yours_5` | all | 5; `place` | partner: 0; `place` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_yours_2_casual` | `msm` | 2; `place`; unnamed ongoing partners: casual | partner: 0; `place` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_theirs_known_1` | all | 0; `place` | partner: 1; `tests_quarterly` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_theirs_known_2` | all | 0; `place` | partner: 2; `tests_quarterly` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_theirs_known_5` | all | 0; `place` | partner: 5; `tests_quarterly` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_theirs_affair_2` | all | 0; `place` | partner: 2; `affair` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 1 | `couple_both_known_2` | all | 2; `place` | partner: 2; `tests_quarterly` | you–partner: `place`, none, 10 y | open | main | `dating_5` |
| 2 | `group_closed_untested` | all | 0; `place` | a, b: each 0 (before: 5); `tests_none` | you–a, you–b: `ongoing`, none, new | closed | `infections` | `dating_5` |
| 2 | `group_closed_tested` | all | 0; `place` | a, b: each 0 (before: 5); `tests_none` | you–a, you–b: `ongoing`, none, new | closed; tested on joining | `infections` | `dating_5` |
| 2 | `group_open_1hop` | all | 0; `tests_none` | a: 5; `tests_none` | you–a: `ongoing`, none, 2 y | open | main | `dating_5` |
| 2 | `group_open_2hop` | all | 0; `tests_none` | a: 0; a2: 5; both `tests_none` | you–a, a–a2: `ongoing`, none, 2 y | open | main | `dating_5` |
| 2 | `group_open_3hop` | all | 0; `tests_none` | a: 0; a2: 0; a3: 5; all `tests_none` | you–a, a–a2, a2–a3: `ongoing`, none, 2 y | open | main | `dating_5` |
| 2 | `group_two_open` | all | 0; `tests_none` | a, b: each 5; `tests_none` | you–a, you–b: `ongoing`, none, 2 y | open | main | `dating_5` |
| 2 | `group_three_open` | all | 0; `tests_none` | a, b, c: each 5; `tests_none` | you–a, you–b, you–c: `ongoing`, none, 2 y | open | main | `dating_5` |
| 2 | `group_two_open_tests` | all | 0; `tests_quarterly` | a, b: each 5; `tests_quarterly` | you–a, you–b: `ongoing`, none, 2 y | open | main | `group_two_open` |
| 2 | `group_two_open_tests_tell` | all | 0; `tests_quarterly` | a, b: each 5; `tests_quarterly` | you–a, you–b: `ongoing`, none, 2 y | open; **people tell** | main | `group_two_open` |
| 2 | `group_two_open_tests_doxy` | all | 0; `tests_quarterly_doxy` | a, b: each 5; `tests_quarterly_doxy` | you–a, you–b: `ongoing`, none, 2 y | open | main | `group_two_open` |
| 2 | `newpartner_has_partner` | all | 0; `place` | b: 0; `tests_none`. c: 2; `tests_none` | you–b: `ongoing`, none, new. b–c: `place`, none, 10 y | open | main | `dating_5` |
| 3 | `status_unknown` | all | 0; `place` | partner: 0; `tests_none`; no status | you–partner: `place`, none, 2 y | closed | `infections_hsv2` | `dating_5` |
| 3 | `status_hsv2` | all | 0; `place` | partner: 0; `tests_none`; herpes, therapy not stated | you–partner: `place`, none, 2 y | closed | `infections_hsv2` | `status_unknown` |
| 3 | `status_hsv2_suppressive` | not WSW | 0; `place` | partner: 0; `tests_none`; herpes, on suppressive therapy | you–partner: `place`, none, 2 y | closed | `infections_hsv2` | `status_unknown` |
| 3 | `status_hsv2_condoms` | not WSW | 0; `place` | partner: 0; `tests_none`; herpes, therapy not stated | you–partner: `place`, condoms on half of acts (0.5), 2 y | closed | `infections_hsv2` | `status_unknown` |
| 3 | `status_hsv2_suppressive_condoms` | not WSW | 0; `place` | partner: 0; `tests_none`; herpes, on suppressive therapy | you–partner: `place`, condoms on half of acts (0.5), 2 y | closed | `infections_hsv2` | `status_unknown` |
| 3 | `status_hiv_unknown` | not WSW | 0; `prep_off` | partner: 0; `prep_off`; no status | you–partner: `place`, none, 2 y | closed | `infections_hiv` | `dating_5` |
| 3 | `status_hiv_suppressed` | not WSW | 0; `prep_off` | partner: 0; `prep_off`; HIV, suppressed | you–partner: `place`, none, 2 y | closed | `infections_hiv` | `status_hiv_unknown` |
| 3 | `status_hiv_on_treatment` | not WSW | 0; `prep_off` | partner: 0; `prep_off`; HIV, on treatment | you–partner: `place`, none, 2 y | closed | `infections_hiv` | `status_hiv_unknown` |
| 3 | `status_hiv_on_treatment_prep` | not WSW | 0; `prep_typical` | partner: 0; `prep_off`; HIV, on treatment | you–partner: `place`, none, 2 y | closed | `infections_hiv` | `status_hiv_unknown` |
| 3 | `newpartner_untested` | all | 0; `place` | partner: 5; `tests_none` | you–partner: `ongoing`, none, new | open | main | `dating_5` |
| 3 | `newpartner_tested_0` | all | 0; `place` | partner: 5; `tests_none`; tested negative 0 days ago | you–partner: `ongoing`, none, new | open | main | `newpartner_untested` |
| 3 | `newpartner_tested_7` | all | 0; `place` | partner: 5; `tests_none`; tested negative 7 days ago | you–partner: `ongoing`, none, new | open | main | `newpartner_untested` |
| 3 | `newpartner_tested_90` | all | 0; `place` | partner: 5; `tests_none`; tested negative 90 days ago | you–partner: `ongoing`, none, new | open | main | `newpartner_untested` |
| 3 | `newpartner_tested_365` | all | 0; `place` | partner: 5; `tests_none`; tested negative 365 days ago | you–partner: `ongoing`, none, new | open | main | `newpartner_untested` |
| 4 | `newcouple_untested` | all | 0; `place` | partner: 0 (before: 5); `tests_none` | you–partner: `place`, none, new | closed | `infections` | `dating_5` |
| 4 | `newcouple_tested` | all | 0; `place` | partner: 0 (before: 5); `tests_none` | you–partner: `place`, none, new | closed; tested on joining | `infections` | `newcouple_untested` |
| 4 | `couple_years` | all | 0; `place` | partner: 0 (before: 5); `tests_none` | you–partner: `place`, none, 2 y | closed | `infections` | `newcouple_untested` |
| 4 | `couple_long` | all | 0; `place` | partner: 0 (before: 5); `tests_none` | you–partner: `place`, none, 10 y | closed | `infections` | `newcouple_untested` |

What the choices are, and why:

- **The partner in a couple keeps the place's routine** in `couple_exclusive` and the `couple_yours` scenarios, which are not about the partner's routine. Where the scenario is about it, the partner has a named routine (`tests_quarterly` or `affair`).
- **"Known" and "affair".** In the `couple_theirs_known` scenarios the partner's outside partners are known about: the partner uses condoms with them as people do and tests every quarter. In `couple_theirs_affair_2` they are hidden: the partner uses no condoms with them and, outside MSM, has no routine tests. What each word stands for is a choice, not a measurement.
- **A past is stated only where the scenario is about it.** The new-couple and closed-group scenarios say "five partners a year until now", so nothing is worked backwards there. Everyone else has an unstated past, taken to be like their present. So `couple_exclusive` (a past like the present: no other partners) and `couple_long` (five a year until ten years ago) are different couples.
- **The same couples with nothing known.** `status_unknown` is the couple of `status_hsv2` with nothing known, and `status_hiv_unknown` is the couple of the HIV scenarios with nothing known. They are the references for the status scenarios: "against the same couple with a partner of unknown status". What therapy or condoms do, given a partner known to be positive, is read from the paired comparison between the status scenarios, not from a second reference.
- **HIV statuses are not shown for WSW**: the studies of partners on treatment are of male couples and heterosexual couples. The partner with HIV is at `prep_off`, since a person with HIV does not take PrEP. You are at `prep_off` in every place, MSM included, so that `status_hiv_on_treatment_prep` shows your PrEP against none.
- **The herpes therapy and condom scenarios are not shown for WSW**: therapy rests on one trial in heterosexual couples, and no WSW scenario has barriers (the owner's decision). `status_unknown` and `status_hsv2` are in all four places.
- **A new partner's test is a single test.** The partner in the `newpartner` scenarios has no routine testing, so the only thing that varies along the series is the date of the negative test. Sex is at the `ongoing` figure, as in the family 2 groups: this is a new ongoing partner and not a couple.
- **In the open `group` scenarios everyone, you included, is at the stated testing level**, because the comparison is the whole group's routine. You have no outside partners there, so your own routine changes your headline in one case only: under `tests_quarterly_doxy`, your doxyPEP protects you against what your partners bring. In the closed groups and in `newpartner_has_partner` you keep the place's routine.
- **An MSM man in a couple has no unnamed casual partners unless the scenario says so**, while the reference man has them. Every MSM couple ratio includes that difference; `couple_yours_2_casual` shows it.
- **The couple scenarios have 1, 2 and 5 outside partners a year.** At one or more, the rule for fewer than one partner a year is not used. Only the partner has an affair scenario (`couple_theirs_affair_2`); there is none for your own outside partners.

### Which inputs a tool would offer

A later step, not yet approved, is a public tool in which a person describes their own situation. This part sets out how to find which inputs such a tool would offer. The owner decides.

**The owner's rule:** an input stays if moving it across its plausible range changes the paired ratio by more than the 90% interval on that ratio, in at least one population; otherwise it is fixed or coarsened. What follows makes that rule computable. Applying the rule to an input is called judging it.

For an input with a set of levels, one **base scenario** *S* (never the reference itself) with its reference *Ref*, one measure *M*, and a place *p*:

```text
F  = the largest, over pairs of levels (a, b), of  exp(| ln median_d( M_d(S at level a) / M_d(S at level b) ) |)      network calculation
W  = 95th percentile ÷ 5th percentile, over draws, of  r_d = M_d(S) / M_d(Ref),  with S as it is written              network calculation
D  = exp(| ln median_d( r_d(network, like for like) / r_d(simple) ) |)
T  = the larger of W and D
```

- **F** is the effect of the input: the largest factor by which the measure changes between any two of its levels.
- **W** is the width of the 90% interval on the scenario's ratio to its reference: its upper end divided by its lower end.
- **D** is the gap between the two calculations for that same ratio, taken draw by draw (the median of the ratio of the two ratios, not a ratio of two medians). It compares like with like, as the verdict does: for MSM the network ratio in D is against the reference man without his casual partners.
- **T** is the threshold: the larger of W and D.

| The input | Under the owner's rule | Under T |
|---|---|---|
| stays | if F > W | if F > T |
| has two levels: its first and its last | if √W < F ≤ W | if √T < F ≤ T |
| is fixed, at the scenario's own value (whether or not that is one of the levels) | otherwise | otherwise |

The levels of an input have an order: the order in which the inputs table lists them, which is also their order in the block below it. Where a level exists only in some places, the order in a place is that of the levels it has.

Among the levels of an input that stays, a level is merged with the one before it when the factor between the two, computed as F is for that pair, is below √W (or √T). Merging runs down the list. So a run of levels that each differ little from the next becomes one level, even if its first and last differ by more than √W.

√W is half the width of the interval on a log scale. The square root is Claude's choice of where "coarsened" ends and "fixed" begins in the owner's rule.

**Both outcomes are shown side by side**: the owner's rule as written, and the stricter one with T. The owner chooses between them. T is never less than D, for this reason. W reflects only the spread of the parameters, and it is narrow whenever a scenario and its reference share their inputs. An input could then "stay" on an effect smaller than the gap between the network and the simple calculation. The figure that plots F against W and T for every input also has a line at a factor of two. The line is there for the reader and is part of neither rule.

The rest of the rule:

- **One measure and one base scenario for each input, declared here.** Where one question is asked of two base scenarios it is two inputs (13a and 13b, for example), each with its own scenario and measure: condoms in a couple against a risk from outside, and condoms with a partner who has herpes, are different questions.
- **The measure is a count of infections**, the main count unless the table says otherwise. The exceptions are the three inputs judged on days infected.
- **Telling, and your own testing, are judged on days infected** (`days_infected_ex_trich`). The reach reading cannot judge them: it does not depend on your own testing at all, and in a pair it does not depend on telling. Infections per year cannot judge testing either. They go up when you test more often, because you spend more of the year uninfected and able to catch something. Infections per year stay an output, and a column in the appendix.
- **Test dates exist only in the simulation.** The model has testing as a rate, with no dates, so this input is judged in the simulation that checks the model. Its F is the ratio, between two test schedules, of your simulated days infected a year. The simulation is run 20 times for each schedule, each time with the same random events under every schedule, so that the schedules differ only in their dates. The 20 is a round figure. The input is judged only if the difference is larger than chance between runs would give: the log of the ratio must be more than twice its standard error across the 20 runs, the usual 95% bar. Otherwise the input is reported as "not resolved" and treated as fixed.
- **A level at which the measure is exactly zero in every draw** makes the effect infinite. The input stays on that ground alone, and F for coarsening is computed among the levels that are not zero.
- **Draws left out.** Draws in which a ratio is not finite are left out. If fewer than 90% of draws are left for W or for D, the input is reported as "not judged", and does not count as fixed or as staying. The column for the owner's rule, which needs only W, is still filled in.
- **Direction.** If the two calculations move in opposite directions between the input's first and last levels, each beyond the 1.1 band of the verdict rule, the input is listed as "cannot say" and is not offered: a tool cannot show a control whose direction the model does not know.
- **By place.** Every statistic is computed for each place separately. The owner's rule says "population"; here that is a place. A tool would offer the input in the places where it stays (for heterosexual people, if it stays for women or for men). "In at least one population" then says whether the input is in the tool at all.
- **Levels.** F compares the levels with each other and does not use the scenario as written; where the scenario's own value is one of the levels it is in bold below. No two levels of an input may be the same description in any place, and any two levels whose measure comes out equal in every draw are named in the table of results.
- **Number of draws.** The statistics use the notebooks' 4,000 draws. If that makes the results notebook take more than 10 minutes or the appendix more than 20, they use 1,000, and the table's caption says so. The choice is made on run time alone.
- **The reading gap E** (above) is compared with the same T.

Not inputs, because they are choices of the model and not things a person knows: the rule for fewer than one partner a year, the rate at which a lasting infection stops counting (ρ), working backwards what a person carried on joining, κ, γ, which body sites a person's tests cover, and the reading of risk. They are variants in the appendix. A test date for a partner of some years is not an input: the model has no defined way to apply one (see "How to read the table").

**The inputs.** In the last column, "stays" means the input is expected to stay. "Open" means it is not known whether it will stay; any direction expected is given after it. Rows that share a number (10a and 10b) ask one question of two base scenarios or in several ways, and each row is one input for the rule.

| # | Input (name in the block below) | Levels, in order (the scenario's own in bold) | Base scenario | Measure | Expected |
|---|---|---|---|---|---|
| 1 | Your new partners a year, dating (`your_partners_dating`) | 1, **2**, 5, 15 | `dating_2` | main count | stays |
| 2 | Your outside partners a year, in a couple (`your_outside_partners`) | 0, 1, **2**, 5 | `couple_yours_2` | main count | stays |
| 3 | Your partner's outside partners a year (`partner_outside_partners`) | 0, 0.5, 1, **2**, 5, 15 | `couple_theirs_known_2` | main count | stays |
| 4 | Closed against open (`closed_or_open`) | closed, **open**. At the closed level partner a has had no outside partners since joining two years ago, and five a year before that | `group_open_1hop` | main count | stays. The closed level is not zero on the main count: HSV-2, HIV and hepatitis B carried from before remain |
| 5 | How long together (`time_together`) | **new**, 2 years, 10 years | `newcouple_untested` | `infections` | stays |
| 6 | Partner tested negative, days ago (`partner_test_days_ago`) | 0, 7, 90, 365, **never**. The four dates are today, a week, a quarter and a year ago | `newpartner_untested` | main count | stays |
| 7 | Tested on joining (`tested_on_joining`) | **no**, yes | `group_closed_untested` | `infections` | stays |
| 8 | Known HSV-2 (`known_hsv2`) | unknown (no status, which is `status_unknown`), **positive with therapy not stated**, on suppressive therapy (this level not for WSW) | `status_hsv2` | `infections_hsv2` | stays |
| 9 | Known HIV, not WSW (`known_hiv`) | unknown (no status, which is `status_hiv_unknown`), suppressed, **on treatment**, untreated | `status_hiv_on_treatment` | `infections_hiv` | stays |
| 10a | Your PrEP, with a partner who has HIV, not WSW (`your_prep_known_hiv`) | **`prep_off`**, `prep_typical`, `prep_high`. The three are the same parts in every place | `status_hiv_on_treatment` | `infections_hiv` | stays for HIV; whether typical and high adherence differ is open |
| 10b | Your PrEP, dating (`your_prep_dating`) | `prep_off`, `prep_typical`, `prep_high`, on you. None of these is the scenario's own: `dating_2` has you at the place's routine. For MSM `prep_off` is the level without PrEP | `dating_2` | main count | as 10a: one expectation was written for both |
| 11a | Your doxyPEP (`your_doxypep`) | `doxy_off`, `doxy_on`, on you | `dating_2` | main count | stays; the effect is on chlamydia, gonorrhea and syphilis |
| 11b | Your vaccines (`your_vaccines`) | `tests_none`, `vaccinated`, on you | `dating_2` | `infections` | stays; the effect is on hepatitis B and HPV |
| 12 | Your act profile, MSM only (`your_act_profile`) | Receptive, versatile or insertive anal sex. At every level you have no condoms, oral PrEP and tests every 91 days (`outside_bare`), which for MSM is the place's routine written out part by part: the model accepts an act profile only with a routine written that way. The scenario as written has the place's routine with its own act profile, so it is none of the three levels; versatile is the nearest | `dating_2` | main count | stays |
| 13a | Condoms in the named partnership, against a risk from outside, not WSW (`condoms_in_partnership`) | **none**, half of acts, always | `couple_theirs_known_2` | main count | open |
| 13b | Condoms with a partner who has herpes, not WSW (`condoms_with_known_hsv2`) | **none**, half of acts, always | `status_hsv2` | `infections_hsv2` | open |
| 14a | Your condoms with outside partners, not WSW (`your_condoms_outside`) | `outside_bare`, `tests_quarterly`, `outside_always`, on you. Not WSW: sex between women in the model has nothing for a condom to act on, so the three levels would give the same numbers | `couple_yours_2` | main count | open |
| 14b | Your partner's condoms with outside partners, not WSW (`partner_condoms_outside`) | `outside_bare`, **`tests_quarterly`**, `outside_always`, on the partner. Not WSW, as 14a | `couple_theirs_known_2` | main count | open |
| 15 | A partner's routine testing (`partner_testing`) | `tests_none`, `tests_yearly`, **`tests_quarterly`** | `couple_theirs_known_2` | main count | open |
| 16a | A partner's doxyPEP (`partner_doxypep`) | `doxy_off`, `doxy_on` | `couple_theirs_known_2` | main count | open |
| 16b | A partner's PrEP (`partner_prep`) | `prep_off`, `prep_typical` | `couple_theirs_known_2` | `infections_hiv` | open |
| 17 | Telling and treating together (`telling`) | **off**, on | `group_two_open_tests` | days infected (`days_infected_ex_trich`) | open; expected to lower infections per year (no expectation was written for days infected) |
| 18 | Number of ongoing partners (`ongoing_partners`) | 1, **2**, 3: the groups of `group_open_1hop`, `group_two_open` and `group_three_open` | `group_two_open` | main count | open |
| 19 | How far out the outside partners are (`hops`) | **1**, 2 or 3 steps away from you, along one line of partners: the groups of `group_open_1hop`, `group_open_2hop` and `group_open_3hop` | `group_open_1hop` | main count | the third step is expected to merge with the second |
| 20 | Sex with each outside partner, heterosexual people and WSW (`outside_encounters`) | Encounters in each outside partnership of the person in the couple: as for someone dating with the person's own partner count; **as for someone dating with five new partners a year**; as for someone dating with fifteen. This is a setting of the calculation, not an edit to the scenario | `couple_theirs_known_2` | `infections` | open |
| 21a | Sex a year in the partnership, against a risk from outside (`partnership_encounters`) | 20, 50, **the place's**, 150 times a year. The three numbers are round figures | `couple_theirs_known_2` | main count | fixed for curable infections (risk levels off); may stay for HSV-2 and HIV |
| 21b | Sex a year with a partner who has herpes (`partnership_encounters_known_hsv2`) | 20, 50, **the place's**, 150 times a year | `status_hsv2` | `infections_hsv2` | may stay |
| 22 | Your own testing interval (`your_testing`) | `tests_none`, `tests_yearly`, `tests_quarterly`, on you | `couple_theirs_known_2` | days infected (`days_infected_ex_trich`) | expected to lower days infected. No effect on the reach reading, which does not depend on your own testing |
| 23a | Who your new partners are: their partner count (`new_partners_class`), varied as the network notebook's section 2 varies it | **The usual mix**, then all your partners in one activity class, for each class of the population (MSM: 0–1, 2–4, 5–9, 10–19, 20–49, 50+ partners a year; heterosexual people and WSW: 0–1, 2, 3–4, 5–9, 10+) | `dating_2` | main count | stays |
| 23b | Who your new partners are: their routine (`new_partners_routine`), varied in the same way | **The usual mix**, then each behaviour their side has in 2026 (MSM: unscreened, annual, quarterly, quarterly with doxyPEP; heterosexual people and WSW: unscreened, annual) | `dating_2` | main count | open |
| 23c | Who your new partners are: their last negative test (`new_partners_test_days_ago`), varied in the same way | **None stated**, 365, 90, 30, 7 days ago | `dating_2` | main count | stays |
| 24 | Test dates, simulation only (`test_dates`) | Everyone tests on the same day (`together`); each person on their own random date (`staggered`); dates evenly spaced (`alternating`). The model has no test dates, so none of these is the scenario's own | `group_two_open_tests` | your simulated days infected a year | expected fixed, or not resolved |
| 25 | MSM: a named partner's unnamed ongoing partners (`partner_unnamed_ongoing`) | **none**, casual partners as the population has them | `couple_theirs_known_2` | main count | open |
| 26 | A partner's vaccination (`partner_vaccination`) | **that of a 25-year-old of 2026** (`tests_none`), `vaccinated` | `newcouple_untested` | `infections_hpv9v` | open |
| 27 | A new partner's partners a year until now (`partner_partners_before`) | 2, **5**, 15 | `newcouple_untested` | `infections` | stays |
| 28 | MSM: your own unnamed casual partners while in a couple (`your_unnamed_casual`) | **none**, casual (which is `couple_yours_2_casual`) | `couple_yours_2` | main count | open |

That is 36 inputs for the rule, under 28 numbers.

**The levels, in the form the scenario file will carry them.** The block below says the same as the table above, in the form the file `safer-dataset/data/scenarios.yaml` will hold, so that the levels are fixed here before any number exists. A test will check that the file matches it. The block's first line, `screening:`, is the name this part has in the file; it means the inputs to be judged, not tests for infections. The owner does not need to read the block. The notes on its format are for whoever writes the file.

Format notes:

- Each entry has the input's name, its base scenario, its measure, the places it is judged in where that is not all of the base scenario's, and what each level changes. Levels are in the order of the table above.
- A level can change the base scenario's description (`you`, `people`, `partnerships`, `group`), which is merged into it before it is evaluated in each place. A partnership is matched by the two people it is `between`; one that the base does not have is added. A field set to null goes back to "nothing stated", and a person set to null leaves the group along with their partnerships.
- A level can set `options`, a setting of the calculation. The one used is `couple_budget`: an outside partnership of someone in a couple gets as many encounters as a new partnership of someone with that many new partners a year, and null means as for someone dating with the person's own partner count.
- A level can set `sim`, a setting of the simulation (its test schedule).
- A level may carry `places:` when it exists only in some places. For `test_dates` the measure names the model's output whose simulated counterpart is used.

```yaml
screening:
  # 1
  - input: your_partners_dating
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      one:     {you: {partners: 1}}
      two:     {you: {partners: 2}}
      five:    {you: {partners: 5}}
      fifteen: {you: {partners: 15}}
  # 2
  - input: your_outside_partners
    base: couple_yours_2
    measure: infections_ex_hpv_trich
    levels:
      zero: {you: {partners: 0}}
      one:  {you: {partners: 1}}
      two:  {you: {partners: 2}}
      five: {you: {partners: 5}}
  # 3
  - input: partner_outside_partners
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    levels:
      zero:    {people: {partner: {partners: 0}}}
      half:    {people: {partner: {partners: 0.5}}}
      one:     {people: {partner: {partners: 1}}}
      two:     {people: {partner: {partners: 2}}}
      five:    {people: {partner: {partners: 5}}}
      fifteen: {people: {partner: {partners: 15}}}
  # 4
  - input: closed_or_open
    base: group_open_1hop
    measure: infections_ex_hpv_trich
    levels:
      closed: {group: {closed: true}}
      open:   {group: {closed: false}}
  # 5
  - input: time_together
    base: newcouple_untested
    measure: infections
    levels:
      new:   {partnerships: [{between: [you, partner], together: new}]}
      years: {partnerships: [{between: [you, partner], together: years}]}
      long:  {partnerships: [{between: [you, partner], together: long}]}
  # 6
  - input: partner_test_days_ago
    base: newpartner_untested
    measure: infections_ex_hpv_trich
    levels:
      days_0:   {people: {partner: {status: {tested_days_ago: 0}}}}
      days_7:   {people: {partner: {status: {tested_days_ago: 7}}}}
      days_90:  {people: {partner: {status: {tested_days_ago: 90}}}}
      days_365: {people: {partner: {status: {tested_days_ago: 365}}}}
      never:    {people: {partner: {status: {tested_days_ago: null}}}}
  # 7
  - input: tested_on_joining
    base: group_closed_untested
    measure: infections
    levels:
      not_tested: {group: {tested_on_joining: false}}
      tested:     {group: {tested_on_joining: true}}
  # 8
  - input: known_hsv2
    base: status_hsv2
    measure: infections_hsv2
    levels:
      unknown:     {people: {partner: {status: {hsv2: null}}}}
      positive:    {people: {partner: {status: {hsv2: positive}}}}
      suppressive: {places: [msm, het_women, het_men], people: {partner: {status: {hsv2: positive_suppressive}}}}
  # 9
  - input: known_hiv
    base: status_hiv_on_treatment
    measure: infections_hiv
    levels:
      unknown:      {people: {partner: {status: {hiv: null}}}}
      suppressed:   {people: {partner: {status: {hiv: suppressed}}}}
      on_treatment: {people: {partner: {status: {hiv: on_treatment}}}}
      untreated:    {people: {partner: {status: {hiv: untreated}}}}
  # 10, two inputs
  - input: your_prep_known_hiv
    base: status_hiv_on_treatment
    measure: infections_hiv
    levels:
      prep_off:     {you: {routine: prep_off}}
      prep_typical: {you: {routine: prep_typical}}
      prep_high:    {you: {routine: prep_high}}
  - input: your_prep_dating
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      prep_off:     {you: {routine: prep_off}}
      prep_typical: {you: {routine: prep_typical}}
      prep_high:    {you: {routine: prep_high}}
  # 11, two inputs
  - input: your_doxypep
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      doxy_off: {you: {routine: doxy_off}}
      doxy_on:  {you: {routine: doxy_on}}
  - input: your_vaccines
    base: dating_2
    measure: infections
    levels:
      cohort:     {you: {routine: tests_none}}
      vaccinated: {you: {routine: vaccinated}}
  # 12
  - input: your_act_profile
    base: dating_2
    measure: infections_ex_hpv_trich
    places: [msm]
    levels:
      receptive_anal: {you: {routine: outside_bare, profile: receptive_anal}}
      versatile_anal: {you: {routine: outside_bare, profile: versatile_anal}}
      insertive_anal: {you: {routine: outside_bare, profile: insertive_anal}}
  # 13, two inputs
  - input: condoms_in_partnership
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    places: [msm, het_women, het_men]
    levels:
      no_condoms: {partnerships: [{between: [you, partner], condoms: none}]}
      half:       {partnerships: [{between: [you, partner], condoms: 0.5}]}
      always:     {partnerships: [{between: [you, partner], condoms: always}]}
  - input: condoms_with_known_hsv2
    base: status_hsv2
    measure: infections_hsv2
    places: [msm, het_women, het_men]
    levels:
      no_condoms: {partnerships: [{between: [you, partner], condoms: none}]}
      half:       {partnerships: [{between: [you, partner], condoms: 0.5}]}
      always:     {partnerships: [{between: [you, partner], condoms: always}]}
  # 14, two inputs
  - input: your_condoms_outside
    base: couple_yours_2
    measure: infections_ex_hpv_trich
    places: [msm, het_women, het_men]
    levels:
      outside_bare:    {you: {routine: outside_bare}}
      tests_quarterly: {you: {routine: tests_quarterly}}
      outside_always:  {you: {routine: outside_always}}
  - input: partner_condoms_outside
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    places: [msm, het_women, het_men]
    levels:
      outside_bare:    {people: {partner: {routine: outside_bare}}}
      tests_quarterly: {people: {partner: {routine: tests_quarterly}}}
      outside_always:  {people: {partner: {routine: outside_always}}}
  # 15
  - input: partner_testing
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    levels:
      none:      {people: {partner: {routine: tests_none}}}
      yearly:    {people: {partner: {routine: tests_yearly}}}
      quarterly: {people: {partner: {routine: tests_quarterly}}}
  # 16, two inputs
  - input: partner_doxypep
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    levels:
      doxy_off: {people: {partner: {routine: doxy_off}}}
      doxy_on:  {people: {partner: {routine: doxy_on}}}
  - input: partner_prep
    base: couple_theirs_known_2
    measure: infections_hiv
    levels:
      prep_off:     {people: {partner: {routine: prep_off}}}
      prep_typical: {people: {partner: {routine: prep_typical}}}
  # 17
  - input: telling
    base: group_two_open_tests
    measure: days_infected_ex_trich
    levels:
      no_telling: {group: {tell: false}}
      telling:    {group: {tell: true}}
  # 18
  - input: ongoing_partners
    base: group_two_open
    measure: infections_ex_hpv_trich
    levels:
      one:   {people: {b: null}}
      two:   {people: {b: {partners: 5, routine: tests_none}}}
      three: {people: {c: {partners: 5, routine: tests_none}},
              partnerships: [{between: [you, c], encounters: ongoing, condoms: none, together: years}]}
  # 19
  - input: hops
    base: group_open_1hop
    measure: infections_ex_hpv_trich
    levels:
      one:   {people: {a: {partners: 5}}}
      two:   {people: {a: {partners: 0}, a2: {partners: 5, routine: tests_none}},
              partnerships: [{between: [a, a2], encounters: ongoing, condoms: none, together: years}]}
      three: {people: {a: {partners: 0}, a2: {partners: 0, routine: tests_none}, a3: {partners: 5, routine: tests_none}},
              partnerships: [{between: [a, a2], encounters: ongoing, condoms: none, together: years},
                             {between: [a2, a3], encounters: ongoing, condoms: none, together: years}]}
  # 20
  - input: outside_encounters
    base: couple_theirs_known_2
    measure: infections
    places: [het_women, het_men, wsw]
    levels:
      as_dating: {options: {couple_budget: null}}
      five:      {options: {couple_budget: 5}}
      fifteen:   {options: {couple_budget: 15}}
  # 21, two inputs
  - input: partnership_encounters
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    levels:
      enc_20:  {partnerships: [{between: [you, partner], encounters: 20}]}
      enc_50:  {partnerships: [{between: [you, partner], encounters: 50}]}
      place:   {partnerships: [{between: [you, partner], encounters: place}]}
      enc_150: {partnerships: [{between: [you, partner], encounters: 150}]}
  - input: partnership_encounters_known_hsv2
    base: status_hsv2
    measure: infections_hsv2
    levels:
      enc_20:  {partnerships: [{between: [you, partner], encounters: 20}]}
      enc_50:  {partnerships: [{between: [you, partner], encounters: 50}]}
      place:   {partnerships: [{between: [you, partner], encounters: place}]}
      enc_150: {partnerships: [{between: [you, partner], encounters: 150}]}
  # 22
  - input: your_testing
    base: couple_theirs_known_2
    measure: days_infected_ex_trich
    levels:
      none:      {you: {routine: tests_none}}
      yearly:    {you: {routine: tests_yearly}}
      quarterly: {you: {routine: tests_quarterly}}
  # 23, three inputs
  - input: new_partners_class
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      usual_mix: {you: {who: {}}}
      p0_1:      {you: {who: {partner_class: p0_1}}}
      p2:        {places: [het_women, het_men, wsw], you: {who: {partner_class: p2}}}
      p2_4:      {places: [msm], you: {who: {partner_class: p2_4}}}
      p3_4:      {places: [het_women, het_men, wsw], you: {who: {partner_class: p3_4}}}
      p5_9:      {you: {who: {partner_class: p5_9}}}
      p10_19:    {places: [msm], you: {who: {partner_class: p10_19}}}
      p10plus:   {places: [het_women, het_men, wsw], you: {who: {partner_class: p10plus}}}
      p20_49:    {places: [msm], you: {who: {partner_class: p20_49}}}
      p50plus:   {places: [msm], you: {who: {partner_class: p50plus}}}
  - input: new_partners_routine
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      usual_mix:      {you: {who: {}}}
      unscreened:     {you: {who: {partner_behaviour: unscreened}}}
      annual:         {you: {who: {partner_behaviour: annual}}}
      quarterly:      {places: [msm], you: {who: {partner_behaviour: quarterly}}}
      quarterly_doxy: {places: [msm], you: {who: {partner_behaviour: quarterly_doxy}}}
  - input: new_partners_test_days_ago
    base: dating_2
    measure: infections_ex_hpv_trich
    levels:
      none_stated: {you: {who: {}}}
      days_365:    {you: {who: {days_since_test: 365}}}
      days_90:     {you: {who: {days_since_test: 90}}}
      days_30:     {you: {who: {days_since_test: 30}}}
      days_7:      {you: {who: {days_since_test: 7}}}
  # 24
  - input: test_dates
    base: group_two_open_tests
    measure: days_infected_ex_trich
    levels:
      together:    {sim: {tests: together}}
      staggered:   {sim: {tests: staggered}}
      alternating: {sim: {tests: alternating}}
  # 25
  - input: partner_unnamed_ongoing
    base: couple_theirs_known_2
    measure: infections_ex_hpv_trich
    places: [msm]
    levels:
      no_casual: {people: {partner: {ongoing: 0}}}
      casual:    {people: {partner: {ongoing: casual}}}
  # 26
  - input: partner_vaccination
    base: newcouple_untested
    measure: infections_hpv9v
    levels:
      cohort:     {people: {partner: {routine: tests_none}}}
      vaccinated: {people: {partner: {routine: vaccinated}}}
  # 27
  - input: partner_partners_before
    base: newcouple_untested
    measure: infections
    levels:
      two:     {people: {partner: {partners_before: 2}}}
      five:    {people: {partner: {partners_before: 5}}}
      fifteen: {people: {partner: {partners_before: 15}}}
  # 28
  - input: your_unnamed_casual
    base: couple_yours_2
    measure: infections_ex_hpv_trich
    places: [msm]
    levels:
      no_casual: {you: {ongoing: 0}}
      casual:    {you: {ongoing: casual}}
```

This part produces a list, by place and under both rules, of the inputs that stay, those kept at two levels, those that are fixed, those not resolved, those not judged, and those whose direction the model cannot say. The owner decides the tool's inputs from that list and the reading-gap findings.

### What is expected beforehand

The figures below come from arithmetic on made-up cases, done to check the formulas. None comes from the model, and none is a result.

**The reading gap, by how long an infection lasts.** The made-up case is a pair in which only the partner has outside partners. Each cell is the reach-reading probability divided by the first-passage probability. The range in a cell is over how readily the infection passes within the pair: from 1 to 12 expected transmissions over the length of one infection. The partner catches 0.01 infections a year from outside unless the cell says otherwise.

| How long an infection lasts | Reach ÷ first passage |
|---|---|
| 0.05 to 0.1 years (weeks: people who test often, infections with symptoms) | 0.96 to 0.99 |
| 0.3 years | 0.88 to 0.93 |
| 1 year | 0.68 to 0.82 (0.59 to 0.82 when the partner catches up to 0.3 infections a year from outside) |
| 1.35 years (untested chlamydia in women, the longest of the curable infections) | 0.61 to 0.79 |

- Over all cases tried the range is 0.51 to 0.99. The lowest is at the longest duration (1.35 years), the readiest transmission and a partner who catches 0.3 infections a year. So the two readings are expected to be close where partners test, and the reach reading to be 0.6 to 0.8 of first passage for untested infections that last a year or more. At a given duration the gap does not close as fewer infections come in.
- In a group of three or more with nobody testing, the gap is expected to be much larger: with every infection lasting a year, 0.24 to 0.36 for three people in a line and 0.10 to 0.16 for a tree of five people. It is far closer to 1 where people test. Testing and telling shorten the time an infection keeps passing between people, which is what the family 2 scenarios with testing and telling are for.
- For a new closed pair the two readings are expected to agree within 2%. For a new partner who has a long-term partner with outside partners (`newpartner_has_partner`) the reach reading is expected to be above first passage, 1.35 times in one made-up case.
- For HPV in an established couple the headline probability is expected to be about half the first-passage figure: 0.46 to 0.58 in one made-up couple of ten years, as the partner's rate of catching HPV outside goes from 0.05 to 0.5 a year.
- For HSV-2, HIV and hepatitis B the two readings are the same number, so E is 1 for scenarios measured on one of them.
- Part of the gap for chlamydia and gonorrhea is expected to be lumping, not reading: in one made-up case with gonorrhea-like sites, lumping alone raised the reach by a factor of 1.14 to 1.25. It does not shrink as infections get shorter.
- E is likely to exceed T on some couple scenarios with untested partners. Whether it does is not known until the scenarios are evaluated, and the rule then puts the choice of headline to the owner.

**What the first-passage reading cannot be used for.** It can fall when a risk to you rises. The reason is that it starts from your being uninfected today. If you are very likely to catch an infection from your partner, then you are uninfected today mostly when nobody in the group is infected. In one made-up line of three people, only the rate at which an infected partner passes the infection to you was raised: from 4 a year to 16 and then to 256 (at 4 a year the infection passes within three months on average). First passage moved from 0.29 to 0.25 to 0.18. So protection that acts on you alone (your doxyPEP, your PrEP) is never judged on the first-passage reading.

**Your own testing, and telling.** Testing yourself more often is expected to raise your infections per year and to lower your days infected. In a made-up pair, cutting how long your infections last from a year to three months raised infections per year from 0.33 to 0.48 while the share of the year infected fell from 33% to 12%. Telling works the other way: it clears the partner who would reinfect you, so it is expected to lower infections per year.

**The two calculations.** For a closed, established group they are expected to give the same number for every curable infection, since nothing comes in. Against the owner's reference man with his casual partners, D would be about 2.4 or more for every MSM scenario. His risk on the main count is 41% with his casual partners and 20% with one-time partners alone, which is about 2.4 times as a cumulative hazard (network notebook Table 1.1, as quoted in `docs/dev/results.md`). That is why the verdict and D compare like with like.

**The flags.** When a new partnership begins, the reach reading counts the infections the established part of the group already holds as if no two were present together. Where infections do coincide it is expected to overstate them, and the crowding index reports how often they do. In one made-up case with infections lasting about a year, the overstatement was 2% where the partner's partner catches 0.02 infections a year, 11% at 0.1 and 43% at 0.5. The share on joining is likely to be set to 0 for herpes in a partner of ten years who has outside partners. In one made-up case such a partner carries herpes with probability 0.17 where the population figure is 0.13. Neither has been checked against the solved populations.

**An exclusive couple of many years** is expected to have a small risk of the lasting infections, not zero: what is left is the chance that one of them has carried herpes, hepatitis B or HIV without knowing since before they met and has not yet passed it on. For curable infections, and for HPV once it has had time to clear, the figure is zero or close to it.

**The inputs.** The last column of the inputs table has what is expected of each.

Any later change to this section is recorded here as a change made after the numbers were seen.
