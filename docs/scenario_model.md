# The scenario model: how it works, its limitations, and open questions

The scenario model gives one person's risk of each infection over the coming year, from a described situation. The situation is a small group of people described one by one: you, your ongoing partners and their ongoing partners, at most six people. For each person it says how many partners they have outside the group and what they do about prevention. For each pair it says how often they have sex, whether they use condoms and how long they have been together. It can also say what is known about a partner's status. Partners outside the group come from the 2026 populations the [network model](network_model.md) has already solved, which this model does not change. Its results are comparisons between situations, never a personal percentage.

The limit of six keeps the arithmetic small: it follows every combination of who in the group is infected, and six people have 64 of them. No scenario below has more than four people.

**The notebooks are behind the model.** They were run before five changes. Three follow decisions of the project's owner: how many partners people have, what a couple starts with, and HIV that is suppressed (changes 6 to 8 under "Changes made after the numbers were seen"). Two are Claude's: what an older couple holds on the day you join it, and which year the days infected of a new group are for (changes 9 and 10). The scenario file and the code have the changes. The sections "How the model works" and "Limitations" describe the model with them. Every number in this document that comes from a notebook is from before them, and each section that has such numbers says so.

Seven of the 42 scenarios are not in the notebooks yet: those with a partner known to have herpes or HIV. The model evaluates them, and has done so in trial runs only. What the HIV ones should be compared with is still open (under "Decisions open with the project's owner"). Five of the 37 inputs a tool might ask about depend on them. The notebooks judge 31 inputs: they also lack the one added by change 6.

The results are in [scenarios.ipynb](../scenarios.ipynb), and the analysis behind them in [scenarios_appendix.ipynb](../scenarios_appendix.ipynb). Below, a table or figure with an A in its number is in the appendix, and one without is in the results notebook.

After the rules comes a second section fixed beforehand, on partners who tell each other about a positive test, which is not built yet. Then come six sections: how the model works, the decisions open with the project's owner, what was changed after numbers had been seen, how the results compare with the rules, the limitations, and the open questions.

The section "Rules fixed before the numbers" was written and committed before any scenario had been evaluated, so that the rules for reading the results could not be shaped by the results. When it was committed, the only code of this model that existed was the arithmetic for a group, which had been run on made-up rates and never on the solved populations. The commit that fixed these rules is the one that added this file (`git log --diff-filter=A -- docs/scenario_model.md`), on 26 December 2026. The notebooks were first executed on 27 December 2026. The commit that added them is found in the same way (`git log --diff-filter=A -- scenarios.ipynb`).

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

## Partners telling each other: fixed before the numbers

Written on 28 December 2026, before any of it was built. When people test positive they can tell their partners, who can then be tested or treated. Until now the model has had two versions of this: nobody tells, or everyone in the group is treated the same day. This section fixes what goes between them. **Nothing in this section has been built or evaluated yet.** The rest of this document describes the model without it.

What had been seen when it was written:

- the results of the two versions the model already has, for the group of `group_two_open_tests` (results notebook §3);
- some figures from tests of the code, for couples close to two of the studies in [scenario_tests.md](scenario_tests.md), which records them under its rule 2. They compared nobody telling with everyone being treated the same day. One of those couples is close to `couple_theirs_known_2` below, with two years together in place of ten. What was printed was how often both partners were infected and how many new infections would be counted, not days infected.

None of this was used to choose a value or a rule here. Telling makes one kind of comparison in those tests larger: couples in which the partner was treated, against couples in which the partner was not. Where a choice below moves that, this section says so.

A change to this section after a result has been seen is recorded at its end, with the reason.

### Whose decisions these are

The project's owner decided the following, on 27 December 2026 except where a date is given. The wording is Claude's summary of the decisions in `CLAUDE.md`.

- Partners tell each other about a positive test. Anyone who hears tells their other partners right away, before they have a result of their own. Each step can fail or be late.
- The immediate partners of someone treated are normally treated too.
- Pausing sex until treated or negative is the main case. Carrying on is shown as a variation.
- In the model's own scenarios, telling is a strategy to compare and not the default.
- It is built before the comparison with studies of couples, not after.
- In that comparison, a study's couples get the testing and telling to be expected of that study's population: what the paper reports, otherwise typical telling (28 December 2026).
- Trichomoniasis is told like any other infection. Couples in the studies are taken to have no routine test for it, apart from the study's own (28 December 2026).

Everything else in this section is Claude's, and the owner has not reviewed it: every value, the details of the process, the four settings, the scenarios, how delays and the pause are handled, and the expectations. The points where the owner may want something else are under "Decisions open with the project's owner".

### The words used

- **News** is the message that a certain person was diagnosed with a certain infection. Each diagnosis is one piece of news.
- **The diagnosed person** is the one it is about. **Direct partners** are those the diagnosed person tells. Anyone else who hears is told **at second hand**.
- **Being seen** is the visit at which someone who was told is treated or tested.
- A **main partner** here is a partnership whose encounters are written `place`, `main` or `established` in the scenario file: a couple. A **casual partner** is one written `ongoing` or `casual`: a named, ongoing partner who is not a main partner. A partnership can state `partner: main` or `partner: casual` instead. It has to if its encounters are a plain number and the setting is *poor* or *usual*.
- **The chances** below are drawn once for each of the model's draws.
- **The arithmetic** is the model's own calculation, which gives the results. **The simulation** follows the same group event by event and checks it. Only the simulation has dates.

### The process, step by step

This is the whole process, as the simulation has it. What the arithmetic leaves out comes after it.

**Who takes part**

1. Only you and the named people tell and are told. Outside partners and unnamed ongoing partners do neither. What they do is already in the network model's populations.
2. You are treated like everyone else: you tell, you pass news on, you go or don't go, you pause.
3. It covers the four curable infections: chlamydia, gonorrhea, syphilis and trichomoniasis. Herpes, hepatitis B, HPV and HIV are left out (HIV: see "Limits known beforehand").
4. Each infection is followed by itself. News of one infection brings no test or treatment for another.
5. A group that tells has done so since the day it began, not only in the coming year.

**A diagnosis**

6. A diagnosis comes from a routine test, from symptoms, or from a test taken because of news. It is treated on the day of the diagnosis. It clears what a diagnosis clears without telling: the body site, or the whole person in the variant that has it so.
7. Infections found at several body sites of one person on one day are one diagnosis, and one piece of news.

**Telling**

8. The diagnosed person tells each named partner with the chance *told* for that kind of partnership, independently for each partner. The messages arrive after the delay *diagnosis to telling*. The partners are those they have on the day the messages arrive.
9. Everyone who hears passes the news on at once to each of their own named partners, with the same chance *told*, before they have been seen or have a result. They do this whether or not they go to be seen.
10. So a piece of news goes round the group in steps, all on one day: first the direct partners, then those they tell, and so on. **What counts for each person is the first step at which they hear.** Hearing the same news again changes nothing and is not passed on again. The diagnosed person takes no notice of their own news coming back.
11. A partnership that has not begun carries no news. When one begins, neither side tells the other about earlier diagnoses. Past partners are not told.

**Going to be seen**

12. Everyone who hears goes to be seen with the chance *goes for care* of the partnership they heard it through. If several partners tell them at the same step, the highest of those chances counts. The visit is *told to seen* days later.
13. **A direct partner who is seen** is treated on the spot with the chance *treated at once*. That clears every body site. Otherwise they are tested, as in step 14.
14. **Someone told at second hand who is seen** is tested, at every body site the model has for the infection, whatever sites their routine tests cover. Each infected site is found with the sensitivity of the test for that site. The result comes *test to treatment* days later, and every site at which something was found is cleared that day, whatever has happened there since. A site at which nothing was found is left as it is.
15. A positive result is a new diagnosis. It is news of its own, and steps 7 to 14 start again. The exception is someone who has been diagnosed with the same infection since the test was taken: their partners have just been told, and the result starts nothing.
16. Someone who was treated on the spot was not diagnosed. They start no news. They have already passed on the news they heard.
17. **When things overlap.** A person has at most one visit to come. If they are told of another diagnosis before that visit, the visit stands and there is no second one. If either message came from the diagnosed person, they are seen as a direct partner. Being told while waiting for a result changes nothing for the person told. A routine test or symptoms can lead to a diagnosis in the meantime. It is treated and told as usual, and the visit or the result still comes.

**Sex in the meantime**

18. **The pause.** Someone who has been told and will go to be seen has no sex with any named partner from the message until they are treated or have a negative result. This stops passing the infection in both directions, in all of that person's named partnerships. It does not stop sex with outside partners. Three things follow, and each is a choice:
    - Someone who was told and will not go to be seen does not pause.
    - The diagnosed person does not pause by themselves. Between the diagnosis and the message the two go on as before.
    - Treatment works at once and protects against nothing afterwards. A person can be infected again the same day, by a partner who was not told, did not go, or did not pause.

    With the pause switched off, all sex goes on.

### What the arithmetic leaves out

The arithmetic has no dates. In it, a diagnosis changes who is infected at that moment, and nothing is still to come. So it has a shorter version of the process:

- **News, visits, tests and treatment all happen at the moment of the diagnosis.** There are no delays, and nothing to pause for.
- **An infection found because of news starts no further news.** The person is cleared at the sites where it was found. Each of the others is then left alone, treated or tested, which is at most 27 patterns in a group of four.
- **Each body site is diagnosed by itself**, so step 7 does not hold: two infected sites of one person give two pieces of news.
- **The reach reading** (the headline) has each person infected or not, without saying where. There, a test finds an infected person with the test's sensitivity averaged over their body sites, each counting by how likely the infection is to sit there. Those are the weights the reading already uses for how long an infection lasts. That reading also follows one infection at a time, so it understates what telling does to the headline.

Carrying dates would need several more states for each person: a message on its way, a visit to come, a result to come and the sites it will name. That is too much for the larger groups. So **delays and the pause stay in the simulation**, and what they do is measured there and printed beside the results, as set out under "What delays and the pause do".

### The values

Each has a lowest, a usual and a highest value. The five chances are drawn from a PERT distribution between them (a smooth hump with its peak at the usual value). Because the lowest is mostly further away than the highest, the middle of what is drawn lies below the usual value. The delays are not drawn: the simulation is run with all three at their usual values, at their lowest and at their highest. The values are given here and are not in the dataset yet: a test fails on a dataset row that no code reads, so the rows go in with the code.

| Input | Lowest | Usual | Highest | Middle of the draws | Grade | Where the usual value is from |
|---|---|---|---|---|---|---|
| **Told**, main partner | 0.50 | 0.85 | 0.95 | 0.82 | C | Five studies: 0.53, 0.73, 0.76, 0.87, 0.93, by the rule below |
| **Told**, casual partner who is named | 0.25 | 0.65 | 0.95 | 0.64 | C | The same five: 0.03, 0.25, 0.37, 0.93, 0.95, by the same rule |
| **Goes for care**, told by a main partner | 0.50 | 0.80 | 0.90 | 0.77 | B | Median of four: 0.74, 0.81, 0.82, 0.88 is 0.82 |
| **Goes for care**, told by a casual partner | 0.25 | 0.50 | 0.80 | 0.51 | C | Median of four: 0.37, 0.39, 0.62, 0.79 is 0.51 |
| **Treated at once**, direct partner who is seen | 0 | 0.90 | 1 | 0.80 | C | 0.87 to 0.91 in one clinic over 25 years; US guidelines; the owner's decision that this is normal |
| **Diagnosis to telling**, days | 0 | 2 | 14 | not drawn | X | Assumed |
| **Told to seen**, days | 1 | 3 | 7 | not drawn | C | Median and middle half of 2,182 visits to one clinic |
| **Test to treatment**, days | 5 | 7 | 8 | not drawn | B | Median and middle half for chlamydia in one clinic |

The grades are the dataset's: B is a good study or several that agree, C is weak or indirect, X is assumed. The chances are rounded to the nearest 0.05.

**Where each comes from.** *Read in full* means that the figure was checked in the paper for this section. *Abstract only* means that no open copy could be had.

- **Told: which studies count.** Those that give a figure for each partner, for main and casual partners apart, and that were read in full. There are five, and the same five serve both rows:

  | Study | Partners counted | Main | Casual |
  |---|---|---|---|
  | Lima, MSM (Braun 2018) | all who were not anonymous | 0.53 | 0.25 |
  | Bangkok, heterosexual men (Charoenwatanachokchai 2017) | all | 0.73 (274 of 376 wives and girlfriends) | 0.37 (76 of 204) |
  | Shenzhen, syphilis (Wang 2020) | all | 0.76 (488 of 641 spouses and regular partners) | 0.03 (37 of 1,108) |
  | Dutch clinics, MSM (van Aar 2012) | those who could be reached | 0.87 (34 of 39) | 0.93 (154 of 165) |
  | One UK service, chlamydia (McMahon 2025) | those who could be reached | 0.93 (96 of 103) | 0.95 (41 of 43 "occasional" partners) |

- **Told: the rule.** The median of all five is 0.76 for main and 0.37 for casual partners. The two that count only partners who could be reached average 0.90 and 0.94. A named partner can be reached, which speaks for the second pair. But in Lima only a quarter of the casual partners who were not anonymous were told, which speaks for the first. Nothing here decides between them, so **the usual value lies half way**: 0.83 and 0.66. The lowest value is Lima's in both rows, rounded, and the highest is the UK service's.
- **What to know about those five.** For casual partners the half-way value is a judgement: none of the five found anything near it. Shenzhen's 0.03 lies far below the lowest value, because most of those partners could not be contacted. In Bangkok "told" means that the patient was given a slip to pass on. In the Dutch clinics a health worker told 4 of the 34 regular and 12 of the 154 casual partners.
- **Goes for care.** The four studies are McMahon 2025 (71 of 96 established and 16 of 41 occasional partners told used a service; 60 and 13 were tested), Wang 2020 (tested: 202 of 246 spouses and 193 of 242 other regular partners, 81% together; 23 of 37 casual ones), van Aar 2012 (tested: 28 of the 34 regular and 57 of the 154 casual partners told; the paper prints the shares over all 39 and 165), and Estcourt 2022 (treated: 84% of established and 75% of occasional partners, divided by the 95% of all partners who were told, in the group with ordinary care). All read in full.
- **Many outcomes in those studies are not known.** McMahon and van Aar count them as not seen. Estcourt 2022 leaves them out: 46% of established and 66% of occasional partners. Counting those as not treated gives 0.48 and 0.27, and the two lowest values are those, rounded. For casual partners the four figures again fall in two pairs, two near 0.4 and two well above. Without Estcourt the median would be 0.39. A study in Peru found that about a third of all partners told went for care (Clark 2007, abstract only).
- **Treated at once.** The usual value is the practice of one clinic in Seattle, whose policy was to treat contacts on the day they came. Of 8,886 visits by people without symptoms who named a partner with chlamydia or gonorrhea, 88% ended in treatment without waiting for a result, and 87% to 91% in each five-year period from 1994 to 2018 (Rowlinson 2020, read in full). **The lowest value is 0, because other clinics don't do this.** In Amsterdam the rule was not to treat someone without symptoms before a result if a partner alone had told them, with no health worker involved. That held before and after the clinic changed its policy in 2020 (Teker 2026, read in full). That is the case this model describes. A Sydney clinic stopped in 2019 (Rasul 2023, abstract only).
- **Diagnosis to telling.** No study measured it. What there is bounds it from above, since a partner is told before being treated. The median from the patient's diagnosis to the partner's treatment was 0 days in a UK pilot (Estcourt 2015, read in full) and 3 days in an earlier study by the same group (Estcourt 2012, as quoted in Althaus 2014). Althaus 2014 also takes 14 days from a study in two London clinics (Brook 2011), whose abstract doesn't give the figure. The first two count only partners known to have been treated. 2 is a round figure, and the highest value is the 14.
- **Told to seen.** Sydney, 2,182 visits by people told by a partner: median 3 days, middle half 1 to 7 (Hall 2025, abstract only). Bangkok gives a median of 2.5 days, and 80% within 9. It is not used, because 26 of the 92 partners came together with the patient, so part of that time comes before telling and would be counted twice.
- **Test to treatment.** Amsterdam, people treated only on a positive result: median 7 days (5 to 8) for chlamydia and 6 (4 to 7) for gonorrhea (Teker 2026, read in full). Clinics that give results the same day would have less.

**Studies of couples that the model is tested on are not used here.** Five trials with some of the best figures on telling (Golden 2005, Kissinger 2006, Schillinger 2003, Schwebke 2010, Whittington 2001) are among the tests in [scenario_tests.md](scenario_tests.md). Its rule 8 keeps a study that a value rests on from being a test. The same goes for a paper that reports the same infection in the same participants, so Mohammed 2010, which includes the women of Kissinger 2006, is not used either. The first notes on the evidence had arrived at 2 days from diagnosis to telling by way of Schwebke 2010. It is kept as a round figure, and graded as assumed for that reason.

**What moves the comparison with those studies.** A choice that makes telling do more makes the model's contrast between treated and untreated partners larger. None of the following was made for its direction.

- *Smaller contrast:* the two lowest values for going for care are below those in the first notes on the evidence, made before this section (0.50 and 0.25 against 0.55 and 0.35), because the notes had misread a figure from the Bangkok study. The usual value for telling a casual partner is below theirs too (0.65 against 0.75), because Mohammed 2010 was taken out. That does not touch a couple.
- *Larger contrast:* the arithmetic has no delays. How that is allowed for in the studies is settled in [scenario_tests.md](scenario_tests.md) before any comparison.

**One more value, used in one variation only.** People may pass news on less often than they tell about their own diagnosis. No study measured it. The variation takes 0.45 for both kinds of partner. It is a guess with some arithmetic behind it: 85% of MSM asked in Seattle said they would tell their other partners (Kerani 2013, abstract only), and in Lima 51% of the partners whom people had said they would tell were told (Braun 2018). The product is 0.43.

### The four settings

| Setting | In the file | What it is |
|---|---|---|
| **None** | `tell: false` | Nobody tells. A diagnosis changes nothing for anyone else. This is the model as it is, and has to give the same numbers to the last digit. |
| **Poor** | `tell: poor` | Fixed values: told 0.50 (main) and 0.25 (casual), goes for care 0.50 and 0.25, nobody treated without a result; in the simulation, delays of 14, 7 and 8 days. Everything is at its worst at once, so this is a bound and not a description of anybody. |
| **Usual** | `tell: usual` | The values of the table, drawn; in the simulation, delays of 2, 3 and 7 days. |
| **Perfect** | `tell: true` | The version the model already has: a diagnosis of anyone treats everyone they are joined to, at every body site, the same day. It has to give the same numbers as today to the last digit, HIV included. |

- **What a diagnosis clears differs.** Under *perfect* it clears every body site of the diagnosed person too. Under the other three it clears the site where the infection was found, unless the variant "the whole person" is used. So part of the difference between *usual* and *perfect* is not telling. Both variants are therefore shown, and the second is the cleaner comparison of the settings.
- **What has to hold exactly**, as a check of the code. With every chance *told* at 0 the result is *none*. With every chance at 1, a test that misses nothing and the variant "the whole person", the result is *perfect*. In a couple the last holds whatever the test misses, since the partner is always a direct partner. In the simulation the news has random numbers of its own, so with nobody told a run is the same as today's.
- A scenario can change one thing about a setting by writing it out: `tell: {setting: usual, onward: 0.45}`. The keys are `setting`, `told` (one chance for every partnership), `onward` (the chance of passing news on, 0 for never) and `treated_at_once`. Delays and the pause are options of the simulation, not of the file.

**Variations**, each with one change from *usual*: news passed on with a chance of 0.45; news not passed on at all; nobody treated without a result; a diagnosis clears the whole person; casual partners given the values of main partners; and, in the simulation, no pause.

### The scenarios

Five groups, each under the four settings and in all four places. Two are in the scenario file already and three are new. All follow the file's conventions: `before` and `sees_others` are the numbers of partners in the file's `counts`, `ongoing` is about weekly, `years` is 2 and `long` is 10.

| Group | People and testing | Status |
|---|---|---|
| `group_two_open_tests` | You and two ongoing partners, who each have outside partners. All three test every three months. | In the file, with *none* and *perfect* |
| `group_two_open_yearly` | The same. All three test once a year. | New |
| `group_two_open_one_tests` | The same. Only the first of your two partners tests, every three months. | New |
| `group_open_3hop_tests` | A line of four: you, your partner, theirs, and a fourth person who has outside partners. All four test every three months. | New |
| `couple_theirs_known_2` | A couple of ten years. Your partner has two outside partners a year and tests every three months. You test as people in that place do: every three months for MSM, never otherwise. | In the file, with *none* |

The numbers of outside partners a year are those of `sees_others`: 5 for MSM, 2 for women with male partners, 3 for men with female partners, and 2 for WSW, each person having the number of their own kind. Everyone in the couple, and everyone with no outside partners, had the number `before` until they joined.

The three new groups, with nobody telling:

```yaml
scenarios:
  group_two_open_yearly:
    label: Two ongoing partners, each with {a.partners outside partner} a year; all three of you test once a year
    family: 2
    places: [msm, het_women, het_men, wsw]
    reference: group_two_open
    you: {partners: 0, partners_before: before, routine: tests_yearly}
    people:
      a: {partners: sees_others, partners_before: sees_others, routine: tests_yearly}
      b: {partners: sees_others, partners_before: sees_others, routine: tests_yearly}
    partnerships:
      - {between: [you, a], encounters: ongoing, condoms: none, together: years}
      - {between: [you, b], encounters: ongoing, condoms: none, together: years}
    group: {closed: false, tell: false}
    measure: infections_ex_hpv_trich

  group_two_open_one_tests:
    label: Two ongoing partners, each with {a.partners outside partner} a year; only one of the two tests, every three months
    family: 2
    places: [msm, het_women, het_men, wsw]
    reference: group_two_open
    you: {partners: 0, partners_before: before, routine: tests_none}
    people:
      a: {partners: sees_others, partners_before: sees_others, routine: tests_quarterly}
      b: {partners: sees_others, partners_before: sees_others, routine: tests_none}
    partnerships:
      - {between: [you, a], encounters: ongoing, condoms: none, together: years}
      - {between: [you, b], encounters: ongoing, condoms: none, together: years}
    group: {closed: false, tell: false}
    measure: infections_ex_hpv_trich

  group_open_3hop_tests:
    label: An ongoing partner whose other partner has a partner with {a3.partners outside partner} a year; all four of you test every three months
    family: 2
    places: [msm, het_women, het_men, wsw]
    reference: group_open_3hop
    you: {partners: 0, partners_before: before, routine: tests_quarterly}
    people:
      a: {partners: 0, partners_before: before, routine: tests_quarterly}
      a2: {partners: 0, partners_before: before, routine: tests_quarterly}
      a3: {partners: sees_others, partners_before: sees_others, routine: tests_quarterly}
    partnerships:
      - {between: [you, a], encounters: ongoing, condoms: none, together: years}
      - {between: [a, a2], encounters: ongoing, condoms: none, together: years}
      - {between: [a2, a3], encounters: ongoing, condoms: none, together: years}
    group: {closed: false, tell: false}
    measure: infections_ex_hpv_trich
```

**A version with telling is its group with four changes and nothing else:**

- the name ends in `_tell_poor`, `_tell_usual` or `_tell` (perfect);
- `tell` is `poor`, `usual` or `true`;
- the label ends in "; people tell their partners about a positive test, late and seldom", "; people tell their partners about a positive test, as people usually do", or "; a diagnosis of one treats everyone the same day";
- `reference` is the group without telling.

`group_two_open_tests_tell` is in the file already. It keeps its reference (`group_two_open`) and its label. The comparisons below pair it with `group_two_open_tests` all the same.

That is 17 new scenarios: 2 for the first group, 4 each for the next three, and 3 for the couple. The file goes from 42 scenarios to 59, and from 152 to 220 when each place is counted.

### What is compared, and how it is read

- **The main comparison** is days infected with chlamydia, gonorrhea or syphilis in the coming year: each setting against the same group with *none*, as a paired ratio with its 90% interval. Days with trichomoniasis are shown beside it by themselves. Days come first because telling mostly shortens infections. It prevents some, and those show in the next line.
- **Beside it:** the main count of the headline (any infection except HPV and trichomoniasis), and infections per year.
- **How far usual telling gets.** For each draw, (none − usual) ÷ (none − perfect) in days infected: the share of what perfect telling does that usual telling does. It is left out where perfect telling lowers the days by less than 10%, since the share then means nothing.
- **The verdict** follows the rule in "Rules fixed before the numbers", with its band of 1.1. "Lower" needs both calculations to have a median ratio below 0.91 and an interval that lies below 1. With a median below 0.91 in both but a wider interval it is "likely lower".
- **A verdict says little here; the size of the ratio is the result.** In the arithmetic telling can hardly do anything but shorten infections, so the interval is almost bound to exclude 1. And the two calculations share everything that happens inside the group, telling included, so their agreement is no evidence for it.
- **Everything is shown both ways a diagnosis can clear**, the site and the whole person. If a verdict differs between them, both are given.
- **The variations** go in the appendix, for `group_two_open_tests` and `couple_theirs_known_2`.
- **Four candidates for a tool's inputs** come from this, each judged on days infected from `group_two_open_tests_tell_usual`. *The chance that people tell* and *whether partners are treated at once* go through the existing input rule, at the lowest and highest values of the table. *How soon* and *whether people pause* exist only in the simulation. They are judged there as the fixed rules judge test dates, at the lowest and highest delays, and with the pause on and off.

### What delays and the pause do

This is measured in the simulation and printed beside the results. It decides nothing about the model.

1. **What is run.** The five groups in all four places, under *usual* and *poor*, for chlamydia, gonorrhea and syphilis. Each person has their own test dates. A diagnosis clears the site, as the model has it by default. The chances and the delays are at fixed values: for *usual* the usual ones, for *poor* the lowest chances and the highest delays. Each case is run in three ways, with the same random events, so that the runs differ only in what follows a diagnosis:
   - *short*: the process as the arithmetic has it;
   - *full*: the whole process, with delays and the pause;
   - *full, no pause*.
2. **What is measured.** **M** is *full* ÷ *short*, for two quantities: days infected, summed over the three infections, and the number of infections that reach you, summed in the same way. A second M is *full, no pause* ÷ *short*. Above 1, the arithmetic makes telling do too much.
3. **Which draw.** All other inputs are those of one draw: the middle one, when the draws are put in order of the days infected with the three infections in that group and place under *none*. For women with male partners and for MSM, *usual* is also run on the 10th and 90th draw in every hundred, and with all delays at their lowest and at their highest.
4. **How it is used.** The owner's main case has delays and a pause. So **the figure given for *usual* and *poor* is the arithmetic's ratio times M**, with the ratio without M and M itself beside it, and the M without a pause as the variation. The interval is multiplied by the same M. That is an approximation, since M comes from one draw. If M moves the ratio across an edge of the verdict's band (0.91 or 1.1), the verdict is given as "depends on how late people tell".
5. **Noise.** Each M is shown with its standard error. The runs are made long enough to bring it below 0.03, up to ten times the usual length. If that is not enough, the M is marked.

### What is expected beforehand

These come from reasoning and arithmetic on the values above. None has been evaluated. Each can turn out wrong, and the results will say which did. "Share" is the share of what perfect telling does (above). "Ratio" is days infected against *none*. Both are medians, from the arithmetic, before M. An expectation fails if any place it names falls outside.

1. **The order.** Days infected: none, then poor, then usual, then perfect, from most to fewest, in every group and place. With the variant "the whole person" this follows from the arithmetic, so there a failure means a mistake in the code.
2. **In the couple, usual telling gets a share of 0.45 to 0.8.** The chance that your partner's news leads to your being seen is about 0.62 in the middle of the draws. The band is for the variant "the whole person". With "the site" the share is lower among MSM, because perfect telling also clears the diagnosed person's other sites. Poor telling gets a share of 0.1 to 0.4: 0.50 × 0.50 is 0.25.
3. **In the groups of ongoing partners, usual telling gets a share of 0.2 to 0.55.** The same chance is about 0.31 for each partnership, and a partner who is missed this time may be reached the next. Poor telling gets less than 0.15: 0.25 × 0.25 is about 0.06.
4. **Telling matters more where people test once a year than every three months**: the ratio under *usual* is lower in `group_two_open_yearly` than in `group_two_open_tests`, in every place. With frequent tests a partner's infection would soon be found anyway. Against that, yearly tests give fewer diagnoses to tell about. If this second effect is the larger one, the expectation is wrong.
5. **Where only one of your partners tests, what helps you is that partner's news.** Perfect telling is expected to bring the ratio below 0.67, since it turns one person's tests into treatment for three. The share under usual telling is that of expectation 3.
6. **In the couple, the ratio under usual telling is lower outside MSM than for MSM**, because you never test there and nothing else ends your infection early.
7. **In the line of four, news from the far end seldom gets to you.** It has to be told three times to reach you, which happens about a quarter of the time (0.65³ is 0.27), and half of those told go. So passing news on, against telling direct partners only, is expected to change your days infected by a factor of less than 1.1. In a couple it changes nothing, since there is nobody to pass it to.
8. **The headline moves less than days infected.** In the couple, the part that comes from new infections does not change at all, to the last digit: it counts infections of your partner's that get to you, and one that has been diagnosed has ended in your partner whether or not you are told. Only what is left from before you met can change, and by a factor of less than 1.05. In groups of three or more the headline falls, by less than a quarter.
9. **Infections per year** can go either way. Treating you sooner leaves you open to a new infection sooner. Treating the partner who would reinfect you works against that. The second is expected to win, as the fixed rules expected for perfect telling: in the groups of three or more, the number under usual telling is 0.75 to 1 times that under *none*.
10. **M for days infected under usual telling is between 0.95 and 1.1 with the pause, and at most 1.2 without it.** The delays add up to 5 days for a partner treated at once and 12 for one who is tested, against infections that last for weeks to months in groups that test.
11. **Trichomoniasis falls less than chlamydia** in every group and place where the model has it, because only some of it is found and told. With the usual values about 47% of women's and 28% of men's infections would be found, among people who test often enough: 19% and 8% have symptoms, and routine tests look for it in 34% and 22%. If it falls as much as chlamydia, routine tests may be wrongly taken to look for it in everybody.

### Limits known beforehand

- **The values are what patients said**, mostly in clinics, and in part about partners who could be reached. People who agreed to be asked probably tell more often than others.
- **The studies come from places that differ in law, stigma and care**: the UK, the Netherlands, the US, Australia, China, Thailand and Peru. The same values are used in all four places of the model, and none was measured among women who have sex with women.
- **No study was found of telling in groups** in which several people have ongoing partners in common, or of news passed on before a result. Step 9 follows the owner's decision, and its chance is borrowed from telling about one's own diagnosis.
- **The chances are taken to be independent.** In life some people tell everyone and some tell nobody, and those who tell may be the ones whose partners go. What that would do has not been worked out.
- **One infection at a time.** A partner who is seen for chlamydia would often be tested for gonorrhea, syphilis and HIV as well. The model leaves that out, so telling does more in life than here.
- **HIV is left out of telling.** Someone diagnosed with HIV no longer passes it on in this model. So their news could lower your risk only by way of a third person, and in a couple not at all. The model also gives no figure for the time lived with undiagnosed HIV. Yet that is where the news matters most: an earlier diagnosis is worth a great deal to the person told, and people who hear may start PrEP. **Nothing here says that telling a partner about HIV does little.**
- **Treatment always works, and nobody waits after it.** Patients are asked to have no sex for a week. In a US study 89% of men and 90% of women with a new infection said they had no sex until they were treated, and 70% and 66% that they had none with an exposed partner until that partner was tested (Gallo 2016, read in full). This is why the pause is shown both on and off. Nobody measured whether the partner who was told paused.
- **Tests find an infection from its first day.** Real tests miss very recent ones. The model has no such window for these four infections, with or without telling. It matters more here, since news often comes soon after the infection.
- **Outside partners are never told**, and go on bringing in infections during a pause.
- **A partner kept secret is not described.** Everyone tells each of their named partners with the chance for that kind of partnership.
- **The limitation about your own long-term partner starting to see someone new** ("What the arithmetic simplifies") applies to *usual* and *poor* as well. The model should not be used for that case with any telling.
- **What the couples in the studies are given** is not settled here. It is written down study by study in [scenario_tests.md](scenario_tests.md) before any comparison: what the paper reports, then what was usual there and then, then the usual values above.

## How the model works

This describes the model as it stands. The [network model's document](network_model.md) describes the populations that outside partners come from. Terms defined in the section above keep their meaning. Except where a line says otherwise, each choice below is Claude's, and the project's owner has not reviewed it.

**The people and the partnerships**

- **The group.** You and up to five named people, joined by partnerships in any arrangement: a couple, a line, or one person with several partners. A partnership is described by how often the pair has sex in a year, whether they use condoms, and how long they have been together. Nobody's age, ethnicity or where they live enters, and only 2026 is modelled.
- **Partners who are not named.** Anyone in the group can also have outside partners, a stated number of new ones a year. MSM can have unnamed ongoing partners as well. Neither is followed one by one.
- **Someone who is dating** has no named partners. Their risk is then exactly the network model's figure for that person.
- **How many partners** depends on who the person is: a woman's male partner has the number that surveys find for men. The figures and where they come from are in the table under change 6.

**What each named person brings**

- **What they catch while you are together.** A named person catches infections from their outside partners at the rate the network model gives someone with their number of new partners and their prevention.
- **What they carried when they joined.** People have a past. On the day of their first partnership in the group, each person may carry an infection, you included. The chance of that is the share of people like them in the population who carry it. "People like them" had as many partners a year as the scenario gives this person before they joined and, as nearly as the population allows, the same testing. A recent negative test lowers the chance, for the infections that the test looks for.
- **A group is followed from the day it began.** The model starts with what people carried on joining, lets their outside partners bring in infections from then on, and works out where the group stands today. So a couple of two years that has never had outside partners may still hold some chlamydia from before they met. After ten years next to nothing is left.
- **What is left of it counts for you.** The headline has one more infection for it: the chance that something people brought is in one of them today and gets to you, given that you are uninfected today. An infection that you brought yourself and still have is not one you catch.
- **What an older partnership holds.** A new partner may come with a partner of ten years. What those two hold between them on the day you join is counted as well. For the curable infections the model follows them from the day they began, every body site of both, and adds the chance that anything they hold that day reaches you. For HPV and the lasting infections it works through their past (below).

**A partner whose status is known**

- **Someone known to have herpes or HIV** has it for certain, and has had it since before you met. The risk is for the coming year, if you have not been infected so far.
- **Herpes** is passed on as people in the population who know that they have it pass it on. With daily suppressive therapy it is passed on about half as readily, which rests on one trial. Condoms lower it in either case.
- **HIV that is suppressed** by treatment is not passed on. If there is no other source of HIV, your risk of it is zero. PrEP and condoms change nothing about that.
- **HIV that is untreated** is passed on at the rate the dataset gives for someone without treatment.
- **HIV on treatment, when it is not known whether it is suppressed,** is one of the two above. The chance that it is suppressed is the share of people on treatment who are: most likely 84%, and between 62% and 92%. The longer the two have been together without you being infected, the more likely it is that the virus is suppressed.
- **One case is refused.** Your partner's own partner can't have HIV that is untreated, or may not be suppressed, while your partner's status is not known (limitations, "Not modelled").

**How an infection in the group reaches you**

- **Passing it on.** In a named partnership, an infected person passes the infection on at a steady rate through the year. The rate comes from how often they have sex, what they do, and the chance of transmission each time, less what condoms, PrEP and doxyPEP prevent.
- **Ending.** An infection that can be cured ends when it clears by itself, when symptoms bring treatment, or when a test finds it.
- **Reach.** At each step between two people, one of two things happens first: the infection is passed on, or it ends. Suppose passing it on takes four months on average and the infection lasts a year on average. Then it is passed on three times in four. The reach of an infection is the chance that it gets to you by any route through the group. Where people tell each other, a diagnosis of anyone ends it in everyone at once.
- **Body sites.** An infection that enters keeps the site where it was caught until it is passed on. After that, each person it passes through is simply infected or not. How readily they pass it on, and how long it lasts, are averages over the sites where they could have it.
- **Your count.** The headline is a sum. Each infection expected to enter the group is counted by its reach. What is left of the infections people brought is added, and so are the infections expected from your own outside partners.

**Lasting infections and the history of a partnership**

- **Which ones.** Herpes (HSV-2 in the rules), HIV and hepatitis B stay for life in this model. HPV clears, but slowly. If a partner of ten years could have passed you one of these, they have probably done so already.
- **The past is worked through.** The model starts on the day each partnership began and follows the infection through the group until now. It then gives your risk in the coming year if the group has not infected you so far. Along the way HPV clears, and HIV stops being passed on once it is diagnosed.
- **What a partner carried at the start** is the share of people with their past who carry it, as for the curable infections. Every scenario states that past. For someone whose past is not stated, it is worked backwards from the share of people like them who carry it today, on the assumption that they have had the same number of outside partners all along (section "The flags").
- **Vaccines protect a person entirely or not at all**, which is the owner's decision. The model works through each combination of who among the named people is protected, and weighs each by how likely it is.

**Following the whole group at once: the joint chain**

- **What it follows.** Every body site of every person, you included, is infected or not. The model works out how the combination of infected sites changes over time. Two people reinfecting each other, and an infection going round a group, are included. This differs from the rules, which had each person infected or not. It is the first change under "Changes made after the numbers were seen".
- **What it gives.** It gives the first-passage reading, infections per year, days infected, and the crowding index behind the mark "several at once". (The rules call the marks flags.)
- **Which year.** For a couple or a group these are for the coming year, from where it stands today, whether it began years ago or begins today. Infections per year and days infected do not take you as uninfected today, so days infected include what is left of an infection you brought. For someone dating, with nobody named, infections per year, days infected and the crowding index are the network model's: those of an arrangement that has lasted for many years.
- **What a diagnosis clears.** A diagnosis clears the body site where the infection was found, as in the network model. Where people tell each other it clears everyone. The appendix shows the results if it cleared every site of the person (Tables A5.1 to A5.4).
- **Which infections.** The joint chain is used for the curable infections and HPV. The other three never end, so nothing goes back and forth.
- **Its limit.** It follows at most twelve body sites in the whole group for one infection, which is 4,096 combinations. In a larger group each person would be followed as infected or not. No scenario in the notebooks needs that.

**Two calculations and a simulation**

- **The network calculation** is the result. The **simple calculation** is the check. They differ in what outside partners bring, and in nothing else.
- **The simulation** follows the same group event by event: each time people have sex, each test on its date, symptoms, and treatment. It uses the model's inputs and none of its arithmetic. So it can show an error in the arithmetic, and not an error in the inputs (appendix §A6).

**What is taken from the network model, and what is not**

- *Taken:*
  - how common each infection is among outside partners;
  - the network model's *multipliers*: it multiplies the rates at which people catch each infection until its populations match surveys;
  - its *exposure elasticity*: in it, risk rises more slowly than the number of partners;
  - how often heterosexual people and WSW have sex with a new partner;
  - transmission each time people have sex, how long infections last, symptoms, testing and vaccination.
- *Not taken.* The multipliers and the exposure elasticity do not act on anything passed within a named partnership. In the network model, heterosexual people and WSW move between bands of partner count from year to year. Named people keep the number the scenario gives them. The populations are left as solved: nothing a group does changes them.
- *Added for sex with outside partners.* This is for heterosexual people and WSW who have a named partner. They have sex with each outside partner as often as someone who is dating with five new partners a year, or with their own number if that is more than five. This five sets how often people have sex, and is not the number of partners of anyone described. The network model's own rule would give those with fewer partners more, because there people with fewer partners have more sex with each.
- *Added below one outside partner a year.* Risk is in proportion to the number: one partner every two years brings half the risk of one a year. The network model's slower rise was measured only from one partner a year upwards.

## Decisions open with the project's owner

None of these has been made. Each line says what is done meanwhile. Table numbers are those of the notebooks as they stand, from before changes 6 to 10.

- **Which reading is the headline.** The rules send this to the owner where the choice moves a ratio by more than its uncertainty, which happens in some comparisons (Table 6.1; limitations, "Your risk, read in two ways"). HPV may need its own answer. In an established couple neither reading is what a person knows about themselves: the headline is for someone the group has not reached so far, and first passage lets you have had HPV and cleared it (Figure 6.2). Meanwhile the headline is the reach reading.
- **Which man MSM are compared with in the verdict.** The choices are to keep the rule, to take casual partners out of both sides, or to base the verdict on the ratio shown. Claude suggests the last. The same choice moves five of the results for inputs (appendix Table A8.3). Meanwhile the rule is applied, and rows where it does not fit carry a star.
- **Whether the joint chain follows body sites** (change 1 below). Meanwhile it does.
- **What a diagnosis clears:** the site, as now, or the whole person (appendix Tables A5.1 to A5.4).
- **How to show couples and groups where nobody tests.** The model may count some of their infection twice, and whether it does is a question for research (open question 2). Until that is known, their results can be shown as they are, shown with a warning, or held back. Meanwhile they are shown, with the warning in the results notebook's §7.
- **Whether to correct what a partner of many years carries** where it comes out above the population's figure (appendix Table A4.2). Meanwhile it is marked and not corrected.
- **Whether named MSM are tested as the population is.** A named man's tests check more body sites (limitations, "Tests and treatment").
- **What the scenarios with a partner's known HIV status are compared with.** The rules name the same couple with the status unknown. Neither of those two has other partners or takes PrEP, and both test every three months. After two years that couple's risk of HIV is almost nil, though they may have carried it when they met: less than 0.001 times that of dating, in the notebooks (appendix Table A2.1) and in trial runs since. In those trial runs every ratio to it was enormous, except with a suppressed partner, and it means little. Changing the reference means changing the table of scenarios fixed beforehand. Meanwhile the rule stands, and these scenarios are not in the notebooks. A suppressed partner needs no reference: the answer is "no HIV risk from this partner".
- **What "status not known" means for a partner:** that nobody has said anything, or that they have not been diagnosed by today. It matters when that partner has a partner with HIV (limitations, "Not modelled"). Meanwhile the model refuses the cases in which the two differ much.
- **How a named partner is described.** It can be by what they do, as now, or as one of the network model's kinds of person (a band of partner count and a way of testing). The two differ for herpes, HIV and hepatitis B: someone described by what they do asks their own outside partners about those infections.
- **Which rule decides the inputs of a tool:** the owner's, with W, or the stricter one, with T (appendix Table A8.1).
- **Whether the number of steps (input 19) should be judged on one step against three** for heterosexual people. At two steps the person with the outside partners is of the other sex than at one or three, so the levels differ in more than distance. Since change 6 the number of outside partners differs too: at one, two and three steps it is 3, 2 and 3 for a woman, and 2, 3 and 2 for a man. For MSM (5) and WSW (2) it is the same at every step. Holding one number along the whole line would be another way out. Meanwhile all three levels are used, as the rules say.
- **How partners tell each other.** The owner decided that they do, and how in outline. The rest is Claude's (section "Partners telling each other: fixed before the numbers"), and nothing of it is built yet. Four points may need the owner's word:
  - *Whose partners are treated without waiting for a result.* The decision says the immediate partners of someone treated. Here it is the partners of someone **diagnosed**. If your partner tests positive and you are treated on the spot, your other partner is only tested, since nobody knows yet that you had anything.
  - *HIV is left out.* The plan had news of HIV bring an earlier test. In this model it could hardly change your own risk, and nothing in the model could check it.
  - *How often a casual partner is told.* The studies give two very different answers, and 0.65 lies half way between them.
  - *Delays and the pause* are in the simulation and not in the model's own arithmetic. The results are multiplied by what the simulation says they do.
- **Whether to build a tool for the public, and what it would show.**

## Changes made after the numbers were seen

The first of these was made after the scenarios had been evaluated in full. The next three were made while the model was being built, from trial runs. The fifth lists how the rules were read where they left something open. Those five are Claude's. The last five were made on 27 December 2026, after the notebooks had been executed. Changes 6 to 8 follow decisions of the project's owner, and each says which part is the owner's and which is Claude's. Changes 9 and 10 are Claude's, and the owner has not reviewed them.

Changes 6 to 8 are in the scenario file and the code since dataset v0.48, and changes 9 and 10 in the code since v0.49. **The notebooks have not been run again since. Their numbers, and the numbers in this document, are from before these five changes.**

Every result is computed 4,000 times, each time with a different set of values for the uncertain inputs. One such set is a **draw**. The trial runs used 50 to 200 draws or made-up rates. The rules' threshold T is called the *limit* in the notebooks.

There are 132 comparisons: each of the 34 scenarios other than the reference, in every place it applies to. The results notebook shows 125 of them. It leaves out the two couples whose herpes or HIV status is not known, which are there to be compared with the seven scenarios that have a partner of known status. Those seven are not in the notebooks yet, nor in these counts.

1. **The joint chain follows body sites (27 December 2026).**
   - *The rules say* that each person is infected or not, and that no joint chain by body site is built.
   - *What was seen.* The simulation agreed with that chain in 93 of 216 checks. It agrees with a chain that follows every body site in 209 (appendix Table A6.1).
   - *What changed.* The first-passage reading, the reading gap E, the mark "several at once", infections per year and days infected now come from the chain over body sites. So do the outcomes of the two inputs judged on days infected in the model, telling (17) and your own tests (22). E_lump is still computed as the rules define it. It no longer explains any part of E, because the chain no longer averages body sites.
   - *What did not change.* Every headline, every verdict and every threshold T.
   - *The effect on the reading gap.* E is above T in two comparisons fewer than with the earlier chain (appendix Table A5.1).
   - *The effect on the marks.* "Several at once" is given for gonorrhea in five more rows: four for women with male partners, and one for men with female partners (appendix Table A5.3).
   - *The effect on days infected.* It is largest for gonorrhea in couples and groups. There the earlier chain gave between 0.30 and 1.6 times the present figure for heterosexual people, and between 0.55 and 2.3 times for MSM (medians; appendix Table A5.4 has the intervals).
   - *The effect on inputs.* Two come out differently (appendix Table A8.3). Telling, for men with female partners under the stricter rule, goes from two levels to staying. Your own tests, for MSM under both rules, go from staying to two levels.
2. **Your own protection against the HPV types the vaccine covers is the share of people like you who are protected (26 December 2026).**
   - *The rules say* that the headline is your risk given that the group has not infected you so far. Applied to your own vaccination, that makes you more likely to be protected the longer you have been exposed.
   - *What was seen.* In a trial run, your risk of HPV went down when a partner of ten years had outside partners, even the risk from your own outside partners.
   - *What changed.* Your own protection against HPV no longer depends on the group's past, in either reading. Hepatitis B still works as the rules say, because for hepatitis B "not reached so far" does mean "not infected today".
   - *What remains.* Your partner's protection is still weighed by the group's past, as the rules say. In trial runs this makes your risk of the vaccine's types alone fall slightly, outside WSW, when a partner of ten years goes from two outside partners a year to five. No notebook table shows those types alone. With both kinds of HPV together the risk rises, in every place (Table 2.2).
3. **No entering infection is counted as less than zero (26 December 2026).**
   - *What was seen.* Where a new partnership links older ones and people tell each other, the count for one entering infection could come out below zero. The group would then have protected you from your own outside partners.
   - *What changed.* Such a count is set to zero. It happens in none of the scenarios in the notebooks.
4. **The marks are read from the network calculation (26 December 2026).**
   - *The rules do not say* which calculation decides them.
   - *What was seen.* In a trial run, for someone dating with six new partners a year, the network calculation gave HPV the mark "several at once" and the simple one did not.
   - *What was settled.* The headline is the network calculation's, so the marks are too. They also apply to a scenario with no named people, as the rules' wording has it.
5. **How the rules were read where they left something open (26 and 27 December 2026).**
   - *"Network only".* The rules give this verdict where you have unnamed ongoing partners yourself, and name `couple_yours_2_casual` as the only such scenario. Among MSM the dating scenarios have them too, so `dating_2` and `dating_15` also get it. For `dating_2` it matters. With both calculations the verdict would be "cannot say", and it is "higher (network only)" (Table 1.1).
   - *Marks for HPV alone.* HPV meets the condition for "several at once" in nearly every scenario with outside partners. The notebooks still give the mark, as the rules require, but put it in brackets where HPV is the only infection. Counts are given with and without those rows.
   - *What the mark "carries more than the population" compares with.* A partner whose past is stated is compared with people in the population who have that past, not with people who have the partner's present number of partners.
   - *Your own vaccination is not in the crowding index.* It is the index for someone who is not protected.
   - *Pairs of levels.* The effect F of an input takes each pair of levels both ways round and keeps the larger factor.
   - *Inputs with a level at which the measure is zero* stay, and their other levels are merged like any input's. An input whose direction the model cannot say is listed as "cannot say", whatever else applies to it.
   - *The order of test dates (24).* The simulation was run on three draws, chosen to give a low, a middle and a high risk. This input is judged on the middle one. The rules do not name a draw.
   - *Your PrEP while dating (10b)* is not compared with an expectation, because the one written down is about HIV with a partner who has it.
   - *A closed group's past.* A past is stated only for people who had outside partners before the group closed. The others have a past like their present: no outside partners.
6. **Partner counts follow from who a person is, not a round five (27 December 2026).**
   - *The rules say* that the reference is someone dating five new partners a year, that an ongoing or new partner who sees others has five a year, and that a new partner had five a year until now, in every place.
   - *What was seen.* All the results, at five. The owner then asked whether evidence supports five. It does for MSM and not for heterosexual people.
   - *The owner's decision.* Partner counts are set for each scenario, by what is expected of the people in it.
   - *Claude's part* is the values. They were settled before any scenario was evaluated with them. A number belongs to the person described: a woman's male partner has the men's number.

   | New partners a year | Women with male partners | Men with female partners | MSM | WSW | Where it comes from |
   |---|---|---|---|---|---|
   | Dating, usual (the reference) | 2 | 2 | 5 | 2 | NSFG 2006–2019, people not living with a partner who had any new one: mean 1.67 (1.63–1.72) for women and 1.98 (1.93–2.04) for men. MSM: Rosenberg 2011, median 5 casual partners among men with no main partner |
   | Dating, few | 1 | 1 | 2 | 1 | The median of the same NSFG groups. MSM: assumed |
   | Dating, many | 5 | 5 | 15 | 5 | The same NSFG groups: 5.5% of the women and 9.6% of the men have five or more. MSM: assumed |
   | Before a couple or a closed group began | 1 | 1.5 | 5 | 1 | NSFG, people whose newest ongoing partner began 0–2 months ago: 1.03 (0.91–1.17) for women and 1.78 (1.58–1.98) for men, or 0.94 and 1.43 if the partners that the survey does not describe were new as often as the others. MSM: Rosenberg 2011, as for dating |
   | The same, low and high | 0 and 5 | 0 and 5 | 2 and 15 | 0 and 5 | NSFG: 56% of the women and 41% of the men had none; 4% and 11% had five or more. MSM: assumed |
   | An ongoing or new partner who also sees others | 2 | 3 | 5 | 2 | NSFG, people with two or more ongoing partners: 2.01 (1.70–2.38) for women and 2.81 (2.57–3.07) for men, or 1.70 and 2.29 by the second way of counting. MSM: assumed |
   | The same, low and high | 1 and 5 | 1 and 5 | 2 and 15 | 1 and 5 | Assumed. For heterosexual people both are within the spread that NSFG finds |
   | Outside partners of someone in a couple | 1 or 2 | 1 or 2 | 1, 2 or 5 | 1 or 2 | NSFG, people living with a partner who saw an earlier partner for three months or more after a new one began: 1.52 (1.34–1.73) for women and 2.01 (1.72–2.32) for men. MSM: Rosenberg 2011, median 2 casual partners among men with a main partner; 5 is assumed, as a higher count |

   - *What the evidence does not support.* No survey was found for WSW: their figures are the women's, by assumption. The figure for women who see others depends on who counts as an ongoing partner. It takes the woman's own answer; by the survey's own coding, which also counts a separated husband, it is 1.84 (1.58–2.17). The 2 stands either way. For couples who already live together NSFG finds fewer partners before: 0.59 (0.33–0.91) for women and 0.74 (0.34–1.13) for men. That group is small and selected, and the model does not use it. Rosenberg's casual partners are not all new, and the men were found at venues in 2003 to 2005. The median of 2 for men with a main partner suggests that five is high for an MSM partner who has a main partner of his own. NSFG's figures are in `safer-dataset/data/nsfg_partner_counts.csv`.
   - *What changed in the scenarios.* The three dating scenarios are now `dating_few`, `dating` (the reference) and `dating_many`. `couple_yours_5` and `couple_theirs_known_5` are for MSM only. In families 2, 3 and 4 the fives became the figures above. The two outside partners in `newpartner_has_partner` stay two, because that person is in a couple. There are still 42 scenarios, and 152 over the places instead of 158.
   - *What changed in the inputs.* Inputs 1, 2, 3, 18, 19 and 27 take their levels from the same table, and input 3 has no level of fifteen any more. The eight inputs that were judged on `dating_2` are judged on `dating_few`, because an input can't be judged on the reference. For MSM that is the same man; for the others it is one new partner a year instead of two. Input 29 is new (`ongoing_partner_sees_others`): how many others each of two ongoing partners sees, judged on `group_two_open`, at the low, usual and high figure for both partners alike. No expectation was written for it. That makes 37 inputs.
   - *What did not change.* How often someone in a couple has sex with each outside partner is still that of someone dating five new partners a year. That five sets a number of times, and is not a number of partners in a scenario.
7. **A couple or a group starts with what its people carried when they met (27 December 2026).**
   - *The rules say* that where all partnerships are established, only what comes in from outside partners counts for the curable infections, and that a past is stated only where the scenario is about it.
   - *What was seen.* A couple of some years with nobody else had none of the four curable infections. That was the assumption itself, not something the model found: untreated chlamydia lasts more than a year in women on average.
   - *The owner's decision.* A couple starts with some rate of infection from before they met, however they practise monogamy.
   - *Claude's part:*
     - The past is stated for everyone described, in every scenario with a partnership. People in couples and closed groups, and people with no outside partners now, have the number "before a couple or a closed group began". A partner who sees others has had as many all along.
     - It applies to every infection and not only the curable ones, because one person can't have two pasts. So nothing is worked backwards any more in the scenarios of the file. That rule stays for a person whose past is not stated.
     - It applies to closed and open groups as well as couples.
     - A group is followed from the day it began. Someone joins on the day of their first partnership in the group and carries what people in the population with their past carry. That goes for you too. Their outside partners count from that day.
     - "Today" is where the group then stands, not the state it would reach after many years.
     - An infection that you brought yourself and still have is not one you catch. One that you brought, passed on, lost and got back from a partner is.
     - What is left of what people brought counts in the headline as one more infection: the chance that some of it is in the named people today and reaches you, given that you are uninfected today.
     - Infections per year, days infected and the crowding index are over the coming year for a group that is followed. They do not take you as uninfected today, so days infected include what is left of an infection you brought.
     - (Until change 10.) A group in which every partnership begins today is worked as before. Its infections per year, days infected and crowding index are still those of an arrangement that has lasted for many years. So these three can't be compared between a new and an established group: a closed couple that begins today shows no days infected, and one of two years shows some.
   - *What did not change.* Dating, and every group that begins today, are worked as before. (Change 10 altered the second.)
8. **Someone with HIV whose virus is suppressed does not pass it on (27 December 2026).**
   - *The rules give no figure* for this. The model had zero as the most likely value and, as an upper limit, what the studies of couples could rule out.
   - *What was seen.* In trial runs that limit made some heterosexual couples read as higher than dating, though no study had seen anyone infected by a partner whose virus was suppressed.
   - *The owner's decision.* Suppressed HIV is not transmitted. It is the public health message, and the model says the same.
   - *What changed.* The figure is zero for everyone. Where a partner's HIV is suppressed and there is no other source of HIV, your risk of it is exactly zero, whatever you do about PrEP or condoms and however often you have sex.
   - *Claude's part.* The rules would call a risk of zero "lower". A comparison in which the scenario has no risk at all now says so instead: "no HIV risk from this partner" where that is the reason, otherwise "no risk".
   - *"On treatment" is something else.* Whether the partner is suppressed is then not known. It is still a mixture: suppressed, and then no risk, or not suppressed.
9. **When you join an older couple, what the two hold that day is worked out exactly (27 December 2026).**
   - *It concerns* one scenario, `newpartner_has_partner`, and its four curable infections.
   - *The rules say* that what the older couple holds that day is counted, as if no two infections were present together. The code did this approximately: one infection at a time, and each person simply infected or not after the first step.
   - *What was seen.* That gave much too little gonorrhea. A couple of ten years passes it back and forth between body sites for a long time. In trial runs the chance that what the two hold reaches you was up to 2.3 times as large when every site was followed.
   - *What changed.* The older couple is followed from the day it began, with every body site of both, and with what they brought and what they have caught since. The headline counts the chance that anything they hold that day reaches you. A group with more than twelve body sites would still be counted the old way. No scenario has one.
   - *The effect.* In trial runs on 200 draws your risk of gonorrhea in this scenario is about 1.4 times what it was for women with male partners, and 1.5 times for men with female partners. The ratio to dating on the main count goes from 2.8 to 2.9 for these women and from 2.6 to 2.7 for these men. MSM and WSW hardly move, and no verdict changes.
   - *HPV is not included.* Its headline there is still the replay of the couple's past, in which each person is one state after the first step. Following every site instead gave MSM 1.7 to 1.9 times as much HPV in trial runs, and women with male partners 0.9 times. So for MSM the headline may have about half the HPV it should.
10. **Days infected and infections per year are for the coming year in a new group too (27 December 2026).**
   - *The rules say* that days infected is a long-run figure, even where the scenario's partnership is new. Change 7 kept that for a group that begins today.
   - *What was seen.* New and established groups could not be compared. A closed couple that begins today showed no days infected, and the same couple after two years showed some.
   - *What changed.* For a group that begins today, infections per year, days infected and the crowding index are those of the coming year. It starts from what everyone carries today, you included. The same holds for you when you join an older couple: you come in with what you carry.
   - *The effect.* In trial runs on 200 draws, a new couple with nobody else goes from none to between 17 days (MSM) and 43 days (women with male partners) with a curable infection in the year. The days are added over the infections. For an untested new partner of a heterosexual person they fall, from about 95 to between 50 and 60, because a year is too short to reach the long-run figure.
   - *The effect when you join an older couple* (`newpartner_has_partner`). Your days infected go from 125 to 149 for women with male partners, from 74 to 88 for men with female partners, from 16 to 26 for MSM and from 17 to 29 for WSW. All of it is what you bring.
   - *The effect on the marks.* A closed group or couple that begins today now has the mark "several at once" for HPV: they may still carry what they brought. A new partner of a heterosexual person loses it for chlamydia. Women who join an older couple, of either kind, and an untested new partner among WSW gain it for the HPV types in the vaccine.
   - *What did not change.* The headline, first passage and every verdict. Dating keeps the network model's long-run figure, so a ratio of days infected between a group and dating sets a coming year against a long run.

## How the results compare with the rules

**The numbers in this section are those of the notebooks as they stand, which are from before changes 6 to 10 (dataset v0.46). They will be replaced when the notebooks are run again. "Five partners", "two partners" and "fifteen" below are the scenarios as the rules have them.**

**One rule was kept although its verdict contradicts the ratio shown beside it.** For MSM the verdict compares with a man who has no casual partners, while the ratio shown is against a man who has them. In five comparisons the two disagree. For example, dating with two new partners a year reads "higher" beside a ratio of 0.80 (0.72–0.89). In two of the five you have casual partners yourself, and the verdict is wrong for the question a reader would ask. In the other three it answers a different question: how you compare with a man who has no casual partners (Table 7.1).

**What was expected beforehand, and what came out.** The expectations are left in the rules as written. These are the main ones, in their order there:

| Expected | Came out |
|---|---|
| The two readings are close where partners test | Yes. In couples whose partner tests every three months the reading gap is 1.02 to 1.06 (appendix Table A2.1) |
| Reach is 0.6 to 0.8 of first passage where long infections go untested | About so. In heterosexual and WSW couples whose partner does not test, the gap is 1.2 to 1.4 on the main count, which mixes long and short infections (appendix Table A2.1) |
| The gap is much larger in untested groups of three or more | Yes, though smaller than in the made-up cases: 1.4 to 2.3 in a line of three people, and 1.8 to 4.6 in a line of four (appendix Table A2.1) |
| The two readings agree for a new couple with nobody else | Yes (appendix Table A2.1) |
| For a new partner who has a long-term partner, reach is above first passage | Only for WSW. Elsewhere it is slightly below (appendix Table A2.1) |
| For HPV in an established couple, the headline is about half of first passage | About so, or a little less. With a partner who has two known outside partners, women's ratio to dating is 0.25 (0.17–0.37) in the headline and 0.56 (0.35–0.88) in first passage (appendix Table A2.2) |
| The two readings are the same for herpes, HIV and hepatitis B | Yes (appendix Table A2.1) |
| Averaging body sites explains part of the gap, by a factor of 1.14 to 1.25 | Yes for the chain the rules were written for, in untested heterosexual groups. It no longer applies (appendix Table A5.2) |
| E exceeds T for some couples with untested partners | Yes, but only for couples in which you have five outside partners. The other cases are groups (Table 6.1) |
| Your own testing lowers days infected | Yes (appendix Table A8.1, input 22). It was also expected to raise infections per year, which no table shows by itself |
| Telling lowers infections per year | Yes in the group where it is shown (appendix Table A2.2). Not always: in trial runs of a couple in which you have outside partners, it raised them in some draws |
| The two calculations agree on curable infections in a closed, established group | Yes: both give none, by assumption |
| For MSM, the reference man's casual partners raise his risk about 2.4 times | About so. The two MSM ratios for dating with two partners, 0.80 (0.72–0.89) with them and 1.88 (1.53–2.32) without, differ by about that much (Table 1.1) |
| The headline is too high where infections coincide in an older couple | Not shown by any table |
| The share a partner of ten years carried on joining is set to 0 for herpes | No. It almost never is. This happens for HPV and hepatitis B instead (appendix Table A4.2) |
| An exclusive couple of many years has a small risk of herpes, HIV and hepatitis B, and next to none of the rest | Yes (Table 2.2) |

**The inputs.** An expectation was written for 65 cases, a case being one input in one place. 40 came out as expected under the owner's rule and 35 under the stricter one (appendix Table A8.2). The clearest misses are a partner's negative test (6), tests on joining (7) and how many partners a new partner had until now (27). They were expected to stay, and stay nowhere.

## Limitations

Grouped, with the ones that matter most first. The results notebook (§7) has the short list.

**The numbers in this section are those of the notebooks as they stand, which are from before changes 6 to 10 (dataset v0.46). They will be replaced when the notebooks are run again.** What is said in words describes the model as it is now, unless a line says otherwise.

### What nothing checks

- **No data on groups.** We know of no study that measures infection in a group of several ongoing partners. The size of every result for a group rests on the model alone.
- **How easily an infection passes within a named partnership.** Both calculations and the simulation use the same rate, so none of them can show that it is wrong. Studies of couples could (open question 1).
- **Agreement between the two calculations is weak evidence for some results.** The two differ only in what outside partners bring. When one group is compared with another, most of what differs is inside the groups, where the two are identical. So their agreement is no check there. The results notebook has 40 such comparisons, and 36 read "lower" (Table 7.2).
- **The simulation's checks cover a small part.** They are for six scenarios, women with male partners and MSM, chlamydia and gonorrhea, and three draws (appendix Table A6.1). An error in the arithmetic for the other places or infections would not have been found.

### What comes from the network model

- **Its multipliers have no clear meaning.** They act on what outside partners bring and not on what a named partner already carries, so they can decide the direction of a comparison between the two. Without them 16 of 132 ratios change side, and 14 of those set a new partner, a new couple or a closed group against dating. For a new MSM couple, with every infection counted, the ratio to dating goes from 0.38 (0.26–0.54) to 2.8 (2.1–3.8) (appendix Table A7.1).
- **Its exposure elasticity is a pattern between people, and its cause is not known.** It says nothing certain about one person who adds partners. The model uses it for you and for everyone in the group. Every ratio to dating leans on it. With fifteen new partners a year the model gives 1.3 to 1.8 times the infections of five, where counting every partner in full gives 3 (Table 1.1).
- **Its misses.** It gives too little HIV among MSM. It is off in both directions for chlamydia and gonorrhea at the urethra among MSM. Among heterosexual people, chlamydia probably rises faster with partner count than it says. No study checks how high risk is for heterosexual people, or anything for WSW. Its inputs were corrected after some of its misses had been seen ([network_model.md](network_model.md), "Limitations"). Everything that comes from outside the group inherits these.
- **Who the outside partners are.** For heterosexual people and WSW they are drawn from people who are dating. In life, some are in a couple of their own. Which way this moves the results is not known. Someone in a couple has one more source of infection, but may have fewer new partners.

### Your risk, read in two ways

- **The two readings can disagree by more than the uncertainty.** They do in 13 of the 132 comparisons. All 13 are among the 125 in the results notebook, and 11 are for heterosexual people (Table 6.1). For men with three ongoing female partners, each of whom has five outside partners a year, the ratio to dating is 3.3 (2.4–4.5) in the reach reading and 8.5 (4.7–15) in the first-passage reading.
- **The headline leaves out reinfection.** It counts each infection that enters the group once. A woman in a couple with five outside partners of her own has a main count of 1.00 times (1.00–1.01) that of someone dating five. With reinfection counted she has 1.9 times (1.5–2.3) the chlamydia, gonorrhea and syphilis (appendix Table A2.2).
- **First passage can fall when a risk to you rises** (see "What the first-passage reading cannot be used for", in the rules). So protection that acts on you alone is never judged on it.
- **For lasting infections, the risk is for someone the group has not reached so far.** After years together, someone who has not caught it is most likely with partners who do not carry it. So what makes an infection easier to pass on can lower the risk this year. In trial runs on 200 draws, more sex in a couple of ten years lowered the risk of herpes for MSM. No notebook table shows this by itself. On the main count more sex still raises the risk, and condoms lower it (appendix Table A8.1, inputs 21a and 13a).
- **Your own testing does not lower the headline.** It shortens your infections. That shows in the days infected.

### Couples and groups where nobody tests

- **An untested couple holds more curable infection than the population does.** In the notebooks, the untested male partner of a woman, with two outside partners a year, has chlamydia 23% (15–34) of the time. Among men like him it is 6.2% (4.5–8.5) (appendix Table A4.3). The two pass it back and forth, on top of rates that were already matched to surveys. Overlapping partnerships in the population are one of the things the multipliers may stand for, so some infection may be counted twice.
- **In a group the figure can be implausible.** For a man with three ongoing female partners, where nobody tests, the median is about 690 days infected a year, added over three infections (appendix Table A2.1). That is 17 times (9.2–28) the days of someone dating (appendix Table A2.2).
- **What a couple holds from before they met rests on how many partners they had then, and on when they began.** Both are taken as the same for every couple, whatever their agreement about monogamy. For heterosexual people the number describes the start of any ongoing relationship, most of which never become a couple of some years. NSFG finds about half as many for people who had just moved in together, in a small and selected group. For MSM and WSW it is not measured (table under change 6). The notebooks still have the older assumption, that a couple of some years with nobody else has none of these infections. The first finding of the results notebook's summary rests on that.
- **The figure for people with that past is the population's, at any moment.** Someone who has just met a new partner may be more likely than that to carry something, or may have tested because of it.

### The verdict and the marks

- **For MSM the verdict can contradict the ratio beside it.** It does in five comparisons (Table 7.1), for the reason given under "How the results compare with the rules".
- **The thresholds are round figures.** A ratio within a factor of 1.1 of 1 counts as the same. The marks use 0.2 and 1.25. None has a derivation, and a different figure would move some verdicts and marks.

### Partner counts

- **For heterosexual people they are the means of one US survey**, rounded. Its public files describe three partners at most, so part of each figure depends on whether the others were new. Partners in the survey are counted, and not how often people had sex with them.
- **For MSM** the usual count is a median from one US study of men found in venues in 2003 to 2005. Its casual partners are not all new. The other MSM counts, and all of those for WSW, are assumptions.
- **An ongoing partner who sees others** has the number that people with two or more ongoing partners have. That number includes the ongoing ones who began in the year, and you may be one of them. So it is probably somewhat high.

### What the arithmetic simplifies

- **One infection at a time.** The reach reading takes each entering infection as if no other were in the group. The mark "several at once" is given in 97 of 125 comparisons, and in 37 for an infection other than HPV, mostly among heterosexual people (Table 7.2). The main count may be too high in those 37.
- **Every infection lasts the average time.** In life some cause symptoms in days and others go unnoticed for a year. Against the simulation, the reach is too high in 33 of 312 cases, mostly for chlamydia (appendix Table A6.3). This is the likely reason.
- **Sites are averaged after the first step.** After an infection has been passed on once, the reach reading uses averages over the body sites it could be at. This is the likely reason why the reach is too low in 13 of the 312 cases, 11 of them gonorrhea among MSM (appendix Table A6.3).
- **Sex is spread evenly.** Each partnership has one yearly number, with no time apart. Each person has one set of acts, the same with everyone. The simulation puts each time people have sex on a date, and mostly agrees with the model (appendix Table A6.1). What time apart, or different acts with different partners, would do has not been checked.
- **The first day with a partner who has a partner is not like the days after it.** On the day you join an older couple, everything the two hold that day counts, because all of it can reach you by a new way. A moment later you are part of an established group. What the two have caught outside so far is then left out, and the coming year's arrivals stand for it, so that nothing is counted twice. The headline therefore drops at once. In trial runs on 200 draws the main count of someone who joined a moment ago is 0.36 times that of someone who joins today for women with male partners, 0.31 times for men with female partners, 0.61 for MSM and 0.49 for WSW. First passage does not drop. So the model should not be asked about "a few weeks together" with a partner who has a partner, and the headline of `newpartner_has_partner` should not be compared with that of an established group of three.
- **Your own long-term partner starts seeing someone new, and people tell each other.** The model should not be used for this case. The count comes out too low.
- **HPV from a new partner who has a long-term partner** is probably too low for MSM, by about half (change 9).
- **Groups do not change.** Nobody joins, leaves or alters their number of outside partners after today. People who overlap for a while and move on are not modelled. Six people is the most.

### Partners of many years

- **What they carry is worked out, not measured, and for HPV it often comes out too high.** The model has a partner of ten years start with what people with their past carry, and then have the same number of outside partners all along. In the notebooks, which worked the start backwards, a partner outside MSM with five a year ends up carrying 1.4 to 1.6 times the population's HPV even if they started with none (appendix Table A4.2). What that partner brings of HPV is then probably too high. The mark "carries more than the population" shows where, and corrects nothing.
- **HPV leaves no immunity in the model.** Someone who had a type and cleared it can catch it again at once from the same partner. A study of couples points the other way: among 65 couples in which one partner had a type that the other did not, the chance of catching that type within 12 months was far higher in couples of two years or less than in couples together longer (Nyitray 2014, whose authors suggest immunity from past exposure as one reason). It was 0.89 (0.76–1.00) from women to men and 0.34 (0.05–0.63) from men to women, against 0.09 (0.01–0.17) and 0.02 (0.00–0.05). The study counts types and not people, so one person can count several times. All of it rests on 27 infections caught, out of 149 that could have been. So HPV passed within couples of some years is probably overstated.
- **For HIV, and for HPV among MSM, they carry less than the population, and no mark shows it.** A male partner of ten years with two outside partners a year carries 0.044 times (0.031–0.066) the population's HIV, and 0.055 times (0.035–0.088) its HPV at the urethra (appendix Table A4.2). For HIV this is intended: a partner who had it would mostly have been diagnosed by now, and would have said so. HPV clears over the years, and two one-time partners a year replace little of it. Men like him in the population also catch it from ongoing partners.

### Tests and treatment

- **What a diagnosis clears.** The model clears the site where the infection was found, because the network model does and the rates come from it. The usual treatment clears the whole person. Doing that instead leaves 0.53 to 0.77 times as many days with gonorrhea for heterosexual people in couples and groups where people don't tell each other. The ratio between a group that tests and one that does not moves by about a fifth at most (appendix Table A5.4, Figure A5.1).
- **Tests have no dates.** In the model a test comes at a random moment. In the simulation, when three people test on the same day they clear the group together, and you are infected on fewer days. Evenly spaced dates give 1.5 to 2.5 times as many on the middle draw, and up to 3.7 times on a high one. The model's figure is close to the one for people who each have their own date (appendix Table A6.4).
- **Telling is instant and complete, and is only about curable infections.** Everyone is treated the same day. So what telling does is probably overstated. A version in which each step can fail or be late is written down in "Partners telling each other: fixed before the numbers", and not built yet.
- **Treatment always works.** It may not. In a trial, 8% (5–11) of the women who said they had not had sex since their treatment for chlamydia still tested positive at follow-up, and none of the men did (Golden 2005). Some of those may be tests that find what is left of a treated infection. If treatment sometimes fails, testing does less than the model says.
- **A named man's tests check every body site.** In the population only a share of MSM have the throat and rectum checked. So a named man's infections are found sooner than those of men like him.
- **A testing routine does not always change what a partner brings on the first day.** The heterosexual and WSW populations have nobody who tests every three months. Someone described that way carries what a person who tests once a year does, unless they have a recent negative test. That is probably too much.
- **A recent negative test can be given only for a new partner.** So the model cannot say what last month's test by a partner of two years is worth.

### Assumed behaviour

- **How often people have sex with an ongoing partner who is not a main partner** is an assumption: about weekly. The dataset's range is 20 to 100 times a year. Over the draws the median is 53 (30–79; appendix Table A1.1). It is first or second among the inputs that matter most for two ongoing partners and for a new partner (appendix Table A7.5). WSW couples are assumed to have sex as often as heterosexual couples.
- **What people in a couple do with outside partners.** The model takes them to have sex with each as often as someone dating with five partners a year does. Other assumptions move the ratios for couples by up to about 1.6 times (appendix Table A7.3). What the model has people do with partners they keep secret (no condoms and, outside MSM, no tests) is Claude's choice. No survey measures it.
- **For MSM, some comparisons change several things.** In the groups of the results notebook's §3, men use condoms with outside partners as often as surveys find, and nobody tests. The dating man they are compared with uses no condoms, tests every three months, and has casual partners. The condoms, and his casual partners, make a group look safer against him. The lack of tests works the other way.
- **Herpes transmission between women is assumed**, and it is among the inputs that matter most for WSW (appendix Table A7.5).
- **A named person's vaccination is that of a 25-year-old**, unless the scenario names the vaccines.

### Not modelled

- Some groups with a partner known to have herpes or HIV. The model does evaluate such a partner, though not in the notebooks yet (see the opening). It has these limits:
  - *What treatment does* rests on one trial for herpes. For HIV, how many people on treatment are suppressed is a provisional reading of US surveillance tables. It matters only where it is not known whether the partner is suppressed.
  - *HIV that may not be suppressed, in a partner of your partner.* The model refuses this unless your partner's own HIV status is known. It lets someone who has been diagnosed catch HIV again. Where the source is a rare outside partner that hardly matters. Beside a partner with untreated HIV it would have your partner infected over and over.
  - *Someone known to have an infection, behind someone else.* Your risk comes out somewhat too high, most of all with two such people, because infections are followed one at a time (above).
- Any year but 2026.
- How much harm an infection does. The results count infections, and do not weigh them.

## Open questions

Most important first. Things the project's owner has decided to do are in [TODO.md](../TODO.md), and decisions that are the owner's to make are listed above, under "Decisions open with the project's owner".

1. **How often do infections pass within couples?** Everything about a named partner depends on it and nothing here checks it. Studies that tested both partners exist. The rules for comparing the model with them are written, and the project's owner approved them on 27 December 2026. No comparison has been run ([scenario_tests.md](scenario_tests.md)).
2. **How much chlamydia, gonorrhea and trichomoniasis do couples hold when nobody tests?** The model has far more in an untested couple with outside partners than in similar people in the population (appendix Table A4.3). A survey that tested both members of couples and asked each about other partners would show whether it counts some infection twice. It may also show what the network model's multipliers stand for.
3. **How far can a new partner, a new couple or a closed group be compared with dating?** The multipliers raise what comes from outside partners and not what passes within a named partnership, so the two sides are not on the same footing. New partner against dating is the plainest question a reader could ask, and one the model mostly cannot answer (Table 4.2, appendix Table A7.1). Matching what a new partner carries to a survey of people with that many partners might help.
4. **Has any group been observed?** Contact tracing, or a study that tests everyone in a set of linked partners over time, could give a first check. It could show how risk changes with the number of steps between you and the outside partners, and with testing together.
5. **How often do people have sex with ongoing partners who are not their main partner?** The number is assumed, and it is the unmeasured input with the most influence (appendix Table A7.5). National surveys may hold it.
6. **What do people in couples do with outside partners?** How often do they have sex with each, do they use condoms, and do they test? The US National Survey of Family Growth (NSFG) and the ARTnet survey of MSM may have part of it (appendix Table A7.3). For MSM and WSW it is also not known how many partners people had before they met an ongoing partner, or how many an ongoing partner has besides them.
7. **What does a partner of many years really carry?** In the notebooks, assuming a steady ten years gives too much HPV and hepatitis B (appendix Table A4.2). A partner count that falls with age, or a limit on what they caught, would lower it.
8. **Should short infections with symptoms be followed apart from long silent ones?** That would remove most of the cases where the reach is too high (appendix Table A6.3). But one named partner would then no longer match the network model's figure, unless the network model changed as well.
9. **How should tests with dates enter the model?** Only the simulation has them. Test dates matter (appendix Table A6.4), and the project's owner has asked for them in a network model ([TODO.md](../TODO.md)).
10. **How transmissible is herpes between women?** It is among the most influential inputs for WSW and rests on an assumption (appendix Table A7.5).
11. **Does having had HPV protect against the same type, and for how long?** The model has no such protection. It decides how much HPV couples of some years pass back and forth.
12. **How should partnerships that begin and end within the year be modelled?** Someone may see several people for a few months each, with overlaps. The model has one-time outside partners and named partners, with nothing between.
