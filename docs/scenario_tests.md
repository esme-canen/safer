# Testing the scenario model against observed couples

**Status: the rules are written and no comparison has been run.** Written on 27 December 2026. The rules, the choice of studies and the way each one is compared are Claude's. The project's owner read them and approved them on the same day, before they were committed. The owner asked for the project's models to be checked on observed data; doing it with couples, and in this form, is Claude's proposal.

The [scenario model](scenario_model.md) gives one person's risk of each infection from a described situation: their partners, those partners' partners, and what each of them does. This document says how it will be compared with studies of real couples. It is committed before any comparison is computed, so that the rules cannot be shaped by the results. The commit that adds this file fixes them (`git log --diff-filter=A -- docs/scenario_tests.md`). Any later change is recorded here, with its date and reason.

**Changed on 27 December 2026, the day the rules were first committed.** No study's figures had been written down for the test, and no comparison had been computed. The owner made three decisions on the points rule 2 had left open. How each is written into the rules is Claude's.

- **Count what the study could have counted.** A study cannot tell a second infection from one that never went away, unless it saw the first one end. The model now counts under the same limit (rule 31; changes in kinds B to E under rule 11).
- **Couples may carry an infection from before they met**, whatever they do about other partners. A couple is no longer assumed to start free of curable infections (rule 33; changes in rules 15 and 28 and in kinds B and E).
- **No comparison at a body site the study did not test** (rule 32).

Later the same day, still before any figure or comparison, the number of partners people had before the couple met was changed from five a year for everyone to figures taken from surveys (rule 15).

What was already known when the rules were written:

- **The studies' results.** Claude had read summaries of the candidate studies, made while searching the literature, and those summaries include results. The rules are about design, but Claude knew many of the results when writing them.
- **The model's output for other situations.** The model had been run on the scenarios in its own file (`safer-dataset/data/scenarios.yaml`). It had not been run on the situation of any study below.
- **Some rough reasoning from the inputs**, by hand. It is behind the expectations near the end of this document.

## What is being tested, and why couples

The scenario model has two parts. The first is what partners outside the described group bring in. It comes from the [network model](network_model.md), which has its own tests. The second is what passes between the people described: whether an infection one of them has reaches another before it is treated or clears. The network model's tests do not reach that part. They compare groups of people by their number of partners, and none follows a pair of partners.

The scenario model's own checks do not test it either. The model has a second, simpler calculation, but that one changes only what outside partners bring in; between the people described its arithmetic is the same. It also has a simulation, which uses different arithmetic but the same rates of transmission. So the simulation can find a mistake in the arithmetic, and neither can find a wrong rate.

Only studies of couples bear on it: studies that examined both partners, followed the uninfected partner of an infected person, followed people after treatment by whether their partner was treated, or compared people by something known about their partner. They can show whether the model's risk between two partners is about right.

They leave these things untested:

- **Groups of three or more.** No study was found of several ongoing partners with measured infections.
- **Women with female partners.** No study of couples was found.
- **Probably also herpes and HIV from a partner of known status, and concordance in male couples.** Every study found so far is behind one of the model's inputs, is too small, or reports something the model does not give.
- **The headline way of counting curable infections.** The headline, the "reach reading" in [scenario_model.md](scenario_model.md), counts each infection that enters the group once. The comparisons below for curable infections use instead the calculation that follows a couple through time (the "joint chain" of that document), because a study follows people or tests them on a day, and count only what the study could have counted (rule 31). Both use the same rates of transmission. Which of the two should be the headline is still open with the owner, and the answer changes nothing in this test.

## Words used here

- **You**: the person whose risk the model gives. In a study, the person whose infection is counted, with one exception: in a study of concordance (below), you are the person who was found infected first, and the infection counted is your partner's. **Your partner** is the other member of the couple.
- **Outside partners**: anyone else either of you has sex with.
- **Place**: the population you belong to in the model: MSM (men who have sex with men), women with male partners, men with female partners, or WSW (women who have sex with women).
- **Situation**: the description given to the model to represent a study.
- **Input**: a value the model takes from the dataset (`safer-dataset/data/parameters.csv`), such as the chance of transmission in one act.
- **Draw**: one set of values for all the inputs, picked at random from their ranges. The model is run on many draws. Its result is the **median** over draws, and its **90% interval** runs from the 5th to the 95th percentile.
- **Concordance**: among people found infected, the share whose partner is infected too. "Men to women" means that the man was found infected first and the woman's infection is counted.
- **Curable infections**: chlamydia, gonorrhea, syphilis and trichomoniasis. **Lasting infections**: herpes (HSV-2), HIV and hepatitis B. **HPV is neither.** It clears by itself, after about two years on average in the model, and can then be caught again. No test or treatment ends it. So it is always named separately here, and it has its own kind of comparison (F, under rule 11).

## The rules

### Order of work

1. **The study's figures come first, the model's second.** For each comparison, these are written into `safer-dataset/data/couple_targets.yaml` and committed: the observed figure with its interval, the situation, what is read out of the model, and its role with the reason (test, consistency check or listed; see "Which studies count"). Only then is the model's value computed. Many papers still have to be obtained, so this can be done in batches. Every entry of a batch is committed before any value in that batch is computed.
2. **The model does not change during the test.** From the commit of the first batch until this document says that the test is closed, no input and no part of the model is changed. That commit is recorded here. A change made afterwards is marked as made after this test. Before that commit, only these may change:
   - the three inputs still to be added for a partner with a known status: how much daily therapy lowers the transmission of herpes, the chance of HIV transmission from a partner whose virus is suppressed, and the share of people on HIV treatment whose virus is suppressed;
   - what a couple carries from before they met, which the owner has decided and the model does not have yet (rule 33);
   - what the model needs in order to count as rules 31 and 32 say. This adds ways of reading the model and changes none of its rates.

   Any other change made before then is recorded here with its date and reason.
3. **An entry does not change once its model value has been computed.** If a mistake is found in its figure, its situation or its role, the correction is recorded here with its date and reason, and the result is shown both ways.
4. **Every candidate is reported**, whatever its role and whatever the result. Every study that is listed or could not be read also gets an entry in `safer-dataset/EXCLUDED_REFERENCES.md`, with the reason.
5. **A later study** goes into a later batch, under the same rules, until the test is closed. This holds for a study found later and for a candidate whose paper arrives later. Results are counted by batch as well as in total.
6. **Figures come from the paper itself**, not from a review or the search notes, and not from an abstract alone. A study whose paper cannot be obtained has no role and is shown as "not read".

### Which studies count

Every comparison gets one of three roles. One study can supply several comparisons with different roles.

- **Test**: it counts as evidence.
- **Consistency check**: an input was derived from the study, or from data that include it, so agreement is not evidence. Where the input rests on that study alone, the model should reproduce it, and a failure shows that something is wrong. Where the study is one of several behind the input, a miss shows how far the input lies from that study, and is reported as that.
- **Listed**: shown with the reason it does not count.

The role is set by three questions, in this order.

7. **Can the model give the study's quantity?** If it is not one of those in the table under rule 11, the comparison is listed. These cases are known already:
   - Concordance at one body site by the partner's infection at another. The comparison is made over all the sites the study tested, taken together (rule 32).
   - Concordance of "any infection". The two partners may have different ones.
   - A partner known to carry HPV or hepatitis B. The model has no such description. A study of HPV that counts only the types the partner carried at the start is one of these.
   - The chance of infection after one or a few acts with an infected person.
   - The change in odds for each additional partner, where the study does not compare two groups of people.
8. **Is the study behind an input that the situation uses?** If so, it is a consistency check. Which inputs a situation uses is not judged by hand. It is taken from the list the model makes of the inputs it used for that situation. That list is made before the model's value for the study is looked at, and the role is committed with it. A study is behind an input if any of these holds:
   - the input cites it;
   - a source the input cites pooled the study's data, or was fitted to them;
   - the input cites another paper that reports the same infection in any of the same participants.

   One case is decided here: concordance of trichomoniasis between women and men is a consistency check whichever study it comes from. Transmission per act was derived from two such studies, by running nearly the same calculation backwards.
9. **Does it meet every condition below?** If so it is a test. If not it is listed.
   - **Design.** It examined both partners; or it followed the partner of a person known to be infected; or it followed people after treatment and compared them by whether their partner was treated; or it compared two groups of people by whether they, or their partner, had outside partners, or by how long the couple had been together.
   - **Diagnosis.** Infections were found by laboratory methods, applied in the same way to everyone compared. In kinds A and B of the table under rule 11, where the figure is a level and not a comparison of two groups, the method must also be a sensitive one: a DNA or RNA test for chlamydia and trichomoniasis; a DNA or RNA test or culture for gonorrhea; a type-specific antibody test or detection of the virus for herpes; blood tests for syphilis and HIV. Infections that people report having had do not count.
   - **Start.** In a study that follows people, they were tested free of the infection, or treated for it, at the start.
   - **Population.** The participants belong to one of the four places, and were not selected for sex work, injecting drug use, pregnancy or detention. For herpes, the infected partner does not have HIV, which raises how much herpes virus a person sheds and is not in the model.
   - **Like compared with like.** Where people are compared by whether their partner has others, the comparison is among people with one partner, or is adjusted for their own number of partners.
   - **Size.** At least 20 new or repeat infections, or in a survey 20 people infected, counted over both groups of a comparison. For concordance, at least 20 partners who were found infected too, not 20 people found first.
   - **Completeness.** At least half have a test result. Half of whom depends on the design. In a study that follows people, of those enrolled, and the test is one made after the start. In a survey, of those enrolled. For concordance, of the partners named by the people found first, if the paper gives that number; if not, one partner is counted for each person found first; in a study that enrolled couples together, of the couples enrolled.
   - **Description.** The paper gives the sex of the partners, which infections were counted and the length of follow-up. Anything else it leaves out is filled in by rules 14 and 15.

   Whether the model agrees with a study is never a reason for its role. The thresholds of 20 and one half are round figures, and they were set knowing the notes' counts. By the notes, Kissinger 2005 falls below one half and Markos 2005 lies close to it. The network model's test asked for 30 infections. Studies of couples are smaller, so 20 is used here; by the notes that lets in Niccolai 2011, which 30 would not.
10. **What counts as one comparison.**
    - Papers on the same participants are one study.
    - Each infection, and each sex of the person whose infection is counted, is a separate comparison if it meets the size condition alone. One that does not is shown beside the others without counting.
    - If neither sex meets it, the sexes are taken together, and the model's values for women and for men are averaged, draw by draw, in proportion to the number of each in the study (for concordance, the number of each found first).
    - If no infection meets it even then, the infections are taken together as one outcome (rule 11).
    - A split by infection or sex is used only if the paper's figure for it is adjusted for the same things as its figure for the total. Otherwise the total is the comparison.
    - In couples of the same sex, partners the paper reports separately (the one with HIV and the one without, for example) are treated as the sexes are above.
    - A comparison and the total that contains it are never both counted.
    - A consistency check is split by sex wherever the paper allows, whatever its size.
    - Where a paper orders people into several groups, the highest is compared with the lowest. If its ratios are all against some group in between, the highest is compared with that group. A ratio printed the other way up, lowest against highest, is inverted.
    - Where it measures one thing in several ways, what people did comes before what they agreed or believed, and a partner's own report before the other person's.

### What is read out of the model

11. **The kind of study decides what is read out.**

| Kind of study | Observed figure | What the model gives |
|---|---|---|
| **A. Partner known to be infected** (herpes, HIV) | New infections per 100 couple-years if the paper gives it, otherwise the share of uninfected partners infected by the end of follow-up | Your chance of catching it within the same length of time, from a partner with that known infection. For a rate, a chance *x* over *T* years is turned into 100 × −ln(1 − *x*) ÷ *T* new infections per 100 couple-years |
| **B. Both partners examined** | Concordance | You are the person found infected first. The model gives the chance that your partner is infected on a day when you are, after the couple has been together as long as the study's couples. An infection at any site the study tested counts |
| **C. Repeat infection by whether the partner was treated** | The difference between the two groups in the share infected again by the end of follow-up | The same difference, in your chance of being found infected at a test the study made in that time. You have just been treated. In one case your partner was treated the same day. In the other your partner was not, and carries what the partner of an infected person carries in B |
| **D. People tested repeatedly, compared by outside partners** (yours or your partner's), curable infections | Ratio of new diagnoses between the two groups | Ratio of the new infections the study's own tests would have counted (rule 31) |
| **E. People tested once, compared by outside partners**, curable infections | Ratio of the share infected | Ratio of your chance of being infected on the day of the test, after the couple has been together as long as the study's couples |
| **F. HPV by time together** | Ratio of new infections between newer and older couples | Ratio of your chance of catching either of the model's two HPV groups (the types in the 9-valent vaccine, and the other high-risk types) within the follow-up |

Notes to the table:

- *Several infections as one outcome.* The model's value is for the same ones together. If the outcome includes an infection the model does not have, and the paper does not separate it, the comparison is listed. In D and E it is also listed if the outcome includes a lasting infection or HPV that the paper does not separate, because the figures read out for D and E are for curable infections only.
- *F, which reading.* The model has two calculations for HPV (its "two readings" in [scenario_model.md](scenario_model.md)). The one used here follows the couple from the day it began and gives the risk of someone who has not caught HPV from this partner so far. The other starts every couple that is past its first day from the same long-run state. It would give two couples of different ages exactly the same risk, whatever the study found.
- *F, which analysis.* The study's figure is for new detections of any HPV type in all the couples it followed, whatever the partner carried. If the paper gives high-risk types separately, those are used. Types outside the model's two groups do not make an outcome one the model does not have: the comparison is a ratio, and the network model's test treated lists of types in the same way.

12. **Levels that depend on outside partners are shown but not counted.** The model's outside partners come from the United States in 2026, and no study here was done there and then. So a study's rate of infection among people with outside partners is given beside the model's as context. What counts is the ratio between two groups in the same study (D, E, F), the difference between two groups (C), or a figure that depends mainly on what passes between two people (A, B). For the same reason a study from another country or decade can be a test. This is wider than the network model's test in two ways. That test was limited to high-income countries, and it left out studies made up only of people with HIV. Under its limits Gray 2025 and Weir 2015 could not be used, in part or in full; here they can.

### Counting within the limits of the study

These three rules were added on 27 December 2026 (see the top of this document). They come before rules 11 to 30 wherever the two differ.

31. **An infection counts for the model only if the study would have counted it.**
    - The model follows the couple through the study's own tests, at the study's own times. If the paper gives only how often people were tested, the tests are evenly spaced.
    - A positive test counts as a new infection if the study had reason to think the earlier one was over: the person had tested negative since, or had been treated. If the paper has its own rule for this, the paper's rule is used.
    - Otherwise a second positive test is the same infection going on, and is not counted again. This is also how it is read if the paper does not say.
    - Several infections between two tests count once. An infection that comes and goes between two tests is not counted.
    - Treatment given in the study ends the infection at every body site of the person treated.
    - A study that tested people once shows who was infected on that day, and nothing about how many infections led to it. So nothing about how often a couple reinfects each other is read from it.
32. **Only the body sites the study tested are compared.** This holds for both partners.
    - An infection at a site the study did not test is not counted on the model's side. In the model it can still be there, and can still be passed on.
    - Tests made by the study find infections only at the sites it tested.
    - If the paper does not say which sites were tested, or the model does not have one of them, the comparison is listed. A cervical, vaginal or urine sample from a woman is taken as the same site, and so is a urethral or urine sample from a man.
33. **What each person carried when the couple met.** For the curable infections, each of the two starts with the same chance of being infected as people in the model's population who are dating with the number of new partners a year that the person had before. That number is the paper's, or the one in the table under rule 15. This holds for every couple, whether or not they have outside partners now. From that day on the infection is passed on, treated or cleared like any other.

### How the situation is written

13. **The paper's own values are used where it gives them**: the mean if it is printed, otherwise the median, otherwise the middle of the range. A value given in bands (sex "one to three times a week") is taken as the middle of each band, averaged over the people in the bands. For an open-ended band ("more than ten"), one and a half times its lower end is used. Frequencies of sex are scaled to a year. The two groups of a comparison differ only in what is being compared. Everything else gets one value for both groups, the whole study's, even where the paper reports it by group, and whether or not the study's estimate was adjusted for it.

14. **From partners reported to new partners a year.** Papers often give the number of partners in the last so many months. The partner in the couple is taken off, and the rest are scaled to a year: (number − 1) × 12 ÷ months. With bands this is done band by band, with none for people who had one partner or none. If only a mean or median is printed and it is one or less, it does not say how many people had more, and the number counts as not given (rule 15). If the paper gives only the share of people who have outside partners, the number is two a year times that share. All partners beyond the first are taken to be new ones, which is an assumption, so a number found by this rule is treated as filled in (rule 18).

15. **What the paper does not give is filled in from this table.** Nobody chooses a value study by study.

| Missing | Value used |
|---|---|
| How often a couple has sex | The dataset's figure for an established couple in that place (about 86 times a year; about 79, anal sex, for MSM). For couples together under six months and for partners who are not main partners, its assumed figure for an ongoing partner (50), as in the model's own scenarios |
| Condoms in the couple | None. For couples together under six months, the survey rate the model uses with new partners |
| Time together | Two years |
| Whether either has outside partners | None for anyone in a group defined by having none. Also none if the paper says the couples were monogamous. Otherwise one new partner a year each |
| How many, for a person known to have outside partners | Two new partners a year |
| Condoms with outside partners | The survey rate the model uses with new partners |
| New partners a year before the couple met | Women with male partners: 1. Men with female partners: 1.5. MSM: 5. WSW: 1, by assumption. See the note below |
| Testing | Where the study tested and treated people at its visits, the time between visits. Otherwise yearly for men in male couples, and none for everyone else |
| Vaccines against HPV and hepatitis B | None |
| Whether a partner with herpes takes daily therapy | Entered as known to be infected, with therapy not stated. For that the model uses the dataset's transmission per act, lowered by up to 40% in some draws because some such people take therapy |

The values in this table that do not come from the dataset are Claude's round figures.

*New partners before the couple met.* The figure was five for everyone until the owner asked, on 27 December 2026, whether evidence supports it. It does for MSM and not for heterosexual people.

- **Heterosexual people:** worked out from the National Survey of Family Growth (NSFG, 2006 to 2019, ages 15 to 49), the files already behind `safer-dataset/data/nsfg_partnerships.csv`. Among people whose current relationship began up to two months before the interview, women had 0.90 new partners on average in the year before it began (1,311 women) and men 1.28 (1,020 men). The survey sees about eleven of those twelve months, which makes it about 1.0 and 1.4. About half had none. Five or more were reported by 4% of women and 8% of men. Among those who already lived with the new partner the averages were lower, about half a partner.
- **MSM:** Rosenberg 2011 (doi 10.1186/1471-2458-11-189), 11,191 men in 15 US cities, 2003 to 2005. Men with no main partner in the past year had a median of five casual partners. Two things may make this too high: the men were recruited at venues, and casual partners include some seen before.
- **What it leaves out:** people in studies from clinics probably had more partners than a national survey finds. The paper's own figure is used wherever it gives one.

A couple together under six months is entered as a new partnership, and the model follows it from its first day. Every other couple is entered as established, with its time together. The model follows it from the day the couple met, with what each of them carried then (rule 33).

A partner's known infection is entered only if it is the infection being compared. A study of chlamydia in couples where one man has HIV is entered without the HIV.

16. **Trials of partner treatment (C) are compared as mixtures.** Trials rarely compare "treated" with "not treated": in both groups some partners are treated. So each group's value is a mixture of the model's two cases, weighted by the share of partners reported as treated in that group. A trial that does not report that share is listed.

17. **Untreated partner against everyone else (C).** Where a study compares people who went on having sex with an untreated partner with everyone else, everyone else is entered as having a partner who was treated.

18. **When a missing value was filled in, its effect is shown.** If the frequency of sex is filled in, the comparison is repeated at half and at twice that value. If the number of outside partners is filled in, it is repeated at half that number and at five a year, for everyone whose number was filled in, all changed together. These repeats are shown and do not count. If any of them changes whether the model agrees, the comparison is marked "depends on an assumed value". The result at the value in the table stands.

19. **Reported condom use is reduced by 15%.** A share of acts with a condom reported by a study's participants is multiplied by 0.85. This comes from the figures the project already uses for studies of condoms: three in ten people who say they always use them had some unprotected sex, taken to be half of their acts. Those figures are about people who say "always". Applying them to people who report less is an assumption, and the dataset makes the same one: it multiplies survey rates of condom use by 0.84. The survey rate filled in under rule 15 has had that reduction already and is not reduced again. The result with condom use as reported is shown beside it and does not count.

### How the study's figure is prepared

20. **Which figure, for a comparison of two groups.** First rule 10 settles what the comparison is. Then the figure for it is the adjusted one that the authors lead with in their abstract, read from the paper's own table. If there is none, or it does not compare like with like (rule 9), it is the one adjusted for the most things that does; if there is none, the unadjusted one, if that does. If the paper gives ratios only separately for each level of something the model does not describe (how common gonorrhea is in the area, for example), and no overall ratio, the comparison is listed. The unadjusted figure is shown beside the one used, where the paper has it. For C, the counts in the two groups are used.

21. **Which share, for concordance.** Everyone found first with that infection counts, whatever else they had; if the paper splits them, the counts are added up. If it gives only those with that infection alone, those are used. The infection of both partners is defined by the most sensitive method that the Diagnosis condition names. If a paper on couples of the same sex gives only the number of couples with one and with both infected, each infected person is counted in turn as the one found first: the concordance is twice the number of couples with both infected ÷ the number of infected people.

22. **Odds ratios are turned into risk ratios**, because the model gives risks and an odds ratio exaggerates when an infection is common. The risk ratio is the odds ratio ÷ (1 − *b* + *b* × odds ratio). Here *b* is the share infected in the group the ratio is taken against, in the estimate's own unit: for a model of repeated visits, the share newly infected per visit. If the paper does not give *b*, the share infected in the whole sample is used and the comparison is marked. If it gives neither, the odds ratio is used as it is and marked. Both ends of the interval are converted in the same way.

23. **Intervals.** The study's own 95% interval is used. Where it gives none, it is computed from the counts: the exact binomial interval for a share; the exact Poisson interval for a rate; for a ratio, from the standard error of its logarithm; and for a difference between two shares, by Newcombe's method, which keeps the interval between −1 and 1.

### What counts as agreement

24. **The model agrees with a study if its median is within a factor of two of the observed figure.** For a ratio between two groups, the model's median must also be on the same side of 1 as the observed ratio. A model ratio of exactly 1 means that nothing in the model differs between the two groups, so it does not agree, however close to 1 the study's ratio is.

25. **Shares are converted before the factor of two is applied.** Shares cannot pass 100%, so for an observed share above one half no model value could be twice too high. Each share *x* in A and B is therefore first turned into −ln(1 − *x*), the same conversion [scenario_model.md](scenario_model.md) uses. For a small share it changes almost nothing. For an observed share of 50%, the model agrees if it gives between 29% and 75%.

26. **Where no factor can be taken.** If a study observed no infections (possible only in a consistency check, which has no size condition), or everyone infected, or in C no more repeat infection with an untreated partner than with a treated one, the model agrees if its median lies inside the study's 95% interval.

27. **Overlap is reported beside agreement**: whether the model's 90% interval and the study's 95% interval have any value in common. Overlap never turns a disagreement into an agreement. A very wide interval on either side overlaps easily and shows little.

28. **Where the model gives the comparison group no risk at all**, the comparison keeps its role. With rule 33 this should no longer happen in kind E, because a couple with no outside partners can still carry an infection from before they met. The rule stands in case it does. A draw with some risk in the first group and none in the comparison group counts as a ratio larger than any number. A draw with none in either is left out. If the median is then larger than any number, the comparison is reported as a disagreement, "too large: no risk in the comparison group". The study found infections there, so this is a real miss and not a gap in the arithmetic. If more than one draw in ten is left out, the result is "not computed", and that does not count as agreement.

29. **The network calculation is what counts.** The scenario model computes everything twice: with partners outside the couple taken from the network model's solved population, and more simply, giving every outside partner the survey prevalence. The simple calculation's value is shown beside the other.

30. **How the results are reported.** The counts are the number of comparisons that are tests, how many agree and how many overlap. They are given for all tests, by kind of study (A to F), by place and by batch, with the direction of every miss. The number of studies is given beside the number of comparisons, because comparisons from one study are not independent: the two directions of concordance, for example, can come from the same couples. Consistency checks have their own table and are never added to the count of tests. There is no pass mark for the whole. A kind of study with no test left is reported as untested.

## Candidates

They come from three sets of literature notes made on 26 December 2026. That was a search by subject, not a systematic review, and no list of queries was kept. Some of the papers were read in full for the notes and many only as abstracts.

**For every study below, the figures are still to be read from the paper**, and the role is the one expected from the notes. The role is settled under rules 7 to 9 when the paper is read. The details of design in the tables, sizes included, also come from the notes and have not been checked against the papers. The DOIs were looked up in Crossref on 27 December 2026 and each belongs to the paper named; the PMIDs have not been checked. For a few papers the year given is that of the printed issue, a year after online publication. "Held" means the project already has a copy, "open" that one can be fetched freely, and "to fetch" that the owner would have to get it.

Three sets of pooled data are known already, read in the project's copies:

- The two sources that pool condom studies of herpes (Martin 2009 and Stanaway 2012) use the same six studies. One is the placebo group of Corey 2004. Another is the vaccine trial in couples that Wald 2001 analysed. Mertz 1992 is not one of the six.
- A source for chlamydia transmission per act (Althaus 2012) was fitted to the couples of Quinn 1996.
- The review behind syphilis transmission (Garnett 1997) uses Schober 1983.

### Partner known to be infected (kind A)

Three inputs are still to be added to the dataset for partners with a known status (rule 2). They are called "coming" inputs here. A study that one of them is derived from is a consistency check.

| Study | Design | What it would test | Expected role | Identifier | Copy |
|---|---|---|---|---|---|
| Corey 2004, placebo group | Trial of suppressive therapy in heterosexual couples, one partner with recurrent herpes | Herpes from a known partner, by sex | Consistency check: cited by the input for condoms and herpes, and by the coming input for therapy | doi 10.1056/NEJMoa035144 | held |
| Corey 2004, treated group | The same | Herpes from a known partner on daily therapy | Consistency check: the coming input for therapy is taken from it | the same | held |
| Wald 2001 | Heterosexual couples in a vaccine trial, one partner with herpes | Herpes from a known partner, by sex | Consistency check: cited by the inputs for transmission per act | doi 10.1001/jama.285.24.3100 | held |
| Magaret 2016 | African couples, the partner with herpes also has HIV | The same, with and without condoms | Consistency check: cited by the same inputs | doi 10.1093/cid/civ908 | held |
| Mertz 1992 | Heterosexual couples, one partner with recurrent herpes, followed about a year | The same | Listed: by the notes, fewer than 20 infections. It is behind no input known so far, so with 20 it would be a test | doi 10.7326/0003-4819-116-3-197 | to fetch |
| Bryson 1993 | The same, a very small cohort | The same | Listed: size | doi 10.1093/infdis/167.4.942 | to fetch |
| Mujugira 2013 | Trial of acyclovir, the partner with herpes also has HIV | Herpes from a known partner on daily therapy | Listed: population (the partner with herpes also has HIV). Not a reason for the role: it used another drug and dose, and by the notes it found no reduction in transmission, which is against the effect the model will use | doi 10.1093/infdis/jit333 | open |
| PARTNER (Rodger 2016) | Couples where one partner has HIV and is on treatment, condomless sex | HIV from a suppressed partner | Consistency check if the coming input for suppressed HIV uses it (its male couples are also in PARTNER2). Otherwise listed for size: by the notes nobody was infected by their partner | doi 10.1001/jama.2016.5148 | to fetch |
| PARTNER2 (Rodger 2019) | The same, male couples | The same | Consistency check: the coming input is to be derived from it | doi 10.1016/S0140-6736(19)30418-0 | open |
| HPTN 052 (Cohen 2016) | Trial of early treatment in couples where one partner has HIV | The same | Consistency check: the same | doi 10.1056/NEJMoa1600693 | open |
| Opposites Attract, HIV results (Bavinton 2018) | Male couples where one partner has HIV | The same | As PARTNER | doi 10.1016/S2352-3018(18)30132-2 | to fetch |

### Both partners examined (kind B)

| Study | Design | What it would test | Expected role | Identifier | Copy |
|---|---|---|---|---|---|
| Schillinger 2016 | Young heterosexual couples from clinics in two US cities, DNA tests and typing | Chlamydia concordance, each direction | Test | doi 10.1097/OLQ.0000000000000525 | open |
| Markos 2005 | Contacts of patients at one UK clinic | The same | Test, if at least half of the partners were tested (rule 9, Completeness) | doi 10.1071/sh04030 | to fetch |
| Lin 1998 | Men with urethritis and their female partners, Boston | Chlamydia and gonorrhea, men to women | Test | doi 10.1086/314485 | to fetch |
| Lycke 1980 | Patients and partners, Gothenburg, culture | Gonorrhea, each direction; chlamydia | Test for gonorrhea. Listed for chlamydia: culture misses too many | doi 10.1097/00007435-198001000-00002 | to fetch |
| Quinn 1996 | Couples at two Baltimore clinics | Chlamydia | Consistency check: cited by an input for transmission per act, and a source of another input was fitted to it | PMID 8940322 | held |
| Sena 2007 | Women with trichomoniasis and their male partners | Trichomoniasis | Consistency check: transmission per act was derived from it | doi 10.1086/511144 | held |
| Krieger 1993 | Male contacts of women with trichomoniasis, culture | Trichomoniasis | Consistency check: trichomoniasis (rule 8), and the input for how long it lasts in men cites another paper on the same men. Culture misses many infections, so the study's figure is expected to be below the model's | doi 10.7326/0003-4819-118-11-199306010-00003 | to fetch; the other paper is held |
| Bochner 2017 | African couples where one partner has HIV, both tested | Trichomoniasis, women to men | Consistency check: transmission per act was derived from it and Sena 2007 | doi 10.1136/sextrans-2016-053034 | held |
| Platt 1983; Hooper 1978 | Women named as contacts of men with gonorrhea; men exposed to infected women | Gonorrhea after one or a few acts | Listed: the model does not give that (rule 7). Transmission per act was taken from them | PMID 6417362; doi 10.1093/oxfordjournals.aje.a112597 | held |
| Schober 1983 | Contacts of patients with early syphilis | Syphilis | Consistency check: cited by the input for transmission per act | doi 10.1136/sti.59.4.217 | held |
| Towns 2018 | Male couples with early syphilis | Syphilis | Listed: size. By the notes, fewer than 20 couples had both infected | doi 10.1136/sextrans-2017-053297 | to fetch |
| Cornelisse 2017 | Male couples attending a Melbourne clinic together | Chlamydia, urethra and rectum | Listed: concordance by body site, and by the notes under 20 pairs. A test only if the paper gives concordance at any site for enough couples | doi 10.1186/s12879-016-2141-7 | open |
| Cornelisse 2018 | The same clinic, culture | Gonorrhea, three sites | Listed: by body site. The same exception | doi 10.1186/s12879-018-3003-2 | open |
| HITCH (Burchell 2010, Burchell 2011) | New heterosexual couples, Montreal | HPV passed on in new couples | Listed: it counts types the partner carried (rule 7). HPV transmission per act was derived from it, so any other figure in these papers that the model can give would be a consistency check | doi 10.1093/infdis/jir644 (2011) | held |

### Repeat infection by whether the partner was treated (kind C)

| Study | Design | What it would test | Expected role | Identifier | Copy |
|---|---|---|---|---|---|
| Niccolai 2011 | Women treated for chlamydia, seen again at four months | Reinfection by an untreated partner | Test. By the notes only just large enough | doi 10.1136/sti.2010.045484 | open |
| Golden 2005 | Trial of treating partners without an examination; women and heterosexual men | The same, chlamydia and gonorrhea | Test, if the paper gives the share of partners treated in each group | doi 10.1056/NEJMoa041681 | to fetch |
| Schillinger 2003 | Trial of women taking treatment to their partners, five US cities | The same, chlamydia | Test, on the same condition | doi 10.1097/00007435-200301000-00011 | to fetch |
| Lyng 1981 | Trial of partner treatment against placebo | The same, trichomoniasis | Listed: size. By the notes, fewer than 20 repeat infections. The only trial with an untreated group, so it is shown first among those listed | PMID 7018164 | to fetch |
| Kissinger 2006 | Trial of partner treatment, trichomoniasis | The same | Test, if the paper gives repeat infections and partners treated in each group; the abstract does not | doi 10.1097/01.olq.0000204511.84485.4c | to fetch |
| Schwebke 2010 | Trial of partner treatment, trichomoniasis | The same | As Kissinger 2006 | doi 10.1097/OLQ.0b013e3181dd1691 | to fetch |
| Kissinger 2005 | Men with urethritis, treatment assigned by month | The same, chlamydia and gonorrhea | Listed: completeness. By the notes, under half were tested again | doi 10.1086/432476 | to fetch |
| Whittington 2001 | Women treated for chlamydia, five US cities | The same | To be decided: the abstract gives no figures by partner treatment | doi 10.1097/00007435-200102000-00011 | to fetch |
| Batteiger 2010 | Young women followed for years, infections typed | Share of repeat infections that come from the same partner | Listed: the model does not give that share | doi 10.1086/648734 | open |

### Outside partners (kinds D and E)

| Study | Design | What it would test | Expected role | Identifier | Copy |
|---|---|---|---|---|---|
| Gray 2025 (Opposites Attract) | Male couples in three countries where one partner has HIV, tested repeatedly for chlamydia, gonorrhea and syphilis | Your own outside partners, MSM (D), for the partner with HIV and the one without | Test. If the paper gives figures by infection only without adjustment, the outcome is the infections together (rule 10) | doi 10.1071/SH24208 | open |
| Gray 2025, both partners infected | As above | Concordance in male couples (B) | Listed, unless the paper gives it for one infection at a time with at least 20 partners infected too | the same | open |
| Niccolai 2011, second comparison | As under kind C | Chlamydia by whether you had sex with a partner not known to be monogamous (D) | Test, if the figure is adjusted for your own partners | as above | open |
| Kenyon 2017 | Women in Alabama, tested every three months | Trichomoniasis by whether your partner has others, as you believe (D) | Test. In `EXCLUDED_REFERENCES.md` for another purpose, the number of the woman's own partners | doi 10.1097/OLQ.0000000000000668 | open |
| Drumright 2004, with Gorbach 2005 | New couples in San Diego, both interviewed and tested | Curable infections by the partner's own report of others (E) | Test, if the paper adjusts for your own partners and has 20 infections | doi 10.1097/01.olq.0000129949.30114.37 | to fetch |
| Staras 2009 | Young patients at a Pittsburgh clinic | The same, as you believe (E) | Listed: the outcome includes genital warts, which the model does not have, and herpes | doi 10.1097/OLQ.0b013e3181901e32 | open |
| Weir 2015 | Survey at social venues in Jamaica | Curable infections by whether your partner has others, as you believe (E) | Test only if the paper separates HIV from the curable infections (by the notes the outcome includes it), and if the comparison is among people with one partner or adjusted for their number | doi 10.1177/0956462414529096 | open |
| Jennings 2004 | Young women at a Baltimore clinic | Chlamydia and gonorrhea by the main partner's others (E) | Test, if the comparison is among people with one partner or adjusted for their number, and the paper gives an overall ratio. By the notes the association depended on how common gonorrhea was in the area (rule 20) | doi 10.1097/01.olq.0000145850.12858.87 | to fetch |
| Janulis 2023 | Young MSM and transgender women, Chicago, tested yearly | Main and casual partners; frequency of sex | Listed: change in odds for each additional partner. Already set aside for that reason in `EXCLUDED_REFERENCES.md` | doi 10.1177/09564624231173728 | open |
| Wilkinson 2017 | MSM at Melbourne clinics, grouped by behaviour | Monogamous men against others | Listed: design. The groups are built from several behaviours at once, not from outside partners or time together | PMID 28338951 | to fetch |
| PARTNER2, HIV from outside the couple | As above | HIV from your own outside partners | Listed: a level that depends on outside partners (rule 12) | as above | open |
| Fenton 2001 (Natsal-2) | British survey, chlamydia by marital status and overlapping partners | Outside partners, heterosexual people | Consistency check if the paper gives a comparison the model can make, otherwise listed. The network model is fitted to this survey's chlamydia | doi 10.1016/S0140-6736(01)06886-6 | held |
| Andersson 2021 | Members of Swedish swinger clubs | A couple with many outside partners | Listed: a level that depends on outside partners, and by the notes under 20 infections | doi 10.1177/0956462420973108 | open |
| Spauwen 2015; Dukers-Muijrers 2010 and 2017 | Swingers at Dutch clinics | The same | Listed: levels, not a comparison of couples | doi 10.1136/sextrans-2014-051626; 10.1136/sti.2009.041954; 10.1136/sextrans-2016-052807 | to fetch; 2010 open |
| Lehmiller 2015; Platteau 2017 | Online surveys | Open against monogamous couples; swingers | Listed: infections as reported by the participants | doi 10.1111/jsm.12987; 10.1080/0092623X.2016.1263702 | to fetch |

### HPV and hepatitis B in couples (kind F, and what cannot be compared)

| Study | Design | What it would test | Expected role | Identifier | Copy |
|---|---|---|---|---|---|
| Nyitray 2014 | Heterosexual couples in Tampa, followed for two years | New HPV by time together (F) | Test, if the figures by time together count new detections in all the couples. Listed, if they count only types the partner carried at the start (rules 7 and 11). Consistency check, if any of the men belong to the HPV in Men study (Giuliano 2011), which also recruited in the Tampa area and from which the model's duration of HPV is derived. That is not the Health in Men cohort the network model uses | doi 10.1093/infdis/jit615 | open |
| Hernandez 2008; Widdice 2013; Mbulawa 2013; Nyitray 2012 | Couples tested repeatedly, or once, for HPV types | HPV from a partner known to carry it | Listed: the model cannot describe that partner (rule 7) | doi 10.3201/eid1406.0706162; 10.1093/infdis/jit018; 10.1016/j.jinf.2013.03.009; 10.1093/infdis/jis327 | open, except Mbulawa: unknown |
| Roumeliotou-Karayannis 1985; Redeker 1975; Szmuness 1975; Perrillo 1979; Inaba 1979; Ko 1989; Papaevangelou 1983 | Spouses of people with acute or chronic hepatitis B | Hepatitis B from a known partner | Listed: the same reason, and none reports a rate over time from a long-term carrier | PMID 3890398; 1101065; 1166979; 437428; doi 10.1136/sti.55.5.366; PMID 2921601; 6371152 | mostly to fetch |

Reviews that pool these studies (Ferreira 2013, Hosenfeld 2009, Balaji 2020, Reiter 2010) are not candidates. The studies behind them are.

## What is expected beforehand

These are Claude's expectations, not results. No model run is behind them. They were written before rules 31 to 33 were added, and are left as they were. Rule 33 bears most on the comparisons that rule 28 was expected to settle (Weir 2015, Jennings 2004): that disagreement is no longer certain. "Agreement" is agreement under rules 24 to 28. A dagger (†) marks a line whose direction, or whose whole outcome, is fixed by how the model is built, so that it could not have come out otherwise.

One reason runs through the comparisons by outside partners. In the model, everyone described as having no outside partners has none. In a study some of them do, and that brings the two groups closer together.

**Tests, or likely tests**

| Comparison | Agreement expected | Direction of the error | Why |
|---|---|---|---|
| Chlamydia concordance, both directions (Schillinger 2016, Markos 2005, Lin 1998) | Yes | Model too high | At the dataset's frequency of sex, most infections pass before they clear |
| Gonorrhea concordance, men to women (Lin 1998, Lycke 1980) | No | Model too high | The dataset's own note says its value per act gives more transmission in a partnership than studies of partners report |
| Gonorrhea concordance, women to men (Lycke 1980) | Yes | Model too low | Transmission per act to men is lower in the dataset, and by the notes this study found as much in this direction as in the other |
| Repeat infection, untreated against treated partner (all of kind C) | No | Difference too large; that it is above zero is fixed † | In the model the couple goes back to sex at its usual rate, and the partner stays infected until a routine test or symptoms find the infection, or it clears. In real life some couples part or wait, and some partners are treated elsewhere |
| Your own outside partners, male couples (Gray 2025) | Yes | Contrast too large; that it is above 1 is fixed † | Unreported outside sex narrows the study's contrast. In both groups the partner also has outside partners, which narrows the model's |
| Your partner has others, trichomoniasis (Kenyon 2017) | Yes | Contrast too small; that it is above 1 is fixed † | By the notes the study's contrast is large. In the model both groups also have the risk from the women's own outside partners, which narrows it |
| Your partner has others, new couples (Drumright 2004) | No | Contrast too small; that it is above 1 is fixed † | In both groups the partner may have brought an infection from before the couple met, and a few months is little time to add to that |
| Your partner has others (Weir 2015, Jennings 2004) | No | Contrast too large; that it is above 1 is fixed † | People often do not know whether their partner has others, so the study's groups are mixed. If the comparison is among people with one partner, rule 28 makes the disagreement certain † |
| A partner not known to be monogamous (Niccolai 2011, second comparison) | No | Contrast too large | By the notes the study found no excess. The model cannot give a ratio of 1 or less here, so if the paper bears that out the disagreement is certain † |
| HPV by time together (Nyitray 2014) | No | Contrast too small | By the notes the study's contrast is very large. In the model both groups also have the same risk from new outside partners, unless the paper calls the couples monogamous |

**Overall, fewer than half of the tests are expected to agree**: most of the concordance comparisons, few of those by outside partners, and none of those by partner treatment.

**Consistency checks**

| Comparison | Agreement expected | Direction of the error | Why |
|---|---|---|---|
| Herpes, Corey 2004, untreated group, women | No | Model about two to three times too high | A rough calculation from the inputs, made by hand while the model was being designed; it is not a run of the model. The input for transmission per act is the middle of two studies about thirty-fold apart, and this trial lies near the lower one |
| The same, men | Yes | Model too high | The two studies are less far apart for men, and this trial lies nearer the middle |
| Herpes, Wald 2001, both sexes | No | Model too high | The input is the middle of this study and Magaret 2016, and this is the lower one |
| Herpes, Magaret 2016 | Yes | Not predicted | Two differences pull in opposite directions. The input is below this study's chance per act without a condom. But most acts reported in it were with condoms, which protect less against herpes in the model than in this study |
| HIV from a suppressed partner | Yes † | None | The input is to be taken from these studies |
| Trichomoniasis concordance, Sena 2007 | Yes | Not predicted | Transmission per act was derived from this study and Bochner 2017, in much the same way, and lies between them |
| Trichomoniasis concordance, Bochner 2017 | No | Model too high | The same, and this is the lower of the two |
| Trichomoniasis concordance, Krieger 1993 | No | Model too high | Culture misses many infections |
| Syphilis concordance, Schober 1983 | No | Model too high | The input reproduces about this share over the few encounters of a new partnership. An established couple has many more |

**Herpes by time together** is not a comparison under the rules. It will be shown as context, from Corey 2004. By the notes, couples together for longer had fewer new infections in that trial. The model will not show this, because its chance per act is the same for every couple. Couples in whom herpes passes easily have mostly passed it on already, so they are missing from a study of uninfected partners.

Known differences between the studies and the model that no rule corrects:

- **People are found because they are ill.** Concordance studies start from patients at clinics, often with symptoms, or from contacts who were traced. The model gives a random moment in a couple's life. Its transmission also leaves out sex during symptoms.
- **Concordance does not say who infected whom.** The model allows either direction, as the studies do. Its answer also depends, to a smaller degree, on both partners' outside partners, which few studies report.
- **The outside partners are those of 2026**, vaccinated against HPV and hepatitis B as people are now. Most of the studies are older. The couple itself is entered as unvaccinated unless the paper says otherwise (rule 15).
- **A factor of two is a wide margin.** It is the margin the network model's tests use. For a ratio near 1 it is hard to fail except by direction, so the direction of the errors, and whether they repeat across studies, will matter more than the count.

## Results

The comparisons have not been run.
