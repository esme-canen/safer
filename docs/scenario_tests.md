# Testing the scenario model against observed couples

**Status: the comparison was run once, on 28 December 2026. The results are [below](#results), and the test is closed.** Written on 27 December 2026. The rules, the choice of studies and the way each one is compared are Claude's. The project's owner read them and approved them on the same day, before they were committed. The owner asked for the project's models to be checked on observed data; doing it with couples, and in this form, is Claude's proposal.

The [scenario model](scenario_model.md) gives one person's risk of each infection from a described situation: their partners, those partners' partners, and what each of them does. This document says how it will be compared with studies of real couples. It is committed before any comparison is computed, so that the rules cannot be shaped by the results. The commit that adds this file fixes them (`git log --diff-filter=A -- docs/scenario_tests.md`). Any later change is recorded here, with its date and reason.

**Changed on 27 December 2026, the day the rules were first committed.** No study's figures had been written down for the test, and no comparison had been computed. The owner made three decisions on the points rule 2 had left open. How each is written into the rules is Claude's.

- **Count what the study could have counted.** A study cannot tell a second infection from one that never went away, unless it saw the first one end. The model now counts under the same limit (rule 31; changes in kinds B to E under rule 11).
- **Couples may carry an infection from before they met**, whatever they do about other partners. A couple is no longer assumed to start free of curable infections (rule 33; changes in rules 15 and 28 and in kinds B and E).
- **No comparison at a body site the study did not test** (rule 32).

Later the same day, still before any figure or comparison, the number of partners people had before the couple met was changed from five a year for everyone to figures taken from surveys (rule 15).

**Added on 27 December 2026, after the papers were read and before any value of the model was computed for a study.** Nothing in the rules was changed, except when the freeze of the model begins (rule 2). What was added:

- how the rules were read where they left something open: ["How the rules were read"](#how-the-rules-were-read);
- the changes made to the model before the test, under rule 2;
- the role each study has now that its paper has been read, in the tables of candidates;
- dated notes, marked as such, where something above or below them no longer fits.

The entries were then checked against the papers a second time. That brought in two more tests, Schwebke 2010 and Schillinger 2003's comparison by the woman's own new partners, and one more consistency check, Mujugira 2013. Claude knew the figures of all three when it decided this. No test was taken out. What the three could do to the model differs:

- *Schillinger 2003* found fewer infections among women with new partners. The model's ratio is above 1, so it is a certain miss. *(Not certain since later on 28 December 2026: see [below](#what-is-no-longer-certain).)*
- *Schwebke 2010* found fewer repeat infections where fewer partners were treated. The model gives a difference the other way. It still agrees if that difference is inside the study's interval, which reaches +6.7 points.
- *Mujugira 2013* found no benefit from daily therapy, and the model's input says that therapy roughly halves transmission. But what is compared is the level of infection on therapy, and that level is high. The model is expected to be too high for herpes, so it may agree more easily. A consistency check never counts in any case.

**Corrected on 28 December 2026, after a review of the entries and of the code, and still before any value of the model was computed for a study.** Two readings are new: what holds before a study's first day, and what completeness is counted over. One figure of a situation changed, the share of partners treated in Schwebke 2010. The model now follows that study through its test of cure too. The passages on Gray 2025, on Kenyon 2017 and on which way the choices lean were rewritten. No role changed.

**Changed later on 28 December 2026, still before any value of the model was computed for a study.** Partners can now notify each other of a diagnosis, in the model and in these studies. Each study's couples get the routine tests and the notification to be expected of their population. Rule 15's row on testing was replaced for this, and the old one is still shown. ["Testing and notification in each study"](#testing-and-notification-in-each-study) says what each study gets and why. Three misses that were certain no longer are. No figure of a study and no role changed.

**The last change of 28 December 2026, still before any value of the model was computed for a study.** Five studies report on notification: four of them how often partners were notified, and four how often partners were then treated (three report both). Their couples now get those figures, in place of the usual ones. How the comparison will be run was settled as well: ["How the comparison is run"](#how-the-comparison-is-run). ["Settled before the freeze"](#settled-before-the-freeze-five-studies-get-their-own-figures) has the figures and the reason.

The figures, situations and roles are in [`safer-dataset/data/couple_targets.yaml`](../safer-dataset/data/couple_targets.yaml), with the words of the papers they were taken from.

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

*Added on 27 December 2026, after the papers were read.* No study is left that could test kind A (a partner known to have herpes or HIV) or kind F (HPV by time together). In kind B none is left for syphilis, for trichomoniasis or for male couples. Hepatitis B is not tested at all. The only test in male couples is Gray 2025, by their own outside partners.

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

   *Record, 27 December 2026: the freeze starts later than this rule says.* The first batch is the commit that adds `safer-dataset/data/couple_targets.yaml` (`git log --diff-filter=A -- safer-dataset/data/couple_targets.yaml`). **That commit does not open the test and does not freeze the model.** The project's owner asked for something to be built first: people telling their partners about a positive test, because people do so at least some of the time. The freeze starts with a later commit, made once that is built and before any value is computed for a study. It will be named here: **not made yet**. From then on the model does not change until the test is closed. The order of work is the owner's request. Writing it down as a change to this rule is Claude's.

   - *Why it matters.* On couples from the model's own scenarios, nobody being told was compared with everyone being told and treated the same day. The share of couples with both infected moved by under 0.1 for women and men and by up to 0.3 for MSM. The ratio between two groups in kind D moved by three times or more in some couples. So this can decide a comparison of kind D. It hardly matters in kind C, where the studies report how many partners were treated.
   - *Two of those couples come close to a study (noted on 28 December 2026).* No entry of the file was run. But the couples were given two years together and tests every three months for a year, and were read out by whether one of them has two outside partners or none. For women and trichomoniasis that is nearly the comparison of Kenyon 2017. For male couples it is close to that of Gray 2025, one infection at a time. The ratios were printed, before those two entries were final. So for these two the figures were not strictly settled before anything like the model's value had been seen. Rule 1 does not foresee this.
     - *What was printed* (medians, 200 draws, nobody told). Women and trichomoniasis, a partner with two outside partners against none, in a couple where she has none: about 640, against the study's 4.8. Male couples where the partner has two outside partners, a man with two of his own against none: 6.2 for chlamydia and 4.9 for gonorrhea, against the study's 2.4 and 2.9 for three infections together. The situations differ from the studies' in ways that matter. Above all, the woman in Kenyon 2017 has some outside partners of her own, which brings such a ratio down. So these are not the model's values for the studies.
     - *What follows.* Both point to the model missing the study, by making the contrast too large. Taking the two out of the count now would therefore favour the model. **They stay tests**, marked `seen` in the file, and the total is given again without them. That is Claude's choice, and the owner can change it before the freeze. Nothing in the model or in the two situations was changed because of what was printed.
   - *Which way it leans.* Claude had seen the studies' results when this was decided. Telling makes the model's contrast larger in kind D. For Kenyon 2017 the expectation written below is that the model's contrast would be too small. **By that expectation the change moves the model towards the study.** By what was printed it moves the model away, because the contrast was already too large.
   - *What keeps it honest.* How often people tell, and how soon, will come from studies of notification, not from the studies here. It will be fixed before any value is computed. Until then every situation in the file says that nobody is told. Where this document calls an outcome certain, it is for a model in which nobody is told, and that is to be looked at again in the same step. What each study gets instead will be settled with that step and recorded here. Rule 3 allows it, because no entry has a value yet.
   - *Settled later on 28 December 2026, with no value computed for any study.* Notification is built. The process and its values were fixed in [scenario_model.md](scenario_model.md), "Partners notifying each other", before any result, and come from studies of notification. None of the studies tested here is behind those values. Three of the owner's decisions bear on the studies: a study's couples get the testing and the notification to be expected of its population, which is what the paper reports or else the usual values; trichomoniasis is notified like any other infection; and nobody has a routine test for it, apart from the study's own. The values for each study, and the replaced row of rule 15, are Claude's and not reviewed by the owner. They were chosen knowing the studies' results, and, for Kenyon 2017 and Gray 2025, knowing the numbers printed above. *(Later that day five studies got the notification figures of their own papers, for their own couples only. The values used for everyone else still rest on none of the studies here.)* Since then, trial results of notification have been seen for the model's own scenarios. One of them, `couple_theirs_known_2`, is a couple close to those of Kenyon 2017 and Gray 2025. They compared one couple under different settings of notification, which is no study's comparison, and nothing here was chosen or changed because of them. *(It was made later that day; see the record of the freeze below.)*

   *Record of the freeze, 28 December 2026.* The freeze commit is `689635a` (dataset v0.51). From it until the test is closed, the model, its inputs, the studies' entries and the program that compares them stay as they are.

   These are the other changes made before the freeze. No value for any study had been computed when they were made. More detail is in [scenario_model.md](scenario_model.md), "Changes made after the numbers were seen".

   | Change | Whose | Reason |
   |---|---|---|
   | The three inputs for a partner of known status were added (dataset v0.47) | Claude, as foreseen above | A situation with such a partner needs them |
   | HIV whose virus is suppressed is not transmitted: the input is zero, with no range (v0.48) | The owner | It is the public health message, and no study saw an infection from a suppressed partner |
   | A couple or a group is followed from the day it met, with what each person carried then (v0.48). This holds for every infection, not only the curable ones that rule 33 names | The owner for couples; Claude for the other groups and the lasting infections | Rule 33. One person can't have two different pasts |
   | The numbers of partners in the model's own scenarios depend on the kind of person, in place of five for everyone (v0.48) | The owner; the values are Claude's | Surveys support five for MSM and not for heterosexual people. It changes no study's situation, which rules 13 to 15 set |
   | Ways of reading the model as a study would have counted: kinds A to F, with the study's own visits, tests, body sites and treatment | Claude, as foreseen above | Rules 11, 31 and 32 |
   | The headline of a group in which a new partnership joins an established one uses what the established part holds on the day you join. Before, it used an approximation (v0.49) | Claude | The approximation gave up to 2.3 times too little gonorrhea. This is for the four curable infections only. HPV in such a group is worked out as it was before. No study here has such a group |
   | Days infected, infections a year and the measure of how many infections go round a group are those of the coming year for a group that begins today, as they already were for an established one (v0.49) | Claude | New and established groups could not be compared. No comparison with a study reads these figures |
   | Partners notify each other of a diagnosis of a curable infection or HIV (v0.50) | The owner; the values and the details are Claude's | People do so at least some of the time. See the record above |
   | Someone found to have HIV can't catch it again, with or without notification. Nor can someone who knew of their HIV on joining, which nobody on PrEP is taken to do. And someone whose HIV is found through a notice notifies all their partners (28 December 2026) | All three are Claude's: the first is a mistake put right, the second a choice, and the last a reading of the owner's rule that people with HIV tell their partners | It changes no figure for a study. The only comparisons for HIV here are with a partner whose virus is suppressed, who passes nothing on |
   | Rule 15's row on testing was replaced (28 December 2026) | Claude, to carry out the owner's decision that couples get the testing to be expected of their population | "None for everyone else" was wrong for American women at clinics, many of whom were found by screening, and a yearly test is more than men in Australia had |
   | Ways of reading the model with notification: before a study and during it, after a visit's finding or not, one infection apart (28 December 2026) | Claude | Without them the row on notification in rule 15 could not be carried out |
   | Rule 18's repeats also cover notification and routine tests (28 December 2026) | Claude | These values are as uncertain as the filled ones. Repeats don't count, but one that changes whether the model agrees gives the mark "depends on an assumed value" |
   | Five studies get the notification figures of their own papers (28 December 2026) | The rule is the owner's: what the paper reports, otherwise the usual values. The figures and their reading are Claude's | See ["Settled before the freeze"](#settled-before-the-freeze-five-studies-get-their-own-figures) |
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

15. **What the paper does not give is filled in from this table.** Nobody chooses a value study by study. *(28 December 2026: that no longer holds for routine tests and notification. Their two rows ask what was usual among each study's people, and Claude answered that study by study. ["Testing and notification in each study"](#testing-and-notification-in-each-study) has each answer with its reason.)*

| Missing | Value used |
|---|---|
| How often a couple has sex | The dataset's figure for an established couple in that place (about 86 times a year; about 79, anal sex, for MSM). For couples together under six months and for partners who are not main partners, its assumed figure for an ongoing partner (50), as in the model's own scenarios |
| Condoms in the couple | None. For couples together under six months, the survey rate the model uses with new partners |
| Time together | Two years |
| Whether either has outside partners | None for anyone in a group defined by having none. Also none if the paper says the couples were monogamous. Otherwise one new partner a year each |
| How many, for a person known to have outside partners | Two new partners a year |
| Condoms with outside partners | The survey rate the model uses with new partners |
| New partners a year before the couple met | Women with male partners: 1. Men with female partners: 1.5. MSM: 5. WSW: 1, by assumption. See the note below |
| Testing, *as it stood until 28 December 2026* | Where the study tested and treated people at its visits, the time between visits. Otherwise yearly for men in male couples, and none for everyone else |
| Testing, *since 28 December 2026* | Where the study tested and treated people at its visits, the time between visits. Otherwise, where a survey gives the share of such people, in that country and near that time, who were tested in a year for what the study tested, the interval is 365 days ÷ that share. If the nearest year is outside the study's years, the value is marked assumed. Without such a survey: yearly for men in male couples, and none for everyone else. Never a routine test for trichomoniasis |
| Whether partners notify each other, *added on 28 December 2026* | What the paper or a source about that population says was usual there. Otherwise the values of the setting `usual` for a main partner in [scenario_model.md](scenario_model.md) |
| Vaccines against HPV and hepatitis B | None |
| Whether a partner with herpes takes daily therapy | Entered as known to be infected, with therapy not stated. For that the model uses the dataset's transmission per act, lowered by up to 40% in some draws because some such people take therapy |

The values in this table that do not come from the dataset are Claude's round figures.

*Testing (28 December 2026).* The model tests at even intervals. So an interval of 365 days ÷ the share is the one at which that share of people has a test in any one year. In life some people are tested often and many never.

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

## How the rules were read

*Added on 27 December 2026, corrected and added to on 28 December.* The rules left some things open, and reading the papers brought up more. This section says how each was settled. **The readings are Claude's, and the project's owner has not reviewed them. They were made knowing the studies' results, and before any value of the model was computed for a study.** The rules themselves stand as they were, except when the freeze begins (rule 2). The numbers in brackets are the rules that a reading belongs to.

### Readings that decide whether a comparison counts

These matter most, because they were made knowing the figures. Each says what it takes in or out, and which way that leans. Two facts about the model make the direction plain. It was expected to be too high for most of the figures on couples with both infected, and too large for the difference between treated and untreated partners. And its ratio between people with and without other partners of their own is above 1 whatever its figures, in the six tests of that kind outside Gray 2025. In each, the two groups start the same, and one of them can also be infected from outside. So a study that found a ratio above 1 agrees on the direction by itself, and one that found less than 1 is a certain miss. (For the tests made after a treatment this depends on the reading "since treatment" below. It also takes nobody to be told of a partner's diagnosis.)

*Note, later on 28 December 2026.* The remark in brackets now matters, because partners do notify each other. The ratio by a person's own partners is still expected to be above 1, but the model no longer fixes that, and no miss among these six tests is certain. Where the bullets below call such a miss certain, or say that the direction is right by itself, read "expected". The reason is under ["What is no longer certain"](#what-is-no-longer-certain).

**They bring a comparison in:**

- **Comparisons by a person's own new or other partners are included** (9, 10). Seven papers have one that the candidates' tables did not name: Golden 2005, Schillinger 2003, Kissinger 2006, Whittington 2001, Niccolai 2011, Drumright 2004 and Jennings 2004. The rules' wording admits them. Six are tests, and Whittington's is listed for the reason below. *Leaning:* three of the six found ratios below 1 and are certain misses (Schillinger 0.91, Drumright 0.56, Jennings 0.97). The other three start with the direction right. They found 1.2, 1.66 and 1.69, and the model agrees with any ratio from just above 1 up to 2.4, 3.3 and 3.4, so they are easy to agree with. If those three agree, keeping all six hardly moves the share of tests that agree, which was expected to be under a half.
- **"A new partner since treatment" counts from the day of treatment** (13, 28 December 2026). Four tests compare people treated in the study by whether they have had a new partner since: Golden 2005, Schillinger 2003, Kissinger 2006 and Niccolai 2011. (Whittington 2001 has the same comparison, which is listed.) The two groups differ from the study's first day on. Until then both have the number of partners that the paper gives for everyone in it, so an untreated partner carries the same in both. *What it replaces:* the model first gave one group its new partners for the couple's whole past, and the other none. That is not what the studies asked, and rule 13 says that groups differ only in what is compared. It also has an odd effect. If someone has always had others, their own infection says less about their partner, who is then less likely to infect them again. In couples made up for the purpose (women with women, and MSM) the ratio was below 1 in most draws where few partners were treated. *Leaning:* both ways. It makes Schillinger 2003 a certain miss, and it gives the other three the right direction by itself.
- **Schillinger 2003's comparison by the woman's own new partners is a test** (9, 16), although the paper does not say how many partners were treated, which its situation needs. Rule 16 lists a study for that only if it is a trial. The share is assumed: 0.80, the share of women who gave him the medicine or an information sheet, which is a ceiling. It is run again at half of that. *Leaning:* against the model, which misses it whatever the share. Niccolai 2011's comparison of the same kind is treated alike. Its 0.79 is a stand-in too: the share of women who did not go on having sex with a partner not known to be treated, 29 of whom had had no sex at all.
- **Several visits are chained where people leave the study when they are found infected** (9, 11): the chance of being found by the second visit is worked out from the share at each. Completeness asks for one test after the start, and both studies meet that at the first visit (66% and 61%). *What it does:* Schwebke 2010 becomes a test, with 28 infections in place of 15. *Leaning:* against the model there, because fewer women were infected again where fewer partners were treated (−4.9 points). It is not a sure miss: the interval reaches +6.7 points, and the model agrees if its value lies inside. Whittington 2001 would be a test without it, on a slightly smaller difference (2.7 points at the first visit, 3.3 chained), so there it is slightly kind to the model. Each study's first visit alone is shown beside it.
- **A swab from a woman's urethra counts as the same site as her cervix, vagina or urine** (32). Rule 32 doesn't name it. Urine passes through the urethra, and the model has one genital site for women. Four tests depend on this: both directions of Schillinger 2016 and both of gonorrhea in Lycke 1980. Without it they would be listed, and kind B would have no test. *Leaning:* towards the model, if anything. All four found high shares (69% to 79%), and those are easier to agree with for a model that runs high.
- **Schillinger 2016 is two tests, one for each direction** (10, 21). In 70 of its 128 couples both were infected, and the paper doesn't say who was found first. Each infected person is therefore counted in turn as the one found first: 70 of 96 women and 70 of 102 men. Rule 21 says this for couples of one sex, and here it is extended to women and men. It is also the question the model answers: the chance that the partner is infected, given that you are. But a couple with both infected could come into the study through either of them, so there are too many such couples in it, and that can only push the shares up. If half of the 70 had come in through each sex, the shares would be 57% and 52% in place of 73% and 69%. *Leaning:* **this is the kinder choice for a model that is too high, as this one was expected to be.** The model agrees with the two figures from 48% to 93% and from 44% to 90%. With one figure for both sexes together, 70 of 128 or 55% (46% to 64%), it would agree from 33% to 79%. Whether it agrees with 55% is reported beside each of the two, and not counted. The file holds that figure as a number, and the report prints it.
- **In a trial with three groups, medicine for the partner is compared with the paper's own reference group** (10, 16). *Leaning:* for Kissinger 2006 this makes a test, with exactly 20 infections, that the model can hardly fail. The two groups differ by only six points in the share of partners treated, and the study's interval reaches +3.9 points. To pass that, an untreated partner would have to add 64 points to a woman's risk within 28 days. For Schwebke 2010 it picks the comparison that goes against the model.
- **Gray 2025 is a test for both partners** (10). That its Table 5 is about the outside partners of the man with HIV is an inference, and the paper can be read both ways (HPP is the partner with HIV, HNP the one without).
  - *For it:* the years with outside sex differ from those in the table for the other man (243.9 and 375.7), while that man's other answers, except the one on PrEP, cover nearly the same years in both tables. The text writes "having anal sex with other partners and the HNP having used PrEP": it says whose answer the second is, and not the first. And the questionnaires asked the man with HIV "with less detail about sexual agreements and acts related to condomless anal intercourse", which is less and not nothing.
  - *Against it:* the methods list the questions about sex with others and then say: "The HPP was not asked these questions due to legal risks".
  - *What settles nothing:* the sums of person-years. In Table 5 outside sex adds up to 574.4, almost the 574.6 of living together, a question both men were asked. But the man's own answers on schooling and work add up to 559.0 and 561.3. The other man's add up to anything from 439.5 to 608.3. An earlier version of this passage gave only the sums that fit.

  If the inference is wrong, the figure is about your partner's others without adjustment for your own, and would be listed. *Leaning:* towards the model, because the ratio is above 1 (2.87). The total is given with and without it.

**They leave a comparison out:**

- **In a trial of partner treatment the trial is the comparison** (10, 17). Golden 2005 and Kissinger 2006 also report people who went on having sex with an untreated partner, which rule 17 covers. That asks what the trial asks (kind C), for the same infections and the same people, so only one of the two can count. The trial does, because its groups were drawn by lot. Rule 10 could be read the other way, since it puts what people did before what they agreed or believed. *Leaning:* the two figures left out point in opposite directions: 2.6 times as many infections in Golden, and 0.66 times in Kissinger. They are shown beside the trials.
- **Completeness counts people with a test result, not people in the groups compared** (9, 28 December 2026). The rule's words are "have a test result", and rule 10 itself leaves people out when it compares the highest group with the lowest. *What it does:* it decides the role of Whittington 2001's comparison by whether partners were treated. 66% of the 1,194 women were tested at the first visit, but only the 595 who answered the question about their partners are compared, which is 50%, and at the second visit 410, which is 34%. If the condition were read on those, it would be missed by two women at the first visit, and the comparison would be listed. In Kenyon 2017 the two groups compared have 49% of the visits, because two answers between them and "unknown" are left out. *Leaning:* it lets in one test of kind C, which is expected to go against the model, and one of kind D.
- **Whittington 2001's comparison by the woman's own new partners is listed** (9, Completeness). It was made only at the second visit, which 42% of the women attended. The test from the same paper uses that visit as well, but it also has the first. *Leaning:* against the model, since the ratio is above 1 (1.3).
- **A trial that does not give the share of partners treated is listed** (16), as the rule says: Schillinger 2003's own trial.
- **Fenton 2001 is listed** (9, Design). Its comparison group is everyone without overlapping partners, single people and people with no partner among them. *Leaning:* against the model, since both ratios are above 1. It could only have been a consistency check.
- **PARTNER's male couples are listed** (10), because PARTNER2 contains them. No infection was seen in either, so it makes no difference.
- **Rates by the partner's others that are not adjusted for your own partners are listed** (9, Like compared with like), as the rule says: in Golden 2005, Niccolai 2011, Drumright 2004 and Jennings 2004. Drumright's figure is adjusted, but for the partner's number of partners and not for your own. *Leaning:* against the model in three, where the printed ratio is above 1. It favours the model in Niccolai 2011 (0.78), which would have been a certain miss.
- **Weir 2015 is listed** (32), because the paper doesn't say which body sites were sampled. Its ratio is also for an outcome that includes HIV. A figure in the paper shows each infection by itself, but its bars are not in the copy held. *Leaning:* against the model, since the ratio is above 1 (1.3).

**They settle a role in another way:**

- **Mujugira 2013 is a consistency check, not listed** (8, 9). Its couples are Magaret 2016's, which two inputs cite, and rule 8 comes before rule 9. *Leaning:* none that can be told, and a check never counts. The trial found no benefit from daily therapy, and the model's input says that therapy roughly halves transmission. But the figure compared is the level on therapy, 5.9 per 100 couple-years, and a high level is easier to agree with for a model that runs high.
- **Completeness can't be judged in Schillinger 2016 and Lycke 1980** (9). Neither gives the number of partners named, and both leave out people whose partner didn't come. They pass by the rule's fallback, which counts one partner for each person found first and is then met by itself. Lycke 1980 also counts partners and not patients: 112 partners of 99 men, and 89 partners of 88 women. The interval takes them as independent, so it is slightly too narrow. Lin 1998, the only study of both partners to print the number named, fails (16%). *Leaning:* it lets in all four tests of kind B, and nobody knows how much is missing from them.

**Tests whose outcome is certain** are marked in the file and counted like the others. The total is given again without them, again without Gray's Table 5, and again without the tests of Kenyon 2017 and Gray 2025, for which something close to the model's value had been seen (the record under rule 2). They are Kissinger 2006's trial, an agreement, and three misses: Schillinger 2003, Drumright 2004 and Jennings 2004, each by the person's own partners.

*Since later on 28 December 2026 only one is left: Kissinger 2006's trial, an agreement.* The marks on Schillinger 2003, Drumright 2004 and Jennings 2004 were taken off the file, and a note there says why. They stay tests. The other two counts, without Gray's Table 5 and without Kenyon 2017 and Gray 2025, are given as before.

### Readings about how a situation is written

- **"Always uses condoms" is a share of people, not of acts** (13, 15, 19). If a paper gives only that, condom use counts as not given, which means none. Two other readings are run beside it and don't count: everyone else uses none, and everyone else uses them half the time. If either changes whether the model agrees, the comparison is marked "depends on an assumed value".
- **Condom use the last time counts as a share of acts** (13): over many people it estimates the share of acts with a condom.
- **"Seldom" means a quarter of the time** (13), in every paper that uses the word.
- **How often a couple has sex is one value for both directions** (13). Where men and women gave different answers, they are pooled.
- **Numbers of partners** (14) are worked out from the mean if the paper prints it, then from bands, then from the share of people who have others. For Drumright 2004 the mean gives 4.8 a year for the other person in the couple, and the share would have given 0.6.
- **People known to have had a new partner have two a year** (15), as the table says for anyone known to have outside partners. In a follow-up of a few months, having had at least one implies more. The repeats at one and at five a year (18) show how much it matters. This keeps the model's contrast down, and most of the ratios it is set against are small, so it is the kinder choice.
- **Whether the partner was treated takes one value for both groups** in a comparison by a person's own partners, the whole study's (13). Where that share is a stand-in (Schillinger 2003, Niccolai 2011), the comparison is run again at half of it.
- **The number of partners before the couple met, where filled in, is repeated** at a low and a high number: none and five a year for heterosexual people, two and fifteen for MSM (15, 18). The repeats don't count.
- **Nobody is told of a partner's diagnosis** except through the study's own treatment. This holds for now, and changes when notification is built (see the record under rule 2). **Nobody takes PrEP or doxyPEP.** The table under rule 15 names neither. Some men in Gray 2025 took PrEP, which changes nothing for the infections compared.
  *Replaced later on 28 December 2026* for notification, by the section below. For PrEP and doxyPEP it stands.
- **Testing before a study** is rule 15's. During it, someone the study tests and treats has no other tests, or the same tests would count twice. *(28 December 2026: rule 15's new row. The values are in the section below. An interval in the file never covers trichomoniasis.)*

### Testing and notification in each study

*Added later on 28 December 2026, before any value of the model was computed for a study.*

**What the owner decided.** A study's couples get the routine tests and the notification to be expected of that study's population: what the paper reports, otherwise the usual values. Trichomoniasis is notified like any other infection. Nobody has a routine test for it, apart from the study's own. **The values and readings below are Claude's, and the owner has not reviewed them.** They were chosen knowing the studies' results. What each one leans towards was reasoned out and not computed.

**The words.** A diagnosis comes from symptoms, from a routine test or from a study's visit. The diagnosed person may *notify* their partner, who may then go for care, where he or she is treated on the spot or tested. *Before* is the time from the day the couple met to the study's first day. *During* is the time from that day on. The process is described in [scenario_model.md](scenario_model.md), "Partners notifying each other".

**The settings.** The two in a couple are always main partners. A stated chance is one number, the same in every draw. For Drumright 2004, whose couples had just met, that is a reading: the two came to the clinic together.

| Setting | Partner is notified | Goes for care, if notified | Treated on the spot, once there | Used for |
|---|---|---|---|---|
| `none` | 0 | – | – | Herpes and HIV; a repeat for Kenyon 2017 |
| `poor` | 0.50 | 0.50 | 0; tested instead | A repeat |
| `usual` | 0.85 (0.50 to 0.95) | 0.80 (0.50 to 0.90) | 0.90 (0 to 1) | Most studies |
| `perfect` | 1 | 1 | 1 | A repeat |
| Tracing by law | 0.95 | 0.90 | as `usual` | Gonorrhea in Lycke 1980 |
| African clinics | 0.53 | 0.25 | as `usual` | Bochner 2017 |
| The paper's own | see the study | see the study | as `usual` | Golden 2005, Schillinger 2003, Kissinger 2006, Schwebke 2010, Whittington 2001 |

The values of `usual` are drawn from the ranges in brackets.

**What each study gets.** Testing is the days between routine tests before the study. "Later" under *during* means later diagnoses only: nobody is notified of what brought the person into the study, but if either is diagnosed after the first day, the other may be notified. Repeats are shown and not counted; "tests" there means routine tests.

| Study | Routine tests | Notification before | During | Repeats | Why |
|---|---|---|---|---|---|
| Schillinger 2016 | Woman 1,440; man none | `usual` | – | `poor`, `perfect`; her tests none, 365 | A quarter of young American women in health plans were screened for chlamydia in 2000 (25.3% of those aged 16 to 26; MMWR 2009;58:362). The paper is silent on what patients did, and says that notification by health workers was not widely used |
| Lin 1998 (listed) | None | `usual` | – | `poor`, `perfect` | 1988 to 1991, before screening was common. Of 325 partners traced, 116 had already been treated elsewhere |
| Lycke 1980, gonorrhea | None | **Tracing by law** | – | `usual`, `poor`, `perfect`; her tests 365 | Swedish law made patients name their partners, who had to be examined. In Uppsala in 1969, 86% of women and 71% of men had at least one partner examined (Hammar 1972, doi 10.2340/0001555552233240). See the reading below. Women were often tested, but no rate is given |
| Lycke 1980, chlamydia (listed) | None | `usual` | – | the same without `usual` | The law covered chlamydia only from 1988 (Ramstedt 1991, a thesis from the same service, PMID 1927207) |
| Quinn 1996 | None | `usual` | – | `poor`, `perfect` | 1989 to 1992. Wide screening had "recently been recommended" |
| Sena 2007 | None | `usual` | – | `poor`, `perfect` | Trichomoniasis. The paper gives the study's own way of reaching partners, not what was usual |
| Bochner 2017 | None | **African clinics** | – | `usual`, `perfect` | In studies from sub-Saharan Africa 53% of patients told a partner, and of those who did, 25% had a partner who went for care (Taleghani 2019, doi 10.1177/0956462418803983). Both vary widely between studies |
| Schober 1983, male couples | 365 | `usual` | – | `poor`, `perfect`; no tests | No source was found for testing. A yearly test among British men about 1980 is doubtful |
| Schober 1983, women and men | None | `usual` | – | `poor`, `perfect` | The paper's 50% of contacts attending covers contacts of every kind, and fits a mixture of main and casual ones |
| Cornelisse 2017 (listed) | Both 990 | `usual` | – | `poor`, `perfect`; tests none, 365 | As the men without HIV in Gray 2025: the same city and near in time |
| Herpes: Corey 2004, Wald 2001, Magaret 2016, Mertz 1992, Mujugira 2013 | None | `none` | `none` | – | Notification does nothing for herpes in the model. None of the papers mentions it |
| HIV: PARTNER, PARTNER2, Bavinton 2018 | 274 or 134, from the papers | `none` | `none` | – | It is known from the first day who has HIV, and that partner's virus is suppressed. So a notice would change nothing |
| Golden 2005 | Woman 1,440; man none | **The paper's own:** notified 0.783, goes for care 0.691 | Later, the same | `usual`, `poor`, `perfect`; her tests none, 365 | Tests as Schillinger 2016. Symptoms led to under a third of the diagnoses. Where infections were most common, health departments offered to notify partners for fewer than 20% of patients |
| Schillinger 2003 | Woman 1,440, **assumed**; man none | **The paper's own:** notified 0.748; goes for care as `usual` | Later, the same | the same | The share for 2000 is taken back to 1996. The paper calls patients telling their partners "the standard practice in the United States" |
| Whittington 2001 | Woman 1,440, **assumed**; man none | **The paper's own:** notified 0.843, goes for care 0.746 | Later, the same | the same | The share for 2000, taken back further |
| Niccolai 2011 | Woman 880; man none | `usual` | Later | `poor`, `perfect`; her tests none, 365 | 41.6% were screened in 2007, from the same report |
| Kissinger 2006 | None, from the paper | **The paper's own:** notified 0.877, goes for care 0.803 | Later, the same | `usual`, `poor`, `perfect` | Trichomoniasis. "Before this study, there was no screening for TV at this clinic" |
| Schwebke 2010 | None | **The paper's own:** notified as `usual`; goes for care 0.31, a floor | Later, the same | `usual`, `poor`, `perfect` | Trichomoniasis |
| Gray 2025 | Man without HIV 990, man with HIV 640 | `usual` | `usual`, after every finding | `poor`, `perfect`; tests of both none, 365 | In three places in Australia in 2012, 36.8% of men without HIV and 57.2% of men with HIV had had a full set of tests in the year (Holt 2014, doi 10.1136/sextrans-2013-051294). No share was found for Brazil and Thailand, which "predominantly undertake syndromic management" |
| Kenyon 2017 | None | `usual` | `usual`, after every finding | `none`, `poor`, `perfect` | Trichomoniasis. The paper is silent |
| Drumright 2004 | Woman 1,440, for chlamydia only; man none | `usual` | – | `poor`, `perfect`; her tests none, 365 | As Schillinger 2016. The paper is silent on notification |
| Jennings 2004 | Woman 1,440; man none | `usual` | – | the same | The same |
| Weir 2015 (listed) | None | `usual` | – | `poor`, `perfect` | No source was found for Jamaica |
| Fenton 2001 (listed) | None | `usual` | – | `poor`, `perfect` | Britain had no screening programme yet |

The words of the papers, with the pages, are in the file, in the `how` of each value.

**Readings behind the table:**

- **People examined once have nothing during the study.** The study's own search for partners is how the partner came to be examined. It must not clear the partner first.
- **People just treated: nobody is notified on the first day.** Each of these entries gives the share of partners who were treated, and that share is what came of notifying them. A notice on that day as well would treat some of the partners whom the paper counted as untreated. This holds in every repeat too, `perfect` included.
- **What that leaves counted twice.** Golden 2005, Schillinger 2003, Kissinger 2006, Whittington 2001 and Niccolai 2011 asked at a later visit whether the partner had been treated or given the medicine. So their share can include a partner who was treated because of a later diagnosis. In the model a later diagnosis can still lead to the treatment of a partner entered as untreated. Whittington 2001 and Niccolai 2011 compare partners who were all treated with partners of whom none was, so there it matters most. It makes the model's contrast between the two groups smaller than the study's own groups would give.
- **Lycke 1980: the two chances of tracing by law are the top of the evidence, by judgement.** 0.95 is the highest value for being notified and 0.90 the highest for going for care, in the table of [scenario_model.md](scenario_model.md). Together they put 86% of partners in care. That is what Uppsala's clinic reached for the partners of women. For the partners of men it reached 71%, which is nearer to the usual values: those put 68% in care. The usual values are among the repeats.
- **People followed from a test: every finding counts from the first visit on**, in Gray 2025 and Kenyon 2017. One person gets one notice at a visit, however many sites were found. If both are found at the same visit, both are treated already.
- **American women: 1,440 days is probably too long.** The share is mostly of women with commercial insurance. In Medicaid plans it was 33.3% in 2000, which would be 1,100 days, and most of these studies drew on public clinics. The whole country's figure is used because it is the report's own headline. The repeat at 365 days goes well past the other. The share is of chlamydia tests, and gonorrhea is taken to be tested with it.
- **Men with women have no routine tests.** No source gives how often they were tested at the time.
- **Gray 2025: a full set of tests** means a swab of the rectum and of the throat, a urine test and a blood test. That is the measure that fits, because the model gives a man one interval for every site. By any one test the shares are higher (72.9% of men without HIV had some test), and all are below the 100% that a test every 365 days stands for.
- **Birmingham.** Schwebke 2010 counted 25% of the partners of women who told them themselves, at a clinic in Birmingham, Alabama. That is a floor: only men who came to that clinic and joined a study of men were counted. Schwebke 2010 gets it, because its own paper reports it. Kenyon 2017 (12 clinics round the city) and Sena 2007 (one of three clinics) keep the usual values, because their papers report nothing. It may say as much about them, so they have `poor` as a repeat, which also puts 25% of partners in care. *(Until later on 28 December 2026 all three had the usual values.)*
- **The repeats are rule 18's.** They don't count. If one of them changes whether the model agrees, the comparison is marked "depends on an assumed value".

#### Settled before the freeze: five studies get their own figures

*Settled on 28 December 2026. No value of the model had been computed for any study. This replaces a part headed "Open with the project's owner before the freeze".*

**What was open.** Five studies report on notification among their own patients. Their couples had the usual values all the same, and which of the two to use was left for the owner. An earlier version of the file had said that the papers give no figure, which was wrong.

**What was settled.** They get what their papers report. **The rule is the owner's:** what the paper reports, otherwise the usual values. It has no exception for these five. That the figures below are what the rule means, and how they were worked out, is Claude's reading. Both were known to Claude when it was made: the papers' figures and the studies' results.

| Study | Who reported | Partner notified | Partner treated, of all partners | Goes for care, if notified |
|---|---|---|---|---|
| Golden 2005, women and men, standard referral (Table 2, p. 681) | The patient, on coming back | 1,098 of 1,403 partners, 0.783 (or known to be treated or negative) | 732 of 1,354, 0.541 ("very likely" treated, or tested negative) | 0.541 ÷ 0.783 = 0.691 |
| Kissinger 2006, women who told him themselves (Table 1, p. 447) | The woman, after about four weeks | 87.7% of 155 partners | 70.4% (he told her that he took it) | 0.704 ÷ 0.877 = 0.803 |
| Whittington 2001 (Table 2, p. 119) | The woman, at the first visit | 638 of 757 women, 0.843 (all her partners) | 476 of 757, 0.629 (all said that they were treated) | 476 ÷ 638 = 0.746 |
| Schillinger 2003, women with one partner, self-referral (Table 1, p. 53; p. 52) | The woman, at follow-up | 431 of 576, 0.748 (she gave him the information sheet) | not reported | `usual` |
| Schwebke 2010, women who told him themselves (p. 394) | The clinic's records | not reported: `usual` | 45 of 179 partners, 0.251 (came to the study's clinic) | 0.251 ÷ 0.808 = 0.31 |

0.808 is the mean of what the model draws for the usual chance of being notified. For comparison, the usual values put 68% of partners in care at their most likely, and about 62% on average over the draws.

**What the figures describe.** The diagnosis that brought the patient into the study, days after a clinic had asked them to notify. They are used here for *other* diagnoses: earlier ones, and later ones during the study. Nothing shows that the same people notify differently at other times, and nothing shows that they don't. This is what they leave uncertain:

- *Golden 2005: probably a floor.* Only patients with a partner still untreated were enrolled. 2,501 of the 5,252 interviewed had all their partners treated already (Figure 1, p. 678).
- *Schillinger 2003: a floor*, for the same reason (p. 50), and because she may have told him without giving him the sheet. The paper asked about that and doesn't report it.
- *Schwebke 2010: a floor.* Men treated elsewhere are missing, and so are those who came and would not join the study of men.
- *Whittington 2001: a floor for going for care.* The 162 women who didn't answer whether their partners were treated are counted as "not treated".
- *Kissinger 2006: probably too high for other diagnoses.* Study staff had counseled every woman for 10 to 20 minutes about notifying, and the authors think that this may be why so many did (p. 449).

**Readings behind the numbers:**

- **Whittington 2001: the paper's 80% is not used.** Table 2 has 476 "yes" out of the 595 women who answered. The share who had talked to their partners is out of 757. Dividing the one by the other would give 0.95 for going for care, which is above every study behind the usual values, and it would take the women who didn't answer to be like the others. The paper itself points the other way. Of the 493 women seen a second time, 426 had talked to all their partners, and 322, or 65.3%, had heard from at least one that he was treated (p. 120). That gives 322 ÷ 426 = 0.756, close to the 0.746 used.
- **Golden 2005: the counts are used and not the printed 52%**, as for the trial itself (see "Readings about figures and inputs"). The 55 partners without an answer are left out. They are 4%, where in Whittington 2001 it is 21%.
- **Only the group that was asked to notify by itself is used**, for both groups of a trial. Rule 13 would take the whole study's value. But the other groups were given medicine for the partner, or health workers who looked for him, and people don't have that at other times.
- **Seen and treated are taken as one.** In the model a partner who goes for care is mostly treated on the spot and otherwise tested, and a test can miss an infection. So slightly fewer are cleared in the model than these papers count as treated: about 1% to 2% fewer.
- **A stated chance has no range**, where the usual ones are drawn. So the model's intervals for these studies leave out that these figures are uncertain too.

**Nothing is counted twice for the same diagnosis.** In three of the studies one count serves twice: Golden's 732 of 1,354, Kissinger's 70.4% and Schwebke's 45 of 179 are also the share of partners treated in the group that notified by itself. In Schillinger 2003 the 431 women are part of the share assumed there. That share stands for the diagnosis that began the study, and the chances above for every other. The model sends no notice on the first day, so the two never act on the same diagnosis. What can still overlap is a partner treated after a *later* diagnosis whom the paper counted under the first ("What that leaves counted twice", above).

**None of the five is behind an input of another test.** The figures are given to the study's own couples only, by hand, and to nobody else. The usual values rest on other studies. The list of inputs was made again for all 58 comparisons that can be computed, without computing a value: none of the five is among the sources, nor is Mohammed 2010, which has participants of Kissinger 2006. One overlap can't be ruled out ("What decided the consistency checks").

**How much hangs on it.** It touches 12 comparisons: nine tests, two that are listed, and Schillinger 2003's trial, which can't be computed. The usual values are now a repeat for all of them, beside `poor` and `perfect`. If a repeat changes whether the model agrees, the comparison is marked. Only Schwebke 2010 moves far from the usual values: 25% in care, against 62%.

#### Notification is instant here

A comparison with a study uses the model's arithmetic, in which everyone is notified, seen and treated at the moment of the diagnosis. In life that takes about 5 days with treatment on the spot and 12 with a test first, against 28 to 134 days between the visits at which these studies counted infections. Nothing corrects for it.

**The direction: two things pull opposite ways.**

- *Too much.* Instant notification does too much for people who go on having sex while they wait. Two partners can pass an infection back and forth until both are treated. It is not a small effect for them: up to 0.19 in the table below. For people who pause it is small.
- *Too little.* The arithmetic gives every infection the average length. In life some show symptoms within weeks and others are silent for a long time, and a notice about a short one can end a long one. Against the simulation, with symptoms and test dates as they come, the arithmetic made usual notification do too little in nearly every case: days infected were up to 0.07 too high as a share of those with nobody notified, mostly through syphilis (three of the five groups, women with male partners and MSM, two draws).

Which of the two is larger for a study's couples has not been worked out.

**How much the days matter**, from the model's own simulation, which can put them back in. This was run on five groups of the model's own scenarios, not on a study, with two draws each. The figures are days infected as a share of those with nobody notified (0 is no days left, 1 is no effect).

| Two ongoing partners, all tested every three months; the four cases run | Days infected |
|---|---|
| Instant | 0.24 to 0.50 |
| With the usual delays, and a pause in sex | 0.28 to 0.55 |
| With the usual delays, and no pause | 0.40 to 0.62 |
| Perfect notification, instant | 0.10 to 0.21 |

Over all five groups the delays added at most 0.07 to the share with a pause, and up to 0.19 without one ([scenario_model.md](scenario_model.md), "Changes to this section"). Nobody has measured how many people pause.

#### What is no longer certain

Three tests were marked as certain misses: Schillinger 2003, Drumright 2004 and Jennings 2004, each by the person's own partners. They found fewer infections among people with other partners. The model's ratio was taken to be above 1 whatever its figures, because an outside partner could only add infections.

With notification an outside partner can also remove one. An infection caught outside can be noticed. The steady partner is then notified, and an old silent infection of his is cleared that he would have passed on later. A ratio above 1 is still expected, and so are the three misses. But expected is not certain, so the marks were taken off.

- **The same reasoning loosens every other direction** that this document calls fixed by how the model is built.
- **The old claim was slightly too strong before.** Treatment clears every body site. So where more than one site is followed, an outside infection noticed at one site could already clear a silent one at another.
- **Kissinger 2006's trial stays all but certain**, an agreement. The shares of partners treated differ by only 0.061, nobody is notified on the first day, and later notification is expected to shrink the difference.
- **HIV from a suppressed partner stays certain**, because the input is zero.

#### Which way this leans

Reasoned from how the model is built, not computed.

| Comparison | Leaning |
|---|---|
| Both partners infected (kind B) | Not obvious. Notification removes couples in which both are infected. It also removes those in which one was treated and the other was left infected, which raises the share of the rest with both infected |
| Treated against untreated partner (kind C) | During the study it shrinks the model's difference a little. The model was expected to give too large a difference, so this is towards the studies. Before the study: not obvious |
| Your own new or other partners | Not obvious. Fewer infections come back from the old partner in both groups, which widens the contrast. A new partner's infection can also lead to the old partner's treatment, which narrows it |
| Gray 2025 | Expected to be small, because both men are tested and treated at each visit. The longer intervals leave more old infections on the first day, and the entry test finds most of them |
| The five studies with their own figures, against the usual values | In four of the five, 54% to 70% of partners end up in care, against 62% on average with the usual values. In Schwebke 2010 it is 25%. During the study that makes the model's difference a little larger, which is away from the study. Before the study: not obvious |
| Kenyon 2017 | By the expectation written beforehand it moves the model towards the study, and by what was printed on 27 December away from it (the record under rule 2). Neither was used to choose the values |
| Herpes and HIV | None |
| Women's routine tests | Fewer old infections. The effect on shares and ratios is not obvious |

### Readings about treatment and visits

- **A study that found an infection at its own visit is taken to have treated it** (31), unless the paper says otherwise or doesn't say that people were told. **Kenyon 2017 is an exception, by assumption.** It doesn't say that women were told or treated. It adjusts for metronidazole received at the visit before, but its own note says that this "could be metronidazole for BV or TV" (bacterial vaginosis or trichomoniasis), so that doesn't show it. The women are taken as treated all the same, because the choice hardly matters there: the paper leaves out the interval after a visit at which a woman was infected, and so does the model. Only intervals that begin with a negative test count.
- **Treatment clears every body site that day, and sex goes on at once** (31). Where a paper gives the share of people who had had sex again, it is shown.
- **A treated partner starts clear at every site. An untreated one carries what the partner of someone found infected carries** (11, C). The mixture of the two (16) is made within each group, before the groups are compared.
- **People can have symptoms and be treated between visits**, as in the rest of the model. The study doesn't know of it, so a positive test after that counts only if there was a negative one in between (31).
- **A visit without a test counts as no infection if the paper counts it so** (31). Gray 2025 does, but doesn't say how many visits had none. So the model tests at every visit, which is stated with the study. Testing may also have been uneven. The paper says that "both study partners were screened for common bacterial STIs at each study visit". Bavinton 2018, on the same couples, says that in Australia tests were done "at most follow-up visits" and that "clinicians decided in consultation with their patients whether STI testing was necessary". Australia has 52 of the 89 diagnoses in the men without HIV. If men with outside partners were tested more often, both ratios are too large, and that is the only side of 1 the model can be on.
- **The interval of a chained share** (23) is Newcombe's, with the sample sizes that match the variance of the chained shares. It is used for Whittington 2001 and Schwebke 2010.
- **In Whittington 2001 the shares of partners treated, 0 and 1, are assumed** (16, 17). The question was whether all partners said that they were treated. "No" includes women with several partners, some of them treated. Half of the 1,194 women answered (595). The shares give the model the largest contrast there can be, which goes against it, because it was expected to give too large a difference. The comparison is run again with half of the partners treated in the first group.
- **In Schwebke 2010 the share of partners treated is a floor** for the women who told him themselves: 25%, those the clinic treated. More may have been treated elsewhere. That also makes the model's contrast large.
- **A partner given medicine counts as treated if he is reported as likely to have taken it** (16, 28 December 2026), in all three trials that report it. In Schwebke 2010 that is 128 of 179 partners, 71.5%. The entry first had the 143 who were given it, 79.9%. Golden 2005 counts partners "very likely" to have been treated, and Kissinger 2006 those reported to have taken the medicine. *Leaning:* towards the model, because the gap between the two groups falls from 55 to 46 points, and with it the model's difference.
- **A test of cure is followed and not counted** (31, 28 December 2026). Schwebke 2010 tested women 5 to 9 days after treatment. 19 of 402 were positive (4.7%), and the paper can't tell a failed treatment from a new infection. They left, and are in neither of the figures compared. So the model tests on day 7 too, whoever is positive leaves uncounted, and its figures are for the women who are still there. Without this the model would count infections from the first week that the study left out. *Leaning:* towards the model, probably slightly.
- **A positive test on the first day is never a new infection.** "Infected" and "free of infection" at the start are judged at the sites the study tested (31, 32).

### Readings about what the model gives

- **The two partners' outside partners are treated alike, and infect each body site at that site's own rate.** Elsewhere the scenario model adjusts your rates, and only yours, so that its two ways of counting agree. With that adjustment, the chance that both of a couple are infected would depend on which of them is called you. In a comparison with a study it must not. On couples made up for the purpose, results without the adjustment were 0.97 to 1.00 times those with it for concordance, 1.00 to 1.28 times for the level of infection, and 1.00 to 1.28 times for a ratio between two groups. The largest differences were for gonorrhea in women.
- **Either partner can be you.** Where both are, or where a study pools men and women, the average is taken within each group first and the groups are compared after that (10). Where a paper doesn't say how many were men and how many women, the two get equal weight. This happens only in Schober 1983.
- **Where a study pools people who were first treated for different infections, the start is the paper's own mix** (10). Golden 2005 does, with chlamydia and gonorrhea. It counts a return of the infection each person had first, and so does the model.
- **A test misses nothing at the sites it covers.** A person is positive if any of those sites is infected. An infection at another site is missed and can still be passed on (32). Syphilis is found by blood. Trichomoniasis is one state per person in the model.
- **From a partner known to be infected (A), only what comes from that partner counts**, as the table under rule 11 says. The chance from any source is shown beside it.
- **C is the chance of being found infected at least once. D is the average number of new infections counted per person** (11, 31).
- **Several infections are taken as independent.** C and E give the chance of any of them. D adds them up.
- **HPV by time together (F)** starts from the day the couple began and takes the model's two groups of types together. No study is left for it.
- **A new couple can't be followed** as in C and D: the model refuses such a situation. No study needs it.
- **Draws in which a ratio can't be formed** are treated as rule 28 says for E, in D as well.

### Readings about figures and inputs

- **The counts in a paper's tables come before its printed percentages, and before its abstract** (6, 20). They differ in Golden 2005, Schillinger 2003, Schwebke 2010 and Whittington 2001. The file says how.
- **Kissinger 2006 prints percentages and ratios for its groups but not all the counts.** Only one set of whole numbers fits them all, and it is used. For the comparison by her own new partners it is 2 infected of 15 against 29 of 360, so that figure rests on two women and hardly tells one model from another.
- **A hazard ratio is not converted** (22), because it is already a ratio of rates.
- **The list of inputs a situation uses** (8) covers the rows of `safer-dataset/data/parameters.csv`. Inputs that matter only for solving the population of outside partners count as used. The list can't see a study that was pooled inside a cited source, nor the numbers in the dataset's other files. Those were checked by hand, in the text of the sources.

### What decided the consistency checks

*Added on 27 December 2026.* The list that rule 8 asks for was made for every comparison with a situation, without computing a value. For the tests it names 68 sources. *(77 since 28 December 2026: the nine sources of the usual values of notification came in. The list was made again after the last change to the studies' notification.)* None of the tests' studies is among them, and none was found to be pooled in one of them or to share participants with one for the same infection. For three sources there was no text to search. One overlap can't be ruled out. Sena 2007, which is behind an input, recruited women with trichomoniasis at the health department of Birmingham, Alabama, from November 2001 to July 2003. Schwebke 2010 enrolled at the county clinic there from February 2003, and Kenyon 2017's women were seen at 12 clinics round the city from 1999 to 2003. No paper says whether anyone was in two of them. If it were known, rule 8 would make a consistency check of the test. Both stay tests, with this said.

*Added on 28 December 2026: a second overlap that can't be ruled out.* The usual chance of being treated at once rests mostly on Rowlinson 2020: visits to the public clinic of Seattle and King County, 1994 to 2018, by people who had been in contact with chlamydia or gonorrhea. Golden 2005 was done in that county from 1998 to 2003, and told patients in its standard group that partners could have free care at that clinic. Whittington 2001 and Schillinger 2003 enrolled some of their women in Seattle. So partners of these studies' patients are probably among those visits, and perhaps some patients. They would be few of 8,886. What the input takes from that paper is what the clinic did, not who was infected, and it is not one of the studies' figures. By the letter of rule 8 (the same infection in any of the same participants) it would matter only if a patient was in both, and no paper says. The three stay tests, with this said.

| Study | The input that rests on it |
|---|---|
| Quinn 1996 | Chlamydia transmission per act: cited, and Althaus 2012 was fitted to its couples |
| Sena 2007, Bochner 2017 | Trichomoniasis transmission per act: derived from both |
| Schober 1983 | Syphilis transmission per act |
| Corey 2004 | Condoms against herpes; for the treated group, the effect of daily therapy as well |
| Wald 2001 | Herpes transmission per act |
| Magaret 2016 | Herpes transmission per act, and condoms against herpes |
| Mujugira 2013 | The same two inputs, through Magaret 2016, which is about the same couples. It is not behind the input for daily therapy, and goes against it |
| PARTNER, PARTNER2, Opposites Attract (Bavinton 2018) | HIV from a suppressed partner. The input is zero by the owner's decision, which rests on these studies, so the model agrees by construction |

### How the comparison is run

*Settled on 28 December 2026, before any value of the model was computed for a study.* Writing the program that runs the comparison (`scripts/compare_couple_studies.py`) showed some points that the rules leave open. They are settled here by the reading closest to the rules. **The readings are Claude's, and the owner has not reviewed them.** The program was tried on an invented file of studies only. The numbers in brackets are the rules.

**The run**

- **4,000 draws, seed 20261124, the populations of 2026.** These are the project's usual numbers, those behind the committed notebooks. The program refuses fewer draws for the studies.
- **The model's default settings** (2), so nothing is chosen for the studies: a diagnosis clears the body site it was made at (`treats=site`), infections are followed from the day the couple met (`lasting=history`), what people carried then is worked backwards where their earlier number of partners is not stated (`backdate=True`), and `calibrated=True`, `below_one=linear`, `couple_budget=5`, `couples_differ=False`. The variant in which a diagnosis clears the whole person is not run. The program prints the settings it used.
- **It is run once** (3). A run that breaks off before its tables are written, because the machine stopped for instance, is not the run. Its files are deleted and it is started again from the same commit with the same seed, which gives the same figures. That it happened is recorded here.

**What counts**

- **A comparison that stops with an error counts as "not computed"** (28), and so not as agreement. It stays among the tests counted, and is named above the counts. That holds too if only one of its repeats stops. The others go on.
- **"No risk" in rule 28 means exactly none.** A very small risk in the comparison group gives a very large ratio. The outcome is the same, too high, in other words.
- **Listed comparisons are run where the model can give the figure**, and shown beside the study's figure with the reason that they don't count (4). Whether they agree is not said.
- **Where only the simple calculation agrees**, the comparison does not count as agreement (29). The text says so.
- **Women and men counted together** are a place of their own in the counts by place (30).
- **Which checks should be reproduced** (the second role under "Which studies count"). Only one input rests on a single study: the effect of daily therapy against herpes, on Corey 2004. The model uses it for that trial's treated group together with the chance of transmission per act, which rests on two other studies. **So no check rests on one study alone, and a miss in one shows how far the input lies from that study.** Two things would show a mistake all the same: any risk of HIV at all from a suppressed partner, since that input is zero, and a treated group in Corey 2004 that is not clearly below the untreated one.
- **How the expectations are judged.** Each line under "What is expected beforehand" is judged on the comparisons it still has. It holds only if it holds for every one of them. The direction is that of the model's median against the study's figure, whether or not the two agree. A line with no comparison left is said to have none.

**Afterwards**

- **If a mistake in the code is found once values have been seen**, the result of the run stands and is what counts (2, 3). The correction is made afterwards. It is recorded here with its date and reason and marked as made after the test, and the results are shown both ways. The program refuses to run once `lib/` has changed, so it would have to be changed for this, openly.
- **The test is closed** when the results of the first batch are in this document and it says so (2). No second batch is planned. A study found after that is not part of this test. One that is added before then has its entries committed first (1), and the model stays as it is in the freeze (2).

## Candidates

They come from three sets of literature notes made on 26 December 2026. That was a search by subject, not a systematic review, and no list of queries was kept. Some of the papers were read in full for the notes and many only as abstracts.

**For every study below, the figures are still to be read from the paper**, and the role is the one expected from the notes. The role is settled under rules 7 to 9 when the paper is read. The details of design in the tables, sizes included, also come from the notes and have not been checked against the papers. The DOIs were looked up in Crossref on 27 December 2026 and each belongs to the paper named; the PMIDs have not been checked. For a few papers the year given is that of the printed issue, a year after online publication. "Held" means the project already has a copy, "open" that one can be fetched freely, and "to fetch" that the owner would have to get it.

**Since read (27 December 2026).** The last column of each table, "Role after reading", is new. It gives the role settled under rules 7 to 9 and its reason. The other columns are as they were written, apart from one identifier: the DOI for Hernandez 2008 was wrong and is corrected (it read 10.3201/eid1406.0706162). The "Copy" column shows how things stood before the papers were fetched: every study with a role is now held. The PMIDs and DOIs were checked in PubMed, and each belongs to the paper named. The figures are in `safer-dataset/data/couple_targets.yaml`. The reasons for the studies that are listed or not read are also in `safer-dataset/EXCLUDED_REFERENCES.md`, section 8.

There are 60 comparisons, all in the first batch:

| Kind | Test | Consistency check | Listed |
|---|---|---|---|
| A. Partner known to be infected | 0 | 13 | 3 |
| B. Both partners examined | 4 | 7 | 8 |
| C. By whether the partner was treated | 7 | 0 | 1 |
| D. Tested repeatedly, by outside partners | 7 | 0 | 3 |
| E. Tested once, by outside partners | 2 | 0 | 5 |
| F. HPV by time together | 0 | 0 | 0 |
| All | 20 | 20 | 20 |

The 20 tests come from 12 studies. Two of the 12, Golden 2005 and Gray 2025, supply six of them. Whittington 2001 and Schillinger 2003 were done at many of the same clinics, one in the years before the other, so they are less independent than two studies usually are. The outcome of four tests is certain before the model is run (see "Readings that decide whether a comparison counts"). *(Since later on 28 December 2026 it is certain for one, Kissinger 2006's trial.)*

Three sets of pooled data are known already, read in the project's copies:

- The two sources that pool condom studies of herpes (Martin 2009 and Stanaway 2012) use the same six studies. One is the placebo group of Corey 2004. Another is the vaccine trial in couples that Wald 2001 analysed. Mertz 1992 is not one of the six.
- A source for chlamydia transmission per act (Althaus 2012) was fitted to the couples of Quinn 1996.
- The review behind syphilis transmission (Garnett 1997) uses Schober 1983.

### Partner known to be infected (kind A)

Three inputs are still to be added to the dataset for partners with a known status (rule 2). They are called "coming" inputs here. A study that one of them is derived from is a consistency check. *(Since added, in dataset v0.47: see the record under rule 2.)*

| Study | Design | What it would test | Expected role | Identifier | Copy | Role after reading |
|---|---|---|---|---|---|---|
| Corey 2004, placebo group | Trial of suppressive therapy in heterosexual couples, one partner with recurrent herpes | Herpes from a known partner, by sex | Consistency check: cited by the input for condoms and herpes, and by the coming input for therapy | doi 10.1056/NEJMoa035144 | held | **Consistency check**, women and men |
| Corey 2004, treated group | The same | Herpes from a known partner on daily therapy | Consistency check: the coming input for therapy is taken from it | the same | held | **Consistency check**, women and men |
| Wald 2001 | Heterosexual couples in a vaccine trial, one partner with herpes | Herpes from a known partner, by sex | Consistency check: cited by the inputs for transmission per act | doi 10.1001/jama.285.24.3100 | held | **Consistency check**, women and men |
| Magaret 2016 | African couples, the partner with herpes also has HIV | The same, with and without condoms | Consistency check: cited by the same inputs | doi 10.1093/cid/civ908 | held | **Consistency check**, women and men |
| Mertz 1992 | Heterosexual couples, one partner with recurrent herpes, followed about a year | The same | Listed: by the notes, fewer than 20 infections. It is behind no input known so far, so with 20 it would be a test | doi 10.7326/0003-4819-116-3-197 | to fetch | **Listed**: 14 infections, 12 of them HSV-2 |
| Bryson 1993 | The same, a very small cohort | The same | Listed: size | doi 10.1093/infdis/167.4.942 | to fetch | **Not read**: no copy could be obtained. Expected to be too small |
| Mujugira 2013 | Trial of acyclovir, the partner with herpes also has HIV | Herpes from a known partner on daily therapy | Listed: population (the partner with herpes also has HIV). Not a reason for the role: it used another drug and dose, and by the notes it found no reduction in transmission, which is against the effect the model will use | doi 10.1093/infdis/jit333 | open | **Consistency check**, treated group, women and men together. The couples are Magaret 2016's, and rule 8 comes before the Population condition |
| PARTNER (Rodger 2016) | Couples where one partner has HIV and is on treatment, condomless sex | HIV from a suppressed partner | Consistency check if the coming input for suppressed HIV uses it (its male couples are also in PARTNER2). Otherwise listed for size: by the notes nobody was infected by their partner | doi 10.1001/jama.2016.5148 | to fetch | **Consistency check** for heterosexual women and men, agrees by construction. Male couples **listed**: they are in PARTNER2 |
| PARTNER2 (Rodger 2019) | The same, male couples | The same | Consistency check: the coming input is to be derived from it | doi 10.1016/S0140-6736(19)30418-0 | open | **Consistency check**, agrees by construction |
| HPTN 052 (Cohen 2016) | Trial of early treatment in couples where one partner has HIV | The same | Consistency check: the same | doi 10.1056/NEJMoa1600693 | open | **Listed**: it gives no couple-years with the virus suppressed, so it has no rate the model could be compared with |
| Opposites Attract, HIV results (Bavinton 2018) | Male couples where one partner has HIV | The same | As PARTNER | doi 10.1016/S2352-3018(18)30132-2 | to fetch | **Consistency check**, agrees by construction |

### Both partners examined (kind B)

| Study | Design | What it would test | Expected role | Identifier | Copy | Role after reading |
|---|---|---|---|---|---|---|
| Schillinger 2016 | Young heterosexual couples from clinics in two US cities, DNA tests and typing | Chlamydia concordance, each direction | Test | doi 10.1097/OLQ.0000000000000525 | open | **Test**, both directions (if a urethral swab counts as a woman's genital site, and each infected person counts as found first) |
| Markos 2005 | Contacts of patients at one UK clinic | The same | Test, if at least half of the partners were tested (rule 9, Completeness) | doi 10.1071/sh04030 | to fetch | **Not read**: no copy could be obtained. It has no role |
| Lin 1998 | Men with urethritis and their female partners, Boston | Chlamydia and gonorrhea, men to women | Test | doi 10.1086/314485 | to fetch | **Listed**: completeness. 97 of the 603 partners named were examined |
| Lycke 1980 | Patients and partners, Gothenburg, culture | Gonorrhea, each direction; chlamydia | Test for gonorrhea. Listed for chlamydia: culture misses too many | doi 10.1097/00007435-198001000-00002 | to fetch | **Test** for gonorrhea, both directions (on the same condition as Schillinger 2016). **Listed** for chlamydia: culture |
| Quinn 1996 | Couples at two Baltimore clinics | Chlamydia | Consistency check: cited by an input for transmission per act, and a source of another input was fitted to it | PMID 8940322 | held | **Consistency check**, both directions |
| Sena 2007 | Women with trichomoniasis and their male partners | Trichomoniasis | Consistency check: transmission per act was derived from it | doi 10.1086/511144 | held | **Consistency check**, women to men |
| Krieger 1993 | Male contacts of women with trichomoniasis, culture | Trichomoniasis | Consistency check: trichomoniasis (rule 8), and the input for how long it lasts in men cites another paper on the same men. Culture misses many infections, so the study's figure is expected to be below the model's | doi 10.7326/0003-4819-118-11-199306010-00003 | to fetch; the other paper is held | **Not read**: this paper could not be obtained. The other one, on the same men, is held |
| Bochner 2017 | African couples where one partner has HIV, both tested | Trichomoniasis, women to men | Consistency check: transmission per act was derived from it and Sena 2007 | doi 10.1136/sextrans-2016-053034 | held | **Consistency check**, both directions |
| Platt 1983; Hooper 1978 | Women named as contacts of men with gonorrhea; men exposed to infected women | Gonorrhea after one or a few acts | Listed: the model does not give that (rule 7). Transmission per act was taken from them | PMID 6417362; doi 10.1093/oxfordjournals.aje.a112597 | held | **Listed**, as expected |
| Schober 1983 | Contacts of patients with early syphilis | Syphilis | Consistency check: cited by the input for transmission per act | doi 10.1136/sti.59.4.217 | held | **Consistency check**, male couples and heterosexual couples |
| Towns 2018 | Male couples with early syphilis | Syphilis | Listed: size. By the notes, fewer than 20 couples had both infected | doi 10.1136/sextrans-2017-053297 | to fetch | **Not read**: no copy could be obtained. Expected to be too small |
| Cornelisse 2017 | Male couples attending a Melbourne clinic together | Chlamydia, urethra and rectum | Listed: concordance by body site, and by the notes under 20 pairs. A test only if the paper gives concordance at any site for enough couples | doi 10.1186/s12879-016-2141-7 | open | **Listed**. Neither the paper nor its supplement gives concordance at any site. The counts put it between 39% and 45% in the 416 couples without symptoms in the urethra (at least 20 pairs), and between 46% and 57% in all 473 |
| Cornelisse 2018 | The same clinic, culture | Gonorrhea, three sites | Listed: by body site. The same exception | doi 10.1186/s12879-018-3003-2 | open | **Listed**: by body site only, and the urethra was tested only in men with symptoms |
| HITCH (Burchell 2010, Burchell 2011) | New heterosexual couples, Montreal | HPV passed on in new couples | Listed: it counts types the partner carried (rule 7). HPV transmission per act was derived from it, so any other figure in these papers that the model can give would be a consistency check | doi 10.1093/infdis/jir644 (2011) | held | **Listed**, as expected |

### Repeat infection by whether the partner was treated (kind C)

| Study | Design | What it would test | Expected role | Identifier | Copy | Role after reading |
|---|---|---|---|---|---|---|
| Niccolai 2011 | Women treated for chlamydia, seen again at four months | Reinfection by an untreated partner | Test. By the notes only just large enough | doi 10.1136/sti.2010.045484 | open | **Test**: 24 infections |
| Golden 2005 | Trial of treating partners without an examination; women and heterosexual men | The same, chlamydia and gonorrhea | Test, if the paper gives the share of partners treated in each group | doi 10.1056/NEJMoa041681 | to fetch | **Test**, three: chlamydia in women, chlamydia in men, gonorrhea in both together. A fourth, by the person's own new partners (D), is a **test** too. By the partner's others it is **listed**: not adjusted for your own |
| Schillinger 2003 | Trial of women taking treatment to their partners, five US cities | The same, chlamydia | Test, on the same condition | doi 10.1097/00007435-200301000-00011 | to fetch | **Listed** as a trial: the share of partners treated is not given. By the woman's own new partners (D) a **test**: 195 infections, with that share assumed |
| Lyng 1981 | Trial of partner treatment against placebo | The same, trichomoniasis | Listed: size. By the notes, fewer than 20 repeat infections. The only trial with an untreated group, so it is shown first among those listed | PMID 7018164 | to fetch | **Not read**: no copy could be obtained. Expected to be too small |
| Kissinger 2006 | Trial of partner treatment, trichomoniasis | The same | Test, if the paper gives repeat infections and partners treated in each group; the abstract does not | doi 10.1097/01.olq.0000204511.84485.4c | to fetch | **Test**: 20 infections, medicine for him against the reference group. By her own new partners (D) also a **test** |
| Schwebke 2010 | Trial of partner treatment, trichomoniasis | The same | As Kissinger 2006 | doi 10.1097/OLQ.0b013e3181dd1691 | to fetch | **Test**: 28 infections over two visits, medicine for him against the reference group |
| Kissinger 2005 | Men with urethritis, treatment assigned by month | The same, chlamydia and gonorrhea | Listed: completeness. By the notes, under half were tested again | doi 10.1086/432476 | to fetch | **Not read**: no copy could be obtained. Expected to fail completeness |
| Whittington 2001 | Women treated for chlamydia, five US cities | The same | To be decided: the abstract gives no figures by partner treatment | doi 10.1097/00007435-200102000-00011 | to fetch | **Test**: 67 infections, by whether she said all partners were treated. By her own new partners (D) **listed**: 42% came to that visit |
| Batteiger 2010 | Young women followed for years, infections typed | Share of repeat infections that come from the same partner | Listed: the model does not give that share | doi 10.1086/648734 | open | **Not read**: the model doesn't give that share, whatever the paper says |

### Outside partners (kinds D and E)

| Study | Design | What it would test | Expected role | Identifier | Copy | Role after reading |
|---|---|---|---|---|---|---|
| Gray 2025 (Opposites Attract) | Male couples in three countries where one partner has HIV, tested repeatedly for chlamydia, gonorrhea and syphilis | Your own outside partners, MSM (D), for the partner with HIV and the one without | Test. If the paper gives figures by infection only without adjustment, the outcome is the infections together (rule 10) | doi 10.1071/SH24208 | open | **Test**, one for each partner. For the partner with HIV this rests on an inference about whose partners the table describes |
| Gray 2025, both partners infected | As above | Concordance in male couples (B) | Listed, unless the paper gives it for one infection at a time with at least 20 partners infected too | the same | open | **Listed**: visits without a test count as uninfected, and the counts are of visits, not people |
| Niccolai 2011, second comparison | As under kind C | Chlamydia by whether you had sex with a partner not known to be monogamous (D) | Test, if the figure is adjusted for your own partners | as above | open | **Listed**: not adjusted for your own partners. By her own new partners it is a **test** |
| Kenyon 2017 | Women in Alabama, tested every three months | Trichomoniasis by whether your partner has others, as you believe (D) | Test. In `EXCLUDED_REFERENCES.md` for another purpose, the number of the woman's own partners | doi 10.1097/OLQ.0000000000000668 | open | **Test**: 193 infections |
| Drumright 2004, with Gorbach 2005 | New couples in San Diego, both interviewed and tested | Curable infections by the partner's own report of others (E) | Test, if the paper adjusts for your own partners and has 20 infections | doi 10.1097/01.olq.0000129949.30114.37 | to fetch | By the partner's others **listed**: adjusted for his or her partners and not for your own. By your own others a **test**: 22 infections. Gorbach 2005 could not be obtained |
| Staras 2009 | Young patients at a Pittsburgh clinic | The same, as you believe (E) | Listed: the outcome includes genital warts, which the model does not have, and herpes | doi 10.1097/OLQ.0b013e3181901e32 | open | **Not read**: by the notes the outcome rules it out |
| Weir 2015 | Survey at social venues in Jamaica | Curable infections by whether your partner has others, as you believe (E) | Test only if the paper separates HIV from the curable infections (by the notes the outcome includes it), and if the comparison is among people with one partner or adjusted for their number | doi 10.1177/0956462414529096 | open | **Listed**: the body sites sampled are not given. The ratio's outcome also includes HIV |
| Jennings 2004 | Young women at a Baltimore clinic | Chlamydia and gonorrhea by the main partner's others (E) | Test, if the comparison is among people with one partner or adjusted for their number, and the paper gives an overall ratio. By the notes the association depended on how common gonorrhea was in the area (rule 20) | doi 10.1097/01.olq.0000145850.12858.87 | to fetch | By the partner's others **listed**: not adjusted, and a third had more than one partner. By her own others a **test**: 65 infected |
| Janulis 2023 | Young MSM and transgender women, Chicago, tested yearly | Main and casual partners; frequency of sex | Listed: change in odds for each additional partner. Already set aside for that reason in `EXCLUDED_REFERENCES.md` | doi 10.1177/09564624231173728 | open | **Not read** beyond the abstract: it gives a change in odds, as expected |
| Wilkinson 2017 | MSM at Melbourne clinics, grouped by behaviour | Monogamous men against others | Listed: design. The groups are built from several behaviours at once, not from outside partners or time together | PMID 28338951 | to fetch | **Not read**: no copy could be obtained. Expected to be listed |
| PARTNER2, HIV from outside the couple | As above | HIV from your own outside partners | Listed: a level that depends on outside partners (rule 12) | as above | open | **Listed**, as expected |
| Fenton 2001 (Natsal-2) | British survey, chlamydia by marital status and overlapping partners | Outside partners, heterosexual people | Consistency check if the paper gives a comparison the model can make, otherwise listed. The network model is fitted to this survey's chlamydia | doi 10.1016/S0140-6736(01)06886-6 | held | **Listed**: the comparison group is not couples |
| Andersson 2021 | Members of Swedish swinger clubs | A couple with many outside partners | Listed: a level that depends on outside partners, and by the notes under 20 infections | doi 10.1177/0956462420973108 | open | **Not read**: by the notes it gives a level, and is too small |
| Spauwen 2015; Dukers-Muijrers 2010 and 2017 | Swingers at Dutch clinics | The same | Listed: levels, not a comparison of couples | doi 10.1136/sextrans-2014-051626; 10.1136/sti.2009.041954; 10.1136/sextrans-2016-052807 | to fetch; 2010 open | **Not read**: by the notes they give levels |
| Lehmiller 2015; Platteau 2017 | Online surveys | Open against monogamous couples; swingers | Listed: infections as reported by the participants | doi 10.1111/jsm.12987; 10.1080/0092623X.2016.1263702 | to fetch | **Not read**: no copy could be obtained. Expected to be listed |

### HPV and hepatitis B in couples (kind F, and what cannot be compared)

| Study | Design | What it would test | Expected role | Identifier | Copy | Role after reading |
|---|---|---|---|---|---|---|
| Nyitray 2014 | Heterosexual couples in Tampa, followed for two years | New HPV by time together (F) | Test, if the figures by time together count new detections in all the couples. Listed, if they count only types the partner carried at the start (rules 7 and 11). Consistency check, if any of the men belong to the HPV in Men study (Giuliano 2011), which also recruited in the Tampa area and from which the model's duration of HPV is derived. That is not the Health in Men cohort the network model uses | doi 10.1093/infdis/jit615 | open | **Listed**: its figures by time together are for 65 couples and count only types the partner carried at the start. All the men came from the HPV in Men study, so it could at most have been a consistency check |
| Hernandez 2008; Widdice 2013; Mbulawa 2013; Nyitray 2012 | Couples tested repeatedly, or once, for HPV types | HPV from a partner known to carry it | Listed: the model cannot describe that partner (rule 7) | doi 10.3201/eid1406.070616; 10.1093/infdis/jit018; 10.1016/j.jinf.2013.03.009; 10.1093/infdis/jis327 | open, except Mbulawa: unknown | **Not read** for this test. The model can't describe that partner |
| Roumeliotou-Karayannis 1985; Redeker 1975; Szmuness 1975; Perrillo 1979; Inaba 1979; Ko 1989; Papaevangelou 1983 | Spouses of people with acute or chronic hepatitis B | Hepatitis B from a known partner | Listed: the same reason, and none reports a rate over time from a long-term carrier | PMID 3890398; 1101065; 1166979; 437428; doi 10.1136/sti.55.5.366; PMID 2921601; 6371152 | mostly to fetch | **Not read**. The model can't describe that partner |

Reviews that pool these studies (Ferreira 2013, Hosenfeld 2009, Balaji 2020, Reiter 2010) are not candidates. The studies behind them are.

## What is expected beforehand

These are Claude's expectations, not results. No model run is behind them. They were written before rules 31 to 33 were added, and are left as they were. Rule 33 bears most on the comparisons that rule 28 was expected to settle (Weir 2015, Jennings 2004): that disagreement is no longer certain. "Agreement" is agreement under rules 24 to 28. A dagger (†) marks a line whose direction, or whose whole outcome, is fixed by how the model is built, so that it could not have come out otherwise.

*Note added on 27 December 2026, after the papers were read and before any value of the model was computed. The expectations below are left as they were written.* What no longer fits:

- **Listed or not read since, so these lines are not tests:** Markos 2005, Lin 1998, Weir 2015, Nyitray 2014, Schillinger 2003's trial, and the comparisons by the partner's others in Drumright 2004, Jennings 2004 and Niccolai 2011. The first line for chlamydia now rests on Schillinger 2016 alone, and both lines for gonorrhea on Lycke 1980. Kenyon 2017 is the only test left of a partner who has others.
- **No expectation was written for the six tests by a person's own new or other partners** outside Gray 2025 (Golden 2005, Schillinger 2003, Kissinger 2006, Niccolai 2011, Drumright 2004, Jennings 2004). None is added, because their figures are known now. Two things follow from how the model is built, as long as nobody is told of a partner's diagnosis. Its ratio is above 1 in all six †, because the two groups start the same and one of them can also be infected from outside (see "since treatment" under the readings). Schillinger 2003, Drumright 2004 and Jennings 2004 found ratios below 1, so the model disagrees with those three whatever its value †.
- **Kissinger 2006 and Schwebke 2010 found more infections where more partners were treated**, so rule 26 applies: the model agrees if its value lies inside the study's interval. For Kissinger 2006's trial that is all but certain †, which the line on kind C below did not foresee.
- **Kenyon 2017:** the line below was written for a model in which nobody is told. Notification makes the contrast larger (see the record under rule 2).
- **HIV from a suppressed partner:** the input is now zero by the owner's decision, so agreement is certain †.
- **Krieger 1993** was not obtained, so its line among the consistency checks has no figure.
- **The overall expectation** was about a different list of tests.

*Second note, added later on 28 December 2026, with notification in the model and still no value computed for a study.* The expectations are left as they were written.

- **The daggers on a direction no longer hold.** They said that a ratio is above 1, or a difference above zero, whatever the model's figures. That took nobody to be notified. It touches the six tests by a person's own partners in the first note, all of kind C, Gray 2025, Kenyon 2017, and the listed comparisons of Drumright 2004, Weir 2015, Jennings 2004 and Niccolai 2011. The directions are still expected, and so are the three misses. ["What is no longer certain"](#what-is-no-longer-certain) has the reason.
- **Two daggers stay:** HIV from a suppressed partner, because the input is zero, and Kissinger 2006's trial.
- **No new expectation is written**, because the figures are known. Which way each choice leans is under ["Which way this leans"](#which-way-this-leans).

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
- **Notification is instant** *(added on 28 December 2026)*. In life it takes days. The effect is under ["Notification is instant here"](#notification-is-instant-here). And outside partners are never notified.
- **A factor of two is a wide margin.** It is the margin the network model's tests use. For a ratio near 1 it is hard to fail except by direction, so the direction of the errors, and whether they repeat across studies, will matter more than the count.

## Results

*Run once, on 28 December 2026, by the rules above, with the model as it was in the freeze commit.* The program wrote every figure to [scenario_tests_results.md](scenario_tests_results.md). Nothing in it has been edited. No comparison stopped with an error, and nothing in the model has been changed because of what came out. This section reads those tables. The reading is Claude's.

**The model agrees with 11 of 20 tests, from 12 studies. Of the nine misses, eight are too high and one is too low.**

| Tests | Comparisons | Studies | Agree | Intervals overlap | Too high | Too low | Depend on an assumed value |
|---|---|---|---|---|---|---|---|
| All | 20 | 12 | 11 | 14 | 8 | 1 | 9 |
| B: both partners infected | 4 | 2 | 3 | 2 | 1 | 0 | 3 |
| C: repeat infection, by whether the partner was treated | 7 | 5 | 3 | 5 | 3 | 1 | 3 |
| D: new infections, by outside partners | 7 | 6 | 5 | 6 | 2 | 0 | 3 |
| E: infected on one day, by outside partners | 2 | 2 | 0 | 1 | 2 | 0 | 0 |
| A and F | 0 | 0 | untested | | | | |
| Men who have sex with men | 2 | 1 | 1 | 1 | 1 | 0 | 2 |
| Men with female partners | 3 | 3 | 2 | 1 | 1 | 0 | 3 |
| Women with male partners | 12 | 10 | 7 | 9 | 5 | 0 | 4 |
| Women and men counted together | 3 | 2 | 1 | 3 | 1 | 1 | 0 |
| Women who have sex with women | 0 | 0 | untested | | | | |
| Without the one whose outcome was certain | 19 | 12 | 10 | 13 | 8 | 1 | 9 |
| Without the one whose report is unclear | 19 | 12 | 10 | 13 | 8 | 1 | 8 |
| Without the three that had come close to being seen | 17 | 10 | 9 | 12 | 7 | 1 | 6 |
| Without any of these | 16 | 10 | 8 | 11 | 7 | 1 | 6 |

All of them are in batch 1. With the simple calculation 12 agree, and not all the same ones. It agrees with Schillinger 2016 (men to women), which the network calculation misses by a hair (2.03 times, where 2 is allowed), and with Gray 2025 (HIV-negative men), which it misses by 2.45 times. It misses Kenyon 2017 by nearly four times. The simple calculation doesn't count (rule 29).

**The count says little by itself.** Five of the 11 agreements are easy ones:

- *Three ratios near 1* (your own new partner in Golden 2005, Kissinger 2006 and Niccolai 2011). The model gives 1.06 to 1.15, and the studies' intervals all include 1. Agreement asks for little more than the right side of 1.
- *Two trials that found more repeat infections where more partners were treated* (Kissinger 2006 and Schwebke 2010). There the model only has to fall inside a wide interval. For Kissinger 2006 that was certain.

Two of the misses are the other side of the same coin. Schillinger 2003 and Drumright 2004 found ratios below 1, the model is a little above, and the intervals overlap. Without these seven it is 6 of 13.

Nine tests depend on an assumed value: one of the repeats changes whether they agree. Five of them are among the six agreements that are left: gonorrhea both ways (Lycke 1980), chlamydia in men (Golden 2005), men with HIV (Gray 2025) and Kenyon 2017. The sixth is Schillinger 2016, women to men. Four are misses: Schillinger 2016 (men to women), Golden 2005 (women), Niccolai 2011 (untreated partner) and Gray 2025 (HIV-negative men).

Schillinger 2016 also has a figure for both sexes together, with each couple counted once: 55%. Against that the model is too high in both directions (88% and 90%, where up to 79% would agree).

### What the misses have in common

**For chlamydia between women and men, the model gives too many infections from an untreated partner.** Four of the eight misses that are too high fit this, from four studies and two kinds of comparison. Three of the four depend on an assumed value. The other infections don't show it. For trichomoniasis the model's repeat infections are as many as in the studies or fewer. For gonorrhea they are as many under usual referral. Syphilis is too high as well, but only among the consistency checks. The other four misses are about partners outside the couple.

| | Study | Model | |
|---|---|---|---|
| Repeat chlamydia in women, partner not treated (Whittington 2001) | about 16% | 53% (40 to 65) | Over two visits; the study's figure is chained from both |
| The same, partner treated | about 12% | 2.7% (1.9 to 3.7) | |
| Repeat chlamydia in women who went on having sex with a partner not known to be treated (Niccolai 2011) | 26% | 62% (50 to 71) | |
| Everyone else | 10% | 3.4% (2.3 to 4.8) | |
| Repeat chlamydia in women, usual referral (Golden 2005) | 13% | 26% (20 to 31) | Rows 5 and 6 are the two groups of a trial |
| The same, medicine for the partner | 11% | 21% (16 to 25) | |
| Partner infected too, chlamydia, men to women (Schillinger 2016) | 69% | 90% (85 to 93) | |

These are the levels behind the comparisons. Rule 12 shows them as context, and what follows is a reading made after the test. With an untreated partner the model gives 2.3 and 3.4 times as many repeat infections as were seen in Niccolai 2011 and Whittington 2001. With a treated partner it gives a third and a fifth as many. So the difference that treating a partner makes comes out 3.5 and 15 times too large.

*The two ends have different causes.* Only the first can come from passing the infection on too readily. For the second, the model leaves something out: in it, treatment always works. In Golden 2005 8% of the women with chlamydia who reported no sex since treatment were still positive (22 of 289), though none of the 57 men.

*The best evidence for the first is in Golden 2005 too.* Of the patients who had sex with a partner they didn't believe treated, 25% of those with chlamydia (34 of 135) and 21% of those with gonorrhea (7 of 34) were infected at the follow-up. With an untreated partner the model gives 52% (39 to 63) and 23% (12 to 35). So it is about twice too high for chlamydia and level for gonorrhea. This was worked out after the test, with 300 draws, and is not one of its comparisons.

*Part of the misses is how the couples were entered*, by the rules fixed beforehand:

- *Golden 2005.* The share of partners treated is the paper's, but the model has every patient with an untreated partner go on having sex with him or her. In the study only 12% and 6% did. With those shares the difference in women is 3.3 points and not 5.2, against 1.8 in the study, which would agree. The levels in women are then too low (9% and 6%), and gonorrhea misses by more. So the levels in the table say little about this study.
- *Whittington 2001.* No partner is treated in one group and every partner in the other, the largest contrast there can be. It was marked as assumed. "No" only means that not all partners said they were treated. With half of them treated the difference is 25 points, against 3. A third of the women had also not gone back to sex by the first visit. It stays a miss.
- *Niccolai 2011.* No condoms are entered, because the paper gives a share of women and not of acts. But 82 of the 154 women who had sex always used one. In the repeat with condoms at 65% of acts the difference is 33 points, against 17, and the model agrees. At 45% it is 43 points and doesn't.

The entries stay as they are, and so does the result (rule 3).

**The other misses:**

- *Partners outside the couple* (Jennings 2004, Drumright 2004, Schillinger 2003). These studies found no more infection, or less, in people with other or new partners. In the model outside partners nearly always add some. Schillinger 2003 is a miss by the side of 1 only, and Drumright 2004 nearly so (2.05 times). The intervals overlap in both. Jennings 2004 is a clear one: 2.9 against 0.97. There the group without other partners is entered with none, but about a fifth of those women had had more than one partner in the past six months. 32% of them were infected, and 4% in the model, which makes its ratio large.
- *Gray 2025, HIV-negative men:* 5.9 against 2.4. The model's rates are too low in both groups, and more so in men without outside partners: 1.4 against 7.6 per 100 a year, and 8.2 against 19.1 in the others. The ratio hangs on the zero that is entered for men without outside partners. The study asked about the past three months only. With one partner every two years in place of none the ratio would be 2.0 (worked out after the test). In the repeat with five outside partners a year for *both* men it is 4.3 and agrees. That comes from the partner's number, 5 in place of 0.85, which raises the comparison group. The other comparison from this study agrees at 4.9 against 2.9, and errs the same way.
- *Gonorrhea in Golden 2005*, the only one too low. The model has the level under usual referral (11%, and 11% in the study). It doesn't have the trial's large fall when partners were given medicine: to 8.8% in the model, to 3.4% in the study, on six infections. The level that fits rests on the same entry, with more sex with untreated partners than the paper reports.

### Consistency checks

These don't count as evidence. The model reproduces 12 of 20. Four of the 12 are HIV from a suppressed partner, which is zero by decision. Neither of the two signs of a mistake appeared: the risk of HIV from a suppressed partner is exactly zero, and herpes in Corey 2004 is clearly lower in the treated group than in the untreated one (women 11% against 17%, men 1.5% against 2.4%).

- **Syphilis in established couples is far too high:** 91% and 94% of partners infected against 49% and 59% (Schober 1983). The chance per act was derived so that a short partnership gives about the study's share. Over an established couple's many encounters it adds up to nearly everyone.
- **Herpes to women is too high in three of four:** 2.3 times in Corey 2004's untreated group, 3.3 times in the treated one, 5.3 times in Wald 2001. Magaret 2016 agrees. Among men Wald 2001 is four times too high and the other three agree. In Mujugira 2013, which is among people with HIV and counts both sexes, the model is too low by 2.5 times. The input is the middle of studies about thirty-fold apart, so it can't fit them all.
- **Trichomoniasis from women to men** is too high against Bochner 2017 (43% against 23%) and agrees with Sena 2007. The input lies between the two.

### The expectations

Judged as settled under "How the comparison is run": a line holds only if it holds for every comparison it still has.

| Expected | Outcome |
|---|---|
| Chlamydia in both partners: agrees, too high | **Failed.** Too high in both directions, as expected, but only one of the two agrees |
| Gonorrhea in both partners, men to women: disagrees, too high | **Failed.** Too high, but it agrees |
| Gonorrhea in both partners, women to men: agrees, too low | Held |
| Repeat infection by partner treatment: disagrees, difference too large | **Failed.** Three of seven agree, and two of the differences are too small (Golden 2005: men with chlamydia, and gonorrhea) |
| Gray 2025: agrees, contrast too large | **Failed.** Too large in both, as expected, but one of the two disagrees |
| Kenyon 2017: agrees, contrast too small | **Failed.** It agrees, but errs the other way: 5.2 against 4.8 |
| Your partner has others (Drumright 2004, Weir 2015, Jennings 2004), a partner not known to be monogamous (Niccolai 2011), HPV by time together (Nyitray 2014) | No comparison left |
| Overall: fewer than half of the tests agree | **Failed.** 11 of 20. It is 8 of 16 without those set apart |
| Overall: most concordance comparisons agree, few by outside partners, none by partner treatment | **Failed.** Three of four, five of nine and three of seven |
| Checks: Corey 2004, untreated women: too high, two to three times; men: agrees, too high | Held |
| Checks: Wald 2001 too high; Magaret 2016 agrees; HIV from a suppressed partner agrees; Sena 2007 agrees; Schober 1983 too high | Held |
| Checks: Bochner 2017: disagrees, too high | **Failed.** Too high in both directions, but men to women agrees |
| Checks: Krieger 1993 | No comparison left |

The expectations were poor at saying what would agree, and better at saying which way the model errs.

### What this means for the model's results

- **Least supported: how much it matters that a partner is treated.** Partner notification works through this. For chlamydia between women and men the model probably makes the benefit too large, and nobody can say yet by how much. For gonorrhea the one trial found a larger effect than the model does (0.32 times as many repeat infections, 0.13 to 0.77, against 0.80). For trichomoniasis the trials are too small to tell. No study here compared couples with and without notification. Results on notification have to say this.
- **Probably too strong: how much chlamydia an untreated partner passes on over months, between a woman and a man.** If so, it matters in a closed group too, but no group was tested.
- **Supported within the wide margin of two, on one study each:** whether both partners are infected (gonorrhea both ways, chlamydia from women to men), and a partner with outside partners (Kenyon 2017). All but the one for chlamydia depend on an assumed value.
- **Not tested here at all:** hepatitis B and HPV; herpes, for which there are only consistency checks; women who have sex with women; male couples, except by their own outside partners; groups of more than two; a partner's recent test; notification itself; and the chance of catching HIV from a partner whose virus is not suppressed. Syphilis is tested only inside Gray 2025's total. The tests use the calculation that follows a couple through time, so the scenario model's headline, the reach reading, is not tested directly either.

Why the model does this for chlamydia is a question for after the test. A second calculation written from the dataset's rows and a simulation gave the program's figures for the largest misses, so no mistake in the code was found. How easily chlamydia passes, how long it lasts, how often couples have sex and how often the partner is infected have not been told apart. Nothing is changed for it here.

### Record

*27 December 2026:* the figures, situations and roles of the first batch are written down in `safer-dataset/data/couple_targets.yaml`. The model has not been evaluated on any of them. The test is not open yet: the freeze starts with a later commit (see the record under rule 2).

*28 December 2026:* routine tests and notification were entered for every situation. The model has not been evaluated on any of them, and the freeze has not started. Later that day five studies got the notification figures of their own papers, and how the comparison is run was settled. None of this changed either of the two. The freeze then began (rule 2), with no value computed.

*28 December 2026, the run:* the comparison was run once, at commit `590e3f9`, with the model of the freeze commit. Of the 60 comparisons 58 were computed: 20 tests, 20 consistency checks and 18 listed. Two listed ones can't be computed (Schillinger 2003's trial and Weir 2015). The output was committed as it was written, in `e07b6f0`. The figures marked in the results as worked out after the test are not part of it.

*28 December 2026, afterwards:* the results were checked by three reviews, all Claude's: the write-up, the code, and a judgement on both. A fourth, on why the model gives too much chlamydia, was stopped before it reported, so that question is open. **The test is closed.** Any change to the model from here on is made after it and has to say so.

*28 December 2026, the one change made because of it:* chlamydia's transmission per act of vaginal sex was cut by a factor of about 2.2 (dataset v0.52), on the project owner's instruction to make one change in the model and say plainly that it was made because of this test: an accurate model matters more here than a pre-specified one, as long as the places where that rigour was given up are named. The owner's own reading of the miss — that couples keep using condoms, for contraception as much as for infection — was examined first and does not account for it. NSFG's public-use files put condom use inside an established heterosexual partnership at 0.143 of acts (0.136–0.152, n = 25,913), 0.120 after this dataset's correction for over-reporting, so the owner is right that couples keep using them, and right about the motive: among married or cohabiting people who used a condom at last vaginal sex, preventing pregnancy alone is the commoner reason, where unmarried people more often give pregnancy and infection together (Nasrullah 2017, Figure 1, already a dataset source). But four couples in five use none at all and one in six uses one every time, so the shape of that distribution caps what any condom row could do at 0.85 of the no-condom figure, where this miss needs 0.48. Golden 2005, the clearest of the five misses, is in any case already entered with condoms at 0.251 of acts, twice the national rate for couples.

What was wrong instead is that the per-act probability and the number of acts came from two fits that are not compatible: the value (9.5%, Althaus 2012) was fitted with one act assumed every five days, while the dataset's 86 acts a year in an established partnership comes from Althaus 2015, which counted them in Natsal-2. Fitted with the counted act rate, the same group's per-act probability is 3.0% (1.9–4.1%), and the paper says in as many words that its values are "somewhat lower than previous estimates (9.5%...)" because its acts are counted. Corrected for the protected acts that estimate includes, it gives 4.6% per unprotected act, and the row's range now spans the published fits (`safer-dataset/scripts/build_dataset.py`, the chlamydia `per_act` rows). The derivation, and what was rejected, are in `docs/dev/model_choices.md`; the references weighed and set aside are in section 10 of `safer-dataset/EXCLUDED_REFERENCES.md`.

**What this does to the figures above, reported and not part of the test.** The comparison was not run again: these come from a chain written independently of the program, which reproduces every committed figure above to within about 1%, at 300 draws. The chlamydia arms fall by roughly half: Golden 2005's repeat infection with an untreated partner from 0.52 to 0.27 against 0.25 observed, Whittington 2001's from 0.53 to 0.28 against 0.16, Niccolai 2011's from 0.61 to 0.37 against 0.26, Golden's two arms for women from 0.261 and 0.209 to 0.142 and 0.115 against 0.133 and 0.114, and Schillinger 2016's concordance from 0.90 and 0.88 to 0.80 and 0.76 against 0.69 and 0.73. Every gonorrhea, trichomoniasis and syphilis figure is unchanged to four decimals, so the change is chlamydia's alone. Of the comparisons priced here, two that the test marked as misses now agree by rules 24 and 25 (Golden's two arms for women, 1.45 times the observed difference where it was 2.8; Schillinger's men to women, 1.40 where it was 2.02), and two still do not: Whittington's and Niccolai's comparisons are *differences* against a treated-partner arm that the model puts far too low (0.023 and 0.028 against 0.120 and 0.097), because in the model treatment always works, so lowering transmission cannot close them. That is the weakness the test named first, and it is untouched.

**What is now weaker.** The chlamydia comparisons above are no longer evidence for the model: the value was changed because of them. The row rests on no measurement of its own quantity — nothing has ever measured a per-act probability for chlamydia — and it no longer reproduces Lewis 2021's per-partnership figures as closely: over the simple calculation's encounters with one infected new partner it gives 0.20 male to female where it gave 0.30, against Lewis's 0.32 (Natsal-2) and 0.35 (NHANES). In the network model the same change raises the multiplier the heterosexual chlamydia fit needs, from 3.57 to 5.20, because prevalence is reproduced in every draw: the fit absorbs the cut rather than breaking, and the multiplier is where it shows. The model's chlamydia gradient is flatter for it, so the exposure elasticity's fit would now prefer about 0.62 against the row's 0.59; it was left alone (`docs/fair_test.md`). And the literature says a constant per-act probability is the wrong shape for a long partnership in both directions at once (section 10 of the excluded references): the lower value stands in for a spread between couples that the model does not have.

*29 December 2026, a change made after the test and not because of it:* treatment that sometimes fails was added to the scenario model (dataset v0.53, change 14 in [scenario_model.md](scenario_model.md)). It comes from measurements of treatment, not from any miss above, and the project owner's instruction that one change be made because of this test was already met by the chlamydia value. **The comparison was not run again and no figure above is recomputed for it**: the program refuses the studies' file once `lib/` has changed, and the independent chain that priced the v0.52 change was not written again. The direction is known from the model's own structure: a failed course leaves the infection where it was, so every arm gains repeat infections. It should help most where the model is furthest below the data — the arms in which the partner was treated (Whittington 2001 and Niccolai 2011, 0.023 and 0.028 against about 0.12), since a share of the order of the failure share is positive at the next visit from their own course alone — and should push the untreated-partner arms, where the model is already too high, a little higher. **So every figure in the results above belongs to the model as it was frozen, and no figure here is evidence about the model as it now stands.**
