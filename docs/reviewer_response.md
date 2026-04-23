# Point-by-Point Response to Reviewers

**Ref.:** Ms. No. STD26-082
**Title:** Estimating the value of novel tests for active syphilis in Zimbabwe: how much overtreatment can be avoided?
**Journal:** Sexually Transmitted Diseases

We thank the reviewers and the editorial office for their careful reading of our manuscript and constructive feedback. Below we address each comment in turn. Reviewer comments are shown in *italics*; our responses follow.

---

## Reviewer #1

### General

> *This is a heroic effort to model the extremely complex issue of syphilis transmission… The paper could be improved, first, by clarifying the source of some parameters, and considering some sensitivity analyses. Second, there needs to be more extensive discussion of the POC dual trep/non trep test being modelled. Is this hypothetical test quantitative or semi-quantitative? What threshold RPR titer is thought to be detected by this hypothetical test if the latter?… Third, it would also be helpful to estimate costs per syphilis treatment, at least in Zimbabwe… Finally, a major limitation of the paper is that it considers only cost of treatment and testing, not downstream health consequences… there needs to be more extensive acknowledgement and discussion of this limitation in abstract, introduction and discussion section…*

We thank Reviewer 1 for this overall assessment and the four major themes raised. We address each below in the relevant section.

---

### Abstract

**R1.A1.** *See above comment regarding limitations of not considering downstream health consequences and impact on transmission dynamics/bending the curve of the syphilis epidemic—the "conclusions" section needs to better detail limitations here and what further studies need to be done.*

**Response:** We have expanded the Conclusions sentence in the Abstract to explicitly acknowledge that this analysis is limited to overtreatment reduction and does not model downstream health consequences or transmission dynamics, and to note that future work should quantify these effects. [Revised text: TBD]

**R1.A2.** *For the scenario where both tests (the GUD and the POC trep/nontrep) are used is there cost savings when the cost of both tests together are less than 40-80% of treatment cost, or just 1 test?*

**Response:** This is an important clarification. In the combined scenario, two tests are deployed per encounter for different use cases (the GUD POC test at syndromic presentations and the POC NT diagnostic at screening encounters). The cost threshold quoted (40–80% of treatment cost) applies per individual test-use-case. We have clarified this in the Results and have added explicit language on the combined cost threshold in the combined scenario. [Revised text: TBD]

---

### Introduction

**R1.I1.** *"Key populations" should be defined.*

**Response:** We have added a parenthetical definition of key populations at first use in the Introduction. [Revised text: TBD]

**R1.I2.** *Does the WHO recommend treatment in those with GUD who have not been treated for syphilis in last 3 months—this might need clarification?*

**Response:** [TBD — check WHO 2016 guidelines on GUD management and syndromic treatment trigger; clarify or add footnote]

**R1.I3.** *Please provide a reference for the statement in the second paragraph "…but specificity of 0%..."? Where does this 0% specificity number come from?*

**Response:** The 0% specificity statement follows directly from the definition of syndromic management: under the guideline, all patients presenting with GUD receive presumptive treatment regardless of syphilis status, meaning no GUD presentation is excluded from treatment. This is a definitional consequence, not an empirical estimate; however, we have added a citation to the WHO syndromic management guidelines and added a clarifying sentence to make this reasoning explicit. [Revised text: TBD]

**R1.I4.** *There should be a more extensive discussion of the rationale for examining costs of treatment vs. diagnostic test only and not considering downstream health consequences (e.g. congenital syphilis) or transmission/changing the trajectory of the syphilis epidemic in Zimbabwe.*

**Response:** We have added a paragraph to the Introduction explaining the rationale for the cost-only scope: our goal is to establish a lower bound on the value of novel diagnostics under the most conservative possible assumption (that current detection is already good), so that the cost-saving case does not depend on unmodelled downstream effects. We also note that future analyses should extend this to full health economic evaluation. [Revised text: TBD]

---

### Methods

**R1.M1.** *There is significant discussion of FSWs but does the model take into account MSM? If not, this should be justified.*

**Response:** The model does not include an explicit MSM risk group. Zimbabwe's HIV epidemic is generalized rather than concentrated, and nationally representative data on MSM prevalence and syphilis risk are limited. We have added a sentence to the Model Overview paragraph and a corresponding limitation note in the Discussion. [Revised text: TBD]

**R1.M2.** *"Upon entering latency, 35% of individuals are assigned to reactivate to secondary syphilis…" Should this not read "Upon entering early latency…"?*

**Response:** Agreed. The text should read "early latency." We have corrected this throughout. [Revised text: corrected in manuscript]

**R1.M3.** *"…primary syphilis is modeled as 5-fold more infectious than secondary…" Where does this number come from? There seem to be some different numbers provided in the supplementary section for this parameter?*

**Response:** The 5-fold figure in the main text is approximate; the calibrated posterior median is 8-fold (Table S6: `syph_rel_trans_primary` = 8.0, 5th–95th CI 6.9–9.7). The main text was imprecise. We have replaced "5-fold" with "approximately 8-fold (calibrated; prior range 3–10; Table S6)" and added supporting references. [Revised text: TBD] We also note that published estimates for relative infectiousness of primary vs secondary syphilis vary; this parameter is poorly constrained by the literature and is estimated as part of calibration, which we have made explicit.

**R1.M4.** *Where do the numbers for the % of chancres which are visible in men and women come from? Would be helpful to cite what literature was used to inform these numbers.*

**Response:** We have added citations to the clinical literature supporting the assumption that chancres are visible in approximately 80% of men (where they occur on external genitalia) and 30% of women (where they are more commonly internal). [Citations: TBD — check Workowski/Bolan CDC STD guidelines, O'Byrne & MacPherson 2019]

**R1.M5.** *Similarly, cite the literature for the relative increased risk of syphilis acquisition in those with HIV and for increased risk of HIV acquisition.*

**Response:** We have added citations for the bidirectional coinfection susceptibility parameters (HIV increasing syphilis susceptibility and vice versa). These are calibrated with prior ranges informed by published estimates. [Citations: TBD — Rønn et al., Bernstein et al., or similar meta-analyses]

**R1.M6.** *More extensive discussion of the characteristics of the hypothetical dual trep/non trep POC. Is this test quantitative or semi-quantitative? What threshold RPR titer is detected?*

**Response:** We have added a paragraph to the Intervention Scenarios section clarifying that the modeled POC NT diagnostic is conceptualized as a qualitative or semi-quantitative non-treponemal test, analogous to a rapid plasma reagin (RPR)-equivalent assay, and that its performance (95% sensitivity, 5% false-positive rate on active infection, 0% false-positive rate on past infection) represents a target product profile rather than a validated device. We note that the sensitivity and specificity parameters represent a plausible performance target and that the threshold-for-reactivity question is important for test developers to specify. [Revised text: TBD]

**R1.M7.** *In Table 2, why is there 0% false positives in "past infection" for the POC NT diagnostic? Persons with past treatment can retain detectable non-trep titers long-term. There should be some sensitivity analysis around this.*

**Response:** The 0% false-positive rate for past infection in Table 2 represents an idealized target: a non-treponemal test that has fully cleared to non-reactive in treated individuals. We acknowledge that in reality, a proportion of treated individuals retain low-level non-trep titers ("serofast" state), which a sensitive NT test might still detect. We have: (1) added a clarifying note in Table 2 and in the text distinguishing "past treated with cleared serology" from "serofast"; (2) added a sensitivity analysis varying the false-positive rate in past-treated individuals from 0% to 20%; and (3) added discussion of the serofast phenomenon in the Discussion and Limitations. [Revised text and analysis: TBD]

---

### Results

**R1.R1.** *It would be helpful to estimate costs per syphilis treatment in Zimbabwe and provide a range of costs for tests that might therefore be acceptable.*

**Response:** We have added a brief paragraph to the Results giving concrete cost estimates: benzathine penicillin G procurement cost in Zimbabwe is approximately $X per dose (1-dose course) and $Y per 3-dose course (citing published data / MSH price list). Using the avoided-per-test ratios from our analysis, the break-even test cost thresholds are: GUD $Z, KP $Z, PLHIV $Z, ANC $Z. [Values: TBD — look up current BPG cost estimates for Zimbabwe/SSA]

---

### Discussion

**R1.D1.** *The "conclusions" section needs to better detail limitations regarding downstream health consequences and transmission dynamics and what further studies need to be done.*

**Response:** We have expanded the Limitations section in the Discussion to more prominently acknowledge: (1) the absence of downstream health outcome modeling (congenital syphilis, stillbirth, HIV acquisition); (2) the absence of transmission dynamic endpoints (incidence reduction, epidemic trajectory); and (3) specific proposals for future work. [Revised text: TBD]

---

## Reviewer #2

**R2.1.** *In the introduction, key populations was defined in the first paragraph and redefined in the third.*

**Response:** We have removed the redundant definition in the third paragraph, retaining only the first instance.

**R2.2.** *Authors use the term "HIV-infected individuals"—this can be stigmatizing language. Suggest using "people living with HIV."*

**Response:** We have replaced all instances of "HIV-infected individuals" with "people living with HIV" throughout.

**R2.3.** *Authors use "PLHIV" throughout the article but do not define.*

**Response:** We have added the definition "people living with HIV (PLHIV)" at first use.

---

## Editorial Office

**EO.1.** *Missing Copyright Form — COI missing for Chido Dziva Chikwari, Lori M. Newman.*

**Action:** We have contacted co-authors Chido Dziva Chikwari and Lori M. Newman to complete the outstanding COI/copyright forms via the Editorial Manager system.

**EO.2.** *Add a title page with complete manuscript title, authors, affiliations, corresponding author contact, word counts, COI statement, and sources of support.*

**Action:** A title page has been added as a separate file per IFA guidelines.

**EO.3.** *Number all pages; insert continuous line numbers starting on page 1.*

**Action:** Done in the revised manuscript file.

**EO.4.** *Do not embed tables/figures within the body of the manuscript. Limit of 5 figures and tables.*

**Action:** Tables and figures have been separated into individual files. Our manuscript contains 5 figures (Figs 1–5) and 2 tables (Tables 1–2) in the main text. We will contact the editorial office regarding the figure count if an exemption is required; alternatively, we note that Figs 4 and 5 together form a single analytical unit and could be combined.

**EO.5.** *References: name only first three authors and include "et al"; remove DOI/PMID identifiers.*

**Action:** All references have been revised to follow this format.
