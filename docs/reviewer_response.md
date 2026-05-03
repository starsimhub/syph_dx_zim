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

**Response:** We have expanded the Conclusions sentence in the Abstract to explicitly acknowledge that this analysis is limited to overtreatment reduction and does not model downstream health consequences or transmission dynamics, and to note that future work should quantify these effects.

**R1.A2.** *For the scenario where both tests (the GUD and the POC trep/nontrep) are used is there cost savings when the cost of both tests together are less than 40-80% of treatment cost, or just 1 test?*

**Response:** This is an important clarification. In the combined scenario, two tests are deployed across different use cases (the GUD POC test at syndromic presentations and the POC NT diagnostic at screening encounters); they are not applied simultaneously to the same individual. The cost threshold quoted (40–80% of treatment cost) therefore applies per test per use case, not to the combined cost of both tests. We have added a clarifying sentence to the Results. [**TBD: add clarifying sentence to Results text**]

---

### Introduction

**R1.I1.** *"Key populations" should be defined.*

**Response:** We have added a parenthetical definition of key populations at first use in the Introduction (para 1) and removed the redundant abbreviation in para 3.

**R1.I2.** *Does the WHO recommend treatment in those with GUD who have not been treated for syphilis in last 3 months—this might need clarification?*

**Response:** We have clarified this in the Introduction. WHO guidance recommends presumptive syphilis treatment for individuals presenting with GUD who have not received syphilis treatment in the previous three months; the guideline permits omitting syphilis treatment when the lesion is clinically consistent with HSV and the patient has had recent syphilis treatment. In practice, the three-month rule is not routinely applied at the point of care and new GUD presentations are typically treated for syphilis regardless of treatment history. Our syndromic management baseline reflects this real-world practice.

**R1.I3.** *Please provide a reference for the statement in the second paragraph "…but specificity of 0%..."? Where does this 0% specificity number come from?*

**Response:** The 0% specificity statement follows directly from the definition of syndromic management: under the guideline, all patients presenting with GUD receive presumptive treatment regardless of syphilis status, so no true negative is excluded. This is a definitional consequence, not an empirical estimate. We have moved the WHO citation to this sentence and added an explicit explanatory clause.

**R1.I4.** *There should be a more extensive discussion of the rationale for examining costs of treatment vs. diagnostic test only and not considering downstream health consequences (e.g. congenital syphilis) or transmission/changing the trajectory of the syphilis epidemic in Zimbabwe.*

**Response:** We have replaced the brief sentence at the end of the Introduction with an explicit paragraph explaining the rationale for the cost-only scope: the goal is to establish a conservative lower bound on the value of novel diagnostics, independent of assumptions about health benefits that are difficult to quantify.

---

### Methods

**R1.M1.** *There is significant discussion of FSWs but does the model take into account MSM? If not, this should be justified.*

**Response:** The model does not include an explicit MSM risk group. Zimbabwe's HIV epidemic is generalized rather than concentrated, and nationally representative data on MSM syphilis prevalence and care-seeking are limited. We have added a sentence to the Model Overview paragraph noting this omission and directing the reader to the limitations, and have expanded the limitations in the Discussion to address the potential impact.

**R1.M2.** *"Upon entering latency, 35% of individuals are assigned to reactivate to secondary syphilis…" Should this not read "Upon entering early latency…"?*

**Response:** Agreed. We have corrected this to "upon entering early latency" throughout.

**R1.M3.** *"…primary syphilis is modeled as 5-fold more infectious than secondary…" Where does this number come from? There seem to be some different numbers provided in the supplementary section for this parameter?*

**Response:** The 5-fold figure in the main text was imprecise. The calibrated posterior median is 8-fold (Table S6: `syph_rel_trans_primary` = 8.0, 5th–95th CI 6.9–9.7). We have replaced "5-fold" with "approximately 8-fold (calibrated; prior range 3–10; Table S6)." Published estimates of relative infectiousness vary and this parameter is poorly constrained; it is estimated as part of calibration, which we have made explicit.

**R1.M4.** *Where do the numbers for the % of chancres which are visible in men and women come from? Would be helpful to cite what literature was used to inform these numbers.*

**Response:** Chancre visibility estimates (~80% in men, ~30% in women) reflect classical descriptions of primary syphilis presentation, in which lesions on external male genitalia are typically observed while lesions on internal female anatomy (cervix, vaginal walls) often go unnoticed. We have added supporting citations to Mindel et al. (1989), a 20-year clinical-features series of primary and secondary syphilis, and Tuddenham & Ghanem (2019), which reviews the evidence on syphilis transmission from asymptomatic persons.

**R1.M5.** *Similarly, cite the literature for the relative increased risk of syphilis acquisition in those with HIV and for increased risk of HIV acquisition.*

**Response:** The coinfection susceptibility parameters are cited in the submitted text (refs 22–23: Sexton et al. 2005, Champredon et al. 2015), which remain the appropriate primary sources for these estimates.

**R1.M6.** *More extensive discussion of the characteristics of the hypothetical dual trep/non trep POC. Is this test quantitative or semi-quantitative? What threshold RPR titer is detected?*

**Response:** We have expanded the Intervention Scenarios section to clarify that the POC NT diagnostic is conceptualized as an assay targeting a marker of active syphilis, and that its parameters represent a target product profile. We have also corrected Table 2 to reflect the actual model assumptions (90% sensitivity, 95% specificity = 5% FP for naive and past-treated individuals), and added text clarifying why a test detecting active-infection markers would not be expected to cross-react with serofast titers.

**R1.M7.** *In Table 2, why is there 0% false positives in "past infection" for the POC NT diagnostic? Persons with past treatment can retain detectable non-trep titers long-term. There should be some sensitivity analysis around this.*

**Response:** We thank the reviewer for this comment. On review, Table 2 contained an error: the actual model implementation used 90% sensitivity and 95% specificity (5% false-positive rate) for the POC NT diagnostic, applying uniformly across naive and past-treated individuals. The 0% entries in Table 2 were incorrect transcriptions of the model parameters and have been corrected to 5%. The key conceptual point is that this test is modeled as detecting a marker of active spirochetemia rather than antibody titers: a serofast individual (with persistent non-treponemal antibody from prior treatment but no active infection) would correctly test negative because the test does not target antibodies. The 5% false-positive rate reflects residual non-specific test error rather than cross-reactivity with serofast titers. We have expanded the Intervention Scenarios section to make this explicit. No sensitivity analysis requiring new model runs is needed; the corrected Table 2 already reflects a 5% FP rate across all non-active states.

---

### Results

**R1.R1.** *It would be helpful to estimate costs per syphilis treatment in Zimbabwe and provide a range of costs for tests that might therefore be acceptable.*

**Response:** We have added Zimbabwe-specific cost estimates drawn from Nhamo et al. (2023), a recent randomised feasibility and costing study of syphilis self-testing among gay, bisexual and transgender men in Zimbabwe. The study reports a benzathine penicillin G treatment cost of approximately US$2 per client (drug only) and a total cost per client of approximately US$9 (inclusive of consultation, dispensing and delivery). We acknowledge that these figures are drawn from a key-population testing context rather than a general-population costing exercise, but they are the most recent published Zimbabwe-specific estimates available; we use them as reference treatment costs and now report the implied break-even POC test prices for each use case in the Results — i.e. the maximum unit price at which the test remains cost-saving — derived from the avoided-treatment-per-test estimates shown in Figure 4E.

---

### Discussion

**R1.D1.** *The "conclusions" section needs to better detail limitations regarding downstream health consequences and transmission dynamics and what further studies need to be done.*

**Response:** We have substantially expanded the limitations section to lead with this point, specifically naming congenital syphilis burden, stillbirth, neonatal death, and HIV acquisition as unmodeled outcomes, noting that the value of diagnostics for pregnant women almost certainly exceeds cost savings from overtreatment reduction alone, and proposing a full health economic evaluation as future work.

---

## Reviewer #2

**R2.1.** *In the introduction, key populations was defined in the first paragraph and redefined in the third.*

**Response:** We have removed the redundant abbreviation "(KP)" in the third paragraph, retaining only the first-paragraph definition.

**R2.2.** *Authors use the term "HIV-infected individuals"—this can be stigmatizing language. Suggest using "people living with HIV."*

**Response:** We have replaced all instances of "HIV-infected individuals" with "people living with HIV" throughout.

**R2.3.** *Authors use "PLHIV" throughout the article but do not define.*

**Response:** We have added the definition "people living with HIV (PLHIV)" at first use.

---

## Editorial Office

**EO.1.** *Missing Copyright Form — COI missing for Chido Dziva Chikwari, Lori M. Newman.*

**Action:** Chido and Lori, can you please complete the outstanding COI/copyright forms via the Editorial Manager system.

**EO.2.** *Add a title page with complete manuscript title, authors, affiliations, corresponding author contact, word counts, COI statement, and sources of support.*

**Action:** A title page has been added as a separate file per IFA guidelines.

**EO.3.** *Number all pages; insert continuous line numbers starting on page 1.*

**Action:** Done in the revised manuscript file.

**EO.4.** *Do not embed tables/figures within the body of the manuscript. Limit of 5 figures and tables.*

**Action:** Tables and figures have been separated into individual files. Our manuscript contains 5 figures (Figs 1–5) and 2 tables (Tables 1–2) in the main text. We will contact the editorial office regarding the figure count if an exemption is required; alternatively, we note that Figs 4 and 5 together form a single analytical unit and could be combined.

**EO.5.** *References: name only first three authors and include "et al"; remove DOI/PMID identifiers.*

**Action:** All references have been revised to follow this format.
