# Revision Plan: Syphilis Dx Zimbabwe

**Date:** 2026-04-01
**Branch:** `submission-mar31`
**Source:** Co-author feedback call (Lori Newman, Darcy Rao, Remco Peters), March 23, 2026
**Manuscript:** `syph_dx_zim_v2.md` (working file)

---

## Status legend

- ✅ Done
- ⏳ Not yet started
- 🔄 In progress
- ❌ Decided: will not do (this revision)

---

## Table 1: Text-only changes (done or ready to do — no recalibration)

| # | Change | Status | Notes |
|---|--------|--------|-------|
| 1.1 | Remove newborn POC (CS) scenario from manuscript + Fig 4 | ✅ | Abstract, Table 2, Results CS paragraph, Fig 4 caption + plot script all updated |
| 1.2 | Standardize "pathways" → "screening and diagnostic strategies" | ✅ | Section header, Table 1 title, abstract, analysis text |
| 1.3 | Reframe Table 1 columns: "Sensitivity (active infection)" + "False-positive rate" | ✅ | |
| 1.4 | Remove AMR mentions (intro + limitations) | ✅ | |
| 1.5 | Strengthen benzathine penicillin supply angle (lead policy implications) | ✅ | Added 115K treatments/yr figure and supply security framing |
| 1.6 | Add HIV context (1–2 sentences in intro) | ✅ | Added 11.8% HIV prevalence to Zimbabwe paragraph |
| 1.7 | Investigate + fix Fig 3 vs Fig 4 number discrepancy | ✅ | See 3.3 |
| 1.8 | Rename "confirmatory test" → "POC NT active infection diagnostic" | ✅ | Updated throughout manuscript + Fig 4 scenario labels. Kept other authors' terminology (Zhang, Langendorf) as-is. |
| 1.9 | Update WHO department name for Peters | ✅ | Done in v2 |
| 1.10 | Fix author middle initials | ✅ | Done in v2 |
| 1.11 | Refocus framing on overtreatment reduction | ✅ | Added "assuming syndromic management is implemented as per guidelines" caveat in Discussion |
| 1.12 | Include undertreatment section | ❌ | Not this paper. Follow-up analysis. |
| 1.14 | GUD sensitivity 80% — note as assumption | ✅ | Added explicit assumption language + pointer to Discussion |
| 1.16 | Newborn pathway assumptions — clarify | ✅ | Resolved by 1.1 (CS removal) |

---

## Table 2: Changes requiring recalibration (do as single batch before updating manuscript)

| # | Change | Code to update | Status | Notes |
|---|--------|---------------|--------|-------|
| 2.1 | Update early/late latent cutoff to WHO 24 months | `diseases.py` — latent transition ~12 → 24 months | ✅ | `dur_early=24mo` committed; recalibration done (2026-04-01) |
| 2.2 | Increase chancre visibility (men 50→80%) and care-seeking (women ×1.5) | `diseases.py` / `interventions.py` — `p_symp` + care-seeking parameters | ✅ | Committed; recalibration done (2026-04-01) |
| 2.3 | Any follow-on parameter changes | TBD | ❌ | Not needed |

**After recalibration:** re-run top-200 msim → scenario analysis → update all figures → update methods + results text

---

## Table 3: Post-recalibration analysis changes

| # | Change | Status | Notes |
|---|--------|--------|-------|
| 3.1 | Budget impact / cost-thresholding analysis | ⏳ | Not a full CEA. Threshold Q: given SOC consult + penicillin costs, how much can a POC test cost and still be cost-saving? Drug + test costs only (BIA not CEA). Scope still needs decision. |
| 3.2 | Figure updates: regenerate all from recalibrated results | ✅ | fig2, fig3, fig4 all regenerated 2026-04-01. See Table 5 for remaining figure bugs. |
| 3.3 | Fix Fig 3 vs Fig 4 number discrepancy | ✅ | Root cause: Fig 3 uses 2000–2025 hist avg (~26K/yr adult) while Fig 4 shows 2025–2040 projection (~215K/yr) driven by KP screening scale-up. Fix: change Fig 3 to 2020–2025 average (closer to Fig 4 baseline) and add year range to title/y-axis label so the comparison is legible. |
| 3.4 | Update STIsim/Starsim version numbers in methods | ⏳ | Currently says v1.5.0 / v3.1.2; update to v1.5.2 / v3.3.0 |
| 3.5 | Update supplement tables (Table S6 posteriors) after recalibration | ⏳ | |

---

## Table 4: Decisions resolved

| Topic | Decision | Notes |
|-------|----------|-------|
| Include undertreatment | ❌ Not in this paper | Follow-up analysis; budget impact may be added (3.1) |
| Newborn CS diagnostic scenario | ❌ Remove from paper | Lori & Darcy; done in 1.1 |
| "Confirmatory test" renaming | ✅ → "POC NT active infection diagnostic" | Done in 1.8 |
| Care-seeking / chancre visibility | → Recalibration batch | Men 50→80% visibility; women CS ×1.5; see 2.2 |
| GUD sensitivity 80% | ✅ Keep; note as assumption | Done in 1.14 |
| Early/late latent definition | → Recalibration batch | WHO 24 months; see 2.1 |

---

## Table 5: Figure bugs and pending changes (identified 2026-04-01)

| # | Issue | Where | Status | Notes |
|---|-------|--------|--------|-------|
| 5.1 | GUD cascade: `p_visible` still hardcodes men=50%, should be 80% | `plot_fig2_treatment.py:233` | ✅ | Fixed; fig 2 looks correct. |
| 5.2 | GUD cascade: care-seeking rate = 2.5% of visible chancres — seems too low after ×1.5 increase | `plot_fig2_treatment.py` | ✅ | Root cause: unit mismatch. `new_infections` (calib_stats) uses SUM aggregation (annual total); `gud_syndromic_success/missed/failure` (treatment_outcomes) uses MEAN aggregation (per-timestep monthly avg). Fix: multiply sought_care_total ×12 in cascade. Corrected seek_rate ~30%, consistent with CSV probabilities (10%/mo men, 15-45%/mo women over 1.4-month primary). Same fix applied to congenital cascade (anc_success etc. also MEAN). TODO: long-term fix is to set summarize_by='sum' in treatment_outcomes Result definitions (requires rerunning scenarios). |
| 5.3 | ANC cascade: only 3/90 ANC attendees shown as screened | `plot_fig2_treatment.py:336–338` | ✅ | No longer relevant — figure cut. |
| 5.4 | Congenital cascade panel: remove newborn section (or whole panel) since CS scenario removed | `plot_fig2_treatment.py:300–416` | ✅ | Decided to cut. |
| 5.5 | `strategy_decomposition.png` not in core figures | TBD | ✅ | Covered by Fig 4 changes (per-pathway stacked Panel C + Panel A). |
| 5.6 | Fig 4 story: GUD scenario barely changes aggregate OT rate (85→84%) but should eliminate OT through GUD pathway | `plot_fig4_scenarios.py` | ✅ | Addressed by per-pathway stacked area Panel C. |
| 5.7 | Fig 3 year range in title, change average period to 2020–2025 | `plot_fig2_treatment.py` | ✅ | Done. |

---

## Co-author comments (preserved for reference)

**REMCO PETERS (on confirmatory test terminology):**
Calling the second test "confirmatory" is probably fine. Prefer "screening followed by confirmatory serological testing" rather than specifying T or NT. For novel active-infection tests where the second test assigns infection status rather than improving specificity, be approach-specific.

**RS DECISION:** Use "POC NT active infection diagnostic" as the standard term throughout.

**LORI NEWMAN (on framing):**
Refocus paper on overtreatment reduction via POC diagnostics. Be careful about "syndromic management works reasonably well" — this is an assumption, not a conclusion. Frame as: "assuming syndromic management is implemented as per guidelines..."
