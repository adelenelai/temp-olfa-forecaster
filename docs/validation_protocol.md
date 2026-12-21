# Validation protocol: Temporal Olfactory Forecaster

*Draft proposal for the chemistry and sensory teams. Version 0.1, 2026-12-20.*

## 1. What we want to know

The forecaster predicts which note a person smells at each moment after a
perfume is applied (1 s to 48 h). It does this in four linked steps:

| Step | What the model does (current code) | Measured by |
|---|---|---|
| 1. Liquid → evaporation | Thin film (1 mg/cm², 25 °C). Each ingredient evaporates at a rate proportional to its mole fraction × vapour pressure (Raoult's law, ideal mixing, activity coefficient = 1). DPG is an odourless ingredient that evaporates too. Mass-transfer coefficient k = 0.005 m/s. | Chemistry |
| 2. Evaporation → headspace | Concentration above the film = mole fraction × vapour pressure (ppb). | Chemistry |
| 3. Headspace → intensity | Odour value OV = concentration ÷ odour threshold. The intensity of a note is computed in two steps: first add the OVs of all ingredients whose main descriptor is that note, then apply one Hill curve, I = 10 · OV^0.5 / (OV^0.5 + 100^0.5). The result runs from 0 to 10, with half of the maximum at OV = 100. | Sensory |
| 4. Intensity → dominant note | Each ingredient counts only for its main (first) descriptor. The dominant note is the note with the highest intensity, and "nothing perceived" means every note is below 0.5. | Sensory |

Uncertainty bands come from two extra runs with every odour threshold at its
low or at its high value; vapour pressures stay central.

A **baseline model** (tab 2 in the app) gives the comparison. In it, each
ingredient decays on its own (first order, so it ignores the mixture and the
solvent), intensity is log10(OV), and the note of the single strongest
ingredient wins.

**Guiding idea: test each link separately, chemistry first.** If the final
forecast is wrong, we must be able to say which step failed. A sensory panel
cannot tell us whether a wrong vapour pressure or a wrong threshold is to
blame. A GC-MS can settle the first of those.

## 2. Part A: chemistry (steps 1–2)

All runs on paper smelling strips (blotters) at controlled 25 °C and still
air, in triplicate.

**A1. Mass loss.** Put a dosed blotter on a microbalance and log its total
mass from 1 min to 48 h. Compare the measured curve with the model's
predicted remaining mass. This is the cheapest test of the evaporation step
and of the value of k. It also tells us whether the film really dries out
when the model says it does.

**A2. Headspace over time.** Sample the air just above the blotter at 1 min,
15 min, 1 h, 6 h and 24 h. Use headspace SPME or dynamic headspace onto
sorbent tubes, then run GC-MS with a calibration for each ingredient. Compare
the measured concentration of each ingredient with the predicted one.

**A3. Build up complexity:**
1. **Single ingredients in DPG.** These test the vapour pressures.
2. **Pairs, e.g. limonene + DPG at several ratios.** These test ideal mixing:
   if the activity coefficient is far from 1, the measured headspace departs
   from the mole-fraction prediction.
3. **The two test mixtures.**

## 3. Part B: sensory (steps 3–4)

Use a trained panel (about 12–20 assessors, screened for musk anosmia).

**B1. Thresholds still marked "guess" in the data.** These are 10 of 16
odorants: benzyl acetate, Aubepine (p-anisaldehyde), dimethyl benzyl
carbinyl acetate, Peach Pure (as γ-undecalactone), hexyl salicylate, benzyl
benzoate, Fixolide (tonalide), Evernyl, ethyl maltol and safranal. Measure
them with a standard ascending forced-choice method. Examples are ASTM E679
or dynamic olfactometry following EN 13725; which standard to use is still to
be confirmed. Thresholds vary by orders of magnitude, so this is the single
biggest source of uncertainty in the model.

**B2. Dose-response shape.** For 3–4 key ingredients (e.g. limonene,
Hedione, Fixolide), panellists rate intensity on a 0–10 scale at 5–6
dilutions. We then fit the curve's exponent (now 0.5) and its half-maximum
(now OV 100). As a check of the "add OVs within a note" rule, also rate pairs
of same-note ingredients: two florals together should score close to
Hill(OV₁ + OV₂), not to the sum of the two separate scores.

**B3. Dominant note over time.** Panellists smell blotters at 1 min, 15 min,
1 h, 6 h and 24 h using Temporal Dominance of Sensations (TDS). At each time
they pick the single dominant note from a fixed list, taken from the model's
note vocabulary plus "nothing". We then compare the panel's timeline with the
model's dominant-note timeline.

## 4. Priorities: test first where the models disagree

1. **The opening of Mixture 1.** Both models now open floral: citrus
   (dipentene) is perceived for about 12 min but never leads. This rests on
   dipentene's threshold, now the pooled midpoint over racemic limonene and
   its (R) and (S) forms (444 ppb, range 20–9,860). With the earlier central
   (38 ppb, measured on the racemate) the full model gave citrus for the
   first 24 s and the baseline until about 2.5 min. So whether a perfumer
   smells citrus first is a direct test of that threshold. Use TDS sampling
   at 15 s, 30 s, 1 min, 2 min and 5 min.
2. **The late phase of Mixture 1.** The full model has musk leading from
   about 15 h and nothing perceived from about 40 h. The baseline has fruity lasting to 48 h and musk never leading. This depends on the guessed
   Fixolide and Peach Pure thresholds, so run B1 first.
3. **Dose-change test.** This is the test that can justify the full model
   over the baseline. The full model couples ingredients through the shared
   film, and the baseline does not. I ran both models on Mixture 1 diluted
   1:1 with DPG (50 % DPG, same 1 mg/cm² applied):

   | | Full model | Baseline |
   |---|---|---|
   | Mixture 1 as is | musk leads from 14.7 h; nothing perceived from 39.7 h | fruity to 48 h; musk never leads |
   | Mixture 1 + equal mass DPG | musk leads from **8.6 h**; nothing perceived from **21.5 h** | fruity to 48 h; musk never leads |

   The full model predicts that adding solvent makes the drydown reach musk
   earlier and end about twice as early. The baseline predicts essentially no
   change in note order. Tripling DPG in Mixture 2 shows the same pattern:
   the full model moves from floral to amber at about 31.5 h, while the
   baseline stays floral throughout.

   Measure this with A1, A2 and B3 on both versions. Note that the opening
   changes very little in either model: dipentene (racemic limonene) is perceived
   until about 12–13 min in both versions.

## 5. Success criteria (fix before seeing the data)

These tolerances are proposals to be agreed with the experts.

- **Headspace:** predicted concentrations within a factor of 3 of GC-MS at
  each time point, for ≥ 80 % of ingredient × time points.
- **Mass loss:** predicted time to 50 % mass lost within a factor of 2.
- **Handover times:** each change of dominant note within a factor of 2 of
  the panel's time (half a decade on the log time axis).
- **Dominant note:** the model's note matches the panel's most-cited
  dominant note at ≥ 70 % of sampled time points.
- **No tuning on the test set:** calibrate k, the curve and the thresholds on
  some formulas, then judge on at least one formula the model has not seen.
- **Full vs baseline:** the full model should beat the baseline on the
  dose-change test. If it does not, the extra complexity is not justified.

## 6. Limits

- **Blotter only at first.** Skin adds absorption, a higher temperature
  (~32 °C), sweat and sebum. Skin is a second phase.
- **Panel variability.** People differ widely, including specific anosmias
  to musks and Ambroxan. Results are panel averages, not one person.
- **GC-MS response factors.** Each ingredient needs its own calibration.
  Co-eluting peaks in the mixtures may need SIM or a second column.
- **Blends.** Commercial materials such as Peach Pure and Fixolide are
  mixtures, modelled here as one representative compound.
- **No masking or synergy.** The model has no perceptual mixture effects
  between different notes. Part B tests this only indirectly.

## 7. To check before use (not sourced; from general knowledge)

- The standard to use for thresholds (ASTM E679, EN 13725, or an in-house
  method), and its current version.
- Panel size (12–20), the TDS protocol details and the sampling times.
- The proposed tolerances (factor 3, factor 2, ≥ 70 %, ≥ 80 %).
- SPME fibre type and sorbent tube choice for these materials.
- Whether 25 °C still air on blotters matches Givaudan's usual
  evaluation-room conditions.
