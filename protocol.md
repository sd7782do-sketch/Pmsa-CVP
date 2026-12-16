# Analysis protocol

## Question

How much information does the analogue mean systemic filling pressure carry beyond
the central venous pressure from which it is computed?

## Cohorts

**MIMIC-IV.** Unit of analysis: the norepinephrine up-titration episode, an increase
in infusion rate of at least 50% sustained for at least 30 minutes with no
interruption of the infusion. Central venous pressure, mean arterial pressure and
cardiac output required before and after.

**VitalDB.** Paired measurement windows in non-cardiac surgery, eight evenly spaced
anchor times per case. Two conditions differing only in how many samples are
averaged, with the interval between paired measurements held constant. A separate
arm uses esophageal Doppler cardiac output.

## Decisions fixed before seeing the results

- Plausibility limits: CVP 0–30 mmHg, MAP 40–150 mmHg, CO 1–15 L/min,
  Pmsa 5–60 mmHg, SVR 200–4000 dyn·s·cm−5.
- Exclusions, applied 30 min before to 90 min after the dose change: further
  norepinephrine dose change before the post-measurement, fluid bolus ≥250 mL,
  transfusion, another vasoactive started or changed by ≥10%, sedation started or
  changed by ≥10%, change in set PEEP.
- One titration per patient as the robustness analysis for MIMIC-IV; within-case
  correlation for VitalDB.
- Primary quantity: Spearman correlation between the change in Pmsa and the change
  in CVP, with the variance of the change decomposed into its three terms.

## Decisions taken from the data, stated as such

- Measurement windows (60 min before, 15–90 min after, 60 min for cardiac output)
  were chosen by counting eligible episodes across a grid of window widths and
  taking the point at which the count saturated. The grid is in the code.
- The esophageal Doppler arm was added after the pulse-contour result, to test
  whether the dependence of pulse-contour cardiac output on the arterial waveform
  explained the finding. It is reported as a sensitivity analysis with 11 cases.
- The analysis of the atrial term as a fraction of the analogue's absolute value
  was added after reading the original derivation, which contains a qualitative
  warning on that point.

## Analyses added after peer review of the draft

- The variance decomposition was recomputed by covariance after it was pointed out
  that dividing each term's variance by the sum of the three ignores the cross
  terms. The published contributions are the covariance-based ones.
- Residual and directional-discordance analyses were added, with denominators
  restricted to windows in which both quantities changed.
- Bootstrap intervals were added, resampled by patient or by surgical case.
- The degradation comparison was repeated on the windows present in both conditions.

## Corrections during the analysis

An earlier version omitted the 0.99^(age − 15) term from the coefficient, which
understated the cardiac output term by a factor of about 1.65. All results were
recomputed; the conclusion was unchanged and the corrected values are the ones
reported.

An earlier version also computed directional discordance over all windows rather
than over those in which both quantities changed. Exact zeros are frequent because
central venous pressure is charted as whole millimetres, so the corrected
percentages are higher: 4.0% rather than 3.1% in the intensive care cohort.
