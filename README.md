# PV-DustBalance

Reproducibility materials for **Evidence-guided wind and sand control in desert photovoltaic power plants**. The analyses use published comparisons of surface treatments and an archived set of simulated unit-source responses.

## Reproduce the analyses

Use Python 3.9–3.12. Install the pinned dependencies in an isolated environment and run the analysis from the repository root.

```sh
python -m pip install -r requirements.txt
python reproduce.py
```

The analysis runs offline after dependency installation. It writes CSV tables to `results/` and checks key numerical results against the archived analysis.

| Analysis | Input | Main results |
| --- | --- | --- |
| Published PV treatment comparisons and exact stopping under four tolerances | `data/treatment_menus.csv` | `stopping_by_menu.csv`, `stopping_by_source.csv`, `duguitala_orders.csv` |
| Pilot comparison across array positions at Kubuqi and equal-area layouts at Mu Us | `data/kubuqi_abstract.csv`, `data/muus_bed_change.csv` | `kubuqi_stopping_bounds.csv`, `muus_equal_area.csv` |
| Shared measurement costs, common-treatment decisions, and acquisition baselines | `data/resource/` | `sharing_frontier.csv`, `policies_by_condition.csv`, `goal_weight_budget_sensitivity.csv` |
| Weather-dependent site priorities and source measurement precision | `data/exposure_unit_responses.csv` | `exposure_by_event.csv`, `exposure_precision.csv` |

## Reading the results

A *menu* groups candidate treatments measured for the same endpoint and condition against a common reference. For a nonnegative response, treatment effect is `1 − treated / reference`. At 5% tolerance, a choice within 0.05 of the best effect is within five percentage points on that scale. When measurements are incomplete, the physical upper bound of one can certify some choices. Each menu includes one reference arm. The shared-resource experiments charge one reference per compatible condition and can reveal multiple outcomes after one treatment arm. Costs are reported in condition arms for retrospective tests against published outcomes.

The five PV menus are comparisons within specific array locations reported in two publications. The shared-resource benchmark uses five non-PV studies. Same-wind holdout excludes candidate outcomes from the target wind speed within a study. Whole-study holdout excludes every outcome from the target study. The comparison retains all seven acquisition policies and records deferral when the observed results do not support a single choice. The Kubuqi table preserves all nine design cells. Six efficiencies are missing from the public abstract.

The exposure application holds weather and follow-up duration constant within each comparison. Its input responses were simulated for a unit mass at a source. The script recomputes ranking reversals, break-even net removal ratios and measurement precision from those responses. Site-specific net export changes and personal exposure require field measurements.

[Data dictionary and source attribution](DATA_SOURCES.md)
