"""Replay stopping on published treatment means and compare signed bed changes."""
from fractions import Fraction
from itertools import permutations
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).absolute().parents[1]
DATA = ROOT / "data"
TOLERANCES = (0.01, 0.025, 0.05, 0.10)


def expected_draws(n, m):
    """First hit without replacement, with full testing if there is no hit."""
    return Fraction(n + 1, m + 1) if m else Fraction(n)


def replay_menus(menus):
    rows = []
    for menu, group in menus.groupby("menu"):
        assert group.treatment.is_unique and group.control.nunique() == 1
        effects = group.eta.to_numpy()
        assert np.isfinite(effects).all() and (effects <= 1).all()
        n = len(effects)
        for tolerance in TOLERANCES:
            certified = effects >= 1 - tolerance - 1e-12
            draws = expected_draws(n, int(certified.sum()))
            regret = effects.max() - effects[certified].mean() if certified.any() else 0.0
            rows.append(dict(menu=menu, study=group.study.iloc[0], cohort=group.cohort.iloc[0],
                             tolerance=tolerance, eligible_for_early_stop=int(certified.sum()),
                             full_arms=n + 1, expected_arms=float(draws + 1),
                             exact_treatment_expectation=str(draws), expected_saved=float(n - draws),
                             expected_loss=regret))
    return pd.DataFrame(rows)


def duguitala_orders(menus, tolerance=0.05):
    treatment_ids = {"Atriplex_only": "T1", "reed_mulch_and_Atriplex": "T2",
                     "reed_mulch_and_grass": "T3"}
    front = menus[(menus.study == "Meng2026") & (menus.condition == "front_edge")]
    effects = dict(zip(front.treatment.map(treatment_ids), front.eta))
    rows = []
    for order in permutations(sorted(effects)):
        best = -np.inf
        for step, treatment in enumerate(order, 1):
            best = max(best, effects[treatment])
            gap = 1 - best if step < len(order) else 0.0
            stop = gap <= tolerance + 1e-12
            rows.append(dict(order="/".join(order), step=step, treatment=treatment,
                             worst_case_loss=gap, stop=stop, arms_used=step + 1))
            if stop:
                break
    return pd.DataFrame(rows)


def kubuqi_bounds(frame):
    """Bound certification counts given missing treatments and a physical upper limit of one."""
    rows = []
    for location, group in frame.groupby("position"):
        observed = group.eta.dropna().to_numpy()
        n = len(group)
        missing = n - len(observed)
        for tolerance in TOLERANCES:
            m = int((observed >= 1 - tolerance - 1e-12).sum())
            rows.append(dict(position=location, tolerance=tolerance, known_arms=len(observed),
                             possible_certified_min=m, possible_certified_max=m + missing,
                             expected_arms_min=float(expected_draws(n, m + missing) + 1),
                             expected_arms_max=float(expected_draws(n, m) + 1)))
    return pd.DataFrame(rows)


def compare_layouts(frame):
    """Compute equal-area absolute bed change and its reading interval in millimetres."""
    rows = []
    for treatment, zones in frame.groupby("treatment"):
        assert zones.zone.is_unique and zones.area_m2.sum() == 126
        weights = zones.area_m2 / zones.area_m2.sum()
        low = zones.lower_mm.to_numpy()
        high = zones.upper_mm.to_numpy()
        lower = np.where((low <= 0) & (high >= 0), 0, np.minimum(abs(low), abs(high)))
        upper = np.maximum(abs(low), abs(high))
        rows.append(dict(treatment=treatment, score=float(weights @ zones.signed_mm.abs()),
                         lower=float(weights @ lower), upper=float(weights @ upper),
                         red_clay_m3=zones.red_clay_m3.iloc[0], gravel_m2=zones.gravel_m2.iloc[0],
                         straw_m2=zones.straw_m2.iloc[0]))
    return pd.DataFrame(rows)


def run(out_dir):
    menus = pd.read_csv(DATA / "treatment_menus.csv")
    evaluations = replay_menus(menus)
    evaluations.to_csv(out_dir / "stopping_by_menu.csv", index=False)
    summary = evaluations.groupby(["cohort", "study", "tolerance"], as_index=False)[
        ["full_arms", "expected_arms", "expected_saved"]].sum()
    summary.to_csv(out_dir / "stopping_by_source.csv", index=False)
    orders = duguitala_orders(menus)
    orders.to_csv(out_dir / "duguitala_orders.csv", index=False)
    assert len(orders.order.unique()) == 6 and orders[orders.stop].arms_used.mean() == 3
    kubuqi = pd.read_csv(DATA / "kubuqi_abstract.csv")
    kubuqi_bounds(kubuqi).to_csv(out_dir / "kubuqi_stopping_bounds.csv", index=False)
    layouts = compare_layouts(pd.read_csv(DATA / "muus_bed_change.csv"))
    layouts.to_csv(out_dir / "muus_equal_area.csv", index=False)

    at_five_percent = summary[summary.tolerance == 0.05].groupby("cohort").sum(numeric_only=True)
    np.testing.assert_allclose(at_five_percent.loc["pv_field", ["full_arms", "expected_arms"]], [20, 19])
    np.testing.assert_allclose(at_five_percent.loc["non_pv", ["full_arms", "expected_arms"]], [277, 252])
    scores = layouts.set_index("treatment")["score"]
    np.testing.assert_allclose(scores["clay"] - scores["gravel_clay"], 0.30142857142857)
