"""Compare site priorities from archived, population-weighted unit-source responses."""
from pathlib import Path

import numpy as np
import pandas as pd

DATA = Path(__file__).absolute().parents[1] / "data"


def audit_responses(responses):
    assert (responses.H_first > 0).all() and (responses.H_second > 0).all()
    response_ratio = responses.H_second / responses.H_first
    results = responses.assign(
        break_even_reduction_ratio=response_ratio,
        symmetric_halfwidth_bound=np.abs(1 - response_ratio) / (1 + response_ratio),
    )
    summaries = []
    for keys, group in results.groupby(["timing", "spectrum", "duration_h", "first", "second"]):
        timing, spectrum, duration, first, second = keys
        assert group.date.nunique() == len(group) == 7
        threshold = group.break_even_reduction_ratio
        unanimous = (threshold < 1).all() or (threshold > 1).all()
        summaries.append(dict(timing=timing, spectrum=spectrum, duration_h=duration,
                              first=first, second=second, events=len(group),
                              threshold_min=threshold.min(), threshold_max=threshold.max(),
                              first_wins_at_equal_reduction=int((threshold < 1).sum()),
                              strict_halfwidth_at_equal_reduction=(
                                  group.symmetric_halfwidth_bound.min() if unanimous else np.nan)))
    return results, pd.DataFrame(summaries)


def run(out_dir):
    events, summary = audit_responses(pd.read_csv(DATA / "exposure_unit_responses.csv"))
    events.to_csv(out_dir / "exposure_by_event.csv", index=False)
    summary.to_csv(out_dir / "exposure_precision.csv", index=False)
    geo10 = summary.query("spectrum == 'geo10' and duration_h == 72")
    gz = geo10.query("first == 'Gonghe' and second == 'Zhangye'")
    assert gz.set_index("timing").first_wins_at_equal_reduction.to_dict() == {
        "first_hour": 4, "upstream_report": 1}
    qg = geo10.query("first == 'Qaidam' and second == 'Gonghe'").set_index("timing")
    np.testing.assert_allclose(qg.loc[["first_hour", "upstream_report"],
                                    "strict_halfwidth_at_equal_reduction"], [0.29035146, 0.5568], atol=5e-5)
