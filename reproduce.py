"""Reproduce the review tables from the included analysis inputs."""
from pathlib import Path

import numpy as np
import pandas as pd

from analysis import exposure, field, resource_replay

ROOT = Path(__file__).absolute().parent
OUT = ROOT / "results"


def check_resources():
    frontier = pd.read_csv(OUT / "sharing_frontier.csv")
    frontier = frontier.query("scope == 'shared_native' and precision == 'point' and tolerance == 0.05")
    counts = frontier.set_index("order")[["full", "spent"]]
    np.testing.assert_allclose(counts.loc["random"], [99, 86.5])
    np.testing.assert_allclose(counts.loc["coverage"], [99, 79.5])

    results = pd.read_csv(OUT / "policies_by_condition.csv")
    full = results[results.objective.isin(["all", "single"]) & results.cap.isna()
                   & (results.split == "wind")]
    metrics = full.groupby(["precision", "policy"])[["used_arms", "full_arms", "certification"]].sum()
    for policy, used in {"random": 78, "coverage": 74, "joint_value": 74, "local_experience": 73}.items():
        np.testing.assert_allclose(metrics.loc[("point", policy)], [used, 87, 14])
        assert metrics.loc[("reading", policy), "certification"] == 10
    assert results.query("split == 'project'").historical_cases.max() == 0


def main():
    OUT.mkdir(exist_ok=True)
    field.run(OUT)
    resource_replay.go()
    check_resources()
    exposure.run(OUT)
    print("Reproduced the field, shared-resource and exposure tables in results/.")


if __name__ == "__main__":
    main()
