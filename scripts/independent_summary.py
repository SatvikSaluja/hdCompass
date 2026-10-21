import json
from pathlib import Path

import numpy as np
import pandas as pd
from independent import NEW, OLD, ROOT
from scipy.stats import binomtest

rows = []
for family, cases in [("new", NEW), ("old", OLD)]:
    for case in cases:
        files = sorted((ROOT / "gain").glob(f"sim-{family}_{case}-*.json"))
        assert len(files) == 20
        trials = [json.loads(p.read_text())["wake"] for p in files]
        wins = sum(t["adapt"]["wins"] for t in trials)
        low, high = binomtest(wins, 20).proportion_ci(method="wilson")
        row = dict(
            family=family,
            case=case,
            wins=wins,
            total=20,
            low=low,
            high=high,
            fixed=sum(t["fixed"]["wins"] for t in trials),
        )
        if case.startswith("ou"):
            k = 1000 / int(case[2:])
            row.update(
                coverage=sum(t["adapt"]["ci"][0][0] <= k <= t["adapt"]["ci"][1][0] for t in trials),
                median_tau_ms=np.median([1000 / t["adapt"]["test"][0] for t in trials]),
            )
        rows.append(row)
d = pd.DataFrame(rows)
d.to_csv(ROOT / "summary.csv", index=False)
print(d.round(2).to_string(index=False))
rows = []
for p in sorted(Path("experiments/stability/primary").glob("*.json")):
    data = json.loads(
        (ROOT / "gain" / ("sim-real_" + p.stem.replace("-", "_") + "-0.json")).read_text()
    )
    for state, r in json.loads(p.read_text())["full"].items():
        n = min(20, max(0, r["angular"]["n_test_blocks"] - 20))
        if state in data:
            rows.append(dict(name=p.stem, state=state, n=n, passed=data[state]["adapt"]["wins"]))
z = pd.DataFrame(rows)
z.to_csv(ROOT / "temporal.csv", index=False)
print(z.query("n>=5").groupby("state").passed.agg(["size", "sum"]), z.query('name=="Mouse32"'))
