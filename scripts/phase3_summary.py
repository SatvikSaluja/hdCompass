"""Aggregate phase III. Preserve pairing within recording."""

import json

import numpy as np
import pandas as pd
from matplotlib.figure import Figure
from phase3 import ROOT
from scipy.stats import wilcoxon


def summarize():
    rows = []
    fig = Figure(figsize=(12, 9), layout="constrained")
    axes = fig.subplots(3, 3)
    for p in sorted(ROOT.glob("*.json")):
        name = p.stem
        sim = name.startswith("sim-")
        group = name.split("-")[1] if sim else ("Mouse32" if name == "Mouse32" else "PoSub")
        repeats = json.loads((ROOT / "repeat" / p.name).read_text())
        for j, (state, records) in enumerate(json.loads(p.read_text()).items()):
            independent = [e["trace"] for r in repeats for e in r[state]["independent"]]
            trace = np.mean(independent, 0) if independent else np.full(41, np.nan)
            for m, r in records.items():
                lags = np.array(r["lags"])
                angular = np.array(r["angular"])
                early = lags <= 0.201
                late = lags >= 0.199
                for key in ["raw", "shape", "pc2", "pc10"]:
                    if key not in r:
                        continue
                    model = r[key]
                    loss = np.mean(model["mse"], 0)
                    k, a, b = model["test"]
                    low, high = np.array(model["ci"])[:, 0]
                    tau = float(group[2:]) / 1000 if group.startswith("ou") else np.nan
                    row = dict(
                        session=name,
                        group=group,
                        state=state,
                        ms=int(m) * 10,
                        space=key,
                        blocks=r["n"],
                        k=k,
                        k_low=low,
                        k_high=high,
                        tau=1 / k,
                        amplitude=a,
                        offset=b,
                        win=model["wins"],
                        covered=low <= 1 / tau <= high if np.isfinite(tau) else None,
                        corrected=loss[0],
                        omitted=loss[1],
                        white=loss[2],
                        constant=loss[3],
                        walk=loss[4],
                        early=np.polyfit(lags[early], angular[early, 0], 1)[0]
                        if early.sum() > 1
                        else None,
                        late=np.polyfit(lags[late], angular[late, 0], 1)[0],
                        drift_gain=r["drift_errors"][0] - r["drift_errors"][-1],
                        independent_peak=trace[20],
                        independent_next=trace[21],
                        independent_pre=trace[19],
                    )
                    if m == "10":
                        q = r["flow"]["3"]
                        mask = np.array(q["distance"]) > np.median(q["distance"])
                        row["far_inward"] = np.mean(np.array(q["inward"])[mask])
                        row["near_inward"] = np.mean(np.array(q["inward"])[~mask])
                        if key in ("raw", "shape"):
                            row["repeat_wins"] = sum(t[state][key]["wins"] for t in repeats)
                    rows.append(row)
            if name == "Mouse32":
                ax, bx, cx = axes[j]
                q = records["10"]["flow"]["2"]
                ax.quiver(*np.array(q["center"]).T, *np.array(q["velocity"]).T, color="#007875")
                ax.set(ylabel=state, title="Isomap flow (100 ms)")
                for m, r in records.items():
                    bx.plot(
                        r["lags"],
                        np.array(r["angular"])[:, 0],
                        ".-",
                        label=str(int(m) * 10) + " ms",
                    )
                bx.set(title="Squared displacement", xlabel="Lag (s)", ylabel="rad²")
                bx.legend(fontsize=7)
                cx.plot(np.arange(-20, 21) * 0.1, trace, label="Separate angles")
                cx.plot(
                    np.arange(-20, 21) * 0.1,
                    np.mean([e["trace"] for e in records["10"]["split"]], 0),
                    label="Shared angle",
                )
                cx.axvline(0, ls=":", color="gray")
                cx.set(title="Group B at group A events", xlabel="Time (s)", ylabel="Signed score")
                cx.legend(fontsize=8)
    fig.savefig(ROOT / "mouse.png", dpi=140)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT / "estimates.csv", index=False)
    t = df.query("ms==100 and space=='shape'")
    summary = t.groupby(["group", "state"]).agg(
        n=("win", "size"),
        wins=("win", "sum"),
        median_k=("k", "median"),
        coverage=("covered", "mean"),
        corrected_better=("corrected", lambda x: sum(x < t.loc[x.index, "omitted"])),
        independent=("independent_peak", "median"),
        replicated=("repeat_wins", lambda x: sum(x == 3)),
    )
    summary.to_csv(ROOT / "summary.csv")
    print(summary.round(3).to_string())
    tests = []
    for (space, ms), g in df.query("group=='PoSub'").groupby(["space", "ms"]):
        for key in ["k", "early", "late", "drift_gain"]:
            z = g.pivot(index="session", columns="state", values=key)
            diff = (z.sws - z.wake).dropna()
            if len(diff):
                tests.append(
                    dict(
                        space=space,
                        ms=ms,
                        key=key,
                        n=len(diff),
                        higher=sum(diff > 0),
                        delta=diff.median(),
                        p=wilcoxon(diff).pvalue if any(diff) else 1,
                    )
                )
    tests = pd.DataFrame(tests).sort_values("p")
    tests["holm"] = (tests.p * np.arange(len(tests), 0, -1)).cummax().clip(upper=1)
    tests.to_csv(ROOT / "paired.csv", index=False)


if __name__ == "__main__":
    summarize()


def gain_summary():
    rows = []
    for p in sorted((ROOT / "gain").glob("*.json")):
        group = (
            p.stem.split("-")[1]
            if p.stem.startswith("sim-")
            else ("Mouse32" if p.stem == "Mouse32" else "PoSub")
        )
        for state, r in json.loads(p.read_text()).items():
            for profile, v in r.items():
                rows.append(
                    dict(
                        session=p.stem,
                        group=group,
                        state=state,
                        profile=profile,
                        k=v["test"][0],
                        win=v["wins"],
                        **{key: value[0] for key, value in v.get("angular", {}).items()},
                    )
                )
    d = pd.DataFrame(rows)
    d.to_csv(ROOT / "gain.csv", index=False)
    print(d.groupby(["group", "state", "profile"]).win.sum().unstack())
    print(
        d.query("group=='PoSub' and profile=='adapt'")[["gaussian", "jump", "persistent"]]
        .idxmax(axis=1)
        .value_counts()
    )
    a = pd.read_csv(ROOT / "estimates.csv")
    s = (
        a.query("ms==100 and space=='shape' and group!='PoSub' and group!='Mouse32'")
        .groupby("group")
        .win.mean()
    )
    b = d.query("profile=='adapt'").groupby("group").win.mean()
    fig = Figure(figsize=(10, 5), layout="constrained")
    ax = fig.subplots()
    x = np.arange(len(s))
    ax.bar(x - 0.2, s, 0.4, label="Directional gain correction", color="#007875")
    ax.bar(
        x + 0.2,
        b.loc[s.index],
        0.4,
        label="Condition on total spikes + refit tuning",
        color="#cb7941",
    )
    ax.set_xticks(x, s.index, rotation=25)
    ax.set(ylabel="Fraction passing forecast check", ylim=(0, 1.25))
    ax.legend(ncol=2)
    fig.savefig(ROOT / "validation.png", dpi=140)


if __name__ == "__main__":
    gain_summary()
