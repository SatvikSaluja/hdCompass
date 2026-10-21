"""Regenerate tables and figures from phase II reports."""

import csv
import json
from pathlib import Path

import numpy as np
from matplotlib.figure import Figure
from scipy.stats import wilcoxon

root = Path("experiments/stability")


def write(name, rows):
    with (root / name).open("w") as file:
        w = csv.DictWriter(file, fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)


rows = []
data = {}
for f in sorted(root.glob("*/*.json")):
    mode = f.parent.name
    d = json.loads(f.read_text())
    data[mode, f.stem] = d
    for space in ("full", "pca"):
        for st, v in d.get(space, {}).items():
            a, t = v["angular"], v["transverse"]
            fc = v.get("forecast", {})
            r = dict(
                mode=mode,
                session=f.stem,
                space=space,
                state=st,
                blocks=a["n_test_blocks"],
                sigma=a["sigma"],
                sigma_ci=a["sigma_ci"],
                drift=a["drift_coef"][0],
                drift_ci=np.array(a["drift_coef_ci"])[:, 0].tolist(),
                rms=a["drift_rms"],
                k=t["kappa"],
                k_ci=t["kappa_ci"],
                tau=t["tau"],
                tau_ci=t["tau_ci"],
                flag=" ".join(t["flags"]),
                weak=t["bootstrap_flag_fraction"],
                events=t["events"]["n_events"],
                hmm_sigma=fc.get("hmm_sigma"),
                fraction=t["dynamic_fraction"],
                laplace_gain=a["heldout_angular_log_scores"]["drift_laplace"]
                - a["heldout_angular_log_scores"]["drift_gaussian"],
                drift_gain=a["heldout_angular_log_scores"]["drift_gaussian"]
                - a["heldout_angular_log_scores"]["zero_drift_gaussian"],
            )
            for key in ("joint", "white", "walk", "attenuated_walk", "hmm"):
                r[key] = fc.get("mse", {}).get(key)
            rows.append(r)
write("estimates.csv", rows)


def cohort(mode="primary", space="full"):
    return {
        (r["session"], r["state"]): r
        for r in rows
        if r["mode"] == mode and r["space"] == space and r["session"] != "Mouse32"
    }


tests = []
for mode, space in [
    ("primary", "full"),
    ("primary", "pca"),
    ("smooth", "full"),
    ("thin", "full"),
    ("adapt", "full"),
]:
    c = cohort(mode, space)
    for key in ["sigma", "k", "tau", "rms", "hmm_sigma"]:
        for a, b in [("sws", "wake"), ("sws", "rem"), ("rem", "wake")]:
            pairs = [
                (v[key], c[i, b][key])
                for (i, s), v in c.items()
                if s == a and (i, b) in c and v[key] is not None
            ]
            if not pairs:
                continue
            x, y = np.array(pairs).T
            tests.append(
                dict(
                    mode=mode,
                    space=space,
                    key=key,
                    a=a,
                    b=b,
                    n=len(x),
                    higher=sum(x > y),
                    median_a=np.median(x),
                    median_b=np.median(y),
                    delta=np.median(x - y),
                    p=wilcoxon(x - y).pvalue if any(x != y) else 1,
                )
            )
adj = 0
for i, r in enumerate(sorted(tests, key=lambda r: r["p"])):
    adj = max(adj, min(1, (len(tests) - i) * r["p"]))
    r["holm"] = adj
write("paired.csv", tests)
fig = Figure(figsize=(13, 10), layout="constrained")
axes = fig.subplots(3, 3)
for ax, (st, v) in zip(axes, data["primary", "Mouse32"]["full"].items(), strict=True):
    a, t = v["angular"], v["transverse"]
    ax[0].plot(a["angles"], a["drift_field"])
    ax[0].fill_between(a["angles"], *a["drift_field_ci"], alpha=0.2)
    ax[0].axhline(0, color="grey")
    ax[0].set(xlabel="Angle (rad)", ylabel=st + " drift (rad/s)")
    for key, tr in [("Observed", t), ("Shuffled", t["phase_scramble"])]:
        e = tr["events"]
        ax[1].plot(e["times"], e["radius_mean"], label=key)
        ax[1].fill_between(e["times"], *e["radius_ci"], alpha=0.15)
    ax[1].set(xlabel="Seconds from crossing", ylabel="Distance")
    ax[1].legend()
    for j in v["local"]:
        for z in np.linspace(-1, 1, 7):
            u, w = np.array(j["J"])[:2, 1] * z
            ax[2].quiver(j["theta"], z, u, w, angles="xy", scale_units="xy", scale=35, color="teal")
    ax[2].set(xlim=(-0.3, 6.4), ylim=(-1.2, 1.2), xlabel="Angle (rad)", ylabel="Residual PC1")
for ax, title in zip(
    axes[0], ["Angular drift", "Natural deviations", "Local response to PC1 offsets"], strict=True
):
    ax.set_title(title)
fig.savefig(root / "fields.png", dpi=150)
fig = Figure(figsize=(12, 4), layout="constrained")
axes = fig.subplots(1, 3)
for ax, key in zip(axes, ["sigma", "k", "tau"], strict=True):
    c = cohort()
    for i, s in c:
        if s == "wake":
            ax.plot(
                ["wake", "REM", "SWS"],
                [c.get((i, st), {}).get(key, np.nan) for st in ["wake", "rem", "sws"]],
                alpha=0.55,
            )
    ax.set_title(dict(sigma="Effective σ (rad/√s)", k="Apparent κ (/s)", tau="Apparent τ (s)")[key])
    if key != "sigma":
        ax.set_yscale("log")
fig.savefig(root / "cohort.png", dpi=150)

ledger = []
for (mode, name), report in data.items():
    if mode == "synthetic":
        continue
    for state in ("wake", "rem", "sws"):
        n = report["full"].get(state, {}).get("angular", {}).get("n_test_blocks", 0)
        if n < 5:
            ledger.append(
                dict(
                    mode=mode,
                    session=name,
                    state=state,
                    blocks=n,
                    status="missing split"
                    if not n
                    else "insufficient blocks for reliable interval",
                )
            )
write("limitations.csv", ledger)
fig = Figure(figsize=(10, 4), layout="constrained")
ax, bx = fig.subplots(1, 2)
for (mode, name), d in data.items():
    if mode != "synthetic":
        continue
    t = d["full"]["wake"]["transverse"]
    x = d["truth"][0]
    if x is not None:
        ax.scatter(x, t["kappa"], color="teal", alpha=0.6)
        ax.scatter(x, d["oracle"]["kappa"], marker="+", color="orange")
    if name.startswith("external"):
        e = t["events"]
        bx.plot(e["times"], e["radius_mean"])
ax.plot([0, 6], [0, 6], color="grey", ls="--")
ax.set(xlabel="True κ (/s)", ylabel="Fitted κ (/s)", title="Spikes (dots) and hidden states (+)")
bx.set(xlabel="Seconds from crossing", ylabel="Distance", title="External input only, four seeds")
fig.savefig(root / "controls.png", dpi=150)
