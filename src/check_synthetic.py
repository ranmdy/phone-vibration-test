"""Run the whole chain on several synthetic datasets and compare with the truth.

One seed can get lucky, so this makes N fresh sets of fake recordings
(different noise, jitter and ambient forcing each time) and tabulates how far
the identified f1 and damping land from the values that were put in.
"""
import argparse
import tempfile
from pathlib import Path

import numpy as np

import analyse
import make_synthetic


def one_run(seed, folder):
    truth = make_synthetic.main(seed, folder)
    f_true = truth["modes"][0]["freq_hz"]
    z_true = truth["modes"][0]["damping_ratio"]

    heel_rec = analyse.prepare(folder / "heel_drop.csv")
    amb_rec = analyse.prepare(folder / "ambient.csv", heel_rec["fs"])
    band = (1.0, 30.0)
    amb = analyse.analyse_ambient(amb_rec, band, 60.0)
    top = max(amb["peaks"], key=lambda p: p["psd"])
    heel = analyse.analyse_heel(heel_rec, band, top["freq"])

    z_logdec = np.mean([d["zeta"] for d in heel["decays"]]) if heel["decays"] else np.nan
    z_hp = top["half_power"]["zeta"] if top["half_power"] else np.nan
    return {
        "seed": seed,
        "f_err_pct": 100 * (top["freq"] - f_true) / f_true,
        "zeta_logdec_err_pct": 100 * (z_logdec - z_true) / z_true,
        "zeta_hp_err_pct": 100 * (z_hp - z_true) / z_true,
        "n_drops": len(heel["decays"]),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--runs", type=int, default=10)
    args = ap.parse_args()

    rows = []
    with tempfile.TemporaryDirectory() as tmp:
        for seed in range(args.runs):
            rows.append(one_run(seed, Path(tmp) / str(seed)))
            r = rows[-1]
            print(f"seed {seed}: f {r['f_err_pct']:+.2f}%  zeta logdec {r['zeta_logdec_err_pct']:+.1f}%  "
                  f"zeta half-power {r['zeta_hp_err_pct']:+.1f}%  drops {r['n_drops']}")

    for key, name in (("f_err_pct", "f1"), ("zeta_logdec_err_pct", "zeta, log decrement"),
                      ("zeta_hp_err_pct", "zeta, half-power")):
        v = np.array([r[key] for r in rows])
        print(f"{name:22s} error: mean {np.nanmean(v):+.2f}%, sd {np.nanstd(v, ddof=1):.2f}%, "
              f"worst {v[np.nanargmax(np.abs(v))]:+.2f}%")


if __name__ == "__main__":
    main()
