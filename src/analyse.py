"""Raw phone CSV -> natural frequency, damping and a short report.

    python src/analyse.py --heel data/synthetic/heel_drop.csv \
        --ambient data/synthetic/ambient.csv --walk data/synthetic/walk.csv \
        --structure data/example_structure.json --label synthetic --synthetic

Any of --heel / --ambient / --walk can be left out, but you need at least
one of heel or ambient to get a frequency.
"""
import argparse
import json
from datetime import date
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy import signal

import hand_calc
import phone_data
import signal_tools as st

ROOT = Path(__file__).resolve().parent.parent


def prepare(path, fs=None):
    raw = phone_data.load_recording(path)
    timing = phone_data.timing_report(raw["t"].to_numpy())
    uniform, fs = phone_data.resample_uniform(raw, fs)
    axis = phone_data.vertical_axis(uniform)
    a = signal.detrend(uniform[axis].to_numpy())   # gravity + slow drift out
    return {"raw": raw, "timing": timing, "fs": fs, "axis": axis,
            "t": uniform["t"].to_numpy(), "a": a, "path": Path(path)}


def analyse_ambient(rec, band, segment_s):
    x = st.bandpass(rec["a"], rec["fs"], *band)
    f, psd = st.welch_psd(x, rec["fs"], segment_s)
    peaks = st.pick_peaks(f, psd, *band)
    for p in peaks:
        p["half_power"] = st.half_power_damping(f, psd, p["index"])
    return {"f": f, "psd": psd, "peaks": peaks, "x": x}


def analyse_heel(rec, band, fn_hint=None):
    fs = rec["fs"]
    x = st.bandpass(rec["a"], fs, *band)
    impacts, _ = st.find_impacts(x, fs)
    if len(impacts) > 0:
        gap = np.min(np.diff(impacts)) / fs if len(impacts) > 1 else 10.0
        f, amp, n_used = st.impact_spectrum(x, fs, impacts, min(gap - 0.2, 10.0))
    else:
        f, amp = st.amplitude_spectrum(x, fs)
    # averaged decay spectra are smoother than a raw ambient Welch, 6 dB is enough here
    peaks = st.pick_peaks(f, amp ** 2, *band, min_prominence_db=6.0)
    fn = fn_hint if fn_hint else max(peaks, key=lambda p: p["psd"])["freq"]

    # isolate the mode before fitting the decay. Fitting one exponential to the
    # multi-mode response is what makes heel-drop damping come out too high
    # (SCI P354 Appendix C.1).
    narrow = st.bandpass(rec["a"], fs, 0.75 * fn, 1.25 * fn)
    noise = st.quiet_level(narrow, fs)
    decays = []
    for k, i in enumerate(impacts):
        # stop well short of the next drop: filtfilt is zero-phase, so it
        # rings a little *before* each impact as well as after
        stop = impacts[k + 1] - int(0.6 * fs) if k + 1 < len(impacts) else None
        d = st.log_decrement(narrow, fs, i, fn, noise, stop=stop)
        if d is not None:
            decays.append(d)
    return {"x": x, "f": f, "amp": amp, "peaks": peaks, "fn": fn,
            "impacts": impacts, "narrow": narrow, "decays": decays, "noise": noise}


def analyse_walk(rec, band):
    x = st.bandpass(rec["a"], rec["fs"], *band)
    rms, xw = st.weighted_running_rms(x, rec["fs"])
    # trim the ends, the filters ring there
    n = int(2 * rec["fs"])
    peak = float(np.max(np.abs(x[n:-n])))
    aw = float(np.max(rms[n:-n]))
    return {"x": x, "rms": rms, "peak": peak, "aw_rms": aw, "R": aw / 0.005}


def plot_timing(recs, out):
    fig, ax = plt.subplots(figsize=(6, 3.2))
    for name, rec in recs.items():
        dt = np.diff(rec["raw"]["t"].to_numpy()) * 1000
        ax.hist(dt[(dt > 0) & (dt < 3 * np.median(dt))], bins=80, histtype="step", density=True, label=name)
    ax.set_xlabel("time between samples (ms)")
    ax.set_ylabel("density")
    ax.set_title("Phone sample timing (before resampling)")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "timing.png", dpi=150)
    plt.close(fig)


def plot_heel(rec, heel, out):
    fs = rec["fs"]
    t = rec["t"]
    fig, axes = plt.subplots(2, 1, figsize=(8, 6))

    axes[0].plot(t, rec["a"], lw=0.5, color="0.6", label="detrended")
    axes[0].plot(t, heel["x"], lw=0.7, color="C0", label="band-passed")
    axes[0].plot(t[heel["impacts"]], heel["x"][heel["impacts"]], "rv", label="impacts found")
    axes[0].set_xlabel("time (s)")
    axes[0].set_ylabel("vertical accel (m/s²)")
    axes[0].legend(loc="upper right", fontsize=8)
    axes[0].set_title("Heel-drop record")

    if heel["decays"]:
        d = heel["decays"][0]
        t0 = d["t_begin"] - 0.5
        t1 = d["peak_times"][-1] + 1.0
        win = (t >= t0) & (t <= t1)
        axes[1].plot(t[win], heel["narrow"][win], lw=0.8, color="C0",
                     label=f"filtered {0.75 * heel['fn']:.1f}-{1.25 * heel['fn']:.1f} Hz")
        axes[1].plot(d["peak_times"], d["peak_amps"], "ko", ms=3, label="peaks used")
        tt = np.linspace(d["peak_times"][0], d["peak_times"][-1], 200)
        env = d["a0"] * np.exp(d["slope"] * (tt - d["t_begin"]))
        axes[1].plot(tt, env, "r--", lw=1, label=f"fit, ζ = {100 * d['zeta']:.2f}%")
        axes[1].plot(tt, -env, "r--", lw=1)
        axes[1].axhline(3 * heel["noise"], color="0.5", ls=":", lw=0.8)
        axes[1].set_xlabel("time (s)")
        axes[1].set_ylabel("accel (m/s²)")
        axes[1].legend(loc="upper right", fontsize=8)
        axes[1].set_title("First free decay, log-decrement fit")
    fig.tight_layout()
    fig.savefig(out / "heel_drop_time.png", dpi=150)
    plt.close(fig)


def _log_ylim(ax, f, y, band):
    # the band-pass edges drive the spectrum to ~0 and squash the plot otherwise
    inside = y[(f >= band[0]) & (f <= band[1])]
    ax.set_ylim(np.percentile(inside, 1) / 3, inside.max() * 5)


def plot_spectrum(heel, amb, f_hand, band, out):
    fig, axes = plt.subplots(2 if (heel and amb) else 1, 1, figsize=(8, 6 if (heel and amb) else 3.5),
                             squeeze=False)
    axes = axes[:, 0]
    k = 0
    if heel:
        ax = axes[k]
        ax.semilogy(heel["f"], heel["amp"], lw=0.7)
        for p in heel["peaks"]:
            ax.annotate(f"{p['freq']:.2f} Hz", (p["freq"], np.sqrt(p["psd"])),
                        textcoords="offset points", xytext=(5, 5), fontsize=8)
        ax.set_ylabel("FFT amplitude (m/s²)")
        ax.set_title(f"Heel-drop record, FFT averaged over {len(heel['impacts'])} decays")
        _log_ylim(ax, heel["f"], heel["amp"], band)
        k += 1
    if amb:
        ax = axes[k]
        ax.semilogy(amb["f"], amb["psd"], lw=0.8, color="C1")
        for p in amb["peaks"]:
            ax.plot(p["freq"], p["psd"], "kv", ms=4)
            ax.annotate(f"{p['freq']:.2f} Hz", (p["freq"], p["psd"]),
                        textcoords="offset points", xytext=(5, 5), fontsize=8)
            hp = p["half_power"]
            if hp:
                ax.hlines(p["psd"] / 2, hp["f1"], hp["f2"], color="r", lw=1.5)
        ax.set_ylabel("PSD ((m/s²)²/Hz)")
        ax.set_title("Ambient record, Welch PSD (red bar = half-power width)")
        _log_ylim(ax, amb["f"], amb["psd"], band)
    for ax in axes:
        ax.axvline(f_hand, color="g", ls="--", lw=0.8, label=f"hand estimate {f_hand:.2f} Hz")
        ax.set_xlim(band)
        ax.legend(loc="upper right", fontsize=8)
    axes[-1].set_xlabel("frequency (Hz)")
    fig.tight_layout()
    fig.savefig(out / "spectrum.png", dpi=150)
    plt.close(fig)


def plot_walk(rec, walk, out):
    fig, ax = plt.subplots(figsize=(8, 3.2))
    ax.plot(rec["t"], walk["x"], lw=0.5, label="band-passed accel")
    ax.plot(rec["t"], walk["rms"], lw=1.2, color="C3", label="Wb-weighted 1 s rms")
    ax.set_xlabel("time (s)")
    ax.set_ylabel("m/s²")
    ax.set_title("Walking record")
    ax.legend(loc="upper right", fontsize=8)
    fig.tight_layout()
    fig.savefig(out / "walk.png", dpi=150)
    plt.close(fig)


def pct(x):
    return f"{100 * x:.2f}%"


def write_report(out, label, synthetic, recs, heel, amb, walk, est, fn, zeta_best, checks, structure):
    lines = []
    lines.append(f"# Vibration test summary: {label}")
    lines.append("")
    if synthetic:
        lines.append("**SYNTHETIC DATA.** These numbers come from made-up signals with known modes "
                     "(see data/synthetic/truth.json). They check the code, they are not a measurement "
                     "of any real structure.")
        lines.append("")
    lines.append(f"Run on {date.today().isoformat()}. Structure model: {structure['name']}.")
    lines.append("")

    lines.append("## Recordings")
    lines.append("")
    lines.append("| record | file | samples | duration (s) | median rate (Hz) | dt scatter (ms) | gaps | repeated stamps | axis used |")
    lines.append("|---|---|---|---|---|---|---|---|---|")
    for name, rec in recs.items():
        tr = rec["timing"]
        lines.append(f"| {name} | {rec['path'].name} | {tr['n_samples']} | {tr['duration_s']:.1f} | "
                     f"{tr['median_rate_hz']:.1f} | {tr['dt_std_ms']:.2f} | {tr['n_gaps']} | "
                     f"{tr['n_repeated_or_backwards']} | {rec['axis'][-1]} |")
    lines.append("")
    lines.append(f"Everything resampled to an even {recs[next(iter(recs))]['fs']} Hz grid before processing.")
    lines.append("")

    lines.append("## Frequency and damping")
    lines.append("")
    lines.append("| method | f (Hz) | damping |")
    lines.append("|---|---|---|")
    if amb:
        for p in amb["peaks"]:
            hp = p["half_power"]
            if hp:
                warn = " (resolution limited)" if hp["bins_across"] < 5 else ""
                z = pct(hp["zeta"]) + f" half-power, {hp['bins_across']:.1f} bins wide" + warn
            else:
                z = "n/a"
            lines.append(f"| ambient, Welch peak | {p['freq']:.2f} | {z} |")
    if heel:
        for p in heel["peaks"]:
            lines.append(f"| heel drop, FFT peak | {p['freq']:.2f} | |")
        if heel["decays"]:
            zs = np.array([d["zeta"] for d in heel["decays"]])
            per = ", ".join(f"{100 * z:.2f}" for z in zs)
            lines.append(f"| heel drop, log decrement ({len(zs)} drops) | {heel['fn']:.2f} | "
                         f"{pct(zs.mean())} mean, {pct(zs.std(ddof=1) if len(zs) > 1 else 0)} sd "
                         f"(each: {per} %) |")
    lines.append("")
    lines.append(f"Taking **f1 = {fn:.2f} Hz** and **ζ = {pct(zeta_best) if zeta_best else 'n/a'}** forward. "
                 "Damping comes from the log decrement when there are usable heel drops; half-power on a "
                 "few minutes of ambient data scattered by ±30% in the synthetic checks, so treat it as rough.")
    lines.append("")

    lines.append("## Hand estimate")
    lines.append("")
    lines.append(f"Simply supported beam, EI = {est['EI'] / 1e6:.1f} MN·m², m = {structure['mass_per_m_kg']} kg/m, "
                 f"L = {structure['span_m']} m:")
    lines.append(f"f1 = (π/2)·sqrt(EI / m L⁴) = **{est['f_beam']:.2f} Hz**. "
                 f"Self-weight deflection {est['delta_mm']:.1f} mm gives 18/sqrt(δ) = {est['f_deflection']:.2f} Hz (SCI P354 eq. 4).")
    ratio = fn / est["f_beam"]
    lines.append(f"Measured / estimated = {ratio:.2f}.")
    lines.append("")

    lines.append("## Comfort checks")
    lines.append("")
    lines.append(f"- SCI P354 sec. 7.2, fundamental frequency at least 3 Hz: "
                 f"{'yes' if checks['p354_min_freq_ok'] else 'NO'} ({fn:.2f} Hz)."
                 + (" Above 10 Hz, so P354 treats it as a high-frequency floor." if checks["high_frequency_floor"] else ""))
    lines.append(f"- AISC DG11 eq. 4.1 with the measured f1, β = {pct(checks['dg11_beta_used'])}, "
                 f"W = {est['weight_kN']:.1f} kN: predicted ap/g = {pct(checks['dg11_ap_g'])} against the "
                 f"{pct(checks['dg11_limit'])} limit for {checks['dg11_label']}: "
                 f"**{'OK' if checks['dg11_ok'] else 'exceeds'}**.")
    if walk:
        lines.append(f"- Measured walking test: peak {checks['walk_peak']:.3f} m/s² ({pct(checks['walk_peak_g'])} g), "
                     f"Sétra (2006) vertical class: {checks['setra']}.")
        lines.append(f"- Wb-weighted 1 s rms peak {walk['aw_rms']:.4f} m/s², response factor R = {checks['walk_R']:.1f}"
                     + (f" against the P354 Table 5.3 factor of {checks['p354_factor']}: "
                        f"**{'OK' if checks['p354_ok'] else 'exceeds'}**." if "p354_factor" in checks
                        else " (P354 factors are for floors, shown for reference only)."))
    lines.append("")
    lines.append("Plots: timing.png, heel_drop_time.png, spectrum.png" + (", walk.png" if walk else "") + ".")
    lines.append("")
    (out / "report.md").write_text("\n".join(lines))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--heel")
    ap.add_argument("--ambient")
    ap.add_argument("--walk")
    ap.add_argument("--structure", default=str(ROOT / "data" / "example_structure.json"))
    ap.add_argument("--label", default="run")
    ap.add_argument("--fs", type=float, help="resample rate, default = median phone rate")
    ap.add_argument("--band", type=float, nargs=2, default=[1.0, 30.0])
    ap.add_argument("--segment", type=float, default=60.0, help="Welch segment length (s)")
    ap.add_argument("--synthetic", action="store_true")
    args = ap.parse_args()

    if not (args.heel or args.ambient):
        ap.error("need --heel or --ambient")

    structure = json.loads(Path(args.structure).read_text())
    out = ROOT / "results" / args.label
    out.mkdir(parents=True, exist_ok=True)

    recs = {}
    fs = args.fs
    for name in ("heel", "ambient", "walk"):
        path = getattr(args, name)
        if path:
            recs[name] = prepare(path, fs)
            fs = recs[name]["fs"]   # keep every record on the same grid

    band = tuple(args.band)
    amb = analyse_ambient(recs["ambient"], band, args.segment) if "ambient" in recs else None

    fn_hint = None
    if amb and amb["peaks"]:
        fn_hint = max(amb["peaks"], key=lambda p: p["psd"])["freq"]
    heel = analyse_heel(recs["heel"], band, fn_hint) if "heel" in recs else None
    walk = analyse_walk(recs["walk"], band) if "walk" in recs else None

    fn = fn_hint if fn_hint else heel["fn"]

    # log decrement first: it doesn't depend on the PSD resolution
    zeta_best = None
    if heel and heel["decays"]:
        zeta_best = float(np.mean([d["zeta"] for d in heel["decays"]]))
    elif amb:
        top = max(amb["peaks"], key=lambda p: p["psd"])
        if top["half_power"]:
            zeta_best = top["half_power"]["zeta"]

    est = hand_calc.hand_estimate(structure)
    checks = hand_calc.comfort_checks(fn, zeta_best, structure, walk)

    plot_timing(recs, out)
    if heel:
        plot_heel(recs["heel"], heel, out)
    plot_spectrum(heel, amb, est["f_beam"], band, out)
    if walk:
        plot_walk(recs["walk"], walk, out)
    write_report(out, args.label, args.synthetic, recs, heel, amb, walk, est, fn, zeta_best, checks, structure)
    print((out / "report.md").read_text())


if __name__ == "__main__":
    main()
