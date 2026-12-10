"""Make fake phone recordings of a footbridge with known modes.

These exist only to test the processing chain before a real recording is
available. Everything here is made up: the modes, the noise, the jitter.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy import signal

rng = np.random.default_rng(42)

OUT = Path(__file__).resolve().parent.parent / "data" / "synthetic"

FS_TRUE = 1000.0      # fine grid the "real" motion lives on
FS_PHONE = 100.0      # roughly what phyphox gives on an iPhone; Androids are often faster
SPAN = 15.0
MASS_PER_M = 334.0    # kg/m, same as data/example_structure.json
MODAL_MASS = MASS_PER_M * SPAN / 2   # sine mode normalised to 1 at midspan

# (frequency Hz, damping ratio, how much of it the phone sees at midspan)
# mode 2 stands in for a torsional mode, phone sits a bit off the centreline
MODES = [(4.60, 0.012, 1.0), (9.70, 0.018, 0.35)]

SENSOR_NOISE = 0.010   # m/s2 rms per axis, assumed
QUANT = 0.0024         # m/s2 step, assumed


def modal_accel(force, fn, zeta, t):
    w = 2 * np.pi * fn
    # q'' + 2 zeta w q' + w^2 q = F / M, output the acceleration q''
    A = [[0, 1], [-w ** 2, -2 * zeta * w]]
    B = [[0], [1 / MODAL_MASS]]
    C = [[-w ** 2, -2 * zeta * w]]
    D = [[1 / MODAL_MASS]]
    _, y, _ = signal.lsim((A, B, C, D), force, t)
    return y


def heel_drop_force(t, times, peak=2000.0, width=0.05):
    # half-sine pulse; the 2 kN / 50 ms numbers are a rough assumption for a heel drop
    f = np.zeros_like(t)
    for t0 in times:
        on = (t >= t0) & (t < t0 + width)
        f[on] += peak * np.sin(np.pi * (t[on] - t0) / width)
    return f


def walking_force(t, start, pace=2.0, stride=0.75, Q=746.0):
    # SCI P354 Table 3.1 Fourier coefficients for walking, Q = 746 N
    hf = pace * np.arange(1, 5)
    alpha = [0.436 * (hf[0] - 0.95), 0.006 * (hf[1] + 12.3),
             0.007 * (hf[2] + 5.2), 0.007 * (hf[3] + 2.0)]
    phase = [0, -np.pi / 2, np.pi, np.pi / 2]
    tau = t - start
    x = pace * stride * tau
    on = (tau >= 0) & (x <= SPAN)
    load = Q + sum(a * Q * np.sin(2 * np.pi * f * tau + p) for a, f, p in zip(alpha, hf, phase))
    shape = np.sin(np.pi * np.clip(x, 0, SPAN) / SPAN)
    return np.where(on, load * shape, 0.0)


def phone_timestamps(duration):
    n = int(duration * FS_PHONE * 1.05)
    dt = 1 / FS_PHONE + rng.normal(0, 0.0004, n)
    dt = np.clip(dt, 0.002, None)
    dt[n // 3] += 0.07            # one dropout, phones do this when the OS gets busy
    t = np.cumsum(dt)
    t = t[t < duration - 0.1]
    stamps = t.copy()
    dup = rng.random(len(t)) < 0.01
    dup[0] = False
    stamps[dup] = stamps[np.where(dup)[0] - 1]   # occasional repeated timestamp
    return t, stamps


def to_phone_csv(path, t_true, vertical, decimal_comma=False):
    t_actual, stamps = phone_timestamps(t_true[-1])
    az_true = np.interp(t_actual, t_true, vertical)
    n = len(t_actual)

    ax = 0.08 + rng.normal(0, SENSOR_NOISE, n)       # small tilt shows up on x and y
    ay = -0.05 + rng.normal(0, SENSOR_NOISE, n)
    az = 9.81 + az_true + rng.normal(0, SENSOR_NOISE, n)
    ax, ay, az = (np.round(a / QUANT) * QUANT for a in (ax, ay, az))
    absolute = np.sqrt(ax ** 2 + ay ** 2 + az ** 2)

    header = ['"Time (s)"', '"Acceleration x (m/s^2)"', '"Acceleration y (m/s^2)"',
              '"Acceleration z (m/s^2)"', '"Absolute acceleration (m/s^2)"']
    sep = ";" if decimal_comma else ","
    rows = [sep.join(header)]
    for row in zip(stamps, ax, ay, az, absolute):
        text = sep.join(f"{v:.9E}" for v in row)
        if decimal_comma:
            text = text.replace(".", ",")
        rows.append(text)
    path.write_text("\n".join(rows) + "\n")
    return len(t_actual)


def ambient_motion(t):
    total = np.zeros_like(t)
    for (fn, zeta, phi), target_rms in zip(MODES, (0.008, 0.004)):
        noise_force = rng.normal(0, 1, len(t))
        y = modal_accel(noise_force, fn, zeta, t)
        total += y / y.std() * target_rms * phi
    return total


def main(seed=42, out=OUT):
    global rng
    rng = np.random.default_rng(seed)
    out = Path(out)
    out.mkdir(parents=True, exist_ok=True)

    t = np.arange(0, 50, 1 / FS_TRUE)
    drops = [5.0, 13.0, 21.0, 29.0, 37.0]
    force = heel_drop_force(t, drops)
    heel = sum(phi ** 2 * modal_accel(force, fn, z, t) for fn, z, phi in MODES)
    heel += ambient_motion(t)
    n_heel = to_phone_csv(out / "heel_drop.csv", t, heel)

    t = np.arange(0, 300, 1 / FS_TRUE)
    n_amb = to_phone_csv(out / "ambient.csv", t, ambient_motion(t), decimal_comma=True)

    t = np.arange(0, 45, 1 / FS_TRUE)
    force = sum(walking_force(t, s) for s in (3.0, 18.0, 33.0))
    walk = sum(phi ** 2 * modal_accel(force, fn, z, t) for fn, z, phi in MODES) + ambient_motion(t)
    n_walk = to_phone_csv(out / "walk.csv", t, walk)

    truth = {
        "note": "SYNTHETIC test data, not a measurement",
        "modes": [{"freq_hz": f, "damping_ratio": z} for f, z, _ in MODES],
        "phone_rate_hz": FS_PHONE,
        "heel_drop_times_s": drops,
        "walk": {"pace_hz": 2.0, "crossings_start_s": [3.0, 18.0, 33.0]},
        "samples": {"heel_drop": n_heel, "ambient": n_amb, "walk": n_walk},
    }
    truth["seed"] = seed
    (out / "truth.json").write_text(json.dumps(truth, indent=2))
    return truth


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--out", default=str(OUT))
    args = ap.parse_args()
    print(json.dumps(main(args.seed, args.out), indent=2))
