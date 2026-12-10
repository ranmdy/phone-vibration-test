import re
import zipfile
from io import StringIO
from pathlib import Path

import numpy as np
import pandas as pd


def _read_table(handle_or_path):
    # phyphox can export "CSV (comma, decimal point)" or "CSV (semicolon, decimal comma)"
    # depending on the phone's locale, so sniff the first line before parsing.
    if hasattr(handle_or_path, "read"):
        text = handle_or_path.read().decode("utf-8-sig")
    else:
        text = Path(handle_or_path).read_text(encoding="utf-8-sig")
    first_line = text.splitlines()[0]
    if ";" in first_line:
        sep, decimal = ";", ","
    elif "\t" in first_line:
        sep, decimal = "\t", "."
    else:
        sep, decimal = ",", "."
    return pd.read_csv(StringIO(text), sep=sep, decimal=decimal)


def _pick_columns(df):
    time_col = None
    axes = {}
    for col in df.columns:
        name = col.lower()
        if time_col is None and (name.startswith("time") or name in ("t", "t (s)")):
            time_col = col
            continue
        if "absolute" in name:
            continue
        m = re.search(r"(?:acceleration|accel|acc|a)[ _]?([xyz])\b", name)
        if m and m.group(1) not in axes:
            axes[m.group(1)] = col
    return time_col, axes


def load_recording(path):
    """Read a phyphox export (csv, or the zip it produces) into t, ax, ay, az."""
    path = Path(path)
    if path.suffix.lower() == ".zip":
        with zipfile.ZipFile(path) as zf:
            candidates = [n for n in zf.namelist()
                          if n.lower().endswith(".csv") and not n.lower().startswith("meta/")]
            df = None
            for name in candidates:
                with zf.open(name) as fh:
                    trial = _read_table(fh)
                t_col, axes = _pick_columns(trial)
                if t_col and len(axes) == 3:
                    df = trial
                    break
            if df is None:
                raise ValueError(f"no accelerometer table found in {path.name}: {candidates}")
    else:
        df = _read_table(path)

    t_col, axes = _pick_columns(df)
    if t_col is None or len(axes) < 3:
        raise ValueError(f"could not find time + x/y/z acceleration columns in {list(df.columns)}")

    out = pd.DataFrame({
        "t": df[t_col].astype(float),
        "ax": df[axes["x"]].astype(float),
        "ay": df[axes["y"]].astype(float),
        "az": df[axes["z"]].astype(float),
    })
    return out.dropna().reset_index(drop=True)


def timing_report(t):
    dt = np.diff(t)
    good = dt[dt > 0]
    median_dt = np.median(good)
    return {
        "n_samples": len(t),
        "duration_s": float(t[-1] - t[0]),
        "median_rate_hz": float(1.0 / median_dt),
        "dt_std_ms": float(np.std(good) * 1000),
        "dt_min_ms": float(good.min() * 1000),
        "dt_max_ms": float(good.max() * 1000),
        "n_repeated_or_backwards": int(np.sum(dt <= 0)),
        "n_gaps": int(np.sum(dt > 3 * median_dt)),
    }


def resample_uniform(df, fs=None):
    """Put the record on an even time grid.

    Phone timestamps jitter and sometimes arrive in batches with repeated
    times, and the FFT/Welch maths assumes even spacing, so this has to
    happen before anything else.
    """
    df = df.sort_values("t")
    # repeated timestamps break np.interp's assumption of increasing x
    df = df.loc[~df["t"].duplicated(keep="first")]
    t = df["t"].to_numpy()

    if fs is None:
        fs = round(1.0 / np.median(np.diff(t)))
    t_new = np.arange(t[0], t[-1], 1.0 / fs)

    out = {"t": t_new - t_new[0]}
    for col in ("ax", "ay", "az"):
        out[col] = np.interp(t_new, t, df[col].to_numpy())
    return pd.DataFrame(out), fs


def vertical_axis(df):
    # With the phone lying flat, gravity sits on whichever axis points up.
    # On a "linear acceleration" export gravity is already gone and this
    # falls back to z, which is right for a phone lying on its back.
    means = {c: abs(df[c].mean()) for c in ("ax", "ay", "az")}
    best = max(means, key=means.get)
    if means[best] < 5.0:
        return "az"
    return best
