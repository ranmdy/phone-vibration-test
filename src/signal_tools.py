import numpy as np
from scipy import signal
from scipy.ndimage import median_filter, uniform_filter1d


def bandpass(x, fs, lo, hi, order=4):
    hi = min(hi, 0.45 * fs)
    sos = signal.butter(order, [lo, hi], btype="bandpass", fs=fs, output="sos")
    # zero-phase so the decay envelope isn't shifted or skewed
    return signal.sosfiltfilt(sos, x)


def amplitude_spectrum(x, fs):
    w = np.hanning(len(x))
    spec = np.fft.rfft(x * w)
    amp = 2.0 * np.abs(spec) / w.sum()
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    return f, amp


def welch_psd(x, fs, segment_s=60.0):
    # long segments so a 1% damped peak spans several bins, but keep at
    # least ~7 averages (with 50% overlap) so the estimate isn't too noisy
    nperseg = min(int(segment_s * fs), len(x) // 4)
    return signal.welch(x, fs=fs, window="hann", nperseg=nperseg, noverlap=nperseg // 2)


def impact_spectrum(x, fs, impacts, length_s):
    # average the spectra of the individual decays instead of FFT-ing the whole
    # record: repeated drops in one FFT give a comb that throws up fake peaks
    n = int(length_s * fs)
    pre = int(0.1 * fs)
    spectra = []
    for i in impacts:
        a = i - pre
        if a < 0 or a + n > len(x):
            continue
        spectra.append(np.abs(np.fft.rfft(x[a:a + n])) ** 2)
    f = np.fft.rfftfreq(n, 1.0 / fs)
    amp = 2.0 * np.sqrt(np.mean(spectra, axis=0)) / n
    return f, amp, len(spectra)


def pick_peaks(f, psd, fmin, fmax, n_peaks=3, min_prominence_db=10.0):
    keep = (f >= fmin) & (f <= fmax)
    idx_offset = np.argmax(keep)
    db = 10 * np.log10(psd[keep] + 1e-30)
    df = f[1] - f[0]
    found, props = signal.find_peaks(db, distance=max(1, int(0.3 / df)))
    # height above the local floor (running median over 2 Hz), not prominence:
    # prominence is measured down to the deepest dip, and a noisy Welch
    # estimate has deep dips, so plain noise bumps passed a 10 dB prominence test
    floor = median_filter(db, size=max(3, int(2.0 / df)), mode="nearest")
    excess = db[found] - floor[found]
    found = found[excess >= min_prominence_db]
    props = {"prominences": excess[excess >= min_prominence_db]}
    order = np.argsort(props["prominences"])[::-1][:n_peaks]

    peaks = []
    for k in sorted(found[order]):
        i = k + idx_offset
        # parabolic fit on the log spectrum to get between the bins
        if 0 < i < len(psd) - 1:
            a, b, c = np.log(psd[i - 1:i + 2] + 1e-30)
            shift = 0.5 * (a - c) / (a - 2 * b + c)
        else:
            shift = 0.0
        peaks.append({"index": int(i), "freq": float(f[i] + shift * df), "psd": float(psd[i]),
                      "prominence_db": float(props["prominences"][list(found).index(k)])})
    return peaks


def half_power_damping(f, psd, peak_index):
    """Damping from the half-power bandwidth of a PSD peak.

    PSD is a power quantity, so the half-power points are at psd_peak / 2
    (amplitude / sqrt(2) if you were working on an amplitude spectrum).
    """
    target = psd[peak_index] / 2.0

    i = peak_index
    while i > 0 and psd[i] > target:
        i -= 1
    j = peak_index
    while j < len(psd) - 1 and psd[j] > target:
        j += 1
    if i == 0 or j == len(psd) - 1:
        return None

    f1 = np.interp(target, [psd[i], psd[i + 1]], [f[i], f[i + 1]])
    f2 = np.interp(target, [psd[j], psd[j - 1]], [f[j], f[j - 1]])
    fn = f[peak_index]
    df = f[1] - f[0]
    return {
        "zeta": float((f2 - f1) / (2 * fn)),
        "f1": float(f1),
        "f2": float(f2),
        # if the bandwidth is only a couple of bins wide the window, not the
        # structure, is setting the width and zeta comes out too high
        "bins_across": float((f2 - f1) / df),
    }


def quiet_level(x, fs, window_s=1.0, pct=5):
    # rms of the quietest stretches. A heel-drop record is mostly ringing, so
    # a whole-record sigma (even a MAD one) sits way above the real noise floor
    rms = np.sqrt(uniform_filter1d(x ** 2, int(window_s * fs)))
    return float(np.percentile(rms, pct))


def find_impacts(x, fs, min_gap_s=3.0, threshold_sigmas=10.0, jump=4.0):
    noise = quiet_level(x, fs)
    peaks, _ = signal.find_peaks(np.abs(x), height=threshold_sigmas * noise,
                                 distance=int(fs / 2))
    # a real impact is a sudden jump; peaks further down a decay are big too
    # but smaller than what came just before them. The lead window stops 0.3 s
    # short because the biggest peak isn't always the first cycle of the impact
    keep = []
    for p in peaks:
        lead = np.abs(x[max(0, p - int(1.3 * fs)):max(1, p - int(0.3 * fs))])
        if np.abs(x[p]) > jump * np.sqrt(np.mean(lead ** 2)):
            if not keep or (p - keep[-1]) > min_gap_s * fs:
                keep.append(p)
    return np.array(keep, dtype=int), noise


def log_decrement(x, fs, start, fn, noise, skip_cycles=1.0, max_cycles=40, min_peaks=5, stop=None):
    """Fit the exponential decay of a band-passed free vibration.

    Uses every positive peak from shortly after the impact until the
    amplitude sinks to ~3x the noise floor, and fits ln(peak) against time
    rather than just taking the first two peaks.  slope = -zeta * omega_n.
    """
    period = int(fs / fn)
    begin = start + int(skip_cycles * period)
    end = min(len(x), begin + max_cycles * period)
    if stop is not None:
        end = min(end, stop)
    seg = x[begin:end]

    pk, _ = signal.find_peaks(seg, distance=int(0.7 * period))
    if len(pk) == 0:
        return None
    amps = seg[pk]
    alive = amps > 3 * noise
    # stop at the first peak that drops into the noise, don't jump over it
    if not alive.all():
        cut = np.argmin(alive)
        pk, amps = pk[:cut], amps[:cut]
    if len(pk) < min_peaks:
        return None

    t = pk / fs
    slope, intercept = np.polyfit(t, np.log(amps), 1)
    fit = slope * t + intercept
    resid = np.log(amps) - fit
    r2 = 1 - np.sum(resid ** 2) / np.sum((np.log(amps) - np.log(amps).mean()) ** 2)

    zeta = -slope / (2 * np.pi * fn)
    delta = -slope / fn
    return {
        "zeta": float(zeta),
        "delta": float(delta),
        "n_peaks": int(len(pk)),
        "r2": float(r2),
        "peak_times": (begin + pk) / fs,
        "peak_amps": amps,
        "a0": float(np.exp(intercept)),
        "slope": float(slope),
        "t_begin": begin / fs,
    }


def wb_weighting(f):
    # BS 6841 Wb, asymptotic form as written in SCI P354 eq. (22)
    w = np.ones_like(f)
    w[f < 2] = 0.4
    mid = (f >= 2) & (f < 5)
    w[mid] = f[mid] / 5.0
    high = f > 16
    w[high] = 16.0 / f[high]
    return w


def weighted_running_rms(x, fs, window_s=1.0):
    spec = np.fft.rfft(x)
    f = np.fft.rfftfreq(len(x), 1.0 / fs)
    xw = np.fft.irfft(spec * wb_weighting(f), n=len(x))
    n = int(window_s * fs)
    return np.sqrt(uniform_filter1d(xw ** 2, n)), xw
