# Vibration test summary: synthetic

**SYNTHETIC DATA.** These numbers come from made-up signals with known modes (see data/synthetic/truth.json). They check the code, they are not a measurement of any real structure.

Run on 2026-12-10. Structure model: made-up 15 m steel footbridge (for the synthetic test only).

## Recordings

| record | file | samples | duration (s) | median rate (Hz) | dt scatter (ms) | gaps | repeated stamps | axis used |
|---|---|---|---|---|---|---|---|---|
| heel | heel_drop.csv | 4986 | 49.9 | 100.1 | 1.42 | 1 | 44 | z |
| ambient | ambient.csv | 29976 | 299.9 | 99.9 | 1.19 | 1 | 326 | z |
| walk | walk.csv | 4485 | 44.9 | 100.0 | 1.41 | 1 | 33 | z |

Everything resampled to an even 100 Hz grid before processing.

## Frequency and damping

| method | f (Hz) | damping |
|---|---|---|
| ambient, Welch peak | 4.60 | 0.90% half-power, 5.0 bins wide (resolution limited) |
| heel drop, FFT peak | 4.60 | |
| heel drop, FFT peak | 9.76 | |
| heel drop, log decrement (5 drops) | 4.60 | 1.19% mean, 0.02% sd (each: 1.20, 1.19, 1.15, 1.21, 1.19 %) |

Taking **f1 = 4.60 Hz** and **ζ = 1.19%** forward. Damping comes from the log decrement when there are usable heel drops; half-power on a few minutes of ambient data scattered by ±30% in the synthetic checks, so treat it as rough.

## Hand estimate

Simply supported beam, EI = 123.5 MN·m², m = 334.0 kg/m, L = 15.0 m:
f1 = (π/2)·sqrt(EI / m L⁴) = **4.24 Hz**. Self-weight deflection 17.5 mm gives 18/sqrt(δ) = 4.30 Hz (SCI P354 eq. 4).
Measured / estimated = 1.08.

## Comfort checks

- SCI P354 sec. 7.2, fundamental frequency at least 3 Hz: yes (4.60 Hz).
- AISC DG11 eq. 4.1 with the measured f1, β = 1.19%, W = 49.1 kN: predicted ap/g = 14.08% against the 5.00% limit for outdoor footbridges: **exceeds**.
- Measured walking test: peak 0.156 m/s² (1.59% g), Sétra (2006) vertical class: maximum comfort.
- Wb-weighted 1 s rms peak 0.0691 m/s², response factor R = 13.8 (P354 factors are for floors, shown for reference only).

Plots: timing.png, heel_drop_time.png, spectrum.png, walk.png.
