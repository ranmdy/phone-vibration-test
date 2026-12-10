# Errors and snags

## 2026-12-09

**pandas missing from system Python.** First check with the Homebrew python3 (3.14.8) failed on `import pandas`. Made a venv in the project instead.

**pip install hung.** `.venv/bin/pip install numpy scipy pandas matplotlib` on Python 3.14 sat for over 5 minutes with nothing installed. A few other heavy installs (torch, open3d) were running on the same machine at the time, so it was probably download contention, maybe made worse by 3.14 wheels. Killed it and switched to `uv venv --python 3.12` + `uv pip install`. That was still running when I stopped for the day: the venv exists but has no packages yet. OPEN. Nothing in src/ has been run yet.

**Couldn't download the comfort-criteria documents directly.** The AISC site returned 403 for the DG11 PDFs and the Facts for Steel Buildings sheet, the Cerema copy of the Sétra guide returned 403, and the HIVOSS background PDF on the RWTH server returned 401. What I did instead:
- SCI P354 (2009 revised edition) is free on steelconstruction.info. Pulled the text out with pdftotext and checked every number I use against it: Table 4.1 damping, Table 5.3 multiplying factors, eq. 4 (f = 18/sqrt(δ)), eq. 22 (Wb weighting), eq. 38 (R = a_w,rms / 0.005), sec. 7.2 (3 Hz minimum), Table 3.1 walking coefficients.
- AISC DG11 1st edition (Murray, Allen, Ungar 1997, 2003 printing) found on archive.org. Checked P0 = 0.29 / 0.41 kN, the 0.5 / 1.5 / 5 %g limits, the 0.01-0.05 damping range and the 3 Hz advice in its text. I have NOT checked the 2nd edition (2016) tables, so the code and README cite the 1st edition.
- Sétra (2006) vertical comfort classes (0.5 / 1.0 / 2.5 m/s²) only confirmed through secondary sources. Flagged as such in hand_calc.py. Still want to read the guide itself. OPEN.

**Got P354's 8.4 Hz wrong at first.** I had a check that "above 8.4 Hz the third walking harmonic can't resonate". Reading sec. 8.1.1 again, 8.4 Hz is the limit for floors under rhythmic jumping, not walking. For walking P354 uses 10 Hz as the line between low- and high-frequency floors. Took the 8.4 Hz check out.

**Column picker precedence bug.** In `phone_data._pick_columns` I wrote `if time_col is None and a or b`, so any column called "t" would overwrite the time column. Fixed with brackets before running anything.

## 2026-12-10

**Install, second go.** The uv install from yesterday never finished. The venv had no packages in it this morning. Ran `uv pip install numpy scipy pandas matplotlib` again in the foreground and it went through in a minute or so (numpy 2.5.5, scipy 1.18.1, pandas 3.1.2, matplotlib 3.11.2 on Python 3.12). Yesterday's hang was almost certainly the other big installs running on the machine at the same time. Fixed. Also tried wrapping it in `timeout`, which doesn't exist on macOS without coreutils.

**First synthetic run: no heel drops found.** The impact detector used a MAD noise estimate over the whole band-passed record and asked for 10x that. A heel-drop record is mostly ringing, so the "noise" was huge and nothing cleared the bar. Switched to the rms of the quietest 5% of 1 s windows (`quiet_level`). Fixed.

**Then 11 "impacts" and negative damping.** With the lower threshold, `find_peaks` with a 3 s spacing happily picked peaks halfway down each decay. Decay fits that started there ran into the next drop and came out with negative zeta (-0.5%). Changed the test so an impact has to be 4x bigger than the rms of the second before it. Fixed.

**Then the 13 s drop went missing.** The biggest |a| of that drop is the second cycle (13.19 s), not the first. The 1 s comparison window ended 50 ms before that peak, so it already contained the start of the impact and the ratio came out 3.95, just under 4. Moved the window to end 0.3 s before the peak. All 5 drops found.

**Fake 13.25 Hz peak.** FFT of the whole heel-drop record (5 drops in one transform) gives a comb, and one ripple passed the 6 dB prominence test. Now I average the spectra of the individual decays instead. Fixed.

**Fake 11.1 and 16.3 Hz peaks in the ambient PSD.** These passed a 10 dB *prominence* test. Prominence is measured down to the deepest neighbouring dip, and a 9-average Welch estimate has deep dips. Changed to height above a 2 Hz running median of the log PSD. That killed the fakes, but the real 9.7 Hz mode in the averaged heel spectrum is only ~6 dB above its floor, so the heel spectrum uses 6 dB and the ambient PSD 10 dB. Fixed, but the thresholds are tuned on synthetic data. Keep an eye on them with a real record.

**Spectrum plots squashed down to 1e-21.** The band-pass drives the PSD to almost nothing at the band edges, and the log axis followed it. Set the y-limits from the in-band data. Fixed.

**Log decrement 5% low (1.14% vs 1.20%).** My first guess was ambient motion inflating the late peaks, but changing the noise cutoff from 3x to 8x changed nothing. The decay plot showed the real cause: the last fitted peak sat on the pre-ringing that `sosfiltfilt` puts *before* the next impact, since a zero-phase filter is non-causal. The fit stopped only 0.2 s before the next drop. Moved that to 0.6 s and got 1.19%. Fixed.

**Decay envelope drawn in the wrong place.** The fit uses time measured from the start of the decay window, but the plot evaluated it on absolute time. The red envelope sat at about 0.1 m/s² instead of on the peaks. Fixed in the plot.

**Half-power damping is unreliable on 5 minutes of ambient.** Not a bug, but the result looked wrong, so I checked it over 10 seeds: -22% mean error with 29% sd using 60 s segments, +30% with 30 s and +48% with 20 s. Short segments are dominated by the Hann window's own width, long ones by the small number of averages. Left the 60 s default, made the report take damping from the log decrement, and told the field procedure to record 20 min of ambient if possible. Open in the sense that I haven't tested longer records.

**DG11 vs measured walk don't agree (14% g predicted, 1.6% g measured).** This one also looked wrong at first, but it's expected. DG11 eq. 4.1 assumes a walking harmonic hits resonance, and the synthetic walker at 2.0 Hz puts its 2nd harmonic at 4.0 Hz, off the 4.6 Hz mode. Added a resonant-pace walk (f1/2 with a metronome) to the field procedure.

**Time-stamp handling checked.** Checked against the synthetic files: the timing report finds the 70 ms gap and the repeated stamps (44 in the heel record, 326 in ambient), and the resample handles them.
