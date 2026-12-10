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
