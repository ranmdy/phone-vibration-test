# Phone vibration test: natural frequency and damping of a floor or footbridge

Can a phone taped to a footbridge tell you its first natural frequency and its damping well enough to say something useful about walking comfort? That's what this project is for. Proper modal testing needs force hammers or shakers, several accelerometers and a data logger. A phone has a MEMS accelerometer sampling at 100-500 Hz, and footbridge and floor modes usually sit between 2 and 15 Hz, so for a first look at one mode it should be enough. Feng et al. (2015) compared smartphone accelerometers with piezoelectric reference sensors on a shake table and found good agreement in both time and frequency domains, which is what got me interested.

The pipeline goes from a raw phyphox CSV to a one-page report:

1. load the export (comma or semicolon/decimal-comma CSV, or the zip phyphox produces)
2. check the timing: phones don't sample evenly, so the script reports the scatter, gaps and repeated time stamps, then resamples onto an even grid
3. pick the vertical axis (the one carrying gravity), detrend, band-pass
4. frequency from a Welch PSD of the ambient record and from the spectra of the individual heel-drop decays
5. damping from the log decrement of each heel-drop decay, plus the half-power bandwidth of the ambient PSD as a cross-check
6. compare f1 with a simply supported beam hand calc, and run the AISC DG11 and SCI P354 checks plus the Sétra comfort classes on the walking record

**Status: I haven't recorded a real structure yet. Every number and plot below comes from synthetic signals with known modes, used to check the code. None of it is a measurement.**

## Recording

The full procedure is in [notes/field_procedure.md](notes/field_procedure.md). In short: phyphox "Acceleration with g", phone flat and taped down at midspan, 5+ minutes of ambient, then 5 heel drops about 8 s apart in one record, and optionally a few walking crossings. Note the structure details and phone model on a sheet as you go.

I use "Acceleration with g" rather than "Linear acceleration" because linear acceleration is a virtual sensor. The phone removes gravity in software using the gyro, and I'd rather not have someone else's filter between me and the structure. Gravity comes out with the detrend anyway.

## Running it

```
python -m venv .venv
.venv/bin/pip install -r requirements.txt

# make the synthetic test recordings (data/synthetic/)
.venv/bin/python src/make_synthetic.py

# raw CSV -> report + plots in results/<label>/
.venv/bin/python src/analyse.py --heel data/synthetic/heel_drop.csv \
    --ambient data/synthetic/ambient.csv --walk data/synthetic/walk.csv \
    --structure data/example_structure.json --label synthetic --synthetic

# repeat the synthetic test over 10 random seeds and compare with the truth
.venv/bin/python src/check_synthetic.py --runs 10
```

For a real test, put the exports in `data/raw/`, copy `data/example_structure.json` to describe your structure (span, EI, mass per metre, occupancy), and drop the `--synthetic` flag. The structure file is where most of the assumptions live, so write down where each number came from.

Options worth knowing: `--band 1 30` sets the band-pass range in Hz, `--segment 60` sets the Welch segment length in seconds, and `--fs` forces a resample rate (by default it uses the phone's median rate).

```
src/
  phone_data.py       loading, timing check, resampling, vertical axis
  signal_tools.py     filters, spectra, peak picking, half-power, log decrement, Wb weighting
  hand_calc.py        beam frequency, DG11 / P354 / Sétra checks
  analyse.py          the script: CSV in, report and plots out
  make_synthetic.py   fake phone recordings of a footbridge with known modes
  check_synthetic.py  runs the chain over many synthetic seeds
data/
  example_structure.json
  synthetic/          the fake recordings + truth.json
results/synthetic/    report.md and plots from the synthetic run
notes/
  field_procedure.md
  errors.md           everything that broke along the way
```

## The synthetic test (not real data)

To check the code before going out with a phone, I made a fake 15 m steel footbridge: two 457x191x67 UBs with a timber deck, 334 kg/m, simply supported. I gave it two modes that the code doesn't know about:

| mode | f (Hz) | ζ | note |
|---|---|---|---|
| 1 | 4.60 | 1.2% | vertical bending, full participation at midspan |
| 2 | 9.70 | 1.8% | stands in for a torsional mode, 35% participation because the phone is off the centreline |

`make_synthetic.py` runs each mode as an SDOF system under:
- heel drops, modelled as 2 kN, 50 ms half-sine pulses (a rough guess, not taken from a source)
- random ambient forcing
- a walker crossing at 2.0 Hz using the P354 Table 3.1 Fourier coefficients and Q = 746 N

It then samples the result the way a phone would: nominal 100 Hz with 0.4 ms of timing jitter, one 70 ms dropout, about 1% repeated time stamps, 0.01 m/s² rms sensor noise per axis, 0.0024 m/s² quantisation, a slight tilt, and gravity on z. The noise and quantisation figures are my assumptions for a typical phone, not datasheet values.

One run (seed 42), from [results/synthetic/report.md](results/synthetic/report.md):

| method | f1 (Hz) | ζ |
|---|---|---|
| truth | 4.60 | 1.20% |
| ambient Welch peak | 4.60 | 0.90% (half-power) |
| heel-drop decay spectra | 4.60, and 9.76 for mode 2 | |
| heel-drop log decrement, 5 drops | 4.60 | 1.19% ± 0.02% |

![heel drop](results/synthetic/heel_drop_time.png)
![spectrum](results/synthetic/spectrum.png)

One seed could be lucky, so `check_synthetic.py` regenerates everything with 10 different seeds:

| quantity | mean error | sd | worst |
|---|---|---|---|
| f1 | +0.15% | 0.49% | +0.97% |
| ζ, log decrement | +0.57% | 1.42% | +2.27% |
| ζ, half-power (60 s Welch segments) | -21.9% | 29.4% | -63.7% |

The frequency is easy. Log decrement on clean, well-separated decays gets the damping to within a couple of percent. Half-power on 5 minutes of ambient data is poor. I tried other segment lengths: 20 s segments overestimate by about 48% on average, because the Hann window's own width is comparable to a 1% peak. 30 s segments overestimate by about 30%. 60 s segments leave only 9 averages and scatter widely. So the report takes damping from the log decrement, and I'd want 20+ minutes of ambient before trusting half-power.

The hand estimate for the fake bridge is 4.24 Hz against the 4.60 Hz I built in. That 8% gap is there because I chose it, so it isn't a finding. With a real structure, the ratio of measured to estimated frequency is the interesting number: it tells you how much stiffness the deck, composite action or support fixity adds that the hand calc ignores.

## Comfort checks and what they mean

The script runs three checks. They are different models, so they won't agree with each other.

**AISC DG11 (1st ed.), eq. 4.1.** ap/g = P0 exp(-0.35 fn) / (β W), with P0 = 0.29 kN for floors and 0.41 kN for footbridges. The limits are 0.5% g for offices and residences, 1.5% for shopping malls and indoor footbridges, and 5% for outdoor footbridges (DG11 Table 4.1 and Section 2.1). I plug in the measured f1 and ζ, and W from the structure file. For the fake bridge it predicts 14% g against the 5% limit. The synthetic walker at 2.0 Hz produced a measured peak of only 1.6% g, because its second harmonic (4.0 Hz) misses the 4.6 Hz mode. DG11's formula assumes a harmonic hits resonance, so it is meant to be conservative. That's why the field procedure now asks for a second walk at a pace of f1/2 when that pace is walkable.

**SCI P354.** The fundamental frequency should be at least 3 Hz (sec. 7.2). Above 10 Hz a floor counts as high frequency. From a walking record I compute the Wb-weighted 1 s running rms (eq. 22) and the response factor R = a_w,rms / 0.005 (eq. 38), then compare R with the Table 5.3 multiplying factors: 8 for offices, 4 for shopping malls. P354 is written for floors, so for a footbridge R is shown for reference only. My 1 s running rms on a measured record is my own approximation of P354's calculated response, not their procedure.

**Sétra (2006) comfort classes.** The vertical peak acceleration classes are below 0.5 m/s² for maximum comfort, 0.5-1.0 for mean and 1.0-2.5 for minimum. I compare them with the measured walking peak. I couldn't download the original guide, so these limits are as reproduced in several later footbridge papers. I still want to check them against the guide itself.

## Limitations

- One phone means one measurement point: no mode shapes, so I can't tell a bending mode from a torsional one except by guessing from where the phone was. Two phones at different positions would help, but their time stamps aren't synchronised out of the box, so the phase between them would need sorting out first.
- Phone accelerometer noise. A stiff concrete floor under ambient conditions may sit below the phone's noise floor, and then only the heel drops will show anything. That's why heel drops are part of the procedure.
- Heel drops excite several modes at once. Fitting one exponential to the raw decay overestimates damping (P354 Appendix C.1 makes this point), so I band-pass ±25% around f1 first. If two modes sit within that band, the decay beats and the log decrement is meaningless. Look at the decay plot before believing the number.
- The zero-phase band-pass (filtfilt) rings slightly before each impact as well as after. My first decay fits ran into the next drop's pre-ringing and came out 5% low, so the fit now stops 0.6 s before the next impact.
- Resampling uses linear interpolation. That's fine for modes well below the sample rate, but it slightly attenuates anything approaching Nyquist.
- The hand calc is a uniform simply supported beam. Real floors are two-way plates with partitions, and DG11 Chapter 3 has the proper panel-mode method if a floor is ever the target.
- The phone's own mass (~200 g) is negligible on a footbridge. It might not be on a very light timber floor.
- The DG11 values I use are from the 1st edition. There's a 2nd edition (Murray, Allen, Ungar and Davis, 2016) and I haven't checked whether it changes any of these numbers.

## References

- Smith, A.L., Hicks, S.J. and Devine, P.J. (2009). *Design of Floors for Vibration: A New Approach*, SCI P354, revised edition (first published 2007). The Steel Construction Institute, Ascot. Free PDF on steelconstruction.info. Used: Table 3.1, Table 4.1, Table 5.1, Table 5.3, eqs. 4, 22 and 38, sec. 7.2, Appendix C.
- Murray, T.M., Allen, D.E. and Ungar, E.E. (1997, revised 2003). *Floor Vibrations Due to Human Activity*, Steel Design Guide 11. AISC / CISC. Used: eq. 4.1, Table 4.1, Section 2.1, Chapters 3 and 4.
- Sétra (2006). *Footbridges: Assessment of vibrational behaviour of footbridges under pedestrian loading*, technical guide. Sétra / AFGC, Paris. Comfort-class values taken from secondary sources, see above.
- Staacks, S., Hütz, S., Heinke, H. and Stampfer, C. (2018). Advanced tools for smartphone-based experiments: phyphox. *Physics Education* 53(4), 045009. doi:10.1088/1361-6552/aac05e
- Feng, M., Fukuda, Y., Mizuta, M. and Ozer, E. (2015). Citizen sensors for SHM: use of accelerometer data from smartphones. *Sensors* 15(2), 2980-2998. doi:10.3390/s150202980
- Welch, P.D. (1967). The use of fast Fourier transform for the estimation of power spectra: a method based on time averaging over short, modified periodograms. *IEEE Transactions on Audio and Electroacoustics* 15(2), 70-73.
- Chopra, A.K. *Dynamics of Structures*. Pearson. Free vibration and log decrement, half-power bandwidth.

Dev diary of what went wrong is in [notes/errors.md](notes/errors.md).
