# Field procedure: phone accelerometer test

What you need: one phone with phyphox (free, Android and iOS; Staacks et al. 2018, Physics Education 53(4) 045009), a second person if possible, tape or putty, a tape measure, and something to write on.

1. In phyphox, use "Acceleration with g", not "Linear acceleration". The linear one is a fused virtual sensor with gravity removed by software, and I'd rather filter the raw signal myself.
2. Find midspan (or the middle of the floor bay) and mark it. Take the phone out of its case and lay it screen-up, flat, right on the deck. Tape it down or press it into a blob of putty. A phone sliding around on a smooth surface gives fake spikes.
3. Write down: structure, span, width, deck and beam type if you can see them, date and time, weather and wind, phone model, where exactly the phone is (centreline or offset, distance from the edge).
4. Ambient record: start recording, walk away or stand still off the span, and leave it for at least 5 minutes, 20 if you can. Five minutes is plenty for the frequency, but the half-power damping from it is rough (see README). No one walking on the span if you can manage it.
5. Heel drops: stand about 0.5 m from the phone. Rise onto the balls of your feet and drop onto your heels with your knees locked. Do 5 drops, about 8-10 s apart, and stay completely still between them so the decay can die away. One record for all 5.
6. Jump (optional, only if the structure is clearly fine for it): same as heel drops but a single two-footed jump each time.
7. Walking record (optional, for the comfort check): walk across at a normal pace 3 times, pausing at the end each time. Note your weight and roughly how many steps per second (count steps over 10 s). If the heel drops already gave you f1 and f1/2 sits between about 1.6 and 2.4 Hz, do a second walking record at a pace of f1/2 with a metronome app. That's the resonant case DG11's formula assumes, and a normal pace can miss it completely.
8. After each record, export with the share button as CSV (comma, decimal point if the option is there; the code handles semicolon/decimal comma too). Name files like `bridge_heel_1.csv` and put them in `data/raw/`.
9. On the sheet, note phyphox's reported sample rate and the duration of each record. The script works these out from the time stamps too, which is a useful cross-check.

Then:

    python src/analyse.py --heel data/raw/bridge_heel_1.csv --ambient data/raw/bridge_ambient_1.csv \
        --walk data/raw/bridge_walk_1.csv --structure data/my_structure.json --label bridge_1

`data/my_structure.json` follows the same layout as `data/example_structure.json`. Its numbers will mostly be assumptions, so say so in the report.

Safety: don't do this on a structure open to traffic, or one that's already a concern. Don't jump on anything you wouldn't happily see 20 people walk across.
