# X-band distributed-coupling linac cell: CST resonance analysis

Single-cell model of the X-band distributed-coupling accelerating cell from
Tantawi et al., *Phys. Rev. Accel. Beams* **23**, 092001 (2020), built in
CST Studio Suite 2026 **Learning Edition**, plus a Python tool that turns
exported S11 (Touchstone `.s1p`) files into resonant frequency, loaded Q and a
frequency-vs-radius sensitivity.

> **Status: work in progress.** The f0-vs-b sensitivity is usable. The Q and
> coupling numbers are **not yet trustworthy** because the exported S11 data are
> non-physical (see [Known issues](#known-issues)).

## Target

| Quantity | Paper value |
|---|---|
| Frequency | 11.424 GHz (pi-mode) |
| Iris aperture | 2.6 mm diameter (a = 1.3 mm) |
| Cell pitch | P = lambda/2 = 13.121 mm |
| Q0 = Qext | about 10000 |
| Shunt impedance | 155 MOhm/m |

The paper's optimized cell profile came from a global optimizer and its exact
dimensions are not published. The dimensions here are my estimates for the same
topology, so absolute numbers will differ from the paper.

## Repository layout

```
analyze_s1p.py        analysis script (reads .s1p, fits resonance, writes CSV + plots)
requirements.txt
data/b_sweep/         26 Touchstone files exported from CST, one per radius b
results/b_sweep/      results.csv, f0_vs_b.png, QL_vs_b.png (generated)
```

The CST project file (`Cavity.cst`) is not included.

## Model (CST)

- One vacuum cell inside a PEC background, axis along z.
- Boundaries: z-min and z-max **magnetic** (Ht = 0), which forces the pi-mode
  in a single cell; x and y electric (Et = 0).
- Cell = cylinder of radius `b` with rounded outer corners (`Rc`), thin end
  walls, nose rings protruding into the cell (`nl`, rounded with `rn`) and a
  straight beam tube of radius `a`.
- Coupling: a thin connector (`hc` x `wn`) leaving the corner blend into a
  wider neck (`hz` x `wp`, length `Lp`) with a waveguide port on its end.
- Solver: Frequency Domain, tetrahedral mesh (Learning Edition limit: 20k tets).

Parameters held fixed in the sweep:

| Parameter | Value (mm) | Parameter | Value (mm) |
|---|---|---|---|
| a | 1.3 | hc | 2.036 |
| t | 1.5 | hz | 5.301 |
| Rc | 4.04 | wn | 6.0 |
| rn | 0.79 | wp | 15.22 |
| nl | 1.5 | Lp | 6.0 |
| P | 13.1212 | f0 (target) | 11.424 GHz |

## The sweep

26 CST runs sweep the cavity radius `b` from 8.000 to 8.990 mm; `xs` (where the
connector starts inside the cavity) follows `b` as `xs = b - Rc - 1`. Each run is
exported over 10 to 13 GHz as `Cavity_N.s1p`. `Cavity_13` is missing from the set.

## Usage

```bash
pip install -r requirements.txt
python analyze_s1p.py                       # defaults: data/b_sweep -> results/b_sweep
python analyze_s1p.py path/to/s1p path/to/out
```

For each file the script

1. reads the run's parameters from the `! Parameters = {...}` header line,
2. fits one resonance to the complex S11,
   `S11(f) = S_off + R / (1 + 2j QL (f - f0)/f0)`, giving f0 and QL directly,
3. checks that |S11| <= 1 (required for a passive one-port),
4. only if the data are physical, reports coupling beta and unloaded Q0.

The `.s1p` parameters line is what gives the radius; no separate mapping file is needed.

## Results so far

![f0 vs b](results/b_sweep/f0_vs_b.png)

| Result | Value |
|---|---|
| df0/db | **-1.17 MHz/um** (+/- 0.01), about -f/b as expected for a TM010-type cell |
| b for 11.424 GHz | **about 8.47 mm** (linear estimate, provisional) |
| Loaded Q (fit) | about 6000 to 6600, rising smoothly with b (provisional) |
| Effect of 1 um in b | 1.17 MHz, more than the resonance half-width (about 0.9 MHz) |

The residuals of the linear fit are curved, so interpolate in a narrow range
around the target when retuning.

## Known issues

1. **Non-physical S11.** All 26 files contain |S11| up to 6 to 7 (it must stay
   at or below 1), and far from resonance |S11| is about 0.64 instead of about 1.
   Because of this, beta and Q0 are deliberately left empty, and the Q/coupling
   plots are not produced. Likely cause: the adaptive frequency sweep fitted a
   smooth curve to a resonance only about 2 MHz wide, inventing a spike and a dip
   about 10 MHz apart. A leak through an open boundary is the other candidate.
2. **Dip is not the resonance.** The S11 minimum sits about 10 MHz above the
   fitted pole, which is about 9 um of `b`. Use the fitted f0, not the dip.
3. **Mode not yet confirmed.** Add an E-field monitor at f0 and check for TM010
   (strong Ez in the middle, near zero at the end walls) before trusting b = 8.47 mm.
4. b = 8.47 mm is well below the roughly 10 mm a plain pillbox suggests; the
   nose rings, rounding and connector can explain this, but it should be verified.

## Next steps

- Re-export with discrete (non-adaptive) frequency samples in a narrow window,
  for example 11.414 to 11.434 GHz at 0.5 MHz steps near b = 8.47 mm, and confirm
  |S11| <= 1.
- Check Simulation > Boundaries: no "Open" faces; background PEC, zero spacing.
- Add an E-field monitor and confirm the mode; run a mesh-convergence check
  (f0 should move by less than 0.1 MHz).
- Once S11 is physical: tune the coupling (`hc`, `wn`) to beta of about 1, then
  extract Q0, R/Q and Rs, and compare with the paper's table.

## Reference

A. Tantawi et al., "Design and demonstration of a distributed-coupling linear
accelerator structure," *Phys. Rev. Accel. Beams* **23**, 092001 (2020).
