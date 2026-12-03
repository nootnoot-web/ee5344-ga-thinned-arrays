# EE 5344 Project: GA Thinning of Planar and Cylindrical Arrays

Nate Berihe and Eitan Shafran | EE 5344 Phased Array Antennas | Cal Poly | Fall 2026

MATLAB code that thins a 10x10 planar array and a 10x10 cylindrical array with a genetic algorithm, for both a sum beam (low sidelobes) and a difference beam (null for tracking), then scans each design and records how it performs.

## Start here

- `presentation/`: the 14-slide deck (`.pptx` and `.pdf`) and `speaker-notes.md` for the 12-minute talk
- `results/`: all numbers (`results_p1.txt` to `results_p4.txt`) and figures (`results/figures/`)
- `matlab/`: the code
- `docs/`: the final report goes here (due after the presentation)

Presentation: slides are due **Monday, Dec 7, 2026 at 10 AM**. We present that day in 20-112, 1-4 PM. The talk is 12 minutes with at most 15 slides, plus 3 minutes of Q&A.

## How to run

Open MATLAB, then run:

```matlab
run('matlab/run_all.m')
```

It takes about 4 minutes (tested on R2023b). It only needs base MATLAB plus `chebwin` from the Signal Processing Toolbox for the Chebyshev comparison. The GA is our own simple version (same idea as the linear thinning HW), so the Global Optimization Toolbox is not needed. Every run uses fixed random seeds, so it gives the same numbers each time.

Figures go in `results/figures/` and the numbers in `results/results_p*.txt`.

## Code

| File | What it does |
|---|---|
| `p1_fft_pattern.m` | 2D FFT array factor in uv-space, checked against direct summation |
| `p2_planar_sum.m` | GA thinning of the planar array for the lowest sum-beam SLL, then the scan study |
| `p3_planar_diff.m` | GA thinning of the planar array for the difference beam, then scan, null depth with phase shifter bits and random errors |
| `p4_cylinder.m` | 10 rings x 10 elements cylinder with a 4-column active sector, sum and difference GA, elevation and azimuth scan |
| `af_fft.m` | uv pattern from a zero-padded `fft2` of the element weights |
| `sll_sum.m`, `sll_diff.m` | peak sidelobe level of a sum or difference pattern |
| `ga_thin.m` | binary GA (tournament selection, single-point crossover, mutation, 2 elites) |
| `quad_full.m` | turns one quadrant of on/off bits into the full mirrored layout |
| `hpbw.m` | half power beamwidth of a cut |
| `run_all.m` | runs parts 1 to 4 |

## Setup

- Planar array: isotropic elements, lambda/2 spacing in x and y.
- The GA picks the on/off state of one quadrant (25 bits for the planar array) and mirrors it, so the layout is always symmetric. At least 60 of the 100 elements stay on. 40 layouts per generation, 150 generations, 3 seeds.
- The pattern inside the GA is computed with the 2D FFT (256x256 points over the full uv cell).
- Cylinder: 10 rings along z with 10 elements on each ring, radius 0.796 lambda so the elements are lambda/2 apart around the ring and along the axis. Only a sector of 4 adjacent columns (40 elements) is on at a time. Each element has a cos pattern pointing out of the cylinder and nothing behind it. Azimuth scanning switches to the 4 columns closest to the beam, then phase steers.
- Difference beam: 180 degree flip between the two halves. Because the layout is mirrored, the halves cancel exactly at the null for any layout. So the GA minimizes the difference beam sidelobes, and null depth is checked afterward with quantized phase shifters and random amplitude/phase errors.
- Benchmarks: full uniform array, Chebyshev taper (planar sum), and random thinning with the same number of elements on.

## Main results

| | Full array | GA thinned | Random thinning, same # on |
|---|---|---|---|
| Planar sum SLL | -13.0 dB | **-18.0 dB** (68 on) | -10.1 dB avg |
| Planar difference SLL | -9.4 dB | **-16.0 dB** (68 on) | -8.5 dB avg |
| Cylinder sum SLL, worst of 0 and 45 deg up | -11.1 dB | **-15.0 dB** (32 of 40 on) | -9.1 dB avg |
| Cylinder difference SLL, worst of 0 and 45 deg up | -8.1 dB | **-12.7 dB** (24 of 40 on) | -5.1 dB avg |

- FFT and direct summation agree to about 1e-12 dB, and the FFT is about 70 times faster.
- Planar sum: the GA was run on the whole uv cell (-1 to 1 in u and v), not just the visible circle. Scanning only shifts the pattern in uv, so the -18 dB SLL holds at every scan angle out to 45 degrees in both planes. A version optimized on the visible circle only starts at -18.2 dB but rises to -15.8 dB once it scans. Beamwidth grows from 12.1 to 17.3 degrees at 45 degrees, with no pointing error.
- Planar difference: -16 dB SLL out to 35 degrees of scan. At 45 degrees the difference lobes are wide enough that the edge of one lobe wraps into view at endfire, so the difference beam is limited to about 40 degrees.
- Null depth: exact with ideal phase. Worst case over 0-45 degrees is -24.8 dB with 6 bit, -19.3 dB with 5 bit and -13.0 dB with 4 bit phase shifters. With 0.5 dB / 5 degree rms random errors the median null is -37.2 dB for the GA array and -38.7 dB for the full array, so thinning costs about 1.5 dB of null depth.
- Cylinder: with only 1024 possible layouts, every layout was also checked. The GA found the true best one for both beams. In elevation the sum SLL stays near -15 dB or lower out to 45 degrees. In azimuth the SLL is best at the sector centers and worst (-11.2 dB, vs -9.5 dB for the full sector) at 18 degrees, halfway between them, where the sector switches. The element patterns pull the beam toward the sector center, giving up to 2.7 degrees of azimuth pointing error.

## Why it is set up this way

- **Cylinder as 10 rings x 10 elements with a 3-4 column active sector.** This is what Prof. Nayeri asked about in the proposal feedback. A ring that wraps all the way around is what makes the array conformal, and only the elements facing the beam can radiate toward it.
- **Element patterns on the cylinder.** On a full cylinder, half the elements face away from any given direction. With isotropic elements that effect disappears, so a cos element pattern is used for the cylinder (the planar array stays isotropic).
- **The FFT is used for the pattern inside the GA.** That was item 2 of the feedback.
- **No element failure study.** The feedback said element failure assessment is complex and time is better spent on the performance of the optimal configurations. The scan study and null depth checks are where that time went.
- **Simple custom GA.** It runs on any MATLAB with no extra toolboxes and is the same algorithm as the linear thinning HW, so it is easy to explain in the presentation.

## Limitations

- Array factor only (no mutual coupling, polarization or real element models).
- One thinning limit (at least 60 of 100) and one cylinder radius.
- The layouts are forced to be symmetric, so the GA searches a smaller space than all possible layouts.
