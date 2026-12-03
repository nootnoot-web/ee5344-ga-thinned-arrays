# Comparison with the first version

This compares the first version of the project (repo `Eitan03-afk/ee5344-sparse-nonplanar-array-ga`) with this one, and explains why this version is set up the way it is. Numbers for the first version come from its `docs/report.md`. Numbers for this version come from `results/`.

## Summary

| Item | First version | This version | Why it changed |
|---|---|---|---|
| Cylinder | 10x10 panel bent around R = 3 lambda, 86 deg of arc, all 100 elements on | 10 rings x 10 elements per ring (R = 0.80 lambda, full circle), 4-column active sector of 40 elements | The proposal feedback asked if 10x10 meant 10 rings x 10 elements and suggested a 3-4 element active sector |
| Cylinder elements | Isotropic | cos pattern pointing out of the cylinder | On a full cylinder half the elements face away from the beam. Isotropic elements hide that |
| Pattern computation | 2D FFT written, but only used in tests. GA and all results use direct summation | 2D FFT used inside the GA and for all planar results, checked against direct summation | Item 2 of the feedback: 2D FFT for pattern computation in uv-space |
| Element failures | Studied (5% random failures), plus position quantization, frequency squint and amplitude/phase errors | Not studied | Feedback said element failure assessment is complex and time is better spent on the optimal configurations |
| Sum beam cost | Peak SLL in the visible region at broadside, with a beamwidth limit | Peak SLL over the whole uv cell | Keeps the SLL low while scanning (see results) |
| Difference beam cost | Null error with 16 random error sets + 0.25 x SLL - slope | Difference beam SLL | Mirrored layouts make the ideal null exact for any layout, so the GA works on sidelobes. Null depth is checked after |
| Active elements | Exactly 60 of 100 | At least 60 of 100 (GA picked 68) | Lets the GA trade element count for SLL |
| GA | MathWorks `ga` with custom operators (needs Global Optimization + Optimization Toolbox) | Simple custom GA, same as the linear thinning HW | Runs on any MATLAB and is easy to explain |
| MATLAB version | R2024b + 2 extra toolboxes | Tested on R2023b, base MATLAB + `chebwin` | Runs on our machines |
| Code size | About 2,000 lines, package folders, JSON/CSV exports, SHA-256 hashes, Python cross-checks | About 600 lines of plain scripts | Easier to read, explain in Q&A, and present |

## Differences from the feedback

1. **Cylinder geometry.** The feedback asked: "For the cylindrical array, when you say 10 by 10. Does this mean 10 rings and 10 elements on each ring? Also, what is the active sector? 3 to 4 elements on the ring is potentially a good option." The first version uses a 3 lambda radius panel that covers only 86 deg of arc and keeps all 100 elements on. It only bulges about 0.8 lambda, so it behaves close to a flat array. This version uses 10 rings of 10 elements around the full cylinder with a 4-column sector, as suggested.
2. **Element failures.** The feedback said element failure assessment is complex and to focus on the performance of the optimal configuration. The first version still includes failures and three other robustness studies.
3. **2D FFT.** The feedback asked for code that does a 2D FFT for pattern computation in uv-space. In the first version the FFT function only appears in the tests. In this version the FFT computes every planar pattern, including inside the GA.
4. **Element patterns.** Lecture 15 (conformal arrays) uses element patterns that point out of the surface. The first version uses isotropic elements on the cylinder, and its report notes strong back radiation as a limitation.

## Results in the first version that would draw questions

- **Difference beam GA is worse than the full array.** Planar difference SLL (xz split) is -7.8 dB for the GA vs -9.4 dB for the full array. Cylinder is -5.4 dB vs -9.2 dB. Its report also says the GA null depth under errors is not better than the full array. The cost weights sidelobes by only 0.25, so the GA mostly ignored them. In this version the GA difference SLL is -16.0 dB vs -9.4 dB for the full array.
- **Sum beam falls apart while scanning.** The planar GA sum beam goes from -16.4 dB at broadside to -8.6 dB at a 45 deg scan, because only the visible region at broadside was optimized. Scanning moves sidelobes from outside the visible circle into view. This version optimizes the whole uv cell and stays at -18.0 dB through +/-45 deg in both planes. (The first version uses exactly 60 elements and this one uses 68, so broadside numbers are not a one-to-one comparison. The scan behavior is the main difference.)
- **Cylinder difference beam while scanning.** Worst scanned difference SLL is -2.3 dB (xz plane).
- **Taper baseline.** The main table lists the Hamming taper at -6.3 dB PSL, worse than the uniform array. That comes from measuring every design with the uniform array's main beam width. The taper's real sidelobes are about -36 dB (listed separately in its `cut_metrics.csv`). The main table makes the taper look broken.

## Practical issues in the first version

- Needs MATLAB R2024b plus Optimization Toolbox and Global Optimization Toolbox. Our machine has R2023b.
- The code is dense and hard to follow (package namespace, one-line functions, JSON/SHA-256 provenance, Python checks). It would be hard to explain line by line in Q&A.
- The report and README have lines that should not be in a submission, for example "No course submission has been made", notes about MATLAB execution evidence, and a note about approving a Windows administrator prompt.

## What the first version got right (and this version kept or agrees with)

- It found the same null problem: with mirrored halves the ideal difference null is exact for any layout, so the ideal null cannot be optimized. Both versions handle this.
- It ran 3 GA seeds and compared against random layouts with the same element count. This version does both too.
- Its null depth under amplitude/phase errors matches this version: the thinned array is about 1.5 dB worse than the full array (first version -37.7 vs -39.3 dB, this version -37.2 vs -38.7 dB). This version added that check after seeing it in the first version, since it is in the approved proposal.
- Its presentation logistics are correct: slides due Monday Dec 7 at 10 AM, present in 20-112, 1-4 PM, 12 minutes and at most 15 slides.

## Results of this version

| | Full array | GA thinned | Random thinning, same # on |
|---|---|---|---|
| Planar sum SLL | -13.0 dB | -18.0 dB (68 on) | -10.1 dB avg |
| Planar difference SLL | -9.4 dB | -16.0 dB (68 on) | -8.5 dB avg |
| Cylinder sum SLL, worst of 0 and 45 deg up | -11.1 dB | -15.0 dB (32 of 40 on) | -9.1 dB avg |
| Cylinder difference SLL, worst of 0 and 45 deg up | -8.1 dB | -12.7 dB (24 of 40 on) | -5.1 dB avg |

- Planar sum SLL stays at -18.0 dB from 0 to 45 deg scan in both planes.
- Planar difference SLL holds -16 dB to 35 deg. At 45 deg one lobe wraps into view at endfire, so the difference beam is limited to about 40 deg.
- Worst null over 0-45 deg: -24.8 dB (6 bit), -19.3 dB (5 bit), -13.0 dB (4 bit) phase shifters.
- Cylinder: the GA found the best of all 1024 possible layouts for both beams. Azimuth SLL is worst (-11.2 dB) at 18 deg, where the active sector switches.
