# Speaker notes

12-minute talk, 14 slides, about 50 seconds per slide. Times are rough targets.

## Slide 1: 

Hi, we're Nate and Eitan. Our project is about thinning phased arrays with a genetic algorithm. We took a 10 by 10 planar array and a 10 by 10 cylindrical array, turned off some of the elements with a GA, and looked at what that does to the sum beam and the difference beam, both at broadside and while scanning. Everything was done in MATLAB. (About 30 seconds.)

## Slide 2: 

The problem from a phased array point of view: every active element needs its own transmit/receive module and phase shifter, so the number of elements drives cost and power. Thinning means switching some elements off while keeping the same aperture size, so the beamwidth barely changes. The catch is the sidelobes. If you just pick 68 elements at random, the sidelobes go from -13 dB for the full array up to about -10 dB. The question is whether a smart choice of which elements to keep can do better. Our GA layout gets -18 dB with the same 68 elements. And for radar tracking we care about two beams: the sum beam for detection and the difference beam, whose null is used for angle tracking. (About 1 minute.)

## Slide 3: 

Here are the goals. Two arrays: a 10 by 10 planar array with half-wavelength spacing, and a cylinder with 10 rings of 10 elements where only a 4-column sector is active at a time. We compute patterns with a 2D FFT in uv-space and check it against direct summation. Then we run a GA for the sum beam and a separate GA for the difference beam. We hold each layout fixed and scan out to 45 degrees in both principal planes, recording sidelobe level, beamwidth, pointing error, and for the difference beam the null. We compare against the full array, a Chebyshev taper, and random thinning with the same number of elements. (About 1 minute.)

## Slide 4: 

Some quick background. The array factor in uv-space is a sum of complex exponentials. With half-wavelength spacing the pattern repeats every 2 in u and v, which makes it exactly a 2D discrete Fourier transform of the element weights, so MATLAB's fft2 computes it directly. Steering is just a linear phase across the array, which slides the pattern in uv. Thinning means every element is on or off, so a layout is a binary string. Even with symmetry there are about 33 million layouts, so we use a genetic algorithm, which Haupt showed works well for thinning back in 1994. It's the same selection, crossover and mutation loop as our linear thinning homework. For the sum beam all elements are in phase. For the difference beam one half is flipped 180 degrees, which puts a null at boresight for tracking. For the cylinder, the elements point outward, so only a sector facing the beam is useful. (About 1 minute 15 seconds.)

## Slide 5: 

Our pattern engine is the 2D FFT. We put the 10 by 10 weights into a matrix, zero-pad to 512 by 512 so the pattern comes out finely sampled, and take fft2. That gives the array factor over the whole uv square from -1 to 1. The dashed circle is the visible region. To make sure it's right, we compared it against brute-force direct summation at the same points, for broadside and for a beam scanned to theta 30, phi 45. They agree to about 10 to the minus 12 dB, which is just rounding error, and the FFT is about 70 times faster. That speed matters because the GA evaluates thousands of patterns. On the left plot the line is the FFT and the circles are direct summation. On the right is the uniform 10 by 10 pattern, with the -13 dB first sidelobes. (About 1 minute.)

## Slide 6: 

This is the GA loop. Each individual is 25 bits, which is the on/off state of one quadrant. We mirror it to get the full 10 by 10 layout, so every design is symmetric. We take the FFT pattern and the cost is the peak sidelobe level in dB. Then tournament selection, single-point crossover and mutation make the next generation, keeping the two best. We run 150 generations and require at least 60 elements on. We made two versions of the sum-beam cost: design A looks for sidelobes over the whole uv cell, and design B only looks inside the visible circle at broadside. That difference turns out to matter a lot for scanning. We ran three seeds to check consistency. The difference beam uses the same GA with the difference-pattern SLL as the cost. For the cylinder there are only 10 bits, so 1024 possible layouts, which let us check the GA against every layout. (About 1 minute 15 seconds.)

## Slide 7: 

Here are the two arrays. The planar one is a 10 by 10 grid with half-wavelength spacing and isotropic elements. The cylinder, based on the feedback we got, is 10 rings stacked along z with 10 elements around each ring. The radius is 0.8 wavelengths, so the circumference is 5 wavelengths and the elements are half a wavelength apart around the ring. Elements on the back of the cylinder face away from the beam, so only a sector of 4 adjacent columns is active, which is 40 elements covering about 108 degrees. Each element has a cosine pattern pointing outward. To scan in elevation we just use phase. To scan in azimuth we switch to the 4 columns closest to the beam direction and then phase-steer. The picture shows the active sector: blue elements are on, red are turned off by the GA, and the arrow is the beam. (About 1 minute.)

## Slide 8: 

First result, the planar sum beam. On the left are the two GA layouts. Design A turns off 32 elements, mostly at the corners and a few inside, and the GA converged in about 50 generations, with all three seeds ending within a tenth of a dB. The table shows the full array at -13 dB, and design A at -18 dB with only 68 elements, a 5 dB improvement. The gain cost is only 1.7 dB because the aperture stays the same size. Random thinning with the same 68 elements averages -10 dB, so the choice of which elements to keep is what matters. The Chebyshev taper gets -25 dB, but it uses all 100 elements and needs amplitude control on every one, while thinning only needs on/off switches. (About 1 minute.)

## Slide 9: 

This is the most interesting planar result. When we scan, the uv pattern slides over, and because of the half-wavelength spacing it repeats every 2 in u. So sidelobes that were outside the visible circle at broadside move into view as we scan. Design B was only optimized inside the circle at broadside. It's the best at broadside, -18.2 dB, but by 10 degrees of scan it's up to -15.8 dB, because sidelobes it never cared about slide into view. Design A was optimized over the whole cell, so every sidelobe that could ever come into view is already low, and it stays flat at -18 dB all the way to 45 degrees in both planes. The beamwidth grows from about 12 to 17 degrees at 45, which is the usual 1 over cos theta broadening, and the beam points exactly where we steer it. (About 1 minute 15 seconds.)

## Slide 10: 

Next, the difference beam. The left half of the array is flipped 180 degrees, shown in red. One thing we noticed: because the layout is mirrored, both halves always have the same elements, so they cancel perfectly at boresight no matter which elements are on. So the null depth can't be improved by the GA, and instead the GA minimizes the difference-beam sidelobes. The full array has difference sidelobes at -9.4 dB, which is pretty high. The GA layout gets -16 dB with 68 elements, and random layouts average -8.5 dB. In the cut on the right you can see the two main lobes stay almost the same, only 2.4 dB lower than the full array, while the outer sidelobes drop a lot. (About 1 minute.)

## Slide 11: 

When we scan the difference beam, the sidelobes stay at -16 dB out to 35 degrees. At 45 degrees they jump up. That's because the difference lobes are wider than the sum beam, so at 45 degrees the outer edge of one lobe wraps around into view at endfire, kind of like a grating lobe. So the difference beam is good to about 40 degrees. For the null, with perfect phase the null is exact, so the real limit is the phase shifters. The middle plot and the table show the worst null over 0 to 45 degrees: -25 dB with 6-bit phase shifters, -19 with 5-bit, and -13 with 4-bit. The null depth jumps around with angle because the rounding error is different at each angle. We also added random amplitude and phase errors, 0.5 dB and 5 degrees rms, over 100 tries. The median null is -37 dB for the GA array and -38.7 for the full array, so thinning only costs about a dB and a half, because fewer elements average out fewer errors. (About 1 minute 15 seconds.)

## Slide 12: 

Now the cylinder. Because the cylinder problem only has 1024 possible layouts, we could try every one of them and compare to the GA. The GA found the exact best layout for both the sum and the difference beam, which is a nice check that the GA works. The cost here was the worst sidelobe level between broadside and 45 degrees up. The full 4-column sector gets -11 dB sum and -8 dB difference. The GA sum layout keeps 32 of 40 elements and gets -15 dB, and the difference layout keeps 24 and gets -12.7 dB. Random layouts with the same count are much worse. The plots show the GA patterns in azimuth and elevation: the sum beam on top and the difference beam on the bottom, with its null along zero elevation. (About 1 minute.)

## Slide 13: 

Scanning the cylinder. In elevation, which is along the cylinder axis, it's just phase steering, and the GA sum design stays around -15 dB or lower all the way to 45 degrees. The difference beam stays at or below -12.7. In azimuth it's different: we switch which 4 columns are active. The sidelobes are best when the beam points at the center of a sector, at 0 and 36 degrees, and worst at 18 degrees, halfway between, right where the sector switches. There the GA design is at -11.2 dB, still better than the full sector at -9.5. Because the elements have a cosine pattern facing outward, the beam also gets pulled toward the center of the sector, so we see up to 2.7 degrees of pointing error in azimuth and 1.6 in elevation. (About 1 minute.)

## Slide 14: 

To wrap up. GA thinning clearly beats the full array on sidelobes: for the planar array the sum beam goes from -13 to -18 dB and the difference beam from -9.4 to -16 dB, using only 68 of 100 elements. Optimizing over the whole uv cell instead of just the visible region keeps that -18 dB flat across the whole scan range. For the difference beam the null depth is limited by phase-shifter bits, not by thinning. For the cylinder the GA matched the best possible layout, and azimuth scanning is worst halfway between sectors. Limitations: this is array factor only, with no mutual coupling, and we only tried symmetric layouts, one thinning limit and one cylinder size. For the report we'll add the full scan tables, compare a 3-column sector, and discuss the azimuth trade-off. Future work would be HFSS element models with coupling, non-symmetric layouts, and optimizing the cylinder over its whole scan range. Thanks, we're happy to take questions. (About 1 minute 15 seconds.)
