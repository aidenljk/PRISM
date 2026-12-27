# When does reconnection pay for itself?

The same camera can give opposite answers for the frame and for the water. In the lake view, enabling reconnection increased the estimated work for the full frame by 14.5% and reduced it for water colour by 58.7%.

Each entry is **on divided by off**. T is median GPU time for a fixed number of passes. V estimates the ratio of weighted sample variances across seeds. Work is T × V, so values below 1 favour reconnection under an inverse-sample-count noise model. The last column refits both factors eight times, omitting a different matched pair each time.

| Camera | T | V, frame | Work, frame | Work, water | Work, water colour | Frame work after dropping a pair |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Coast | 1.636 | 0.0307 | 0.0502 | 0.0492 | 0.0321 | 0.0307–0.1846 |
| Ramp | 1.456 | 0.7087 | 1.0318 | 1.0278 | 1.0391 | 0.9774–1.1476 |
| Lake | 1.164 | 0.9837 | 1.1447 | 0.7758 | 0.4128 | 1.1228–1.1541 |
| Open sea | 1.261 | 1.0112 | 1.2755 | 1.2717 | 1.1483 | 1.2674–1.2827 |
| Oblique | 1.281 | 0.5544 | 0.7100 | 0.6728 | 0.6388 | 0.6889–0.7626 |

- On the coast, one bright pixel contributed about 71% of the measured improvement. Removing that pair changes frame work to 0.185.
- The ramp changes direction when a single pair is removed. In the oblique view uniform pixel weights change the frame estimate to 1.124.
- These are five camera positions with eight paired seeds each. The estimates describe this workload. They cannot certify unbiasedness, predict an exact wall-clock speedup, or measure the live RGB renderer.

## Conditions

[SpectralGI v0.5.0](https://github.com/aidenljk/SpectralGI/releases/tag/v0.5.0), RTX 5060 Laptop GPU, 1920 × 1080, 24 passes of one sample, water dispersion enabled, Adaptive forced to path tracing. Both settings incur full-frame cost. The RGB metric combines signed linear channel variances with weights (0.2126, 0.7152, 0.0722). Each 4 × 4 cell uses a weight of 1 / (max(Y, 0) + 0.04)² from the mean luminance of two independent 480 × 270 anchor films. This gives dark areas more weight. All pairs are retained. The [photographs and interpretation](https://spectralgi.logicneko.com/wiki/reconnection/) include matched crops.

## Check the arithmetic

Run this command from the repository root with Python 3.9 or later, using the standard library.

~~~sh
python -I -B bench/check_release.py
~~~

- [measurements.json](measurements.json) is the [published summary](https://spectralgi.logicneko.com/img/prism/measurements.json) with JAR digest, seed list, work estimates, paired bootstrap intervals and crop coordinates.
- [moments.csv](moments.csv) records the two weighted RGB variance estimates per region from the release audit. [pairs.csv](pairs.csv) contains per-seed GPU times and the corresponding leave-one-pair-out variance ratios.
- The checker recomputes time ratios from those timings, frame and water RGB variance ratios from the two moments, work for all three metrics, and paired deletion ranges. It uses the recorded water colour variance ratio. It cannot reconstruct per-pixel samples, validate the original masks or rerun the bootstrap. The captures, anchor films and signed images are outside this repository.

The [synthetic pool harness](../../README.md) uses a different scene and an internal moment-based noise proxy. Use it to check the implementation separately.
