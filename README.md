# PRISM

Papers, reference implementations and benchmarks for two light transport methods developed in
[SpectralGI](https://github.com/aidenljk/SpectralGI), a spectral path tracer for Minecraft.

| | Paper | Reference code |
| --- | --- | --- |
| **PRISM: Path Reconnection via Inter-Spectral Mapping** (wavelength reconnection) | [`papers/reconnection`](papers/reconnection) ([PDF](papers/reconnection/main.pdf)) | [`reference/recon_ref.cpp`](reference/recon_ref.cpp) |
| **Tile-local adaptive estimator selection** | [`papers/adaptive`](papers/adaptive) ([PDF](papers/adaptive/main.pdf)) | [`reference/adaptive_ref.cpp`](reference/adaptive_ref.cpp) |

**PRISM (wavelength reconnection).** Hero wavelength spectral sampling loses all but one wavelength of a path at a
dispersive refraction. For a camera path whose first scattering vertex lies behind a dispersive interface, the
other wavelengths are reconnected to that vertex through their own refracted paths (Newton's method), weighted by
the balance heuristic over the choice of the hero wavelength and splatted at their own film points. The proof assumes every hero in a family makes
the same choice between reconnection and collapse. The closure test uses a common anchor wavelength near caustic
folds. Finite-precision implementations can disagree, so the mathematical result alone cannot certify a renderer.

The name is the method: a prism separates white light into its wavelengths, each on its own path; PRISM takes the
separated paths of a wavelength packet and maps them back onto one, so that the packet can go on together.

**Adaptive estimator selection.** An offline integrator that gives every 16x16 pixel tile the estimator that
measures best for it (guided path tracing with photon-owned caustics, or a guided bidirectional estimator) and
allocates samples per pixel and light paths by measured variance and cost. At a fixed iteration count, averaging
conditionally unbiased estimates preserves unbiasedness. Photon merging instead uses shrinking kernels and
has finite-sample bias. The paper derives a square-root law and a one-dimensional multiplier search under
its cost model. The renderer defaults to a fixed-point update with hysteresis; the finite scan is optional.

## SpectralGI 0.5.0 measurements

[Five cameras, eight paired seeds per camera](bench/results/v0.5.0) compare wavelength reconnection at 1080p.
All five views took longer per pass. Two had lower estimated full-frame work after accounting for the noise
change. On the lake, the water colour benefited even though the frame as a whole cost more.
The [audit script](bench/check_release.py) checks the numbers with Python's standard library.
The [production harnesses](bench) also run directly against the 0.5.0 JAR.

## December 12 implementation update

Both PDFs retain their original experiments and include a dated addendum. The Adaptive addendum describes
why a shared wavelength sequence can invalidate the conditional-mean argument, camera-beam gathering for
underwater caustics and a cross-surface photon leak found with independent references.
The reconnection addendum separates these results from the air-to-water camera-chain estimator and clarifies
what can be inferred from a dispersion toggle. See the [protocol](bench/reef.md), [paired reef results](bench/results/reef.csv)
and [noon control and references](bench/results/noon.csv). The new reef measurements supersede the first set:
both arms now use the same geometric surface test. Paired differences measure repeatability, not absolute error.
The GPU photo estimator and the in-game frame-time controller have different objectives.

## Layout

- `papers/` LaTeX sources and PDFs. Build with any TeX distribution, e.g. `tectonic papers/reconnection/main.tex`.
- `reference/` two self-contained C++17 programs (no dependencies) that implement the methods on canonical problems
  and check the papers' statements numerically. `sh reference/build.sh`, then `./recon_ref`, `./adaptive_ref`.
- `bench/` the headless Java benchmarks on procedural scenes, the reducer for private water captures
  and `bench/results/` with the outputs the papers quote.
- `SUBMISSION.md` notes on where and how the papers could be submitted.

## Reproducing the numbers

Reference programs (CPU only, a few minutes):

```sh
sh reference/build.sh
./reference/recon_ref dispersion=1 waves=1 spp=1024 ref=8192      # Table 1 of the reconnection paper
./reference/adaptive_ref                                           # Section 6 of the adaptive paper
```

Production benchmarks need a build of SpectralGI (Windows, NVIDIA RTX GPU, JDK 21+; see its README) and its jar;
[`bench/README.md`](bench/README.md) has the commands. The programs build their test scenes procedurally (a room lit
only through a skylight, a pool with sunlit caustics seen from above and from under water, a dispersive pool),
render a path-traced reference and then every integrator for the same time.

## License

Apache License 2.0 (see [`LICENSE`](LICENSE), [`NOTICE`](NOTICE)). The papers' text and figures are covered by the
same license.
