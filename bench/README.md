# Benchmarks of the production implementation

Headless Java programs that drive the SpectralGI renderer (no game needed). They build their scenes from quads,
render a reference and the requested candidates, then report per-channel means and noise diagnostics.
The [v0.5.0 measurements](results/v0.5.0) cover separate captured scenes and include a CPU audit script. Requirements: Windows, an NVIDIA RTX GPU, JDK 21+, and the SpectralGI jar (see its README for the build).
Run them from an empty directory; set both paths to absolute paths. System properties go before the source file.

```powershell
$jar = "D:\src\SpectralGI\build\libs\spectralgi-0.5.0.jar"
$prism = "D:\src\PRISM"
# Adaptive paper, Table 1: room / pool from above / pool under water; PT, BPT, VCM, Adaptive (consistent, unbiased)
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=room' '-Dms=15000' "$prism\bench\AdaptiveTest.java"
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=pool' '-Dms=15000' "$prism\bench\AdaptiveTest.java"
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=pool' '-Dunder=true' '-Dms=15000' "$prism\bench\AdaptiveTest.java"
# Reconnection paper: dispersive pool, path tracing (reference) against Adaptive; SPECTRALGI_RECONNECT=0 switches it off
java --enable-native-access=ALL-UNNAMED -cp $jar '-Ddisp=true' '-Dlist=0,7' '-Dms=20000' "$prism\bench\ReconTest.java"
```

## Reading ReconTest

The default list is PT followed by Adaptive (0,7). The first integrator uses the reference seed (4789).
When PT is first it receives twice the requested time. Candidates share a distinct seed (7). Use
"-DrefSeed=4789" and "-Dseed=7" to control these. The seeds must be different and fit in 24 bits.
A single integrator prints standalone statistics. A second PT entry allows an independent PT comparison.

The loop checks wall time between launches. The last launch can overshoot. The output distinguishes
launches from the range of second-moment counts over the central crop. In Adaptive, measurement
launches can be absent from the image. The per-channel relative standard error proxy assumes independent
pixels. The relative pixel variance proxy uses a weighted sum of the channel estimates divided by squared
luminance with a floor of 1e-6. It omits channel covariance and does not measure error against a reference
image. Compare independent seeds and both reconnection settings before drawing conclusions.

## Historical results

`results/` holds the outputs the papers quote: `recon_ref.txt` and `adaptive_ref.txt` (the reference programs),
`adaptive_test.txt` and `recon_ab.txt` (the production renderer on an RTX 5060 Laptop GPU).
Those tables describe the original build. The current harness uses independent PT reference seeds and rejects
insufficient or non-finite samples. `-DrefBatches=30000` fixes AdaptiveTest's PT reference at 120000 samples per
pixel instead of using a time limit. For Adaptive, `it` counts launches of the host iteration loop, including
measurements. Use `image iterations` on the next line for the count that actually entered the image.
For the two implementation notes see the [water protocol](reef.md).
The game scenes of the reconnection paper (coast, forest lake) are captured worlds and are not part of this
repository; `recon_ab.txt` records their runs.
