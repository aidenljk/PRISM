# Benchmarks of the production implementation

Headless Java programs that drive the SpectralGI renderer (no game needed). They build their scenes from quads,
render a path-traced reference and then the listed integrators for the same time, and print per-channel means and
noise. Requirements: Windows, an NVIDIA RTX GPU, JDK 21+, and the SpectralGI jar (see its README for the build).
Run them from an empty directory; system properties go before the source file.

```powershell
$jar = "<SpectralGI>\build\libs\spectralgi-0.1.0.jar"
# Adaptive paper, Table 1: room / pool from above / pool under water; PT, BPT, VCM, Adaptive (consistent, unbiased)
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=room' '-Dms=15000' <PRISM>\bench\AdaptiveTest.java
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=pool' '-Dms=15000' <PRISM>\bench\AdaptiveTest.java
java --enable-native-access=ALL-UNNAMED -cp $jar '-Dscene=pool' '-Dunder=true' '-Dms=15000' <PRISM>\bench\AdaptiveTest.java
# Reconnection paper: dispersive pool, path tracing (reference) against Adaptive; SPECTRALGI_RECONNECT=0 switches it off
java --enable-native-access=ALL-UNNAMED -cp $jar '-Ddisp=true' '-Dlist=0,7' '-Dms=20000' <PRISM>\bench\ReconTest.java
```

`results/` holds the outputs the papers quote: `recon_ref.txt` and `adaptive_ref.txt` (the reference programs),
`adaptive_test.txt` and `recon_ab.txt` (the production renderer on an RTX 5060 Laptop GPU).
The game scenes of the reconnection paper (coast, forest lake) are captured worlds and are not part of this
repository; `recon_ab.txt` records their runs.
