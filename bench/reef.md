# Water-camera tests

These timings are for a development build of SpectralGI and its recorded reef, not a comparison of GPUs.
The camera starts inside water and looks up towards a sunlit free surface. The capture is
`data/scenes/promo3/reef.sgscene` in the original workspace. It contains game textures and is not distributed.
A different capture tests the same hypotheses but cannot reproduce these numbers. The CSV is the numerical record.
Snapshot SHA-256: `77ddf978c2ec74bdad8e8835833f7b914253ac3010578a9e10340388938b9a2b`.

## Protocol

Use a Windows GPU build of SpectralGI containing the `onMergeDisk` correction. Run each row below in a **separate empty working directory**.
Point the class path at the built jar, and use absolute paths for the test source, job and snapshot. The defaults are
480 × 270, 22 seconds per seed, water dispersion off, seeds 7, 1009, 42 and 4093. Keep the same snapshot for all runs.

```powershell
$env:SPECTRALGI_PTC_OFF = "0"
java --enable-native-access=ALL-UNNAMED -cp $jar "-Dseconds=22" "-Ddisp=false" "-Dseeds=7,1009,42,4093" "$repo/tests/ReefBench.java" "$repo/tools/promo/jobs/underwater.job" $scene
```

| Directory | PTC_OFF | Seconds per seed | Water dispersion | Seeds |
| --- | ---: | ---: | --- | --- |
| beam | 0 | 22 | false | 7,1009,42,4093 |
| control | 16 | 22 | false | 7,1009,42,4093 |
| control-disp | 16 | 18 | true | 7,1009 |
| beam-disp | 0 | 18 | true | 7,1009 |

Changing the environment requires a new JVM. Do not override the light scale, kernel scale or camera sample cap.
All jobs use the GPU, strict transport, volumes, Adaptive with merging, a 1.5-pixel filter, initial surface radius
0.05 and alpha 0.75. Use the linear raw beauty images before denoising or display mapping. The time limit counts
rendering after initialization, and may run over by one iteration. A control disables the beam and its budget/radius
policy, retaining the shared grid and surface-plane corrections. This measures the combined change. It does not isolate the beam.

Run `python bench/reef.py <parent-of-the-four-directories> --output reef.csv` with NumPy to recompute
[reef.csv](results/reef.csv). The EXR reader is specific to SpectralGI's uncompressed FLOAT BGR scanlines.
The archived runs identify seeds by directory; for new runs the reducer also checks `seed` in `render.txt`.
Keep the arm names and environment settings together: the EXR does not encode the beam switch.
For each pair A, B, set Y to the luminance of their average. Each pixel contributes
`0.5 * dot((A-B)^2, [0.2126,0.7152,0.0722]) / (Y^2 + (0.02 * mean(Y))^2)`.
Mean, median and 99th percentile are over all pixels. The twelve regional means are linear Y on a 4 by 3 grid in
row-major order. Cross-check each pair with `java <repo>/tests/TwinExr.java 480 270 7.exr 1009.exr`.

This measures repeatability at fixed time. Shared kernel bias cannot be detected by differencing seeds. The
view and the first seed pair were used during tuning. More scenes, held-out cameras, a converged independent
reference and multiple runs per setting are necessary for a general efficiency claim. The free-standing
`python bench/beam_check.py` tests coverage and inclusion probabilities, independently of timing and scene assets.

## Independent reference and surface leak

A second private snapshot, `underwater-noon.sgscene` (SHA-256
`5cf845c90414c2366e373e040fda1bb9545a083792a4506f9facecb3de6469b6`), looks across submerged steps.
It was not used to select the beam budget, but **was** used to diagnose the surface kernel. Repeat the two
dispersion-off `ReefBench` arms with `-Dseeds=23,2017` and 22 seconds per seed. The optional `legacy-beam`
row uses the previous distance-only surface test (SpectralGI `87211a6`) with the beam enabled. Do not treat
it as the control for the beam. A programmatic plane test that needs no game assets is in
[`tests/native/probe.cpp`](https://github.com/aidenljk/SpectralGI/blob/main/tests/native/probe.cpp).

Use the same job, snapshot, resolution and filter for independent PT and bidirectional references. Run from
a fresh parent directory containing `beam` and `control` as above; set `$scene` to the noon snapshot.

```powershell
$env:SPECTRALGI_PTC_OFF = "0"
foreach ($run in "PATH:5549:60","PATH:8513:60","PATH:16271:120","BDPT:3593:90") {
    $method, $seed, $seconds = $run.Split(':')
    $folder = $method.ToLowerInvariant() + "-" + $seed
    New-Item -ItemType Directory -Path $folder -ErrorAction Stop | Out-Null
    Push-Location $folder
    try {
        java --enable-native-access=ALL-UNNAMED -cp $jar "-Djob=$repo/tools/promo/jobs/underwater.job" "-Dscene=$scene" "-Dw=480" "-Dh=270" "-Djobs=${method}:$seconds" "-Dset=mode=MANUAL;seed=$seed;manifold=false;volumes=true;waterDispersion=false" "$repo/tests/SceneCompare.java"
        if ($LASTEXITCODE) { throw "Failed $run" }
    } finally { Pop-Location }
}
python "$prism/bench/reef.py" . --noon --output noon.csv
```

In [noon.csv](results/noon.csv), `passes_a` is samples per pixel for PATH and iterations otherwise.
The three PT estimates are weighted by their actual sample counts (9595, 9612, 17987), not by elapsed
seconds. The BDPT run stays separate. The erroneous surface test let sunlight on a horizontal tread
contribute to a vertical riser. In region 7 (zero-based), the legacy mean was 2.07650, the corrected
beam mean 0.44967 and pooled PT 0.44541. The full-frame means were 0.88115, 0.57702 and 0.579575.
The independent BDPT mean was 0.58228. Noisy references and finite-radius bias limit the interpretation.
