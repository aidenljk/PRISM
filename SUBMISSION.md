# Submission notes

Where the two papers stand, what reviewers will ask for, and where they fit. Deadlines move every year: check the
calls for papers before planning.

## What is strong

- Both methods come with proofs of unbiasedness / consistency and with code that reproduces the statements.
- Wavelength reconnection is a small, self-contained idea with a clear win (colour noise behind dispersive
  interfaces) and no bias; it fits any renderer with hero wavelength sampling.
- The adaptive integrator's accumulation scheme (iteration means) and its allocation result (error x cost,
  square-root law, Lagrangian scan with a global-optimality argument) are independent of the application.

## What reviewers will ask for

1. **Standard scenes.** All production results are from one renderer and a voxel world. A port of the two methods
   to PBRT-v4 or Mitsuba 3 with results on public scenes (water pool / swimming pool, glass of water, the
   Bitterli scene collection, the usual caustic test scenes) is the single most valuable addition.
2. **Comparisons.** Reconnection: against plain HWSS collapse (done), against per-wavelength splitting, and against
   spectral gradient sampling. Adaptive: against VCM and UPBP at equal time, against efficiency-aware MIS
   (Grittmann et al. 2022) and EARS (Rath et al. 2022), which adapt per pixel in related ways, and against
   path guiding alone.
3. **Ablations.** Closure test on / off (bias near folds), deferred visibility cost, the splat statistics;
   iteration-mean accumulation against pooled samples; scan against the fixed point; guides on / off.
4. **Error metrics against references**, not only the renderer's own variance estimates (the benchmark harness
   renders references; long references for the game scenes are still to be produced).
5. **Light-side reconnection** (photons through the interface) would complete the first paper's story.

## Venues

| Venue | Fit | Notes |
| --- | --- | --- |
| **JCGT** (Journal of Computer Graphics Techniques) | Both papers | Practical techniques with code, open access, rolling submission, no page pressure. The best first target for the reconnection paper as it stands. |
| **EGSR** (Eurographics Symposium on Rendering; CGF track and symposium track) | Both | The rendering venue for exactly this kind of work; needs items 1-3. Submission usually in spring. |
| **HPG** (High-Performance Graphics) | Adaptive integrator, GPU implementation | Values the GPU engineering (register pressure, launch structure, timings). Spring deadline. |
| **Computer Graphics Forum** (journal submission) | Adaptive integrator, long version | Room for the full analysis and proofs. |
| **Pacific Graphics**, **Computers & Graphics**, **The Visual Computer** | Either | Good fallbacks with shorter review cycles. |
| **SIGGRAPH / SIGGRAPH Asia** technical papers | Either, after items 1-5 | Highest bar; conference-track papers (7 pages) suit the reconnection paper once it has standard-scene results. Talks and posters are a low-risk way to present the work early. |
| **arXiv** (cs.GR) | Both | Post before or at submission for a time stamp; all venues above allow preprints (check the anonymity rules of double-blind tracks first). |

## Suggested plan

1. Post both papers on arXiv with this repository.
2. PRISM (reconnection): add the PBRT-v4 port and public scenes, submit to JCGT (or EGSR if the timing fits).
3. Adaptive integrator: add the comparisons of item 2, submit to EGSR or HPG; keep the long version for CGF.
4. Double-blind venues require removing the author, the repository links and the game's name from the PDF and
   submitting the code as anonymous supplemental material.
