import dev.spectralgi.NativeBridge;
import java.nio.ByteBuffer;
import java.nio.ByteOrder;

/**
 * Wavelength reconnection check (copy of SplitTest: the DispersionTest pool, sunlit floor under wavy water), per
 * channel: the first listed integrator is the reference. PT receives twice the time budget when first.
 * Run from a scratch directory (system properties BEFORE the source file, else they are program arguments and ignored):
 *   java ['-Ddisp=true'] ['-Dunder=true'] ['-Dwalls=true'] ['-Dlist=0,7'] ['-Dms=20000'] ['-DsunElev=3.4'] (degrees;
 *   default ~67) ['-Dmerging=1'] (Adaptive: 1 consistent, 0 unbiased) ['-Dclamp=0'] -cp <jar> ReconTest.java
 * Env SPECTRALGI_RECONNECT=0: no reconnection (collapse at the camera's first refraction); SPECTRALGI_ADAPT_KFORCE=n
 * fixes k (with adaptiveForce), SPECTRALGI_WAVE_SPLIT=0: the old collapse everywhere.
 */
public final class ReconTest {
    static final int W = 160, H = 100;
    static ByteBuffer buffer(int n) { return ByteBuffer.allocateDirect(n).order(ByteOrder.nativeOrder()); }
    static void vertex(ByteBuffer q, float x, float y, float z) { q.putFloat(x).putFloat(y).putFloat(z).putFloat(0).putFloat(0).putInt(0); }
    static void sheet(ByteBuffer q, float x0, float x1, float y, float z0, float z1, int m) {
        vertex(q, x0, y, z0); vertex(q, x0, y, z1); vertex(q, x1, y, z1); vertex(q, x1, y, z0); q.putInt(m);
    }
    static int[] integrators() {
        String[] entries = System.getProperty("list", "0,7").split(",", -1);
        int[] ids = new int[entries.length];
        for (int i = 0; i < entries.length; ++i) {
            ids[i] = Integer.parseInt(entries[i].trim());
            if (ids[i] < 0 || ids[i] > 7) throw new IllegalArgumentException("Integrator ID must be 0..7");
        }
        return ids;
    }
    public static void main(String[] a) throws Exception {
        boolean disp = Boolean.getBoolean("disp"), under = Boolean.getBoolean("under");
        int ms = Integer.parseInt(System.getProperty("ms", "20000"));
        int[] ids = integrators();
        if (ms <= 0) throw new IllegalArgumentException("ms must be positive");
        int seed = Integer.parseInt(System.getProperty("seed", "7"));
        int refSeed = Integer.parseInt(System.getProperty("refSeed", "4789"));
        if (seed < 0 || refSeed < 0 || seed >= (1 << 24) || refSeed >= (1 << 24) || seed == refSeed)
            throw new IllegalArgumentException("Use distinct 24-bit nonnegative seeds");
        float clamp = Float.parseFloat(System.getProperty("clamp", "0"));
        if (!Float.isFinite(clamp)) throw new IllegalArgumentException("clamp must be finite");
        float elev = Float.parseFloat(System.getProperty("sunElev", "-1"));
        if (!Float.isFinite(elev) || (elev != -1 && (elev < 0 || elev > 90)))
            throw new IllegalArgumentException("sunElev must be 0..90 or -1 for the default");
        int merging = Integer.parseInt(System.getProperty("merging", "1"));
        if (merging != 0 && merging != 1) throw new IllegalArgumentException("merging must be 0 or 1");
        System.out.printf(java.util.Locale.ROOT, "ms=%d disp=%s under=%s merging=%d refSeed=%d seed=%d reconnect=%s%n",
                ms, disp, under, merging, refSeed, seed, System.getenv().getOrDefault("SPECTRALGI_RECONNECT", "default"));
        NativeBridge.load();
        try {
            ByteBuffer atlas = buffer(12); atlas.putInt(0x00ffffff).putInt(0xffbbbbbb).putInt(0x60ffffff).flip();
            boolean walls = Boolean.getBoolean("walls");
            ByteBuffer q = buffer(300 + (walls ? 4 * 100 : 0));
            sheet(q, -40, 40, 0, -40, 40, 0);       // pool floor
            sheet(q, -40, 40, 2, -40, 40, 3);       // water surface
            if (walls) {                            // closed pool: light can enter only through the surface
                vertex(q, -40, 0, -40); vertex(q, -40, 2.5f, -40); vertex(q, -40, 2.5f, 40); vertex(q, -40, 0, 40); q.putInt(0);
                vertex(q, 40, 0, 40); vertex(q, 40, 2.5f, 40); vertex(q, 40, 2.5f, -40); vertex(q, 40, 0, -40); q.putInt(0);
                vertex(q, 40, 0, -40); vertex(q, 40, 2.5f, -40); vertex(q, -40, 2.5f, -40); vertex(q, -40, 0, -40); q.putInt(0);
                vertex(q, -40, 0, 40); vertex(q, -40, 2.5f, 40); vertex(q, 40, 2.5f, 40); vertex(q, 40, 0, 40); q.putInt(0);
            }
            q.flip();
            float[] c = new float[32]; c[0] = 0; c[1] = under ? 1.4f : 4f; c[3] = 0; c[4] = -.96f; c[5] = -.28f; c[6] = 1; c[9] = 0; c[10] = -.28f; c[11] = .96f;
            c[12] = .5f; c[13] = (float)W / H; c[14] = .35f; c[15] = .92f; c[16] = .17f; c[17] = 1f; c[18] = 10; c[23] = 100;
            if (elev >= 0) {        // sun from the far side (in front of the camera), elevation in degrees
                double e = Math.toRadians(elev), h = Math.cos(e);
                c[14] = (float)(h * .3); c[15] = (float)Math.sin(e); c[16] = (float)(-h * .954);
            }
            if (under) c[19] = 1;
            NativeBridge.offlineAtlas(3, 1, atlas);
            NativeBridge.offlineSection(0, 0, 0, q, walls ? 6 : 2);
            double[] ref = null;
            String[] names = {"PT", "BRANCHED", "BDPT", "VCM", "PPM", "SPPM", "MLT", "ADAPT"};
            for (int run = 0; run < ids.length; ++run) {
                int id = ids[run];
                float[] s = {0, 3, 1, 1, 0, 8, 0, disp ? 1 : 0, 0, clamp < 0 ? 0 : 1, 0, 0, 1, 0, .012f, .5f, id == 0 ? 0 : clamp, 7, id, .05f, .75f, .3f, 0, under ? 3 : 0, 0, merging};
                s[17] = run == 0 ? refSeed : seed;
                NativeBridge.offlineBegin(W, H, s, c, null, true);
                long t0 = System.nanoTime(); int it = 0;
                long budget = run == 0 && id == 0 ? 2L * ms : ms;
                while ((System.nanoTime() - t0) / 1e6 < budget) { NativeBridge.offlineRender(id == 0 ? 16 : 1, 0, 0, W, H); ++it; }
                double elapsed = (System.nanoTime() - t0) / 1e6;
                double minCount = Double.POSITIVE_INFINITY, maxCount = 0;
                ByteBuffer b = buffer(W * H * 16), sq = buffer(W * H * 16); NativeBridge.offlineRead(b, sq, null, null, null);
                float[] img = new float[W * H * 4], m2 = new float[W * H * 4]; b.asFloatBuffer().get(img); sq.asFloatBuffer().get(m2);
                double[] r = new double[3], e = new double[3]; int n = 0;
                double relativeVariance = 0;
                for (int y = H / 5; y < H - H / 5; y++) for (int x = W / 5; x < W - W / 5; x++, ++n) {
                    int i = 4 * (y * W + x); double cnt = m2[i + 3], w = img[i + 3];
                    if (!(w > 0 && cnt >= 2 && Double.isFinite(w) && Double.isFinite(cnt)))
                        throw new AssertionError(names[id] + ": insufficient samples for variance");
                    minCount = Math.min(minCount, cnt); maxCount = Math.max(maxCount, cnt);
                    double lum = 0, var = 0;
                    for (int k = 0; k < 3; ++k) {
                        double mean = img[i + k] / w; r[k] += mean;
                        if (!Double.isFinite(mean) || !Float.isFinite(m2[i + k]) || m2[i + k] < 0)
                            throw new AssertionError(names[id] + ": invalid image or second moment");
                        double v = Math.max(0, m2[i + k] / cnt - mean * mean) / (cnt - 1);
                        e[k] += v;
                        double yk = k == 0 ? .2126 : k == 1 ? .7152 : .0722; lum += yk * mean; var += yk * v;
                    }
                    relativeVariance += var / Math.max(1e-6, lum * lum);
                }
                for (int k = 0; k < 3; ++k) { r[k] /= n; e[k] = Math.sqrt(e[k]) / n / Math.max(1e-12, r[k]); }
                if (!Double.isFinite(relativeVariance))
                    throw new AssertionError(names[id] + ": invalid variance proxy");
                String comparison = ids.length == 1 ? "standalone" : "reference";
                if (ref == null) {
                    ref = r;
                    for (double v : r) if (ids.length > 1 && v == 0)
                        throw new AssertionError("undefined reference ratio");
                } else {
                    comparison = String.format(java.util.Locale.ROOT, "ratio %.4f %.4f %.4f",
                            r[0] / ref[0], r[1] / ref[1], r[2] / ref[2]);
                }
                System.out.printf(java.util.Locale.ROOT,
                        "%-6s %d launches  %.0f..%.0f moment samples/pixel  %.1f ms  rgb %.5f %.5f %.5f  %s  rel.SE proxy %.4f %.4f %.4f  pixel rel.var proxy %.6g%n",
                        names[id], it, minCount, maxCount, elapsed, r[0], r[1], r[2], comparison, e[0], e[1], e[2], relativeVariance / n);
                if (id == 7) System.out.println("  " + NativeBridge.offlineAdaptive());
            }
        } finally { NativeBridge.offlineClose(); NativeBridge.close(); }
    }
}
