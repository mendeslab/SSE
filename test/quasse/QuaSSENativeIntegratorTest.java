package quasse;

import SSE.QuaSSENativeIntegrator;
import SSE.SSEUtils;
import SSE.fft.FftwFFT;
import org.junit.Test;
import java.util.Random;
import static org.junit.Assert.*;

public class QuaSSENativeIntegratorTest {
    // Model likelihoods can hide stale segment values: change dt with rates held fixed on one owner.
    // Explicit half-T/X/half-T composition checks Strang ordering beyond likelihood references.
    // Compare full arrays and one-step calls; revisit Java equivalence when the algorithms diverge.
    @Test
    public void matchesJavaSegments() {
        Random random = new Random(128);
        for (int size : new int[]{32, 128}) for (int dims : new int[]{1, 2, 3}) {
            try (FftwFFT fft = new FftwFFT(size);
                 QuaSSENativeIntegrator nativeT = new QuaSSENativeIntegrator(size, dims)) {
                for (int steps : new int[]{0, 1, 2, 7}) {
                    int left = steps % 3, right = 3 - left, useful = size - 4;
                    double[] birth = new double[useful], death = new double[useful];
                    double[] kernel = new double[2 * size], spectrum = new double[2 * size];
                    kernel[0] = .7;
                    kernel[2] = .2;
                    kernel[2 * size - 2] = .1;
                    fft.forward(kernel, spectrum);
                    double[][] initial = new double[dims][2 * size];
                    for (int i = 0; i < useful; ++i) {
                        birth[i] = .15 + .1 * random.nextDouble();
                        death[i] = .01 + .05 * random.nextDouble();
                    }
                    for (int d = 0; d < dims; ++d) {
                        for (int i = 0; i < 2 * size; i += 2)
                            initial[d][i] = random.nextDouble() - (d == 0 ? 0 : .2);
                    }
                    double[] savedBirth = birth.clone(), savedDeath = death.clone(), savedKernel = spectrum.clone();
                    for (double dt : new double[]{.005, .02}) for (double psi : new double[]{0, .07, .01}) {
                        double[][] expected = new double[dims][], actual = new double[dims][], singleSteps = new double[dims][];
                        for (int d = 0; d < dims; ++d) {
                            expected[d] = initial[d].clone();
                            actual[d] = initial[d].clone();
                            singleSteps[d] = initial[d].clone();
                        }
                        double[][] scratch = new double[dims][2 * size], transformed = new double[dims][2 * size];
                        nativeT.integrateSegment(actual, birth, death, spectrum, psi, dt, steps, left, right);
                        for (int step = 0; step < steps; ++step) {
                            SSEUtils.propagateEandDinTQuaSSEInPlaceSSTJavaFftService(
                                    expected, scratch, birth, death, psi, dt / 2, useful, dims - 1);
                            SSEUtils.propagateEandDinXQuaSSE(expected, transformed, spectrum, scratch,
                                    size, left, right, 1, dims - 1, fft);
                            SSEUtils.propagateEandDinTQuaSSEInPlaceSSTJavaFftService(
                                    expected, scratch, birth, death, psi, dt / 2, useful, dims - 1);
                            nativeT.integrateSegment(singleSteps, birth, death, spectrum, psi, dt, 1, left, right);
                        }
                        for (int d = 0; d < dims; ++d) {
                            assertArrayEquals(expected[d], actual[d], steps == 0 ? 0 : 1e-12);
                            // Combined reaction halves differ only by floating-point rounding.
                            assertArrayEquals(singleSteps[d], actual[d], steps == 0 ? 0 : 1e-12);
                        }
                    }
                    assertArrayEquals(savedBirth, birth, 0);
                    assertArrayEquals(savedDeath, death, 0);
                    assertArrayEquals(savedKernel, spectrum, 0);
                }
            }
        }
    }

    // Likelihood normalization can hide leakage from E into tiny D. With zero reaction rates,
    // direct convolution supplies a scale-sensitive reference for the real segment calculation.
    @Test
    public void preservesDAtItsOwnScale() {
        int size = 64, left = 2, right = 1, useful = size - left - right - 1, steps = 10;
        double[] kernel = new double[2 * size], spectrum = new double[2 * size], rates = new double[useful];
        double[] weights = {0.05, 0.15, 0.45, 0.35};
        for (int offset = -left; offset <= right; ++offset)
            kernel[2 * Math.floorMod(offset, size)] = weights[offset + left];

        try (FftwFFT fft = new FftwFFT(size); QuaSSENativeIntegrator owner = new QuaSSENativeIntegrator(size, 2)) {
            fft.forward(kernel, spectrum);
            for (double scale : new double[]{1, 1e-24, 0}) {
                double[][] rows = new double[2][2 * size];
                double[] expected = new double[size];
                for (int i = 0; i < useful; ++i) {
                    rows[0][2 * i] = .5 + .2 * Math.sin(i);
                    rows[1][2 * i] = expected[i] = scale / (1 + Math.abs(i - size / 2));
                }
                for (int step = 0; step < steps; ++step) {
                    double[] next = expected.clone();
                    for (int i = right; i < useful - left; ++i) {
                        next[i] = 0;
                        for (int offset = -left; offset <= right; ++offset)
                            next[i] += weights[offset + left] * expected[i - offset];
                    }
                    expected = next;
                }
                owner.integrateSegment(rows, rates, rates, spectrum, 0, .01, steps, left, right);
                double peak = java.util.Arrays.stream(expected).max().getAsDouble();
                for (int i = 0; i < size; ++i) assertEquals(expected[i], rows[1][2 * i], 1e-12 * peak);
            }
        }
    }

    // Full likelihoods can hide range-end errors: include absent flanks and a one-bin interior.
    // Compare all components and repeated inputs; revisit when native X's numerical contract changes.
    @Test
    public void matchesJavaX() {
        Random random = new Random(127);
        for (int size : new int[]{32, 128}) {
            try (FftwFFT fft = new FftwFFT(size);
                 QuaSSENativeIntegrator nativeX = new QuaSSENativeIntegrator(size, 3)) {
                for (int[] flanks : new int[][]{{0, 0}, {0, 3}, {3, 0}, {1, 2}, {2, 1},
                        {size / 2 - 1, 0}, {0, size / 2 - 1}}) {
                    double[][] javaValues = new double[3][2 * size];
                    double[][] nativeValues = new double[3][];
                    for (int d = 0; d < 3; ++d) {
                        for (int i = 0; i < 2 * size; ++i) javaValues[d][i] = random.nextDouble() - 0.4;
                        nativeValues[d] = javaValues[d].clone();
                    }
                    double[] kernel = new double[2 * size];
                    for (int i = 0; i < kernel.length; ++i) kernel[i] = random.nextDouble();
                    double[] savedKernel = kernel.clone();
                    int left = flanks[0], right = flanks[1];
                    SSEUtils.propagateEandDinXQuaSSE(javaValues, new double[3][2 * size], kernel,
                            new double[3][2 * size], size, left, right, 1, 2, fft);
                    nativeX.propagateX(nativeValues, kernel, left, right);
                    for (int d = 0; d < 3; ++d) assertArrayEquals(javaValues[d], nativeValues[d], 1e-12);
                    assertArrayEquals(savedKernel, kernel, 0);
                }
            }
        }
    }

    // In a pure-extinction bin even the half-step multiplier exp(-1000) rounds to zero.
    // Identity transport isolates that bin from its zero-rate neighbor in the native segment.
    @Test
    public void allowsExtinctionMultiplierToUnderflow() {
        int size = 4;
        double[] birth = {0, 0, 0}, death = {2000, 0, 0};
        double[] spectrum = {1, 0, 1, 0, 1, 0, 1, 0};
        double[][] rows = {{.5, 0, .5, 0, .5, 0, 0, 0}, {1, 0, 1, 0, 1, 0, 0, 0}};
        try (QuaSSENativeIntegrator owner = new QuaSSENativeIntegrator(size, 2)) {
            owner.integrateSegment(rows, birth, death, spectrum, 0, 1, 1, 0, 0);
        }
        assertEquals(1, rows[0][0], 1e-12);
        assertEquals(0, rows[1][0], 0);
        assertEquals(.5, rows[0][2], 1e-12);
        assertEquals(1, rows[1][2], 1e-12);
    }

    // A late numerical failure can leave partially updated native rows. Check isolation and reuse
    // at the segment boundary, where full-tree likelihood tests cannot observe the failed input.
    @Test
    public void recoversAfterInvalidReaction() {
        int size = 16, left = 1, right = 1, useful = size - left - right - 1;
        double[] rates = new double[useful], spectrum = new double[2 * size];
        double[][] rows = new double[2][2 * size];
        for (int i = 0; i < size; ++i) {
            spectrum[2 * i] = 1; // Identity convolution.
            rows[0][2 * i] = .5;
            rows[1][2 * i] = 1;
        }
        int last = 2 * (useful - 1);
        rows[0][last] = Double.NaN;
        double[][] saved = {rows[0].clone(), rows[1].clone()};
        try (QuaSSENativeIntegrator owner = new QuaSSENativeIntegrator(size, 2);
             QuaSSENativeIntegrator fresh = new QuaSSENativeIntegrator(size, 2)) {
            assertThrows(IllegalStateException.class,
                    () -> owner.integrateSegment(rows, rates, rates, spectrum, .1, .02, 1, left, right));
            for (int d = 0; d < rows.length; ++d) assertArrayEquals(saved[d], rows[d], 0);

            rows[0][last] = saved[0][last] = .5;
            owner.integrateSegment(rows, rates, rates, spectrum, .1, .02, 1, left, right);
            fresh.integrateSegment(saved, rates, rates, spectrum, .1, .02, 1, left, right);
            for (int d = 0; d < rows.length; ++d) assertArrayEquals(saved[d], rows[d], 1e-12);
        }
    }

    // JNI must reject malformed storage before writing results and serialize close with use.
    // Model tests cannot exercise this public boundary; obsolete if native ownership is removed.
    @Test
    public void validatesBeforeWritingAndCloses() {
        assertThrows(IllegalArgumentException.class, () -> new QuaSSENativeIntegrator(0, 2));
        assertThrows(IllegalArgumentException.class, () -> new QuaSSENativeIntegrator(16, 0));
        double[] first = new double[32];
        first[0] = 7;
        double[] kernel = new double[32];
        QuaSSENativeIntegrator nativeX = new QuaSSENativeIntegrator(16, 2);
        try (nativeX) {
            for (double[][] bad : new double[][][]{null, {first}, {first, null},
                    {first, new double[31]}, {first, first}, {first, kernel}}) {
                assertThrows(IllegalArgumentException.class, () -> nativeX.propagateX(bad, kernel, 1, 2));
                assertEquals(7, first[0], 0);
            }
            double[][] valid = {first, new double[32]};
            assertThrows(IllegalArgumentException.class, () -> nativeX.propagateX(valid, null, 1, 2));
            assertThrows(IllegalArgumentException.class, () -> nativeX.propagateX(valid, kernel, -1, 2));
            assertThrows(IllegalArgumentException.class,
                    () -> nativeX.propagateX(valid, kernel, Integer.MAX_VALUE, 2));
            nativeX.propagateX(valid, kernel, 1, 2);
            double[] rates = new double[12];
            for (double[] bad : new double[][]{null, new double[11], new double[13]}) {
                assertThrows(IllegalArgumentException.class,
                        () -> nativeX.integrateSegment(valid, bad, rates, kernel, 0.0, .01, 1, 1, 2));
                assertThrows(IllegalArgumentException.class,
                        () -> nativeX.integrateSegment(valid, rates, bad, kernel, 0.0, .01, 1, 1, 2));
                assertEquals(7, first[0], 0);
            }
            assertThrows(IllegalArgumentException.class,
                    () -> nativeX.integrateSegment(valid, rates, rates, kernel, 0.0, .01, -1, 1, 2));
            nativeX.integrateSegment(valid, rates, rates, kernel, 0.0, Double.NaN, 0, 1, 2);
            assertEquals(7, first[0], 0);
            try (QuaSSENativeIntegrator onlyE = new QuaSSENativeIntegrator(16, 1)) {
                onlyE.integrateSegment(new double[][]{first}, rates, rates, kernel, 0.0, .01, 0, 1, 2);
            }
        }
        nativeX.close();
        assertThrows(IllegalStateException.class, () -> nativeX.propagateX(null, null, 0, 0));
        assertThrows(IllegalStateException.class,
                () -> nativeX.integrateSegment(null, null, null, null, 0.0, .01, 1, 0, 0));
    }
}
