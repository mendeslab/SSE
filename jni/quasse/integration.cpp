// Native T/X calculations. Java chooses the grid and time steps and collects likelihood scales.
#include "SSE_QuaSSENativeIntegrator.h"
#include "native_support.h"
#include <algorithm>
#include <cmath>
#include <numbers>
#include <numeric>
#include <vector>
#include <sstream>

using namespace quasse_native;

namespace {

// Keep headroom in both directions before reaction and transport. Outside [2^-256,2^256]
// a binary shift puts the peak in [1,2); the returned scale restores the original D.
double rescaleDIfNeeded(double* row, int useful) {
    const double peak = std::reduce(row, row + useful, 0.0, [](double a, double b) { return std::max(a, b); });
    if (peak >= 0x1p-256 && peak <= 0x1p256) return 0;
    if (!(peak > 0) || !std::isfinite(peak)) throw std::runtime_error("Invalid QuaSSE D scale.");
    const int exponent = std::ilogb(peak);
    for (int i = 0; i < useful; ++i) row[i] = std::scalbn(row[i], -exponent);
    return exponent * std::numbers::ln2;
}


// Independent real rows share a kernel. FFTW stores only the nonredundant spectrum of each row.
class BatchedRealFFT {
    const int size, dimensions, frequencies;
    std::unique_ptr<double, decltype(&fftw_free)> next;
    std::unique_ptr<fftw_complex, decltype(&fftw_free)> spectrum;
    std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)> forward{nullptr, fftw_destroy_plan};
    std::unique_ptr<fftw_plan_s, decltype(&fftw_destroy_plan)> inverse{nullptr, fftw_destroy_plan};

public:
    std::unique_ptr<double, decltype(&fftw_free)> current;

    // Plans can overwrite the buffers during preparation. The caller loads E and D afterwards.
    BatchedRealFFT(int n, int dims) : size(n), dimensions(dims), frequencies(n / 2 + 1),
        next(fftw_alloc_real(std::size_t(n) * dims), fftw_free),
        spectrum(fftw_alloc_complex(std::size_t(frequencies) * dims), fftw_free),
        current(fftw_alloc_real(std::size_t(n) * dims), fftw_free) {
        if (!next || !spectrum || !current) throw std::bad_alloc();
        forward.reset(fftw_plan_many_dft_r2c(1, &size, dims, current.get(), nullptr, 1, size,
                                             spectrum.get(), nullptr, 1, frequencies, FFTW_MEASURE));
        inverse.reset(fftw_plan_many_dft_c2r(1, &size, dims, spectrum.get(), nullptr, 1, frequencies,
                                             next.get(), nullptr, 1, size, FFTW_MEASURE));
        if (!forward || !inverse) throw std::runtime_error("FFTW could not prepare real QuaSSE transforms.");
    }

    // A real drift kernel can have a complex spectrum. Apply it to each row separately so
    // rounding in the order-one E row cannot swamp a small D row.
    void propagate(const std::vector<double>& kernel, int left, int right) {
        fftw_execute_dft_r2c(forward.get(), current.get(), spectrum.get());
        for (int d = 0; d < dimensions; ++d) {
            auto* row = spectrum.get() + std::size_t(d) * frequencies;
            for (int k = 0; k < frequencies; ++k) {
                const double a = row[k][0], b = row[k][1];
                row[k][0] = a * kernel[2 * k] - b * kernel[2 * k + 1];
                row[k][1] = a * kernel[2 * k + 1] + b * kernel[2 * k];
            }
        }
        fftw_execute_dft_c2r(inverse.get(), spectrum.get(), next.get());
        const int useful = size - left - right - 1;
        const double scale = 1.0 / size;
        for (int d = 0; d < dimensions; ++d) {
            const auto* input = current.get() + std::size_t(d) * size;
            auto* output = next.get() + std::size_t(d) * size;
            // Convolution reads input[i-offset], so the right kernel extent protects the left edge.
            std::copy_n(input, right, output);
            for (int i = right; i < useful - left; ++i) output[i] = std::max(output[i] * scale, 0.0);
            std::copy_n(input + useful - left, left, output + useful - left);
            std::fill(output + useful, output + size, 0.0);
        }
        current.swap(next);
    }
};

// Reusable storage, not a cache: every call replaces all original arrays and the kernel.
class Integration {
public:
    ComplexFFT fft;
    std::unique_ptr<BatchedRealFFT> real;
    const int dimensions;
    std::vector<double> original, kernel;
    std::vector<double> birth, death, dFactors, lowerRoot, rootOffsetRate;
    std::vector<double> decayFullStep, decayIntegralFullStep, decayHalfStep, decayIntegralHalfStep;

    // Caller holds preparation_mutex, including destruction if an allocation fails.
    Integration(int size, int dims) : fft(size), dimensions(dims),
        original(std::size_t(2) * size * dims), kernel(2 * size),
        birth(size), death(size), dFactors(size), lowerRoot(size), rootOffsetRate(size),
        decayFullStep(size), decayIntegralFullStep(size), decayHalfStep(size), decayIntegralHalfStep(size) {}

    // Evaluate B=w+Aq and its two weights in log space before either term can underflow.
    // For an occupied bin store log(D*J) as rate*h + residual in the existing two rows.
    double propagateLogReaction(int useful, const std::vector<double>& decayIntegral,
                                double psi, double h, bool scaleD) {
        auto* e = real->current.get();
        auto* d = scaleD ? e + fft.size : nullptr;
        auto& logRates = dFactors;
        double maxRate = -INFINITY;
        for (int i = 0; i < useful; ++i) {
            const double birthRate = birth[i], mu = death[i], oldE = e[i];
            const double v = birthRate - mu - psi;
            const double kappa = std::hypot(v, 2 * std::sqrt(birthRate) * std::sqrt(psi));
            double rate = kappa, correction = 0;
            if (psi == 0 && oldE == 1) {
                // E=1 is an equilibrium only for zero fossil sampling. J=exp((birthRate-mu)*h).
                rate = v;
            } else {
                const double root = lowerRoot[i], eta = rootOffsetRate[i], q = decayIntegral[i];
                const double a = eta + birthRate * (1 - oldE);
                double logA = std::log(std::abs(a));
                // Rationalized eta = 2*birthRate*psi/(kappa+v) can itself be subnormal.
                if (oldE == 1 && v > 0 && psi > 0)
                    logA = std::numbers::ln2 + std::log(birthRate) + std::log(psi) - std::log(kappa + v);
                const double logTerm = logA + std::log(q), logW = -kappa * h;
                double ratio, denominator;
                if (logTerm <= logW) {
                    // B=w*(1+Aq/w). For negative Aq from E roundoff, retain B>0.
                    ratio = std::copysign(std::exp(logTerm - logW), a);
                    denominator = a < 0 ? -std::expm1(logTerm - logW) : 1 + ratio;
                    correction = -2 * (a < 0 ? std::log(denominator) : std::log1p(ratio));
                    e[i] = a < 0 ? root + (oldE - root) / denominator : (oldE + root * ratio) / denominator;
                } else {
                    // B=Aq*(1+w/Aq). This form never divides by an underflowed w.
                    if (a < 0) throw std::runtime_error("Invalid QuaSSE log reaction.");
                    ratio = std::exp(logW - logTerm);
                    denominator = 1 + ratio;
                    rate = -kappa;
                    correction = -2 * (logTerm + std::log1p(ratio));
                    e[i] = (oldE * ratio + root) / denominator;
                }
                if (!(denominator > 0) || !std::isfinite(e[i])) throw std::runtime_error("Invalid QuaSSE log reaction.");
            }
            if (d != nullptr) {
                if (!std::isfinite(d[i]) || !std::isfinite(correction))
                    throw std::runtime_error("Invalid QuaSSE log reaction.");
                logRates[i] = rate;
                if (d[i] > 0) {
                    maxRate = std::max(maxRate, rate);
                    d[i] = std::log(d[i]) + correction;
                } else {
                    d[i] = -INFINITY;
                }
            }
        }
        if (d == nullptr) return 0;
        if (!std::isfinite(maxRate)) throw std::runtime_error("Invalid D scale in QuaSSE log reaction.");
        // D_i = exp(rate_i*h + residual_i). Remove a common rate before multiplying
        // by h, then shift by the largest remaining log value to retain the row shape.
        double peak = -INFINITY;
        for (int i = 0; i < useful; ++i) {
            if (d[i] == -INFINITY) continue;
            d[i] += (logRates[i] - maxRate) * h;
            peak = std::max(peak, d[i]);
        }
        const double scale = maxRate * h + peak;
        if (!std::isfinite(scale)) throw std::runtime_error("Invalid D scale in QuaSSE log reaction.");
        for (int i = 0; i < useful; ++i) d[i] = std::exp(d[i] - peak);
        return scale;
    }

    // At fixed trait x, λ is speciation, μ is extinction, and ψ is non-removing fossil sampling.
    // E is the probability of no sampled descendants; D is the descendant-subtree likelihood.
    // Exactly solves E′ = μ − (λ + μ + ψ)E + λE² and D′ = [2λE − (λ + μ + ψ)]D backward
    // in time, without trait transport. The combined Strang calculation remains approximate.
    // This extends Fitzjohn's propagate_t (src/quasse-eqs-fftC.c) and fftR.propagate.t
    // (R/model-quasse-fftR.R), whose reaction equations have ψ = 0.
    //
    // integrate() prepares v = λ − μ − ψ, κ = sqrt(v² + 4λψ), β = (λ + μ + ψ + κ)/2.
    // For λ > 0, r₋ and r₊ are the lower and upper roots of the reaction polynomial E′ = 0.
    // β = λr₊ and s = μ/β = r₋; the latter is stored in lowerRoot.
    // rootOffsetRate stores η = β − λ = λ(r₊ − 1). The same coefficients cover λ = 0;
    // all-zero rates use s = 0. For reaction duration h, the supplied arrays contain
    // w = exp(−κh) and q = ∫₀ʰ exp(−κt) dt, named decayFactor and decayIntegral.
    //
    // For OLD E = e, A = η + λ(1 − e), B = w + Aq, and Enew = (we + sAq)/B.
    // Aq is denominatorTerm and B is denominator. Differentiating Enew in e gives J = w/B².
    // J satisfies J′ = [2λE − (λ + μ + ψ)]J, J(0) = 1, so Dnew = Dold * J is exact too.
    // Both updates use old E. Real useful bins are updated first; saved dFactors then update D.
    // E-only execution needs no D factor. Only the branch likelihood requests D rescaling.
    double propagateT(int useful, const std::vector<double>& decayFactor,
                    const std::vector<double>& decayIntegral,
                    double psi, double duration, bool scaleD, double maxRateSum, double maxGrowingSum) {
        double* dRow = real->current.get() + fft.size;
        const double scale = scaleD ? rescaleDIfNeeded(dRow, useful) : 0;
        constexpr double headroom = 256 * std::numbers::ln2;
        bool useLog = maxGrowingSum * duration > headroom;
        if (!useLog && scaleD && maxRateSum * duration > headroom) {
            // One occupied bin above both bounds ensures Dnew >= Dold*exp(-(lambda+mu+psi)*h)
            // stays above 2^-512. Severe growth elsewhere needs stable weights even for E alone.
            useLog = true;
            for (int i = 0; i < useful; ++i)
                if (dRow[i] >= 0x1p-256 && (birth[i] + death[i] + psi) * duration <= headroom) {
                    useLog = false;
                    break;
                }
        }
        if (useLog && (scaleD || dimensions == 1))
            return scale + propagateLogReaction(useful, decayIntegral, psi, duration, scaleD);
        // Reduce the validity checks across bins so the reaction can run in SIMD lanes.
        bool anyInvalid = false;
        for (int i = 0; i < useful; ++i) {
            const double e = real->current.get()[i];
            const double denominatorTerm = (rootOffsetRate[i] + birth[i] * (1 - e)) * decayIntegral[i];
            const double denominator = decayFactor[i] + denominatorTerm;
            const double nextE = (decayFactor[i] * e + lowerRoot[i] * denominatorTerm) / denominator;
            const double dFactor = dimensions > 1 ? (decayFactor[i] / denominator) / denominator : 1;
            // At high extinction rates the D multiplier can round to zero in this bin.
            anyInvalid |= !(denominator > 0) | !std::isfinite(denominator) | !std::isfinite(nextE)
                        | (dFactor < 0) | !std::isfinite(dFactor);
            real->current.get()[i] = nextE;
            if (dimensions > 1) dFactors[i] = dFactor;
        }
        if (anyInvalid) {
            std::ostringstream message;
            message << "Invalid QuaSSE reaction: psi=" << psi << ", dt=" << duration;
            throw std::runtime_error(message.str());
        }
        for (int d = 1; d < dimensions; ++d) {
            auto* values = real->current.get() + std::size_t(d) * fft.size;
            // Clipping D first preserves NaN and signed zero.
            for (int i = 0; i < useful; ++i) values[i] = std::max(values[i], 0.0) * dFactors[i];
        }
        return scaleD ? scale + rescaleDIfNeeded(dRow, useful) : 0;
    }

    // Adjacent Strang half-Ts compose to T(dt) for fixed rates: T/2, X, T, ..., X, T/2.
    // X still restores its input boundaries. Combine only within this fixed-resolution segment;
    // Java stores real model values in the even slots of its interleaved rows.
    double integrate(double psi, double dt, int steps, int left, int right, bool scaleD) {
        if (!real) {
            std::lock_guard lock(preparation_mutex);
            real = std::make_unique<BatchedRealFFT>(fft.size, dimensions);
        }
        const std::size_t bins = std::size_t(dimensions) * fft.size;
        for (std::size_t i = 0; i < bins; ++i) real->current.get()[i] = original[2 * i];
        const int useful = fft.size - left - right - 1;
        // Prepare coefficients once per segment: rates and dt stay fixed in the loop below,
        // but each reaction step still calculates its E-dependent denominator and D multiplier.
        // For positive v, η = (κ − v)/2 would cancel; use η = 2λψ/(κ + v) instead.
        // q = (1 − w)/κ uses expm1, with q = h at κ = 0 (including λ = μ, ψ = 0).
        // Full-step coefficients follow w(2h) = w(h)² and q(2h) = q(h)(1 + w(h)).
        // Refresh every segment, even when only dt or ψ changes. Ordinary timesteps then
        // need no exponentials or square roots. These arrays cache storage, not model state.
        double maxRateSum = 0, maxGrowingSum = 0;
        for (int i = 0; i < useful; ++i) {
            const double sum = birth[i] + death[i] + psi;
            maxRateSum = std::max(maxRateSum, sum);
            if (birth[i] > death[i] + psi) maxGrowingSum = std::max(maxGrowingSum, sum);
            const double netRateMinusSampling = birth[i] - death[i] - psi;
            const double kappa = std::hypot(netRateMinusSampling, 2 * std::sqrt(birth[i]) * std::sqrt(psi));
            const double upperRootRate = (birth[i] + death[i] + psi + kappa) / 2;
            lowerRoot[i] = upperRootRate > 0 ? death[i] / upperRootRate : 0;
            rootOffsetRate[i] = netRateMinusSampling > 0
                ? 2 * birth[i] * psi / (kappa + netRateMinusSampling)
                : (kappa - netRateMinusSampling) / 2;
            decayHalfStep[i] = std::exp(-kappa * (dt / 2));
            decayIntegralHalfStep[i] = kappa > 0 ? -std::expm1(-kappa * (dt / 2)) / kappa : dt / 2;
            decayFullStep[i] = decayHalfStep[i] * decayHalfStep[i];
            decayIntegralFullStep[i] = decayIntegralHalfStep[i] * (1 + decayHalfStep[i]);
        }
        double logScale = propagateT(useful, decayHalfStep, decayIntegralHalfStep, psi, dt / 2,
                                     scaleD, maxRateSum, maxGrowingSum);
        for (int step = 0; step < steps; ++step) {
            real->propagate(kernel, left, right);
            const bool last = step == steps - 1;
            logScale += propagateT(useful, last ? decayHalfStep : decayFullStep,
                                   last ? decayIntegralHalfStep : decayIntegralFullStep, psi,
                                   last ? dt / 2 : dt, scaleD, maxRateSum, maxGrowingSum);
        }
        for (std::size_t i = 0; i < bins; ++i) {
            original[2 * i] = real->current.get()[i];
            original[2 * i + 1] = 0;
        }
        return logScale;
    }

    // Match SSEUtils: forward, complex product, normalized inverse, real clipping, real restoration.
    // Convolution reads input[i-offset], so left/right kernel extents restore opposite boundaries.
    // Imaginary entries are transformed but never clipped or restored; even negative flanks survive.
    void propagate(int left, int right) {
        const int length = 2 * fft.size;
        const int useful = fft.size - left - right - 1;
        auto* input = reinterpret_cast<double*>(fft.input.get());
        auto* output = reinterpret_cast<double*>(fft.output.get());
        for (int d = 0; d < dimensions; ++d) {
            auto* source = original.data() + std::size_t(d) * length;
            std::copy_n(source, length, input);
            fft.transform(false);
            for (int i = 0; i < length; i += 2) {
                const double a = output[i], b = output[i + 1];
                input[i] = a * kernel[i] - b * kernel[i + 1];
                input[i + 1] = a * kernel[i + 1] + b * kernel[i];
            }
            fft.transform(true);
            // Validated flanks do not overlap: restore edges, clip only the interior, then zero padding.
            // Kernel extents restore opposite edges; imaginary entries remain untouched in every range.
            for (int i = 0; i < right; ++i) output[2 * i] = source[2 * i];
            // Keep x first to preserve NaNs and negative zero; unconditional stores allow vectorization.
            for (int i = right; i < useful - left; ++i)
                output[2 * i] = std::max(output[2 * i], 0.0);
            for (int i = useful - left; i < useful; ++i) output[2 * i] = source[2 * i];
            for (int i = useful; i < fft.size; ++i) output[2 * i] = 0;
            std::copy_n(output, length, source);
        }
    }

    // Validate and copy current inputs for either X-only or whole-segment execution.
    bool readInputs(JNIEnv* env, jobjectArray rows, jdoubleArray kernelArray, int left, int right) {
        const int length = 2 * fft.size;
        const std::int64_t flanks = std::int64_t(left) + right;
        if (left < 0 || right < 0 || fft.size - flanks - 1 < flanks
                || !rows || env->GetArrayLength(rows) != dimensions
                || !kernelArray || env->GetArrayLength(kernelArray) != length) {
            throw_java(env, "java/lang/IllegalArgumentException", "Invalid QuaSSE arrays or padding.");
            return false;
        }
        for (int d = 0; d < dimensions; ++d) {
            auto row = static_cast<jdoubleArray>(env->GetObjectArrayElement(rows, d));
            if (env->ExceptionCheck()) return false;
            bool valid = row && env->GetArrayLength(row) == length && !env->IsSameObject(row, kernelArray);
            for (int previous = 0; valid && previous < d; ++previous) {
                jobject other = env->GetObjectArrayElement(rows, previous);
                if (env->ExceptionCheck()) return false;
                valid = !env->IsSameObject(row, other);
                env->DeleteLocalRef(other);
            }
            if (!valid) {
                env->DeleteLocalRef(row);
                throw_java(env, "java/lang/IllegalArgumentException", "QuaSSE requires distinct rows of 2*N doubles.");
                return false;
            }
            env->GetDoubleArrayRegion(row, 0, length, original.data() + std::size_t(d) * length);
            env->DeleteLocalRef(row);
            if (env->ExceptionCheck()) return false;
        }
        env->GetDoubleArrayRegion(kernelArray, 0, length, kernel.data());
        if (env->ExceptionCheck()) return false;
        return true;
    }

    // Write only completed results into the caller's existing rows.
    void writeOutput(JNIEnv* env, jobjectArray rows) {
        const int length = 2 * fft.size;
        for (int d = 0; d < dimensions; ++d) {
            auto row = static_cast<jdoubleArray>(env->GetObjectArrayElement(rows, d));
            if (env->ExceptionCheck()) return;
            env->SetDoubleArrayRegion(row, 0, length, original.data() + std::size_t(d) * length);
            env->DeleteLocalRef(row);
            if (env->ExceptionCheck()) return;
        }
    }
};

} // namespace

// Allocate independently owned resources; reject sizes whose array lengths/products overflow.
JNIEXPORT jlong JNICALL Java_SSE_QuaSSENativeIntegrator_create(JNIEnv* env, jclass, jint size, jint dims) {
    if (size <= 0 || size > std::numeric_limits<jint>::max() / 2 || dims <= 0
            || std::size_t(size) > std::numeric_limits<std::size_t>::max() / sizeof(double) / 2 / dims) {
        throw_java(env, "java/lang/IllegalArgumentException", "Invalid QuaSSE array size or dimension count.");
        return 0;
    }
    try {
        std::lock_guard lock(preparation_mutex);
        return static_cast<jlong>(reinterpret_cast<std::intptr_t>(new Integration(size, dims)));
    } catch (...) {
        translate_exception(env);
        return 0;
    }
}

// Validate/copy all inputs and finish calculation before writing any Java result row.
JNIEXPORT void JNICALL Java_SSE_QuaSSENativeIntegrator_propagateXNative(JNIEnv* env, jclass, jlong handle,
        jobjectArray rows, jdoubleArray kernel, jint left, jint right) {
    try {
        auto* integration = reinterpret_cast<Integration*>(static_cast<std::intptr_t>(handle));
        if (!integration) {
            throw_java(env, "java/lang/IllegalStateException", "QuaSSE integrator has been closed.");
            return;
        }
        if (!integration->readInputs(env, rows, kernel, left, right)) return;
        integration->propagate(left, right);
        integration->writeOutput(env, rows);
    } catch (...) {
        translate_exception(env);
    }
}

// Copy rates once per segment; no JNI calls or allocation occur in the repeated T/X loop.
JNIEXPORT jdouble JNICALL Java_SSE_QuaSSENativeIntegrator_integrateSegmentWithScaleNative(JNIEnv* env, jclass, jlong handle,
        jobjectArray rows, jdoubleArray birth, jdoubleArray death, jdoubleArray kernel,
        jdouble psi, jdouble dt, jint steps, jint left, jint right, jboolean scaleD) {
    try {
        auto* integration = reinterpret_cast<Integration*>(static_cast<std::intptr_t>(handle));
        if (!integration) {
            throw_java(env, "java/lang/IllegalStateException", "QuaSSE integrator has been closed.");
            return 0;
        }
        if (!integration->readInputs(env, rows, kernel, left, right)) return 0;
        const int useful = integration->fft.size - left - right - 1;
        if (steps < 0 || integration->dimensions < 1 || (scaleD && integration->dimensions != 2)
                || !birth || !death || env->GetArrayLength(birth) != useful || env->GetArrayLength(death) != useful) {
            throw_java(env, "java/lang/IllegalArgumentException", "Segment requires E with optional D, useful-bin rates and nonnegative steps.");
            return 0;
        }
        if (steps == 0 || dt == 0) return 0;
        env->GetDoubleArrayRegion(birth, 0, useful, integration->birth.data());
        if (env->ExceptionCheck()) return 0;
        env->GetDoubleArrayRegion(death, 0, useful, integration->death.data());
        if (env->ExceptionCheck()) return 0;
        double logScale = integration->integrate(psi, dt, steps, left, right, scaleD);
        integration->writeOutput(env, rows);
        return logScale;
    } catch (...) {
        translate_exception(env);
        return 0;
    }
}

// Java excludes execution on this owner; the shared lock excludes other FFT preparation/destruction.
JNIEXPORT void JNICALL Java_SSE_QuaSSENativeIntegrator_destroy(JNIEnv* env, jclass, jlong handle) {
    try {
        std::lock_guard lock(preparation_mutex);
        delete reinterpret_cast<Integration*>(static_cast<std::intptr_t>(handle));
    } catch (...) {
        translate_exception(env);
    }
}
