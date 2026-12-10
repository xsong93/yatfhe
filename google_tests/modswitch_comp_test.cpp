
#include <chrono>
#include <cmath>
#include <cstdint>
#include <vector>
#include "gtest/gtest.h"
#include "yatfhe/yatfhe_parameters.h"
#include "yatfhe/tlwe.h"
#include "yatfhe/trlwe.h"
#include "yatfhe/trgsw.h"
#include "yatfhe/bootstrapping.h"
#include "yatfhe/keyswitching.h"
#include "yatfhe/polynomial.h"
#include "yautil/initializer.h"

namespace {
YatfheParameters p32() {
    YatfheParameters param{};
    param.n = 1024;
    param.lweNoiseB = 10;
    param.torusBase = 32;
    param.setRadixBits(14);
    param.l = 4;
    param.lApprox = 2;
    return param;
}

struct Xs {
    uint64_t s;
    explicit Xs(uint64_t seed) : s(seed) {}
    uint64_t next() { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return s; }
};

} // namespace

TEST(ModSwitchComp, PbsCorrectnessAndTiming) {
    auto param = p32();
    initYatfhe(param);

    const int n = param.n, N = param.N, p = param.torusBase, encMod = 2 * p;
    TlweKey tlweKey{param};
    TrgswKey trgswKey{param};
    TrlweKey& trlweKey = trgswKey.trlweKey;
    BootstrappingKeyMP bskMP{param, param.lApprox};
    TlweKeySwitchingKey ksk{param};
    genTlweKey(tlweKey);
    genTrlweKey(trlweKey);
    genBootstrappingKeyMP(bskMP, trgswKey, tlweKey, param);
    TlweKey ksKey = tlweKey;
    genTlweKeySwitchingKey(ksk, trlweKey, ksKey, param);

    TorusPolynomial v{N};
    {
        const int boxSize = 2 * N / p, half = boxSize / 2, hh = half / 2;
        for (int i = 0; i < N; i++) {
            const int slot = intModP(i / half, p);
            v.coeffs[i] = modSwitchToTorus32((7 * slot + 3) % p, p);
        }
        for (int i = 0; i < hh; i++) {
            v.coeffs[i] = -v.coeffs[i];
        }
        std::rotate(v.coeffs.begin(), v.coeffs.begin() + hh, v.coeffs.begin() + N);
    }
    Xs rng(777);
    int trials = 1500;
    int fail[2] = {0, 0};
    double tPbs[2] = {0, 0};
    for (int mode = 0; mode < 2; mode++) {
        gModSwitchMeanCompensation = mode == 1;
        for (int t = 0; t < trials; t++) {
            const int slot = static_cast<int>(rng.next() % p);
            Tlwe in{n}, out{n};
            symEncTlwe(in, modSwitchToTorusGeneral(slot, encMod, LWE_Q), tlweKey);
            const auto t0 = std::chrono::steady_clock::now();
            functionalBootstrappingMPNtt(out, in, bskMP, ksk, v, param);
            tPbs[mode] += std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - t0).count();
            const int got = static_cast<int>(symDecTlweToInt(out, tlweKey, p));
            const int want = (7 * slot + 3) % p;
            if (((got % p) + p) % p != want) {
                fail[mode]++;
                if (fail[mode] < 6) {
                    printf("  mismatch slot=%d got=%d want=%d\n", slot, got, want);
                }
            }
        }
    }
    gModSwitchMeanCompensation = true;
    printf("[PBS] trials=%d per mode: failures off=%d on=%d ; mean ms/PBS off=%.3f on=%.3f\n", trials, fail[0], fail[1], tPbs[0] / trials, tPbs[1] / trials);
    EXPECT_EQ(fail[1], 0);

    // pure modulus-switch overhead
    Tlwe in{n};
    symEncTlwe(in, 0, tlweKey);
    ScaledTlwe o{2 * N, n};
    int reps = 200000;
    for (int mode = 0; mode < 2; mode++) {
        gModSwitchMeanCompensation = mode == 1;
        const auto t0 = std::chrono::steady_clock::now();
        for (int r = 0; r < reps; r++) {
            in.a[r % n] ^= 1; rescaleTlweToNewMod(o, in);
        }
        const double us = std::chrono::duration<double, std::micro>(std::chrono::steady_clock::now() - t0).count() / reps;
        printf("[MS-TIME] compensation %s: %.3f us per rescaleTlweToNewMod (n=%d)\n", mode ? "ON" : "OFF", us, n);
    }
    gModSwitchMeanCompensation = true;
}
