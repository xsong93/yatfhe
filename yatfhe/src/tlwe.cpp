//
// Created by Xintong Song on 2023/12/8.
//
#include <iostream>
#include "yatfhe/tlwe.h"
#include "yatfhe/numeric.h"

using namespace std;

void genTlweKey(TlweKey& key) {
    for (auto i = 0; i < key.n; i++) {
#ifdef TERNRY
        key.s[i] = ternaryDistrib(rng);
#else
        key.s[i] = binaryDistrib(rng);
#endif
    }
}

// b = aj * sj + u + e
void symEncTlwe(Tlwe& tlweSample, const Torus message, const TlweKey& key) {
    int64_t tmp = 0;
    for (auto i = 0; i < key.n; i++) {
        tlweSample.a[i] = static_cast<LweTorus>(uniformTorusDistrib(LWE_MIN, LWE_MAX)(rng));
        if (key.s[i] != 0) {
            tmp += static_cast<int64_t>(tlweSample.a[i]) * key.s[i];
        }
    }
    Torus muE = addTUniformNoise(message, key.errorB, LWE_Q);
    tlweSample.b = static_cast<LweTorus>(addTorus(LWE_Q, muE, static_cast<Torus>(longModP(tmp, LWE_Q))));
}

Torus symDecTlweToTorus(Tlwe& in, const TlweKey& key, const int torusBase) {
    int64_t tmp = 0;
    for (auto i = 0; i < key.n; i++) {
        if (key.s[i] != 0) {
            tmp += static_cast<int64_t>(in.a[i]) * key.s[i];
        }
    }
    auto aXs = static_cast<Torus>(longModP(tmp, LWE_Q));
    return roundTorusGeneralError(subTorus(LWE_Q, in.b, aXs), torusBase, LWE_Q);
}

Integer symDecTlweToInt(Tlwe& in, const TlweKey& key, const int torusBase) {
    int64_t tmp = 0;
    for (auto i = 0; i < key.n; i++) {
        if (key.s[i] != 0) {
            tmp += static_cast<int64_t>(in.a[i]) * key.s[i];
        }
    }
    auto aXs = static_cast<Torus>(longModP(tmp, LWE_Q));
    return modSwitchFromTorusGeneral(roundTorusGeneralError(subTorus(LWE_Q, in.b, aXs), torusBase, LWE_Q), torusBase, LWE_Q);
}

Torus calTlweError(Tlwe& in, const TlweKey& key, const Integer mu) {
    int64_t tmp = 0;
    for (auto i = 0; i < key.n; i++) {
        if (key.s[i] != 0) {
            tmp += static_cast<int64_t>(in.a[i]) * key.s[i];
        }
    }
    auto aXs = static_cast<Torus>(longModP(tmp, LWE_Q));
    auto phase = subTorus(LWE_Q, in.b, aXs);
    auto expected = modSwitchToTorusGeneral(mu, MESSAGE_P, LWE_Q);
    return static_cast<Torus>(longModP(static_cast<int64_t>(phase) - static_cast<int64_t>(expected), LWE_Q));
}

void rescaleTlweFromTorus(Tlwe& output, const Tlwe& input) {
    output.b = static_cast<LweTorus>(modSwitchFromTorusGeneral(input.b, LWE_Q, TORUS_Q));
    for (auto i = 0; i < input.n; i++) {
        output.a[i] = static_cast<LweTorus>(modSwitchFromTorusGeneral(input.a[i], LWE_Q, TORUS_Q));
    }
}

// Mean-compensated modulus switching.
// variance (1 + n*Var(s))/12
bool gModSwitchMeanCompensation = KEY_MEAN_TIMES2 != 0;

void rescaleTlweToNewMod(ScaledTlwe& output, const Tlwe& input) {
    const auto newMod = output.mod;
    if (!gModSwitchMeanCompensation || KEY_MEAN_TIMES2 == 0 || LWE_Q < newMod || LWE_Q % newMod != 0) {
        output.b = static_cast<int32_t>(modSwitchFromTorusGeneral(input.b, newMod, LWE_Q));
        for (auto i = 0; i < input.n; i++) {
            output.a[i] = static_cast<int32_t>(modSwitchFromTorusGeneral(input.a[i], newMod, LWE_Q));
        }
        return;
    }
    const int64_t scale = LWE_Q / newMod;
    int64_t sumD = 0; // sum_i (a~_i * scale - a_i), exact, scale (2^-32 torus) units; |sumD| <= n*scale/2
    for (auto i = 0; i < input.n; i++) {
        const auto a = static_cast<int64_t>(input.a[i]);
        int64_t r = (a + scale / 2) / scale;
        if ((a + scale / 2) % scale < 0) r--;
        sumD += r * scale - a;
        output.a[i] = static_cast<int32_t>(longModP(r, newMod));
    }
    // b~ = floor((b + mu*sumD)/scale + 1/2) with mu = KEY_MEAN_TIMES2/2, all in half units to stay exact.
    const int64_t num = 2 * static_cast<int64_t>(input.b) + KEY_MEAN_TIMES2 * sumD + scale;
    const int64_t den = 2 * scale;
    int64_t bt = num / den;
    if (num % den < 0) {
        bt--;
    } // floor division
    output.b = static_cast<int32_t>(longModP(bt, newMod));
}

void addTlwe(Tlwe& output, const Tlwe& input1, const Tlwe& input2) {
    for (auto i = 0; i < output.n; i++) {
        output.a[i] = static_cast<LweTorus>(addTorus(LWE_Q, input1.a[i], input2.a[i]));
    }
    output.b = static_cast<LweTorus>(addTorus(LWE_Q, input1.b, input2.b));
}

void subTlwe(Tlwe& output, const Tlwe& input1, const Tlwe& input2) {
    for (auto i = 0; i < output.n; i++) {
        output.a[i] = static_cast<LweTorus>(subTorus(LWE_Q, input1.a[i], input2.a[i]));
    }
    output.b = static_cast<LweTorus>(subTorus(LWE_Q, input1.b, input2.b));
}

// output -= input
void subTlweInPlace(Tlwe& output, const Tlwe& input) {
    for (auto i = 0; i < output.n; i++) {
        output.a[i] = static_cast<LweTorus>(subTorus(LWE_Q, output.a[i], input.a[i]));
    }
    output.b = static_cast<LweTorus>(subTorus(LWE_Q, output.b, input.b));
}

void multTlwe(Tlwe& output, const int scalar) {
    for (auto i = 0; i < output.n; i++) {
        output.a[i] = static_cast<LweTorus>(multTorus(LWE_Q, output.a[i], scalar));
    }
    output.b = static_cast<LweTorus>(multTorus(LWE_Q, output.b, scalar));
}

void copyTlwe(Tlwe& output, const Tlwe& input) {
    for (auto i = 0; i < output.n; i++) {
        output.a[i] = input.a[i];
    }
    output.b = input.b;
}

void resetTlweToZero(Tlwe& tlwe) {
    tlwe.b = 0;
    for (auto& ai : tlwe.a) {
        ai = 0;
    }
}

void inverseTlwe(Tlwe& tlwe) {
    tlwe.b = static_cast<LweTorus>(modMulQ(static_cast<Torus>(tlwe.b), static_cast<Torus>(-1), LWE_Q));
    for (auto i = 0; i < tlwe.n; i++) {
        tlwe.a[i] = static_cast<LweTorus>(modMulQ(static_cast<Torus>(tlwe.a[i]), static_cast<Torus>(-1), LWE_Q));
    }
}
