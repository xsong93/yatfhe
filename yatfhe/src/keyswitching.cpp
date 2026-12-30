//
// Created by Xintong Song on 2024/3/8.
//
#include "yatfhe/gadget_decomposition.h"
#include "yatfhe/numeric.h"
#include "yatfhe/tlwe.h"
#include "yatfhe/trlwe.h"
#include "yatfhe/trgsw.h"
#include "yatfhe/keyswitching.h"

#include "yautil/multi_threading.h"
#include <stdexcept>

void genCompressedTlweKeySwitchingKey(CompressedTlweKeySwitchingKey& ksk, const TrlweKey& currKey, const TlweKey& targetKey, const YatfheParameters& param) {
    TlweKey inKey{param.k * param.N};
    convertTrlweKeyToTlweKey(inKey, currKey);
    CompressedTlweKeySwitchingKey result;
    result.nTargetKey = param.n;
    result.level = param.ksLevel;
    result.rows.resize(inKey.n);
    const auto generate = [&](const int i) {
        auto& row = result.rows[i];
        row.seed = drawChaCha20Seed();
        row.bodies.resize(param.ksLevel);
        UniformMask sample(row.seed, LWE_Q, LWE_MIN);
        vector<Torus> sOverB(param.ksLevel);
        // Shift the magnitude so a negative ternary coefficient never undergoes a signed left shift.
        const auto secret = inKey.s[i];
        decomposeOverBKS(sOverB, std::abs(secret), param);
        for (int j = 0; j < param.ksLevel; ++j) {
            int64_t dot = 0;
            for (const auto coeff : targetKey.s) {
                dot += sample() * coeff;
                if (LWE_Q > Q_32) {
                    dot = longModP(dot, LWE_Q);
                }
            }
            const auto message = secret < 0 ? applySign(sOverB[j], -1) : sOverB[j];
            const auto noisy = addTUniformNoise(message, targetKey.errorB, LWE_Q);
            row.bodies[j] = static_cast<LweTorus>(longModP(dot + noisy, LWE_Q));
        }
    };
    TaskGroup tasks;
    ThreadPool::instance().run(tasks, inKey.n, generate);
    tasks.wait();
    ksk = std::move(result);
}

void decompressTlweKeySwitchingKey(TlweKeySwitchingKey& output, const CompressedTlweKeySwitchingKey& input) {
    const auto expand = [&](const int i) {
        const auto& row = input.rows[i];
        UniformMask sample(row.seed, LWE_Q, LWE_MIN);
        for (int j = 0; j < input.level; ++j) {
            auto& ct = output.decomposedKsk[i][j];
            for (auto& coeff : ct.a) {
                coeff = static_cast<LweTorus>(sample());
            }
            ct.b = row.bodies[j];
        }
    };
    TaskGroup tasks;
    ThreadPool::instance().run(tasks, output.nCurrKey, expand);
    tasks.wait();
}

/**
 * The key switching key is a LWE encryption of decomposed current secret key under target secret key.
 * ksk = ksk[i,j] <- TLWE_s'(s_i * B^-j), where i in [0, j*N), j in [0, ks_level)
 * @param ksk TlweKeySwitchingKey
 * @param currKey TrlweKey: Current key to be switched.
 * @param targetKey TlweKey: Target key remaining afterwards.
 * @param param YatfheParameters
 */
void genTlweKeySwitchingKey(TlweKeySwitchingKey& ksk, const TrlweKey& currKey, const TlweKey& targetKey, const YatfheParameters& param) {
    TlweKey inKey {param.k * param.N};
    convertTrlweKeyToTlweKey(inKey, currKey);
    for (auto i = 0; i < inKey.n; i++) {
        std::vector<Torus> sOverB(param.ksLevel);
        decomposeOverBKS(sOverB, inKey.s[i], param); // s_i * B^-j
        for (auto j = 0; j < param.ksLevel; j++) {
            symEncTlwe(ksk.decomposedKsk[i][j], sOverB[j], targetKey);
        }
    }
}

void genPrivateKeySwitchingKey(PrivateKeySwitchingKey& psk, const TrlweKey& trlweKey, const TlweKey& tlweKey, const YatfheParameters& param) {
    const auto n = param.n;
    // f(m) is treated as a monomial in R; embed scalar as X^0.
    const int monoIndex = 0;
    encTrlevSingleSampleMonomial(psk.one, trlweKey, 1, monoIndex, param);
    for (auto i = 0; i < n; i++) {
        encTrlevSingleSampleMonomial(psk.trlevs[i], trlweKey, tlweKey.s[i], monoIndex, param);
    }
}

/**
 * Basically, the idea is to homomorphically cancel the current secret key and re-encrypt it under a new secret key.
 * @param output Tlwe: Tlwe ciphertext under new key.
 * @param ksk TlweKeySwitchingKey
 * @param input Tlwe: Tlwe ciphertext to be keyswitched.
 * @param param YatfheParameters
 */
void switchKeyForTlwe(Tlwe& output, const TlweKeySwitchingKey& ksk, const Tlwe& input, const YatfheParameters& param) {
    const int nOut = output.n;
    vector<int64_t> delta(nOut, 0);
    int64_t delta_b = 0;
    DecomposedData aBar{param.ksLevel};
    for (int i = 0; i < input.n; i++) {
        signedGadgetDecompositionKs(aBar, input.a[i], param);
        for (int j = 0; j < param.ksLevel; j++) {
            const int64_t coeff = static_cast<int64_t>(aBar.value[j]) * aBar.sign;
            if (coeff == 0) {
                continue;
            }
            const auto& kskij = ksk.decomposedKsk[i][j];  // hoist double dereference
            for (int k = 0; k < nOut; k++) {
                delta[k] += coeff * kskij.a[k];
            }
            delta_b += coeff * kskij.b;
        }
    }

    for (int k = 0; k < nOut; k++) {
        output.a[k] = static_cast<LweTorus>(longModP(-delta[k], LWE_Q));
    }
    output.b = static_cast<LweTorus>(longModP(static_cast<int64_t>(input.b) - delta_b, LWE_Q));
}

// LWE-to-RLWE Private Key Switching (Wang et al., 2024, Sec. 2.3.1).
// PrivateKS_f(c=(a,b)) = sum_i a_i ⊙ RLWE'(f(s_i)) + b ⊙ RLWE'(f(1)).
// Here f is identity and RLWE'(f(s_i)) is reused from bootstrap key cPrime terms.
void tlweToTrlwePrivateKeySwitching(Trlwe& out, const Tlwe& in, const PrivateKeySwitchingKey& psk,
                                    const YatfheParameters& param) {
    // Ensure output is clean.
    clearTrlwe(out);

    // b ⊙ RLWE'(1): represented as a noiseless RLWE with only constant term.
    const auto bScaled = modSwitchFromTorusGeneral(in.b, TORUS_Q, LWE_Q);
    multTrlevWithConst(out, psk.one, bScaled, param);

    // -sum_i a_i ⊙ RLWE'(s_i).
    for (int i = 0; i < in.n; ++i) {
        if (in.a[i] == 0) {
            continue;
        }
        Trlwe tmp{param};
        auto& currKey = psk.trlevs[i];
        const Torus a_i_scaled = modSwitchFromTorusGeneral(in.a[i], TORUS_Q, LWE_Q);
        multTrlevWithConst(tmp, currKey, a_i_scaled, param);
        subTrlwe(out, out, tmp);
    }
}