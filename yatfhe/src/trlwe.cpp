//
// Created by Xintong Song on 2023/12/25.
//
#include "yatfhe/yatfhe_parameters.h"
#include "yatfhe/tlwe.h"
#include "yatfhe/trlwe.h"
#include "yatfhe/polynomial.h"
#include "yatfhe/numeric.h"
#include "yatfhe/ntt_hexl.h"
#include "yatfhe/gadget_decomposition.h"
#include "yautil/multi_threading.h"
#include "yautil/tool.h"

#include <stdexcept>
#include <utility>

using namespace std;
using namespace NttHexl;

namespace {
    void expandTrlweMask(Trlwe& trlwe, const ChaCha20Seed& seed) {
        if (TORUS_Q <= 0) {
            throw std::logic_error("TRLWE torus modulus is not initialized");
        }
        const auto q = static_cast<uint64_t>(TORUS_Q);
        uint64_t mask = q - 1;
        for (int shift = 1; shift < 64; shift *= 2) {
            mask |= mask >> shift;
        }
        const bool twoWords = mask > UINT32_MAX;
        ChaCha20Rng maskRng(seed);
        for (auto& poly : trlwe.a) {
            for (auto& coeff : poly.coeffs) {
                uint64_t sample;
                do {
                    // Each attempt consumes a fixed number of words, low word first.
                    sample = maskRng();
                    if (twoWords) {
                        sample |= static_cast<uint64_t>(maskRng()) << 32;
                    }
                    sample &= mask;
                } while (sample >= q);
                coeff = static_cast<Torus>(static_cast<int64_t>(sample) + TORUS_MIN);
            }
        }
    }

    void initTrlweSingleSample(Trlwe& trlwe, const Torus mu, const int pos, double sigma) {
        initCoeffsWithTUniformNoiseSingleSample(trlwe.b.coeffs, mu, pos, sigma, TORUS_Q);
        for (auto i = 0 ; i < trlwe.k; i++) {
            initCoeffsViaUniformDistribution(trlwe.a[i].coeffs, TORUS_MIN, TORUS_MAX);
        }
    }

    void initTrlweSingleSampleSimple(TrlweDft& trlweDft, const Torus mu, const int pos, double sigma) {
        TorusPolynomial bTmp{trlweDft.b.N};
        initCoeffsWithTUniformNoiseSingleSample(bTmp.coeffs, mu, pos, sigma, TORUS_Q);
        applyNtt(trlweDft.b, bTmp);
        for (auto i = 0 ; i < trlweDft.k; i++) {
            initNttCoeffsViaUniformDistribution(trlweDft.a[i].coeffs, NTT_MIN, NTT_MAX);
        }
    }

    void initTrlweMultiSample(Trlwe& trlwe, const vector<Torus>& mu, double sigma) {
       initCoeffsWithTUniformNoiseMultiSample(trlwe.b.coeffs, mu, sigma, TORUS_Q);
       for (auto i = 0 ; i < trlwe.k; i++) {
           initCoeffsViaUniformDistribution(trlwe.a[i].coeffs, TORUS_MIN, TORUS_MAX);
       }
    }

    void initTrlweMultiSampleSimple(TrlweDft& trlweDft, const vector<Torus>& mu, double sigma) {
        TorusPolynomial bTmp{trlweDft.b.N};
        initCoeffsWithTUniformNoiseMultiSample(bTmp.coeffs, mu, sigma, TORUS_Q);
        applyNtt(trlweDft.b, bTmp);
        for (auto i = 0 ; i < trlweDft.k; i++) {
            initNttCoeffsViaUniformDistribution(trlweDft.a[i].coeffs, NTT_MIN, NTT_MAX);
        }
    }

    void symEncTrlwe(Trlwe& trlwe, const TrlweKey& key) {
        for (auto i = 0; i < trlwe.k; i++) {
            multTorusPolynomialAcc(trlwe.b, trlwe.a[i], key.s[i]);
        }
    }

    void symEncTrlweNtt(Trlwe& trlwe, TrlweDft& trlweDft, const TrlweKey& key) {
        applyNttForAB(trlweDft, trlwe);
        calModularInnerProductNtt(trlweDft.b, trlweDft.a, key.sDft);
        applyIntt(trlwe.b, trlweDft.b);
    }

    void compressFreshTrlwe(CompressedTrlwe& output, Trlwe& trlwe, const TrlweKey& key) {
        const auto seed = drawChaCha20Seed();
        expandTrlweMask(trlwe, seed);
        TrlweDft trlweDft(trlwe.k, trlwe.N);
        symEncTrlweNtt(trlwe, trlweDft, key);
        output.b = std::move(trlwe.b);
        output.seed = seed;
        output.N = trlwe.N;
        output.k = trlwe.k;
    }

    void symEncTrlweNttSimple(TrlweDft& trlweDft, const TrlweKey& key) {
        calModularInnerProductNtt(trlweDft.b, trlweDft.a, key.sDft);
    }


}


void genTrlweKey(TrlweKey& key) {
    for (int i = 0; i < key.k; i++) {
        for (int j = 0; j < key.N; j++) {
#ifdef TERNARY
            key.s[i].coeffs[j] = ternaryDistrib(rng);
#else
            key.s[i].coeffs[j] = binaryDistrib(rng);
#endif
        }
        applyNtt(key.sDft[i], key.s[i]);
    }
}

void symEncTrlweSingleSample(Trlwe& trlwe, const TrlweKey& key, const Torus mu, const int pos) {
    initTrlweSingleSample(trlwe, mu, pos, key.errorB);
    symEncTrlwe(trlwe, key);
}

void symEncTrlweSingleSampleNtt(Trlwe& trlwe, TrlweDft& trlweDft, const TrlweKey& key, const Torus mu, const int pos) {
    initTrlweSingleSample(trlwe, mu, pos, key.errorB);
    symEncTrlweNtt(trlwe, trlweDft, key);
}

void symEncTrlweSingleSampleNttSimple(TrlweDft& trlweDft, const TrlweKey& key, const Torus mu, const int pos) {
    initTrlweSingleSampleSimple(trlweDft, mu, pos, key.errorB);
    symEncTrlweNttSimple(trlweDft, key);
}

void symEncTrlweMultiSample(Trlwe& trlwe, const TrlweKey& key, const vector<Torus>& mu) {
    initTrlweMultiSample(trlwe, mu, key.errorB);
    symEncTrlwe(trlwe, key);
}

void symEncTrlweSingleSampleCompressed(CompressedTrlwe& trlwe, const TrlweKey& key, const Torus mu, const int pos) {
    Trlwe fresh(key.k, key.N);
    initCoeffsWithTUniformNoiseSingleSample(fresh.b.coeffs, mu, pos, key.errorB, TORUS_Q);
    compressFreshTrlwe(trlwe, fresh, key);
}

void symEncTrlweMultiSampleCompressed(CompressedTrlwe& trlwe, const TrlweKey& key, const vector<Torus>& mu) {
    if (mu.size() < static_cast<size_t>(key.N)) {
        throw std::invalid_argument("TRLWE message has fewer than N coefficients");
    }
    Trlwe fresh(key.k, key.N);
    initCoeffsWithTUniformNoiseMultiSample(fresh.b.coeffs, mu, key.errorB, TORUS_Q);
    compressFreshTrlwe(trlwe, fresh, key);
}

void decompressTrlwe(Trlwe& output, const CompressedTrlwe& input) {
    Trlwe expanded(input.k, input.N);
    expandTrlweMask(expanded, input.seed);
    expanded.b = input.b;
    output = std::move(expanded);
}

void symEncTrlweMultiSampleNtt(Trlwe& trlwe, TrlweDft& trlweDft, const TrlweKey& key, const vector<Torus>& mu) {
    initTrlweMultiSample(trlwe, mu, key.errorB);
    symEncTrlweNtt(trlwe, trlweDft, key);
}

void symEncTrlweMultiSampleSimple(TrlweDft& trlweDft, const TrlweKey& key, const vector<Torus>& mu) {
    initTrlweMultiSampleSimple(trlweDft, mu, key.errorB);
    symEncTrlweNttSimple(trlweDft, key);
}

void symDecTrlweToDouble(DoublePolynomial& output, const Trlwe& trlwe, const TrlweKey& key, const int torusBase) {
    TorusPolynomial tmp {output.N};
    TorusPolynomial innerProduct {output.N};
    for (auto i = 0; i < trlwe.k; i++) {
        multTorusPolynomialAcc(innerProduct, trlwe.a[i], key.s[i]);
    }
    subTorusPolynomial(tmp, trlwe.b, innerProduct);
    torusPolyToDoublePoly(output, tmp);
    roundErrorDoublePoly(output, torusBase);
}

void symDecTrlweToTorus(TorusPolynomial& output, const Trlwe& trlwe, const TrlweKey& key, const int torusBase) {
    symDecTrlweWoRounding(output, trlwe, key);
    for (auto i = 0 ; i < output.N; i++) {
        output.coeffs[i] = roundTorus32Error(output.coeffs[i], torusBase);
    }
}

void symDecTrlweToInt(IntPolynomial& output, const Trlwe& trlwe, const TrlweKey& key, const int torusBase) {
    TorusPolynomial tmp {output.N};
    symDecTrlweWoRounding(tmp, trlwe, key);
    for (auto i = 0 ; i < tmp.N; i++) {
        tmp.coeffs[i] = roundTorus32Error(tmp.coeffs[i], torusBase);
        output.coeffs[i] = modSwitchFromTorus32(tmp.coeffs[i], torusBase);
    }
}

void symDecTrlweToIntNtt(IntPolynomial& output, const TrlweDft& trlweDft, const TrlweKey& key, const int torusBase) {
    TorusPolynomial tmp {output.N};
    symDecTrlweWoRoundingNtt(tmp, trlweDft, key);
    for (auto i = 0; i < tmp.N; i++) {
        tmp.coeffs[i] = roundTorus32Error(tmp.coeffs[i], torusBase);
        output.coeffs[i] = modSwitchFromTorus32(tmp.coeffs[i], torusBase);
    }
}

void symDecTrlweWoRounding(TorusPolynomial& output, const Trlwe& trlwe, const TrlweKey& key) {
    for (auto i = 0; i < trlwe.k; i++) {
        multTorusPolynomialAcc(output, trlwe.a[i], key.s[i]);
    }
    subTorusPolynomial(output, trlwe.b, output);
}

void symDecTrlweNtt(DoublePolynomial& output, const TrlweDft& trlweDft, const TrlweKey& key, const int torusBase) {
    TorusPolynomial tmp {output.N};
    NttPolynomial innerProduct {trlweDft.b.N};
    NttPolynomial res {trlweDft.b.N};
    calModularInnerProductNtt(innerProduct, trlweDft.a, key.sDft);
    subNttPolynomial(res, trlweDft.b, innerProduct);
    applyIntt(tmp, res);
    torusPolyToDoublePoly(output, tmp);
    roundErrorDoublePoly(output, torusBase);
}

void symDecTrlweWoRoundingNtt(TorusPolynomial& output, const TrlweDft& trlweDft, const TrlweKey& key) {
    NttPolynomial tmp {trlweDft.b.N};
    calModularInnerProductNtt(tmp, trlweDft.a, key.sDft);
    subNttPolynomial(tmp, trlweDft.b, tmp);
    applyIntt(output, tmp);
}

// Trlwe: (X^-b) * (0,...,0,v)
void genNoiselessTrlweSample(Trlwe& accum, const TorusPolynomial& v, const ScaledTlwe& scaledInput) {
    const auto barb = scaledInput.b;
    // accum may be reused and hold a previous mask, so zero it
    for (auto& poly : accum.a) {
        std::fill(poly.coeffs.begin(), poly.coeffs.end(), 0);
    }
    rotateTorusPolynomial(accum.b, -barb, v);
}

// G^-1 * Trlwe = DecomposedTrlwe
void gadgetDecomposeTrlwe(DecomposedTrlwe& output, const Trlwe& input, const YatfheParameters& param) {
    const auto k = input.k;
    const int N = static_cast<int>(input.b.coeffs.size());
    const auto l = output.l;
    std::vector<Torus*> outPtr(l);
    for (auto row = 0; row < k + 1; row++) {
        auto& currIn = (row < k) ? input.a[row] : input.b;
        for (auto lvl = 0; lvl < l; lvl++) {
            auto& currOut = (row < k) ? output.trlwes[lvl].a[row] : output.trlwes[lvl].b;
            outPtr[lvl] = currOut.coeffs.data();
        }
        decomposeRow(outPtr.data(), currIn.coeffs.data(), N, l, param);
    }
}

void gadgetDecomposeTrlweA(vector<vector<DecompPolynomial>>& output, const vector<TorusPolynomial>& a, const YatfheParameters& param) {
    const auto k = param.k;
    const auto N = param.N;
    const auto l = param.l;
    std::vector<Decomp*> outPtr(l);
    for (auto row = 0; row < k; row++) {
        for (auto lvl = 0; lvl < l; lvl++) {
            outPtr[lvl] = output[lvl][row].coeffs.data();
        }
        decomposeRow(outPtr.data(), a[row].coeffs.data(), N, l, param);
    }
}

void gadgetDecomposeTrlweB(vector<DecompPolynomial>& output, const TorusPolynomial& b, const YatfheParameters& param) {
    const auto N = param.N;
    const auto l = param.l;
    std::vector<Decomp*> outPtr(l);
    for (auto lvl = 0; lvl < l; lvl++) {
        outPtr[lvl] = output[lvl].coeffs.data();
    }
    decomposeRow(outPtr.data(), b.coeffs.data(), N, l, param);
}

// Combine l decomposed Trlwe a & b into one.
void recomposeTrlwe(Trlwe& output, const DecomposedTrlwe& input, const YatfheParameters& param) {
    const auto k = output.k;
    const auto N = output.b.coeffs.size();
    const auto l = input.l;
    resetTrlweToZero(output.a, output.b);
    for (auto lvl = 0; lvl < l; lvl++) {
        for (auto row = 0; row < k + 1; row++) {
            auto& currIn = (row < k) ? input.trlwes[lvl].a[row] : input.trlwes[lvl].b;
            auto& currOut = (row < k) ? output.a[row] : output.b;
            for (auto j = 0; j < N; j++) {
                currOut.coeffs[j] += currIn.coeffs[j] << (param.torusBits - (lvl + 1) * param.radixBits);
            }
        }
    }
}

// out = (a', b[index])
void extractTlweFromTrlwe(Tlwe& out, const Trlwe& in, const int index) {
//    tlweCLear(out);
    const auto N = in.b.N;
    for (auto i = 0; i < in.k; i++) {
        for (auto j = 0; j < N; j++) {
            out.a[i * N + j] = modSwitchFromTorusGeneral(j <= index ? in.a[i].coeffs[index - j] : -in.a[i].coeffs[N + index - j], LWE_Q, TORUS_Q);
        }
    }
    out.b = modSwitchFromTorusGeneral(in.b.coeffs[index], LWE_Q, TORUS_Q);
}

// flatten a trlwe key as a tlwe key
void convertTrlweKeyToTlweKey(TlweKey& tlweKey, const TrlweKey& trlweKey) {
    for (auto i = 0; i < trlweKey.k; i++) {
        const auto N = trlweKey.s[i].N;
        for (auto j = 0; j < N; j++) {
            tlweKey.s[i * N + j] = trlweKey.s[i].coeffs[j];
        }
    }
}

void rotateTrlwe(Trlwe& res, const Trlwe& input, const int a) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateTorusPolynomial(res.a[i], a, input.a[i]);
    }
    rotateTorusPolynomial(res.b, a, input.b);
}

void rotateAccumulateTrlwe(Trlwe& accum, const Trlwe& input, const int aTrue, const int isWrap) {
    for (auto i = 0; i < static_cast<int>(input.a.size()); i++) {
        rotateAccumulateTorusPolynomial(accum.a[i], aTrue, isWrap, input.a[i]);
    }
    rotateAccumulateTorusPolynomial(accum.b, aTrue, isWrap, input.b);
}

void rotateTrlweNtt(TrlweDft& res, const TrlweDft& input, const int r) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateNttPolynomial(res.a[i], input.a[i], r);
    }
    rotateNttPolynomial(res.b, input.b, r);
}

// res = X^a * input - input
void rotateTrlweMinusOne(Trlwe& res, const Trlwe& input, const int a) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateTorusPolynomialMinusOne(res.a[i], a, input.a[i]);
    }
    rotateTorusPolynomialMinusOne(res.b, a, input.b);
}

void rotateTrlweMinusOneBPlusOne(Trlwe& res, TorusPolynomial& b, const Trlwe& input, const int a, const Torus one) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateTorusPolynomialMinusOne(res.a[i], a, input.a[i]);
    }
    rotateTorusPolynomialMinusOne(b, a, input.b);
    b.coeffs[0] = addTorus(TORUS_Q, b.coeffs[0], one);
}

void rotateTrlweMinusOneNtt(TrlweDft& res, const TrlweDft& input, const int r) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateNttPolynomialMinusOne(res.a[i], input.a[i], r);
    }
    rotateNttPolynomialMinusOne(res.b, input.b, r);
}

void rotateTrlweMinusOneBPlusOneNtt(TrlweDft& res, const TrlweDft& input, const int r) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateNttPolynomialMinusOne(res.a[i], input.a[i], r);
    }
    rotateNttPolynomialMinusOne(res.b, input.b, r);
    const auto q = NttHexl::getNttHexl().GetModulus();
    for (auto& coeff : res.b.coeffs) {
        coeff += 1;
        if (coeff >= q) coeff -= q;
    }
}

void rotateTrlwe8MinusOne(Trlwe8& res, const Trlwe8& input, const int a, int modP) {
    for (auto i = 0; i < input.a.size(); i++) {
        rotateInt8PolynomialMinusOne(res.a[i], a, input.a[i], modP);
    }
    rotateInt8PolynomialMinusOne(res.b, a, input.b, modP);
}

void copyTrlwe(Trlwe& target, const Trlwe& source, const bool copyA, const bool copyB) {
    const auto size = source.a.size();
    const auto N = source.b.N;
    for (auto j = 0; j < N; j++) {
        if (copyA) {
            for (auto i = 0; i < size; i++) {
                target.a[i].coeffs[j] = source.a[i].coeffs[j];
            }
        }
        if (copyB) {
            target.b.coeffs[j] = source.b.coeffs[j];
        }
    }
}

void rescaleTrlweToNewMod(Trlwe& output, const Trlwe& in, const int64_t newMod, const int64_t currMod) {
    for (auto i = 0; i < in.k; i++) {
        auto& aIn = in.a[i];
        auto& aOut = output.a[i];
        for (auto j = 0; j < aIn.N; j++) {
            aOut.coeffs[j] = modSwitchFromTorusGeneral(aIn.coeffs[j], newMod, currMod);
        }
    }
    for (auto j = 0; j < in.b.N; j++) {
        output.b.coeffs[j] = modSwitchFromTorusGeneral(in.b.coeffs[j], newMod, currMod);
    }
}

// no GD, direct NTT mult
void multTrlweWithPolyNtt(Trlwe& output, const Trlwe& in, const IntPolynomial& poly, const YatfheParameters& param) {
    const auto K = param.k;
    TrlweDft inDft{param};
    TrlweDft resDft{param};
    NttPolynomial polyDft{param.N};

    // ntt
    applyNttForAB(inDft, in);
    applyNtt(polyDft, poly);

    // mult, resDft starts at zero so the accumulating product yields in * poly
    for (auto k = 0; k < K; k++) {
        calModularInnerProductNtt(resDft.a[k], inDft.a[k], polyDft);
    }
    calModularInnerProductNtt(resDft.b, inDft.b, polyDft);

    //intt
    applyInttForAB(output, resDft);
}
