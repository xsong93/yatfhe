//
// Created by Xintong Song on 2023/12/25.
//
#include "yatfhe/trlwe.h"
#include "yatfhe/bootstrapping.h"
#include "yatfhe/blind_rotate.h"
#include "yatfhe/keyswitching.h"
#include "yatfhe/ntt24.h"
#include "yatfhe/ntt_hexl.h"
#include "yatfhe/key_patterns.h"
#include "yautil/multi_threading.h"

#include <climits>
#include <stdexcept>

using namespace NttHexl;

namespace {
    void genBootstrappingKeyGroup(BootstrappingKey& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
        int j = 0;
        const auto group = param.group;
        const auto batchSize = 1 << group;
        const int max = param.n - param.n % param.group;
        for (int i = 0; i < max; i = i + group) {
            int combined = 0;
            for (int i2 = 0; i2 < group; i2++) {
                const auto s = tlweKey.s[i + i2] << (group - 1 - i2);
                combined |= s;
            }

            for (int k = 0; k < batchSize; ++k) {
                const int mu = combined == k ? 1 : 0;
                encryptTrgswNtt(bsk.bsk[j + k], bsk.bskDft[j + k], mu, trgswKey, 0, param);
            }
            j += batchSize;
        }
        for (int i = max; i < tlweKey.n; ++i) {
            encryptTrgswNtt(bsk.bsk[j], bsk.bskDft[j], tlweKey.s[i], trgswKey, 0, param);
            j++;
        }
    }

    void genBootstrappingKeyNormal(BootstrappingKey& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
        for (auto i = 0; i < bsk.n; i++) {
            encryptTrgswNtt(bsk.bsk[i], bsk.bskDft[i], tlweKey.s[i], trgswKey, 0, param);
        }
    }
}

void functionalBootstrapping(Tlwe& out, const Tlwe& input, const BootstrappingKey& bsk, const TlweKeySwitchingKey& ksk, const TorusPolynomial& v, const YatfheParameters& param) {
    ScaledTlwe inputModN2 {param.N * 2, param.n};
    Trlwe accum {param.k, param.N};
    Trlwe accumScaled {param.k, param.N};
    Tlwe tmp {ksk.nCurrKey};
    rescaleTlweToNewMod(inputModN2, input); // rescale to mod 2N
    genNoiselessTrlweSample(accum, v, inputModN2); // accum = (X^-b) * (0,...,0,v)
    blindRotate(accum, bsk.bsk, inputModN2, param);
    rescaleTrlweToNewMod(accumScaled, accum, LWE_Q, TORUS_Q);
    extractTlweFromTrlwe(tmp, accumScaled, param.driftPhase); // tmp = (a', b0), a' = ((a1)0, -(a1)N-1, ... , -(a1)1, ..., ..., (ak)0, -(ak)N-1, ... , -(ak)1)
    switchKeyForTlwe(out, ksk, tmp, param);
}

void functionalBootstrappingNtt(Tlwe& out, const Tlwe& input, const BootstrappingKey& bsk, const TlweKeySwitchingKey& ksk, const TorusPolynomial& v, const YatfheParameters& param) {
    ScaledTlwe inputModN2 {param.N * 2, param.n};
    Trlwe accum {param.k, param.N};
    Tlwe tmp {ksk.nCurrKey};
    rescaleTlweToNewMod(inputModN2, input); // rescale to mod 2N
    genNoiselessTrlweSample(accum, v, inputModN2); // accum = (X^-b) * (0,...,0,v)
    blindRotateNtt(accum, bsk.bskDft, inputModN2, param);
    extractTlweFromTrlwe(tmp, accum, param.driftPhase); // tmp = (a', b0), a' = ((a1)0, -(a1)N-1, ... , -(a1)1, ..., ..., (ak)0, -(ak)N-1, ... , -(ak)1)
    switchKeyForTlwe(out, ksk, tmp, param);
}

void functionalBootstrappingMPNtt(Tlwe& out, const Tlwe& input, const BootstrappingKeyMP& bsk, const TlweKeySwitchingKey& ksk, const TorusPolynomial& v, const YatfheParameters& param) {
    ScaledTlwe inputModN2 {param.N * 2, param.n};
    Trlwe accum {param.k, param.N};
    Tlwe tmp {ksk.nCurrKey};
    rescaleTlweToNewMod(inputModN2, input); // rescale to mod 2N
    genNoiselessTrlweSample(accum, v, inputModN2); // accum = (X^-b) * (0,...,0,v)
    blindRotateMP21Ntt(accum, bsk.bskDft, inputModN2, param);
    extractTlweFromTrlwe(tmp, accum, param.driftPhase); // tmp = (a', b0), a' = ((a1)0, -(a1)N-1, ... , -(a1)1, ..., ..., (ak)0, -(ak)N-1, ... , -(ak)1)
    switchKeyForTlwe(out, ksk, tmp, param);
}

void functionalBootstrappingCrt(Tlwe& out, const Tlwe& input, const BootstrappingKeyCRT& bskCRT, const TlweKeySwitchingKey& ksk, const TorusPolynomial& v, const YatfheParameters& param) {
    ScaledTlwe inputModN2{param.N * 2, param.n};
    Trlwe tv{param.k, param.N};
    Trlwe acc{param.k, param.N};
    std::vector<Trlwe8> accCRT(param.d, Trlwe8{param.k, param.N});
    Tlwe tmp{ksk.nCurrKey};
    rescaleTlweToNewMod(inputModN2, input);// rescale to mod 2N
    genNoiselessTrlweSample(tv, v, inputModN2); // accum = (X^-b) * (0,...,0,v)
    decompTrlweMcrt(accCRT, tv, param);
    blindRotateApproxCRTNtt(accCRT, bskCRT.bskCRT, inputModN2, param);
    trlweMcrtToCrt(accCRT, param);
    recompTrlweCrt(acc, accCRT, param);
    extractTlweFromTrlwe(tmp, acc, param.driftPhase); // tmp = (a', b0), a' = ((a1)0, -(a1)N-1, ... , -(a1)1, ..., ..., (ak)0, -(ak)N-1, ... , -(ak)1)
    switchKeyForTlwe(out, ksk, tmp, param);
}

void genBootstrappingKey(BootstrappingKey& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
    if (bsk.group == 1) {
        genBootstrappingKeyNormal(bsk, trgswKey, tlweKey, param);
        return;
    }
    genBootstrappingKeyGroup(bsk, trgswKey, tlweKey, param);
}

void genBootstrappingKeyWWL24(BootstrappingKeyWWL24& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
#ifdef TERNARY
    throw std::runtime_error("genBootstrappingKeyWWL24: not implemented for ternary keys");
#else
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);
    for (auto i = 0; i < bsk.n; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
            TorusPolynomial muPoly{param.N};
            Trlwe tmp{param.k, param.N};
            for (auto lvl = 0; lvl < bsk.bskDft[i].l; lvl++) {
                muPoly.coeffs[0] = tlweKey.s[i] << (param.torusBits - (lvl + 1) * param.radixBits);
                symEncTrlweMultiSampleNtt(tmp, bsk.bskDft[i].cPrime[lvl], trgswKey.trlweKey, muPoly.coeffs);
            }
        }));
    }
    joinAll(futures);
    symEncTrlevWithKeyNtt(bsk.s2Dft, trgswKey.trlweKey, trgswKey.trlweKey.s, true, param);
#endif
}

void genBootstrappingKeyWWL24Alt(BootstrappingKeyWWL24Alt& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
#ifdef TERNARY
    throw std::runtime_error("genBootstrappingKeyWWL24Alt: not implemented for ternary keys");
#else
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);
    for (auto i = 0; i < bsk.n; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
            TorusPolynomial muPoly{param.N};
            TrlweDft tmp{param.k, param.N};
            for (auto lvl = 0; lvl < bsk.trgsws[i].l; lvl++) {
                muPoly.coeffs[0] = tlweKey.s[i] << (param.torusBits - (lvl + 1) * param.radixBits);
                symEncTrlweMultiSampleNtt(bsk.trgsws[i].cPrime[lvl], tmp, trgswKey.trlweKey, muPoly.coeffs);
            }
        }));
    }
    joinAll(futures);
    symEncTrlevWithKeyNtt(bsk.s2Dft, trgswKey.trlweKey, trgswKey.trlweKey.s, true, param);
#endif
}

void genBootstrappingKeyMP(BootstrappingKeyMP& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);
    for (auto i = 0; i < bsk.n; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
#ifdef TERNARY
            const auto si = tlweKey.s[i];
            if (si == 0) {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 0, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 0, trgswKey, 0, param);
            } else if (si == 1) {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 1, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 0, trgswKey, 0, param);
            } else {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 0, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 1, trgswKey, 0, param);
            }
#else
            encryptTrgswMPNtt(bsk.bskDft[i][0], tlweKey.s[i], trgswKey, 0, param);
#endif
        }));
    }
    joinAll(futures);
}

void genCompressedBootstrappingKeyMP(CompressedBootstrappingKeyMP& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param, const int level, const bool half) {
    const auto& key = trgswKey.trlweKey;
    const int group = param.group;
    const int64_t count = group == 1 ? param.n : (param.n / group) * (int64_t{1} << group);
    CompressedBootstrappingKeyMP result;
    result.group = group;
    result.k = key.k;
    result.N = key.N;
    result.level = level;
    result.isHalf = half;
    result.rows.resize(count);
    const auto generate = [&](const int i) {
        auto& rows = result.rows[i];
        rows.resize(result.rowsPerIndex());
        const auto secret = i < tlweKey.n ? tlweKey.s[i] : 0;
        vector<Torus> message(key.N);
        size_t index = 0;
        for (int sign = 0; sign < result.signs; ++sign) {
            const bool bit = secret == (sign == 0 ? 1 : -1);
            for (int lvl = 0; lvl < level; ++lvl) {
                const int shift = param.torusBits - (lvl + 1) * param.radixBits;
                const auto g = static_cast<Torus>(static_cast<UnsignedInteger>(bit) << shift);
                symEncTrlweSingleSampleCompressed(rows[index++], key, g, 0);
                // Moving the gadget term out of mask j subtracts g*s_j from the body.
                for (int j = 0; !half && j < key.k; ++j) {
                    for (int x = 0; x < key.N; ++x) {
                        message[x] = static_cast<Torus>(longModP(-static_cast<int64_t>(g) * key.s[j].coeffs[x], TORUS_Q));
                    }
                    symEncTrlweMultiSampleCompressed(rows[index++], key, message);
                }
            }
        }
    };
    TaskGroup tasks;
    ThreadPool::instance().run(tasks, static_cast<int>(count), generate);
    tasks.wait();
    bsk = std::move(result);
}

void decompressBootstrappingKeyMP(BootstrappingKeyMP& output, const CompressedBootstrappingKeyMP& input) {
    const auto expand = [&](const int i) {
        const auto& rows = input.rows[i];
        size_t index = 0;
        Trlwe scratch;
        const auto transform = [&](TrlweDft& target) {
            const auto& row = rows[index++];
            decompressTrlwe(scratch, row);
            applyNttForAB(target, scratch);
        };
        for (auto& g : output.bskDft[i]) {
#ifdef TERNARY
            // The ternary constructor allocates full rows even for a half key.
            if (input.isHalf && !g.isHalf) {
                g.c.clear();
                g.isHalf = true;
            }
#endif
            for (int lvl = 0; lvl < g.l; ++lvl) {
                transform(g.cPrime[lvl]);
                for (int j = 0; !g.isHalf && j < g.k; ++j) {
                    transform(g.c[lvl][j]);
                }
            }
        }
    };
    TaskGroup tasks;
    ThreadPool::instance().run(tasks, output.n, expand);
    tasks.wait();
}

void genBootstrappingKeyMPOpt(BootstrappingKeyMPOpt& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey, const TorusPolynomial& v, const YatfheParameters& param) {
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);  // 1 first-block task + (n-1) loop tasks

    // process first key component
    futures.emplace_back(pool.enqueue([&bsk, &trgswKey, &tlweKey, &v] {
#ifdef TERNARY
        if (tlweKey.s[0] == 0) {
            symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0);
            symEncTrlweSingleSample(bsk.bskFirst[1], trgswKey.trlweKey, 0);
        } else if (tlweKey.s[0] == 1) {
            symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
            symEncTrlweSingleSample(bsk.bskFirst[1], trgswKey.trlweKey, 0);
        } else {
            symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0);
            symEncTrlweMultiSample(bsk.bskFirst[1], trgswKey.trlweKey, v.coeffs);
        }
#else
        if (tlweKey.s[0] == 1) {
            symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
        } else {
            symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0, 0);
        }
#endif
    }));

    // process remaining n - 1 components concurrently with the first
    for (auto i = 0; i < bsk.n - 1; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
#ifdef TERNARY
            const auto si = tlweKey.s[i + 1];
            if (si == 0) {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 0, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 0, trgswKey, 0, param);
            } else if (si == 1) {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 1, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 0, trgswKey, 0, param);
            } else {
                encryptTrgswMPNtt(bsk.bskDft[i][0], 0, trgswKey, 0, param);
                encryptTrgswMPNtt(bsk.bskDft[i][1], 1, trgswKey, 0, param);
            }
#else
            encryptTrgswMPNtt(bsk.bskDft[i][0], tlweKey.s[i + 1], trgswKey, 0, param);
#endif
        }));
    }
    joinAll(futures);
}

void genBootstrappingKeyMPLazy(BootstrappingKeyMPLazy& bsk, TrgswKey& trgswKey, const TlweKey& tlweKey,
                               const TorusPolynomial& v, const YatfheParameters& param) {
#ifdef TERNARY
    throw std::runtime_error("genBootstrappingKeyMPLazy: not implemented for ternary keys");
#else
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);  // 1 first-block task + (n-1) loop tasks

    // process first key component
    futures.emplace_back(pool.enqueue([&bsk, &trgswKey, &tlweKey, &v] {
        if (tlweKey.s[0] == 1) {
            symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
        } else {
            symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0, 0);
        }
    }));

    // process remaining n - 1 components concurrently with the first
    for (auto i = 0; i < bsk.n - 1; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
            TrgswMP tmp{param, bsk.level, true};
            encryptTrgswMP(tmp, tlweKey.s[i + 1], trgswKey, 0, param);
            for (auto l0 = 0; l0 < bsk.level; l0++) {
                auto& a = tmp.cPrime[l0].a;
                auto& dA = bsk.bskDecompA[bsk.decompIndex(i, l0)];
                for (auto k = 0; k < param.k; k++) {
                    for (auto j = 0; j < param.N; j++) {
                        DecomposedData d{param.l};
                        signedGadgetDecomposition(d, a[k].coeffs[j], param);
                        for (auto l = 0; l < param.l; l++) {
                            dA[l][k].coeffs[j] = d.value[l] * d.sign;
                        }
                    }
                }
                NttHexl::applyNtt(bsk.bskTrim[i][0].cPrime[l0].b, tmp.cPrime[l0].b);
            }
        }));
    }
    joinAll(futures);
#endif
}

void genBootstrappingKeyMPLazyPipe(BootstrappingKeyMPLazyPipe& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey,
                                   const TorusPolynomial& v, const YatfheParameters& param) {
#ifdef TERNARY
    throw std::runtime_error("genBootstrappingKeyMPLazyPipe: not implemented for ternary keys");
#else
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);  // 1 first-block task + (n-1) loop tasks

    // process first key component
    futures.emplace_back(pool.enqueue([&bsk, &trgswKey, &tlweKey, &v] {
        if (tlweKey.s[0] == 1) {
            symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
        } else {
            symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0, 0);
        }
    }));

    // process remaining n - 1 components concurrently with the first
    for (auto i = 0; i < bsk.n - 1; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
            TrgswMP tmp{param, bsk.level, true};
            encryptTrgswMP(tmp, tlweKey.s[i + 1], trgswKey, 0, param);
            for (auto l0 = 0; l0 < bsk.level; l0++) {
                auto& a = tmp.cPrime[l0].a;
                auto& dA = bsk.bskDecompA[bsk.decompIndex(i, l0)];
                for (auto k = 0; k < param.k; k++) {
                    for (auto j = 0; j < param.N; j++) {
                        DecomposedData d{param.l};
                        signedGadgetDecomposition(d, a[k].coeffs[j], param);
                        for (auto l = 0; l < param.l; l++) {
                            dA[l][k].coeffs[j] = d.value[l] * d.sign;
                        }
                    }
                }
                NttHexl::applyNtt(bsk.bskB[bsk.decompIndex(i, l0)], tmp.cPrime[l0].b);
                auto& b = tmp.cPrime[l0].b;
                auto& dB = bsk.bskDecompB[bsk.decompIndex(i, l0)];
                for (auto j = 0; j < param.N; j++) {
                    DecomposedData d{param.l};
                    signedGadgetDecomposition(d, b.coeffs[j], param);
                    for (auto l = 0; l < param.l; l++) {
                        dB[l].coeffs[j] = d.value[l] * d.sign;
                    }
                }
            }
        }));
    }
    joinAll(futures);
    symEncTrlevWithKeyNtt(bsk.s2Dft, trgswKey.trlweKey, trgswKey.trlweKey.s, true, param);
#endif
}

void genBootstrappingKeyMPLazyPipeAlt(BootstrappingKeyMPLazyPipeAlt& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey,
                                   const YatfheParameters& param) {
#ifdef TERNARY
    throw std::runtime_error("genBootstrappingKeyMPLazyPipeAlt: not implemented for ternary keys");
#else
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bsk.n);

    for (auto i = 0; i < bsk.n; i++) {
        futures.emplace_back(pool.enqueue([i, &bsk, &trgswKey, &tlweKey, &param] {
            encryptTrgswMP(bsk.bskPrime[i], tlweKey.s[i], trgswKey, 0, param);
        }));
    }
    joinAll(futures);
    symEncTrlevWithKeyNtt(bsk.s2Dft, trgswKey.trlweKey, trgswKey.trlweKey.s, true, param);
#endif
}

void genBootstrappingKeyMPPreRot(BootstrappingKeyMPPreRot& bsk, const TrgswKey& trgswKey, const TlweKey& tlweKey,
                                 const TorusPolynomial& v, const int batchSize, const YatfheParameters& param) {
    const auto n = param.n;
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(batchSize);
#ifdef TERNARY
        for (int start = 0; start < n; start += batchSize) {
        futures.clear();
        const auto minVal = min(start + batchSize, n);
        for (int i = start; i < minVal; i++) {
            if (i == 0) {
                if (tlweKey.s[i] == 1) {
                    symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
                    symEncTrlweSingleSample(bsk.bskFirst[1], trgswKey.trlweKey, 0);
                    symEncTrlweSingleSample(bsk.bskFirst[2], trgswKey.trlweKey, 0);
                } else if (tlweKey.s[i] == 0) {
                    symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0);
                    symEncTrlweSingleSample(bsk.bskFirst[1], trgswKey.trlweKey, 0);
                    symEncTrlweMultiSample(bsk.bskFirst[2], trgswKey.trlweKey, v.coeffs);
                } else {
                    symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0);
                    symEncTrlweMultiSample(bsk.bskFirst[1], trgswKey.trlweKey, v.coeffs);
                    symEncTrlweSingleSample(bsk.bskFirst[2], trgswKey.trlweKey, 0);
                }
                continue;
            }
            futures.emplace_back(pool.enqueue([i, &tlweKey, &bsk, &trgswKey, &param] {
                auto j = i-1;
                if (tlweKey.s[i] == 1) {
                    encryptTrgswMPNtt(bsk.bskDft[j][0],1, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][1],0, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][2],0, trgswKey, 0, param);
                } else if (tlweKey.s[i] == 0) {
                    encryptTrgswMPNtt(bsk.bskDft[j][0],0, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][1],0, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][2],1, trgswKey, 0, param);
                } else {
                    encryptTrgswMPNtt(bsk.bskDft[j][0],0, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][1],1, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][2],0, trgswKey, 0, param);
                }
            }
            ));
        }
        for (auto& f : futures) {
            f.wait();
        }
    }
#else
    for (int start = 0; start < n; start += batchSize) {
        futures.clear();
        const auto minVal = min(start + batchSize, n);
        for (int i = start; i < minVal; i++) {
            if (i == 0) {
                if (tlweKey.s[i] == 1) {
                    symEncTrlweMultiSample(bsk.bskFirst[0], trgswKey.trlweKey, v.coeffs);
                    symEncTrlweSingleSample(bsk.bskFirst[1], trgswKey.trlweKey, 0, 0);
                } else {
                    symEncTrlweSingleSample(bsk.bskFirst[0], trgswKey.trlweKey, 0, 0);
                    symEncTrlweMultiSample(bsk.bskFirst[1], trgswKey.trlweKey, v.coeffs);
                }
                continue;
            }
            futures.emplace_back(pool.enqueue([i, &tlweKey, &bsk, &trgswKey, &param] {
                auto j = i-1;
                if (tlweKey.s[i] == 1) {
                    encryptTrgswMPNtt(bsk.bskDft[j][0],1, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][1],0, trgswKey, 0, param);
                } else {
                    encryptTrgswMPNtt(bsk.bskDft[j][0],0, trgswKey, 0, param);
                    encryptTrgswMPNtt(bsk.bskDft[j][1],1, trgswKey, 0, param);
                }
            }
            ));
        }
        for (auto& f : futures) {
            f.wait();
        }
    }
#endif
}


void genBootstrappingKeyApproxCrt(BootstrappingKeyCRT& bskCRT, TrgswKey& trgswKey, const TlweKey& tlweKey, const YatfheParameters& param) {
    auto& pool = ThreadPool::instance();
    vector<future<void>> futures;
    futures.reserve(bskCRT.n);
    for (auto i = 0; i < bskCRT.n; i++) {
        futures.emplace_back(pool.enqueue([i, &bskCRT, &trgswKey, &tlweKey, &param] {
            Trgsw tmp{param};
            encryptTrgswApproxCRT(tmp, param, trgswKey, tlweKey.s[i]);
            decompTrgswMcrt(bskCRT.bsk8[i], tmp, param);
            for (size_t d = 0; d < param.d; d++) {
                NttNative24::applyNttForRgsw(bskCRT.bskCRT[i][d], bskCRT.bsk8[i][d]);
            }
        }));
    }
    joinAll(futures);
}

void decompBootstrappingKeyMcrt(BootstrappingKeyCRT& bskCRT, const BootstrappingKey& bsk, const YatfheParameters& param) {
    for (size_t i = 0; i < param.n; i++) {
        decompTrgswMcrt(bskCRT.bsk8[i], bsk.bsk[i], param);
        auto& bsk8D = bskCRT.bsk8[i];
        auto& bskNttD = bskCRT.bskCRT[i];
        for (size_t d = 0; d < param.d; d++) {
            auto& bsk8 = bsk8D[d];
            auto& bskNtt = bskNttD[d];
            NttNative24::applyNttForRgsw(bskNtt, bsk8);
        }
    }
}

void transferValueToIndex(Trlwe& output, Tlwe& input, const BootstrappingKeyMP& bskMP, const YatfheParameters& param) {
    TorusPolynomial v{param.N};
    generateTestPolynomialOne(v);
    ScaledTlwe inputModN2{param.N * 2, param.n};
    inverseTlwe(input);
    rescaleTlweToNewMod(inputModN2, input);
    genNoiselessTrlweSample(output, v, inputModN2);
    blindRotateMP21Ntt(output, bskMP.bskDft, inputModN2, param);
}

void transferValueToIndexRange(Trlwe& output, Tlwe& input, const Integer v, const BootstrappingKeyMP& bskMP, const YatfheParameters& param) {
    TorusPolynomial tv{param.N};
    generateTestPolynomialValue(tv, v);
    ScaledTlwe inputModN2{param.N * 2, param.n};
    // inverseTlwe(input);
    rescaleTlweToNewMod(inputModN2, input);
    genNoiselessTrlweSample(output, tv, inputModN2);
    blindRotateMP21Ntt(output, bskMP.bskDft, inputModN2, param);
}