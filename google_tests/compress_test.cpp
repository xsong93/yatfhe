#include <limits>
#include <sstream>
#include <stdexcept>

#include "gtest/gtest.h"
#include "yatfhe/ntt_hexl.h"
#include "yatfhe/trlwe.h"
#include "yautil/initializer.h"
#include "yautil/ya_serializer.h"

namespace {
    constexpr auto defaultQ = sizeof(Torus) == 4 ? Q_32 : Q_56;

    ChaCha20Seed fixedSeed() {
        ChaCha20Seed seed{};
        for (size_t i = 0; i < seed.size(); ++i) seed[i] = static_cast<uint8_t>(i);
        return seed;
    }

    void expectSameTrlwe(const Trlwe& expected, const Trlwe& actual) {
        ASSERT_EQ(expected.k, actual.k);
        ASSERT_EQ(expected.N, actual.N);
        ASSERT_EQ(expected.a.size(), actual.a.size());
        EXPECT_EQ(expected.b.coeffs, actual.b.coeffs);
        for (size_t i = 0; i < expected.a.size(); ++i) {
            EXPECT_EQ(expected.a[i].coeffs, actual.a[i].coeffs);
        }
    }

    void expectDecryption(const Trlwe& ct, const TrlweKey& key, const std::vector<Torus>& mu, int base) {
        IntPolynomial decoded(key.N);
        symDecTrlweToInt(decoded, ct, key, base);
        TorusPolynomial phase(key.N);
        symDecTrlweWoRounding(phase, ct, key);
        // A wrap of the NTT modulus costs one unit. It cannot happen on a 32-bit torus, see torus.h.
        const int64_t bound = (int64_t{1} << key.errorB) + (sizeof(Torus) == 4 ? 0 : 4);
        for (int i = 0; i < key.N; ++i) {
            SCOPED_TRACE(i);
            EXPECT_EQ(modSwitchFromTorus32(mu[i], base), decoded.coeffs[i]);
            const auto error = longModP(static_cast<int64_t>(phase.coeffs[i]) - mu[i], TORUS_Q);
            EXPECT_GE(error, -bound);
            EXPECT_LE(error, bound);
        }
    }
}

class TRLWE_COMPRESSION : public testing::Test {
    const int64_t savedQ = TORUS_Q;
    const Torus savedMin = TORUS_MIN;
    const Torus savedMax = TORUS_MAX;

protected:
    static void setModulus(int64_t q) {
        TORUS_Q = q;
        TORUS_MIN = static_cast<Torus>(-(q / 2));
        TORUS_MAX = static_cast<Torus>((q - 1) / 2);
    }

    void SetUp() override { setModulus(defaultQ); }

    void TearDown() override {
        TORUS_Q = savedQ;
        TORUS_MIN = savedMin;
        TORUS_MAX = savedMax;
    }
};

TEST_F(TRLWE_COMPRESSION, CHACHA20) {
    ChaCha20Rng seeded(ChaCha20Seed{});
    for (const uint32_t word : {0xade0b876u, 0x903df1a0u, 0xe56a5d40u, 0x28bd8653u,
                                0xb819d2bdu, 0x1aed8da0u, 0xccef36a8u, 0xc70d778bu}) {
        EXPECT_EQ(word, seeded());
    }
}

TEST_F(TRLWE_COMPRESSION, FIXEDMASK_ROT) {
#ifdef TORUS32
    const std::vector<Torus> first{-47448775, -367409703, -150749811, -917840712};
    const std::vector<Torus> second{-271043190, 1282072252, -864170830, 304409304};
#else
    const std::vector<Torus> first{-28774384702587591, -14956963913548403, -5947548575976054, -25637483140232014};
    const std::vector<Torus> second{-26070920044207317, -61321765777857, 10123967695520293, -17632556046211134};
#endif
    CompressedTrlwe packed(2, 4);
    packed.seed = fixedSeed();
    packed.b.coeffs = {1, 2, 3, 4};
    Trlwe stored(2, 4);
    stored.a[0].coeffs = first;
    stored.a[1].coeffs = second;
    stored.b = packed.b;

    Trlwe expanded, expandedAgain;
    decompressTrlwe(expanded, packed);
    decompressTrlwe(expandedAgain, packed);
    expectSameTrlwe(stored, expanded);
    expectSameTrlwe(expanded, expandedAgain);

    Trlwe rotatedStored(2, 4), rotatedExpanded(2, 4);
    rotateTrlwe(rotatedStored, stored, 1);
    rotateTrlwe(rotatedExpanded, expanded, 1);
    expectSameTrlwe(rotatedStored, rotatedExpanded);
}

TEST_F(TRLWE_COMPRESSION, ENC_DEC) {
    for (const int N : {1024, 2048}) {
        for (const int k : {1, 2}) {
            SCOPED_TRACE(testing::Message() << "N=" << N << ", k=" << k);
            YatfheParameters param;
            param.N = N;
            param.k = k;
            initYatfhe(param);
            TrlweKey key(param);
            for (int row = 0; row < k; ++row) {
                for (int i = 0; i < N; ++i) {
                    key.s[row].coeffs[i] = (i + row) % 3 != 0;
                }
                NttHexl::applyNtt(key.sDft[row], key.s[row]);
            }
            CompressedTrlwe packed(param);
            Trlwe expanded;
            std::vector<Torus> mu(N);
            const int pos = N - 1;
            mu[pos] = modSwitchToTorus32(-1, param.torusBase);
            symEncTrlweSingleSampleCompressed(packed, key, mu[pos], pos);
            const auto seed = packed.seed;
            decompressTrlwe(expanded, packed);
            expectDecryption(expanded, key, mu, param.torusBase);
            symEncTrlweSingleSampleCompressed(packed, key, mu[pos], pos);
            EXPECT_NE(seed, packed.seed);

            for (int i = 0; i < N; ++i) mu[i] = modSwitchToTorus32(i % param.torusBase, param.torusBase);
            symEncTrlweMultiSampleCompressed(packed, key, mu);
            decompressTrlwe(expanded, packed);
            expectDecryption(expanded, key, mu, param.torusBase);
        }
    }
}

TEST_F(TRLWE_COMPRESSION, MASK_DISTRIBUTION) {
    constexpr int64_t oddQ = 3 * (defaultQ / 4) + 1;
#ifdef TORUS32
    const std::vector<Torus> oddPrefix{489422137, 169461209, 386121101, -380969800};
#else
    const std::vector<Torus> oddPrefix{-19767185447846599, -5949764658807411, 3059650678764938, -16630283885491022};
#endif
    for (const auto q : {defaultQ, oddQ}) {
        SCOPED_TRACE(q);
        setModulus(q);
        CompressedTrlwe packed(2, 2048);
        packed.seed = fixedSeed();
        Trlwe expanded;
        decompressTrlwe(expanded, packed);
        if (q == oddQ) {
            const auto& first = expanded.a[0].coeffs;
            EXPECT_TRUE(std::equal(oddPrefix.begin(), oddPrefix.end(), first.begin()));
        }

        constexpr int numBins = 16;
        std::array<int, numBins> bins{};
        bool negative = false, positive = false;
        for (const auto& poly : expanded.a) {
            for (const auto coeff : poly.coeffs) {
                ASSERT_GE(coeff, TORUS_MIN);
                ASSERT_LE(coeff, TORUS_MAX);
                negative |= coeff < 0;
                positive |= coeff >= 0;
                const auto bin = (static_cast<int64_t>(coeff) - TORUS_MIN) * numBins / q;
                ++bins[bin];
            }
        }
        EXPECT_TRUE(negative);
        EXPECT_TRUE(positive);
        const double expected = static_cast<double>(packed.k * packed.N) / numBins;
        double chiSquare = 0;
        for (const int count : bins) {
            const double diff = count - expected;
            chiSquare += diff * diff / expected;
        }
        EXPECT_LT(chiSquare, 40.0);
    }
}

TEST_F(TRLWE_COMPRESSION, SERIALIZATION) {
    CompressedTrlwe packed(2, 4);
    packed.seed = fixedSeed();
    packed.b.coeffs = {TORUS_MIN, -1, 0, TORUS_MAX};
    std::stringstream stream;
    serialize(packed, stream);
    serialize(packed, stream);
    const auto bytes = stream.str();
    EXPECT_EQ(32 + 4 * sizeof(Torus), packed.payloadSizeBytes());
    const auto recordSize = packed.payloadSizeBytes() + 2 * sizeof(int);
    ASSERT_EQ(2 * recordSize, bytes.size());

    CompressedTrlwe restored;
    for (int i = 0; i < 2; ++i) {
        deserialize(restored, stream);
        EXPECT_EQ(packed.k, restored.k);
        EXPECT_EQ(packed.N, restored.N);
        EXPECT_EQ(packed.seed, restored.seed);
        EXPECT_EQ(packed.b.N, restored.b.N);
        EXPECT_EQ(packed.b.coeffs, restored.b.coeffs);
    }

    for (size_t size = 0; size < recordSize; ++size) {
        std::istringstream truncated(bytes.substr(0, size));
        EXPECT_THROW(deserialize(restored, truncated), std::runtime_error) << size;
    }
    std::istringstream throwing(bytes.substr(0, recordSize - 1));
    throwing.exceptions(std::ios::failbit | std::ios::badbit);
    EXPECT_THROW(deserialize(restored, throwing), std::runtime_error);

    const auto invalidDimensions = [&](int k, int N) {
        std::stringstream invalid;
        writePOD(invalid, k);
        writePOD(invalid, N);
        invalid << bytes.substr(2 * sizeof(int));
        EXPECT_THROW(deserialize(restored, invalid), std::runtime_error) << k << ", " << N;
    };
    invalidDimensions(0, 4);
    invalidDimensions(-1, 4);
    invalidDimensions(2, 0);
    invalidDimensions(2, -1);
    invalidDimensions(2, 3);
    invalidDimensions(2, 1 << 30);
    invalidDimensions(std::numeric_limits<int>::max(), 4);
    EXPECT_EQ(packed.seed, restored.seed);
    EXPECT_EQ(packed.b.coeffs, restored.b.coeffs);
}
