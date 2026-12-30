//
// Created by xintong on 10/27/25.
//

#include "yautil/ya_serializer.h"
#include <utility>

namespace {
    std::ofstream openForWrite(const std::string& filename) {
        std::ofstream os(filename, std::ios::binary | std::ios::trunc);
        if (!os) throw std::runtime_error("Failed to open file for writing: " + filename);
        return os;
    }

    void closeChecked(std::ofstream& os, const std::string& filename) {
        os.close();
        if (!os) throw std::runtime_error("Failed to write file: " + filename);
    }
}

// Serialize NttPolynomial
void serialize(const NttPolynomial& p, std::ostream& os) {
    writePOD(os, p.N);
    os.write(reinterpret_cast<const char*>(p.coeffs.data()), p.N * sizeof(NttType));
}

void deserialize(NttPolynomial& p, std::istream& is) {
    readPOD(is, p.N);
    p.coeffs.resize(p.N);
    is.read(reinterpret_cast<char*>(p.coeffs.data()), p.N * sizeof(NttType));
}

// Serialize TorusPolynomial
void serialize(const TorusPolynomial& p, std::ostream& os) {
    writePOD(os, p.N);
    os.write(reinterpret_cast<const char*>(p.coeffs.data()), p.N * sizeof(Torus));
}

void deserialize(TorusPolynomial& p, std::istream& is) {
    readPOD(is, p.N);
    p.coeffs.resize(p.N);
    is.read(reinterpret_cast<char*>(p.coeffs.data()), p.N * sizeof(Torus));
}

// Serialize DecompPolynomial
void serialize(const DecompPolynomial& p, std::ostream& os) {
    writePOD(os, p.N);
    os.write(reinterpret_cast<const char*>(p.coeffs.data()), p.N * sizeof(Decomp));
}

void deserialize(DecompPolynomial& p, std::istream& is) {
    readPOD(is, p.N);
    p.coeffs.resize(p.N);
    is.read(reinterpret_cast<char*>(p.coeffs.data()), p.N * sizeof(Decomp));
}

// Serialize Trlwe
void serialize(const Trlwe& t, std::ostream& os) {
    writePOD(os, t.k);
    writePOD(os, t.N);
    serialize(t.b, os);
    writePOD(os, static_cast<int>(t.a.size()));
    for (const auto& poly : t.a) serialize(poly, os);
}

void deserialize(Trlwe& t, std::istream& is) {
    readPOD(is, t.k);
    readPOD(is, t.N);
    deserialize(t.b, is);
    int a_size;
    readPOD(is, a_size);
    t.a.resize(a_size);
    for (auto& poly : t.a) deserialize(poly, is);
}

void serialize(const CompressedTrlwe& t, std::ostream& os) {
    writePOD(os, t.k);
    writePOD(os, t.N);
    os.write(reinterpret_cast<const char*>(t.seed.data()), t.seed.size());
    os.write(reinterpret_cast<const char*>(t.b.coeffs.data()), t.N * sizeof(Torus));
}

void deserialize(CompressedTrlwe& t, std::istream& is) {
    constexpr size_t maxExpandedBytes = 64 * 1024 * 1024;
    try {
        int k{}, N{};
        readPOD(is, k);
        readPOD(is, N);
        if (!is) {
            throw std::runtime_error("Truncated compressed TRLWE header");
        }
        if (k <= 0 || N <= 0 || (N & (N - 1)) != 0 ||
            static_cast<size_t>(N) > maxExpandedBytes / sizeof(Torus)) {
            throw std::runtime_error("Invalid compressed TRLWE dimensions");
        }
        const size_t polyBytes = static_cast<size_t>(N) * sizeof(Torus);
        if (static_cast<size_t>(k) + 1 > maxExpandedBytes / (polyBytes + sizeof(TorusPolynomial))) {
            throw std::runtime_error("Compressed TRLWE exceeds the expanded size limit");
        }
        ChaCha20Seed seed;
        if (!is.read(reinterpret_cast<char*>(seed.data()), seed.size())) {
            throw std::runtime_error("Truncated compressed TRLWE seed");
        }
        CompressedTrlwe result(k, N);
        result.seed = seed;
        if (!is.read(reinterpret_cast<char*>(result.b.coeffs.data()), polyBytes)) {
            throw std::runtime_error("Truncated compressed TRLWE body");
        }
        t = std::move(result);
    } catch (const std::ios_base::failure&) {
        throw std::runtime_error("Failed to read compressed TRLWE");
    }
}

namespace {
    constexpr size_t maxKeyBytes = uint64_t{4} << 30;
    constexpr size_t maxRowBytes = 64 * 1024 * 1024;

    template<typename Key, typename Read>
    void readCompressedKey(Key& key, std::istream& is, const Read& read) {
        try {
            Key result;
            int count{};
            readPOD(is, count);
            if (!is || count <= 0) {
                throw std::runtime_error("Invalid compressed key count");
            }
            read(result, count);
            key = std::move(result);
        } catch (const std::ios_base::failure&) {
            throw std::runtime_error("Failed to read compressed key");
        }
    }
}

void serialize(const CompressedBootstrappingKeyMP& key, std::ostream& os) {
    writePOD(os, static_cast<int>(key.rows.size()));
    writePOD(os, key.group);
    writePOD(os, key.k);
    writePOD(os, key.N);
    writePOD(os, key.level);
    writePOD(os, static_cast<uint8_t>(key.isHalf));
    writePOD(os, key.signs);
    for (const auto& index : key.rows) {
        for (const auto& row : index) {
            serialize(row, os);
        }
    }
}

void deserialize(CompressedBootstrappingKeyMP& key, std::istream& is) {
    readCompressedKey(key, is, [&](CompressedBootstrappingKeyMP& result, const int count) {
        uint8_t half{};
        int signs{};
        readPOD(is, result.group);
        readPOD(is, result.k);
        readPOD(is, result.N);
        readPOD(is, result.level);
        readPOD(is, half);
        readPOD(is, signs);
        if (!is || half > 1 || signs != result.signs || result.group <= 0 || result.group >= 31 ||
            result.k <= 0 || result.level <= 0 || result.level > 8 * sizeof(Torus) ||
            result.N <= 0 || (result.N & (result.N - 1)) != 0) {
            throw std::runtime_error("Invalid compressed bootstrapping key header");
        }
        result.isHalf = half;
        const size_t polyBytes = static_cast<size_t>(result.N) * sizeof(NttType) + sizeof(NttPolynomial);
        const size_t polys = static_cast<size_t>(result.k) + 1;
        if (polys > maxRowBytes / polyBytes || result.rowsPerIndex() > maxKeyBytes / polyBytes / polys / count) {
            throw std::runtime_error("Compressed bootstrapping key exceeds the expanded size limit");
        }
        for (int i = 0; i < count; ++i) {
            auto& rows = result.rows.emplace_back();
            for (size_t j = 0; j < result.rowsPerIndex(); ++j) {
                auto& row = rows.emplace_back();
                deserialize(row, is);
                if (row.k != result.k || row.N != result.N) {
                    throw std::runtime_error("Inconsistent compressed bootstrapping row");
                }
            }
        }
    });
}

void serialize(const CompressedTlweKeySwitchingKey& key, std::ostream& os) {
    writePOD(os, static_cast<int>(key.rows.size()));
    writePOD(os, key.nTargetKey);
    writePOD(os, key.level);
    for (const auto& row : key.rows) {
        os.write(reinterpret_cast<const char*>(row.seed.data()), row.seed.size());
        os.write(reinterpret_cast<const char*>(row.bodies.data()), row.bodies.size() * sizeof(LweTorus));
    }
}

void deserialize(CompressedTlweKeySwitchingKey& key, std::istream& is) {
    readCompressedKey(key, is, [&](CompressedTlweKeySwitchingKey& result, const int count) {
        readPOD(is, result.nTargetKey);
        readPOD(is, result.level);
        if (!is || result.nTargetKey <= 0 || result.level <= 0 || result.level > 8 * sizeof(LweTorus)) {
            throw std::runtime_error("Invalid compressed key switching header");
        }
        const size_t bytes = sizeof(Tlwe) + static_cast<size_t>(result.nTargetKey) * sizeof(LweTorus);
        if (bytes > maxRowBytes || result.level > maxKeyBytes / bytes / count) {
            throw std::runtime_error("Compressed key switching key exceeds the expanded size limit");
        }
        for (int i = 0; i < count; ++i) {
            auto& row = result.rows.emplace_back();
            row.bodies.resize(result.level);
            if (!is.read(reinterpret_cast<char*>(row.seed.data()), row.seed.size()) ||
                !is.read(reinterpret_cast<char*>(row.bodies.data()), result.level * sizeof(LweTorus))) {
                throw std::runtime_error("Truncated compressed key switching row");
            }
        }
    });
}

// Serialize TrlweDft
void serialize(const TrlweDft& t, std::ostream& os) {
    writePOD(os, t.k);
    writePOD(os, t.a_initialized);
    serialize(t.b, os);
    if (t.a_initialized) {
        writePOD(os, static_cast<int>(t.a.size()));
        for (const auto& poly : t.a) serialize(poly, os);
    }
}

void deserialize(TrlweDft& t, std::istream& is) {
    readPOD(is, t.k);
    readPOD(is, t.a_initialized);
    deserialize(t.b, is);
    if (t.a_initialized) {
        int a_size;
        readPOD(is, a_size);
        t.a.resize(a_size);
        for (auto& poly : t.a) deserialize(poly, is);
    } else {
        t.a.clear();
    }
}

// Serialize TrlevDft
void serialize(const TrlevDft& t, std::ostream& os) {
    writePOD(os, t.l);
    writePOD(os, static_cast<int>(t.trlweDfts.size()));
    for (const auto& trlweDft : t.trlweDfts) serialize(trlweDft, os);
}

void deserialize(TrlevDft& t, std::istream& is) {
    readPOD(is, t.l);
    int trlweDfts_size;
    readPOD(is, trlweDfts_size);
    t.trlweDfts.resize(trlweDfts_size);
    for (auto& trlweDft : t.trlweDfts) deserialize(trlweDft, is);
}

// Serialize Trlev (plaintext domain)
void serialize(const Trlev& t, std::ostream& os) {
    writePOD(os, t.l);
    writePOD(os, static_cast<int>(t.trlwes.size()));
    for (const auto& trlwe : t.trlwes) serialize(trlwe, os);
}

void deserialize(Trlev& t, std::istream& is) {
    readPOD(is, t.l);
    int trlwes_size;
    readPOD(is, trlwes_size);
    t.trlwes.resize(trlwes_size);
    for (auto& trlwe : t.trlwes) deserialize(trlwe, is);
}

// Serialize TrgswMP
void serialize(const TrgswMP& t, std::ostream& os) {
    writePOD(os, t.l);
    writePOD(os, t.k);
    writePOD(os, t.isHalf);
    // Serialize c (vector<vector<Trlwe>>)
    if (!t.isHalf) {
        writePOD(os, static_cast<int>(t.c.size()));
        for (const auto &inner: t.c) {
            writePOD(os, static_cast<int>(inner.size()));
            for (const auto &trlwe: inner) serialize(trlwe, os);
        }
    }
    // Serialize cPrime (vector<Trlwe>)
    writePOD(os, static_cast<int>(t.cPrime.size()));
    for (const auto& trlwe : t.cPrime) serialize(trlwe, os);
}

void deserialize(TrgswMP& t, std::istream& is) {
    readPOD(is, t.l);
    readPOD(is, t.k);
    readPOD(is, t.isHalf);

    // Only deserialize c if !isHalf (mirror serialization)
    if (!t.isHalf) {
        int outer_size;
        readPOD(is, outer_size);
        t.c.resize(outer_size);
        for (auto& inner : t.c) {
            int inner_size;
            readPOD(is, inner_size);
            inner.resize(inner_size);
            for (auto& trlwe : inner) deserialize(trlwe, is);
        }
    } else {
        t.c.clear();  // Ensure c is empty if isHalf
    }

    // Deserialize cPrime
    int cPrime_size;
    readPOD(is, cPrime_size);
    t.cPrime.resize(cPrime_size);
    for (auto& trlwe : t.cPrime) deserialize(trlwe, is);
}

// Serialize TrgswMPDft
void serialize(const TrgswMPDft& t, std::ostream& os) {
    writePOD(os, t.l);
    writePOD(os, t.k);
    writePOD(os, t.isHalf);
    // Serialize c (vector<vector<TrlweDft>>)
    if (!t.isHalf) {
        writePOD(os, static_cast<int>(t.c.size()));
        for (const auto &inner: t.c) {
            writePOD(os, static_cast<int>(inner.size()));
            for (const auto &trlwe: inner) serialize(trlwe, os);
        }
    }
    // Serialize cPrime (vector<TrlweDft>)
    writePOD(os, static_cast<int>(t.cPrime.size()));
    for (const auto& trlwe : t.cPrime) serialize(trlwe, os);
}

void deserialize(TrgswMPDft& t, std::istream& is) {
    readPOD(is, t.l);
    readPOD(is, t.k);
    readPOD(is, t.isHalf);

    // Only deserialize c if !isHalf (mirror serialization)
    if (!t.isHalf) {
        int outer_size;
        readPOD(is, outer_size);
        t.c.resize(outer_size);
        for (auto& inner : t.c) {
            int inner_size;
            readPOD(is, inner_size);
            inner.resize(inner_size);
            for (auto& trlwe : inner) deserialize(trlwe, is);
        }
    } else {
        t.c.clear();  // Ensure c is empty if isHalf
    }

    // Deserialize cPrime
    int cPrime_size;
    readPOD(is, cPrime_size);
    t.cPrime.resize(cPrime_size);
    for (auto& trlwe : t.cPrime) deserialize(trlwe, is);
}

void serializeBskWWL24(const BootstrappingKeyWWL24& t, const std::string& filename) {
    auto os = openForWrite(filename);
    for (auto i = 0; i < t.n; i++) {
        serialize(t.bskDft[i], os);
    }
    serialize(t.s2Dft, os);
    writePOD(os, t.n);
    writePOD(os, t.group);
    closeChecked(os, filename);
}

void deserializeBskWWL24(BootstrappingKeyWWL24& bsk, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    bsk.bskDft.resize(n);  // Initialize outer vector (size = n)

    for (int i = 0; i < n; i++) {
        deserialize(bsk.bskDft[i], inFile);  // Read TrgswMPDft in order
    }
    deserialize(bsk.s2Dft, inFile);

    // Read remaining fields (n, group, isHalf) if they were serialized
    readPOD(inFile, bsk.n);
    readPOD(inFile, bsk.group);
    inFile.close();
}

void serializeBskWWL24Alt(const BootstrappingKeyWWL24Alt& t, const std::string& filename) {
    auto os = openForWrite(filename);
    for (auto i = 0; i < t.n; i++) {
        serialize(t.trgsws[i], os);
    }
    serialize(t.s2Dft, os);
    writePOD(os, t.n);
    writePOD(os, t.group);
    closeChecked(os, filename);
}

void deserializeBskWWL24Alt(BootstrappingKeyWWL24Alt& bsk, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    bsk.trgsws.resize(n);  // Initialize outer vector (size = n)

    for (int i = 0; i < n; i++) {
        deserialize(bsk.trgsws[i], inFile);
    }
    deserialize(bsk.s2Dft, inFile);

    // Read remaining fields (n, group, isHalf) if they were serialized
    readPOD(inFile, bsk.n);
    readPOD(inFile, bsk.group);
    inFile.close();
}

void serializeBskMP(const BootstrappingKeyMP& t, const std::string& filename) {
    auto os = openForWrite(filename);
    for (auto i = 0; i < t.n; i++) {
        serialize(t.bskDft[i][0], os);
    }
    writePOD(os, t.n);
    writePOD(os, t.group);
    writePOD(os, t.isHalf);
    closeChecked(os, filename);
}

void deserializeBskMP(BootstrappingKeyMP& bsk, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    bsk.bskDft.resize(n);  // Initialize outer vector (size = n)

    for (int i = 0; i < n; i++) {
        bsk.bskDft[i].resize(1);       // Initialize inner vector (size = 1)
        deserialize(bsk.bskDft[i][0], inFile);  // Read TrgswMPDft in order
    }

    // Read remaining fields (n, group, isHalf) if they were serialized
    readPOD(inFile, bsk.n);
    readPOD(inFile, bsk.group);
    readPOD(inFile, bsk.isHalf);
    inFile.close();
}

void serializeBskMPOpt(const BootstrappingKeyMPOpt& t, const std::string& filename) {
    auto os = openForWrite(filename);
    serialize(t.bskFirst[0], os);
    for (auto i = 0; i < t.n - 1; i++) {
        serialize(t.bskDft[i][0], os);
    }
    writePOD(os, t.n);
    writePOD(os, t.group);
    closeChecked(os, filename);
}

void deserializeBskMPOpt(BootstrappingKeyMPOpt& bskOpt, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    bskOpt.bskFirst.resize(1);      // bskFirst is a vector of size 1
    bskOpt.bskDft.resize(n - 1);     // bskDft has n-1 elements

    // Step 1: Deserialize bskFirst[0]
    deserialize(bskOpt.bskFirst[0], inFile);

    // Step 2: Deserialize bskDft[i][0]
    for (int i = 0; i < n - 1; i++) {
        bskOpt.bskDft[i].resize(1);  // Each bskDft[i] is a vector of size 1
        deserialize(bskOpt.bskDft[i][0], inFile);
    }

    // Step 3: Deserialize remaining fields (n, group)
    readPOD(inFile, bskOpt.n);
    readPOD(inFile, bskOpt.group);
    inFile.close();
}

void serializeBskMPLazy(const BootstrappingKeyMPLazy& t, const std::string& filename) {
    auto os = openForWrite(filename);
    serialize(t.bskFirst[0], os);
    for (auto i = 0; i < t.n - 1; i++) {
        serialize(t.bskTrim[i][0], os);
    }
    for (auto i = 0; i < t.n - 1; i++) {
        for (auto lvl = 0; lvl < t.level; lvl++) {
            serializeNestedVector(t.bskDecompA[t.decompIndex(i, lvl)], os);
        }
    }
    writePOD(os, t.n);
    writePOD(os, t.level);
    writePOD(os, t.group);
    writePOD(os, t.initialized);
    closeChecked(os, filename);
}

void deserializeBskMPLazy(BootstrappingKeyMPLazy& bskLazy, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    bskLazy.bskFirst.resize(1);       // bskFirst is a vector of size 1
    bskLazy.bskTrim.resize(n - 1);    // bskTrim has n-1 elements

    // Step 1: Deserialize bskFirst[0]
    deserialize(bskLazy.bskFirst[0], inFile);

    // Step 2: Deserialize bskTrim[i][0]
    for (int i = 0; i < n - 1; ++i) {
        bskLazy.bskTrim[i].resize(1);  // Each bskTrim[i] is a vector of size 1
        deserialize(bskLazy.bskTrim[i][0], inFile);
    }
    
    bskLazy.level = bskLazy.bskTrim[0][0].l;
    bskLazy.group = 1;
    bskLazy.bskDecompA.resize(static_cast<size_t>(n - 1) * bskLazy.level); // bskDecompA has (n-1)*level cells

    // Step 3: Deserialize bskDecompA[i][lvl]
    for (int i = 0; i < n - 1; ++i) {
        for (int lvl = 0; lvl < bskLazy.level; ++lvl) {
            deserializeNestedVector(bskLazy.bskDecompA[bskLazy.decompIndex(i, lvl)], inFile);
        }
    }

    // Step 4: Deserialize metadata (n, level, group, initialized)
    readPOD(inFile, bskLazy.n);
    readPOD(inFile, bskLazy.level);
    readPOD(inFile, bskLazy.group);
    readPOD(inFile, bskLazy.initialized);
    inFile.close();
}

void serializeBskLazyPipe(const BootstrappingKeyMPLazyPipe& t, const std::string& filename) {
    auto os = openForWrite(filename);

    writePOD(os, t.level);

    // Step 1: Write bskFirst[0] and s2 (written outside loop)
    serialize(t.bskFirst[0], os);
    serialize(t.s2Dft, os);

    // Step 2: Write alternating pattern
    for (int i = 0; i < t.n - 1; ++i) {

        // Write bsk
        for (auto lvl = 0; lvl < t.level; lvl++) {
            serializeNestedVector(t.bskDecompA[t.decompIndex(i, lvl)], os);
            // serialize(t.bskB[t.decompIndex(i, lvl)], os);
            serializeNestedVector(t.bskDecompB[t.decompIndex(i, lvl)], os);
        }
    }
    closeChecked(os, filename);
}

void deserializeBskLazyPipe(BootstrappingKeyMPLazyPipe& bskLazy, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    readPOD(inFile, bskLazy.level);

    // Resize vectors to match serialization structure
    bskLazy.bskFirst.resize(1);

    // Step 1: Read bskFirst[0] and s2 (written outside loop)
    deserialize(bskLazy.bskFirst[0], inFile);
    deserialize(bskLazy.s2Dft, inFile);

    bskLazy.group = 1;
    bskLazy.bskDecompA.resize(static_cast<size_t>(n - 1) * bskLazy.level);
    // bskLazy.bskB.resize(static_cast<size_t>(n - 1) * bskLazy.level);
    bskLazy.bskDecompB.resize(static_cast<size_t>(n - 1) * bskLazy.level);

    // Step 2: Read alternating pattern
    for (int i = 0; i < n - 1; ++i) {

        // Read bsk
        for (auto lvl = 0; lvl < bskLazy.level; lvl++) {
            deserializeNestedVector(bskLazy.bskDecompA[bskLazy.decompIndex(i, lvl)], inFile);
            // deserialize(bskLazy.bskB[bskLazy.decompIndex(i, lvl)], inFile);
            deserializeNestedVector(bskLazy.bskDecompB[bskLazy.decompIndex(i, lvl)], inFile);
        }
    }

    inFile.close();
}

void serializeBskLazyPipeAlt(const BootstrappingKeyMPLazyPipeAlt& t, const std::string& filename) {
    auto os = openForWrite(filename);

    // Step 1: Write s2Dft
    serialize(t.s2Dft, os);

    // Step 2: Write bskPrime[i] (all n components, the first for the derivation)
    for (int i = 0; i < t.n; ++i) {
        serialize(t.bskPrime[i], os);
    }

    // Step 3: Write meta data
    writePOD(os, t.level);
    writePOD(os, t.group);
    closeChecked(os, filename);
}

void deserializeBskLazyPipeAlt(BootstrappingKeyMPLazyPipeAlt& bskLazy, const std::string& filename, const int n) {
    std::ifstream inFile(filename, std::ios::binary);
    if (!inFile) throw std::runtime_error("Failed to open file");

    // Resize vectors to match serialization structure
    bskLazy.bskPrime.resize(n);

    // Step 1: Read s2Dft
    deserialize(bskLazy.s2Dft, inFile);

    // Step 2: Read bskPrime[i] (all n components)
    for (int i = 0; i < n; ++i) {
        deserialize(bskLazy.bskPrime[i], inFile);
    }

    // Step 3: Read meta data
    bskLazy.n = n;
    readPOD(inFile, bskLazy.level);
    readPOD(inFile, bskLazy.group);
    inFile.close();
}