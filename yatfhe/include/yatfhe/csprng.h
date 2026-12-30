//
// ChaCha20-based CSPRNG.
//
#ifndef YATFHE_CSPRNG_H
#define YATFHE_CSPRNG_H

#include <array>
#include <cstdint>
#include <cstddef>
#include <stdexcept>

using ChaCha20Seed = std::array<uint8_t, 32>;
static_assert(sizeof(ChaCha20Seed) == 32);

ChaCha20Seed drawChaCha20Seed();

class ChaCha20Rng {
public:
    using result_type = uint32_t;

    ChaCha20Rng();
    explicit ChaCha20Rng(const ChaCha20Seed& seed);

    result_type operator()();

    static constexpr result_type min() { return 0; }
    static constexpr result_type max() { return UINT32_MAX; }

private:
    void refill();

    std::array<uint32_t, 16> state_{};
    std::array<uint32_t, 16> block_{};
    size_t blockPos_ = 16; // force a refill on first use
};

// A single stream spans all coefficients of a seeded mask.
class UniformMask {
    ChaCha20Rng rng;
    uint64_t q;
    uint64_t mask;
    int64_t minimum;

public:
    UniformMask(const ChaCha20Seed& seed, const int64_t modulus, const int64_t minimum) :
            rng(seed), q(modulus), mask(q - 1), minimum(minimum) {
        for (int shift = 1; shift < 64; shift *= 2) {
            mask |= mask >> shift;
        }
    }

    int64_t operator()() {
        uint64_t sample;
        do {
            // Each attempt consumes a fixed number of words, low word first.
            sample = rng();
            if (mask > UINT32_MAX) {
                sample |= static_cast<uint64_t>(rng()) << 32;
            }
            sample &= mask;
        } while (sample >= q);
        return static_cast<int64_t>(sample) + minimum;
    }
};

#endif //YATFHE_CSPRNG_H
