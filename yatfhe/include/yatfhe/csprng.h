//
// ChaCha20-based CSPRNG.
//
#ifndef YATFHE_CSPRNG_H
#define YATFHE_CSPRNG_H

#include <array>
#include <cstdint>
#include <cstddef>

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

#endif //YATFHE_CSPRNG_H
