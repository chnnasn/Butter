#pragma once

#include <cstdint>
#include <string_view>

#define BUTTER_VERSION_MAJOR 1
#define BUTTER_VERSION_MINOR 0
#define BUTTER_VERSION_PATCH 0
#define BUTTER_VERSION_STRING "1.0.0"

namespace butter {

struct Version {
    std::uint32_t major{BUTTER_VERSION_MAJOR};
    std::uint32_t minor{BUTTER_VERSION_MINOR};
    std::uint32_t patch{BUTTER_VERSION_PATCH};

    static constexpr Version current() noexcept {
        return {BUTTER_VERSION_MAJOR, BUTTER_VERSION_MINOR, BUTTER_VERSION_PATCH};
    }
    static constexpr std::string_view string() noexcept { return BUTTER_VERSION_STRING; }

    friend constexpr bool operator==(Version, Version) = default;
};

} // namespace butter
