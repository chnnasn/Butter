#pragma once

#include <algorithm>
#include <cmath>
#include <cstdint>

namespace butter {

enum class CombineMode : std::uint8_t {
    Average = 0,
    Minimum = 1,
    Maximum = 2,
    Multiply = 3,
    GeometricMean = 4
};

inline float combine_material_values(float a, float b, CombineMode mode) noexcept {
    switch (mode) {
    case CombineMode::Average:
        return 0.5f * (a + b);
    case CombineMode::Minimum:
        return std::min(a, b);
    case CombineMode::Maximum:
        return std::max(a, b);
    case CombineMode::Multiply:
        return a * b;
    case CombineMode::GeometricMean:
        return std::sqrt(std::max(0.0f, a * b));
    }
    return std::sqrt(std::max(0.0f, a * b));
}

// Higher-precedence combine mode wins when two materials disagree:
// Minimum > Multiply > GeometricMean > Average > Maximum (classic game-engine rule for ice/bouncy).
inline CombineMode resolve_combine_mode(CombineMode a, CombineMode b, CombineMode default_mode) noexcept {
    if (a == b)
        return a;
    if (a != default_mode && b == default_mode)
        return a;
    if (b != default_mode && a == default_mode)
        return b;
    auto rank = [](CombineMode m) -> int {
        switch (m) {
        case CombineMode::Minimum: return 4;
        case CombineMode::Multiply: return 3;
        case CombineMode::GeometricMean: return 2;
        case CombineMode::Average: return 1;
        case CombineMode::Maximum: return 0;
        }
        return 0;
    };
    return rank(a) >= rank(b) ? a : b;
}

struct Material {
    float friction{0.5f};
    float restitution{0.0f};
    float density{1.0f};
    bool is_trigger{false};
    float static_friction{0.5f};
    float rolling_friction{0.0f};
    float restitution_threshold{1.0f};
    float surface_velocity{0.0f};
    CombineMode friction_combine{CombineMode::GeometricMean};
    CombineMode restitution_combine{CombineMode::Maximum};

    constexpr Material() = default;
    constexpr Material(float friction, float restitution, float density = 1.0f)
        : friction(friction), restitution(restitution), density(density),
          static_friction(friction) {}

    Material &set_friction(float value) noexcept {
        friction = value;
        static_friction = value;
        return *this;
    }
    Material &set_static_friction(float value) noexcept { static_friction = value; return *this; }
    Material &set_rolling_friction(float value) noexcept { rolling_friction = value; return *this; }
    Material &set_restitution(float value) noexcept { restitution = value; return *this; }
    Material &set_restitution_threshold(float value) noexcept { restitution_threshold = value; return *this; }
    Material &set_surface_velocity(float value) noexcept { surface_velocity = value; return *this; }
    Material &set_density(float value) noexcept { density = value; return *this; }
    Material &set_friction_combine(CombineMode mode) noexcept { friction_combine = mode; return *this; }
    Material &set_restitution_combine(CombineMode mode) noexcept { restitution_combine = mode; return *this; }

    static float combine_friction(const Material &a, const Material &b) noexcept {
        const CombineMode mode = resolve_combine_mode(
            a.friction_combine, b.friction_combine, CombineMode::GeometricMean);
        return std::max(0.0f, combine_material_values(a.friction, b.friction, mode));
    }

    static float combine_restitution(const Material &a, const Material &b) noexcept {
        const CombineMode mode = resolve_combine_mode(
            a.restitution_combine, b.restitution_combine, CombineMode::Maximum);
        return std::clamp(combine_material_values(a.restitution, b.restitution, mode), 0.0f, 1.0f);
    }

    static float combine_surface_velocity(const Material &a, const Material &b) noexcept {
        return a.surface_velocity - b.surface_velocity;
    }
};

} // namespace butter
