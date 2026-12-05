#pragma once

#include <algorithm>
#include <cmath>

namespace butter::physics3d {

struct ContactSoftness {
    float bias_rate{0};
    float mass_scale{1};
    float impulse_scale{0};

    static ContactSoftness make(float hertz, float damping_ratio, float dt) {
        if (hertz <= 0.0f || dt <= 0.0f)
            return {};
        const float omega = 2.0f * 3.14159265358979323846f * hertz;
        const float a1 = 2.0f * damping_ratio + dt * omega;
        const float a2 = dt * omega * a1;
        const float a3 = 1.0f / (1.0f + a2);
        return {omega / std::max(a1, 1.0e-6f), a2 * a3, a3};
    }
};

} // namespace butter::physics3d
