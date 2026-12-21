#pragma once

#include "butter/math/simd/simd.h"
#include <algorithm>
#include <cstddef>
#include <vector>

namespace butter::core {

// Structure-of-Arrays hot solver body data for cache-friendly batch integration & SIMD.
struct SolverBodies2D {
    std::vector<float> position_x;
    std::vector<float> position_y;
    std::vector<float> angle;
    std::vector<float> velocity_x;
    std::vector<float> velocity_y;
    std::vector<float> angular_velocity;
    std::vector<float> force_x;
    std::vector<float> force_y;
    std::vector<float> torque;
    std::vector<float> inverse_mass;
    std::vector<float> inverse_inertia;

    void resize(std::size_t n) {
        position_x.resize(n);
        position_y.resize(n);
        angle.resize(n);
        velocity_x.resize(n);
        velocity_y.resize(n);
        angular_velocity.resize(n);
        force_x.resize(n);
        force_y.resize(n);
        torque.resize(n);
        inverse_mass.resize(n);
        inverse_inertia.resize(n);
    }

    void clear() noexcept { resize(0); }
    std::size_t size() const noexcept { return position_x.size(); }

    void integrate_velocities_simd(float gx, float gy, float dt) noexcept {
        const std::size_t n = size();
        math::simd::integrate_velocities_2d(n, velocity_x.data(), velocity_y.data(),
                                            force_x.data(), force_y.data(),
                                            inverse_mass.data(), gx, gy, dt);
        for (std::size_t i = 0; i < n; ++i) {
            if (inverse_inertia[i] > 0.0f)
                angular_velocity[i] += torque[i] * inverse_inertia[i] * dt;
        }
    }

    void integrate_positions(float dt) noexcept {
        const std::size_t n = size();
        for (std::size_t i = 0; i < n; ++i) {
            if (inverse_mass[i] > 0.0f) {
                position_x[i] += velocity_x[i] * dt;
                position_y[i] += velocity_y[i] * dt;
                angle[i] += angular_velocity[i] * dt;
            }
        }
    }
};

struct SolverBodies3D {
    std::vector<float> position_x;
    std::vector<float> position_y;
    std::vector<float> position_z;
    std::vector<float> velocity_x;
    std::vector<float> velocity_y;
    std::vector<float> velocity_z;
    std::vector<float> angular_x;
    std::vector<float> angular_y;
    std::vector<float> angular_z;
    std::vector<float> force_x;
    std::vector<float> force_y;
    std::vector<float> force_z;
    std::vector<float> inverse_mass;

    void resize(std::size_t n) {
        position_x.resize(n);
        position_y.resize(n);
        position_z.resize(n);
        velocity_x.resize(n);
        velocity_y.resize(n);
        velocity_z.resize(n);
        angular_x.resize(n);
        angular_y.resize(n);
        angular_z.resize(n);
        force_x.resize(n);
        force_y.resize(n);
        force_z.resize(n);
        inverse_mass.resize(n);
    }

    void clear() noexcept { resize(0); }
    std::size_t size() const noexcept { return position_x.size(); }

    void integrate_velocities_simd(float gx, float gy, float gz, float dt) noexcept {
        math::simd::integrate_velocities_3d(size(), velocity_x.data(), velocity_y.data(),
                                            velocity_z.data(), force_x.data(), force_y.data(),
                                            force_z.data(), inverse_mass.data(), gx, gy, gz, dt);
    }

    void integrate_positions(float dt) noexcept {
        const std::size_t n = size();
        for (std::size_t i = 0; i < n; ++i) {
            if (inverse_mass[i] > 0.0f) {
                position_x[i] += velocity_x[i] * dt;
                position_y[i] += velocity_y[i] * dt;
                position_z[i] += velocity_z[i] * dt;
            }
        }
    }
};

} // namespace butter::core
