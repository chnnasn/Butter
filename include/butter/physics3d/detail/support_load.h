#pragma once

// Included inside butter::physics3d::World private section.
#ifdef BUTTER_PHYSICS3D_WORLD_IMPL

std::vector<std::uint32_t> support_order_;
std::vector<float> support_load_;
std::vector<std::size_t> support_indices_;

// Cold-start analytic support-load warm-start seeding for stacked 3D islands.
// Distributes gravitational weight down a directed support DAG (high-to-low along -gravity)
// so newly formed 3D stacks converge in fewer solver iterations.
bool apply_analytic_load_warmstart(std::span<const std::size_t> island_constraints,
                                   std::span<const std::uint32_t> island_bodies,
                                   float dt) {
    if (dt <= 0.0f || island_constraints.empty())
        return false;
    const float g_mag = config_.gravity.length();
    if (g_mag <= 1.0e-5f)
        return false;
    const Vec3 up = -(config_.gravity / g_mag);

    const std::size_t nb = island_bodies.size();
    if (nb < static_cast<std::size_t>(config_.adaptive.analytic_min_island_size) ||
        nb > static_cast<std::size_t>(config_.adaptive.analytic_max_island_size)) {
        return false;
    }

    // Check if island already has strong warm-start impulses; only seed cold contacts.
    bool has_cold_support = false;
    for (std::size_t ci : island_constraints) {
        const auto &c = constraints_[ci];
        if (std::abs(c.normal.dot(up)) < 0.7f)
            continue;
        float sum = 0.0f;
        for (int k = 0; k < c.count; ++k)
            sum += points_.hot[c.point_begin + static_cast<std::size_t>(k)].normal_impulse;
        if (sum < 1.0e-4f) {
            has_cold_support = true;
            break;
        }
    }
    if (!has_cold_support)
        return false;

    // Sort dynamic island bodies from top to bottom along `up`.
    auto &ordered = support_order_;
    ordered.assign(island_bodies.begin(), island_bodies.end());
    std::sort(ordered.begin(), ordered.end(), [&](std::uint32_t ia, std::uint32_t ib) {
        return bodies_[ia]->transform.position.dot(up) > bodies_[ib]->transform.position.dot(up);
    });

    auto &load = support_load_;
    load.assign(bodies_.size(), 0.0f);
    for (std::uint32_t bi : ordered) {
        const Body &b = *bodies_[bi];
        if (b.type == BodyType::Dynamic && b.inverse_mass > 0.0f && b.gravity_enabled)
            load[bi] = b.mass * g_mag * dt / (1.0f + std::max(0.0f, b.linear_damping) * dt);
    }

    for (std::uint32_t bi : ordered) {
        if (load[bi] <= 0.0f)
            continue;
        // Gather downward support constraints for body `bi`.
        auto &supports = support_indices_;
        supports.clear();
        for (std::size_t ci : island_constraints) {
            const auto &c = constraints_[ci];
            const bool bi_is_b = (c.body_b == bi && c.normal.dot(up) > 0.7f);
            const bool bi_is_a = (c.body_a == bi && c.normal.dot(up) < -0.7f);
            if (bi_is_b || bi_is_a)
                supports.push_back(ci);
        }
        if (supports.empty())
            continue;
        const float share = load[bi] / static_cast<float>(supports.size());
        for (std::size_t ci : supports) {
            const auto &c = constraints_[ci];
            const std::uint32_t below = (c.body_b == bi) ? c.body_a : c.body_b;
            if (bodies_[below]->type == BodyType::Dynamic)
                load[below] += share;
            const float per_pt = share / static_cast<float>(std::max(1, c.count));
            for (int k = 0; k < c.count; ++k) {
                auto &hp = points_.hot[c.point_begin + static_cast<std::size_t>(k)];
                if (hp.normal_impulse < per_pt * 0.5f)
                    hp.normal_impulse = per_pt;
            }
        }
    }
    ++step_statistics_.analytic_islands;
    return true;
}

#endif
