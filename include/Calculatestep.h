#pragma once
#include <iostream>
#include <algorithm>
#include <stdexcept>
#include <vector>
#include "Particle.h"
#include "Node.h"
#include "Config.h"
#include "Constitution.h"
#include <cmath>
#include <BCParticle.h>
using namespace MPM;
using namespace MPM::Data;



// ================================================================
// MLS 边界点从属更新工具
// 目的：替代原来的“边界点用节点速度独立积分”方法。
// 初始化时，对每个 BC_Particle 找附近真实物质点并计算固定权重 W；
// 每一步用 X_b = sum(W_p * X_p) 直接由真实物质点当前位置重构边界点。
// 这里只使用 x-y 平面坐标计算二维 MLS 权重；z 坐标用相同权重重构。
// ================================================================
namespace BoundaryMLS {
    constexpr double singular_tol = 1.0e-12;

    inline double sqr(const double x) { return x * x; }

    inline bool solve2x2(double A[2][2], const double b[2], double x[2]) {
        const double det = A[0][0] * A[1][1] - A[0][1] * A[1][0];
        if (std::fabs(det) < singular_tol) {
            return false;
        }
        x[0] = ( b[0] * A[1][1] - A[0][1] * b[1]) / det;
        x[1] = (-b[0] * A[1][0] + A[0][0] * b[1]) / det;
        return true;
    }

    inline bool solve3x3(double A[3][3], const double b[3], double x[3]) {
        double M[3][4] = {
            {A[0][0], A[0][1], A[0][2], b[0]},
            {A[1][0], A[1][1], A[1][2], b[1]},
            {A[2][0], A[2][1], A[2][2], b[2]}
        };
        for (int col = 0; col < 3; ++col) {
            int pivot = col;
            double max_abs = std::fabs(M[col][col]);
            for (int r = col + 1; r < 3; ++r) {
                const double v = std::fabs(M[r][col]);
                if (v > max_abs) {
                    max_abs = v;
                    pivot = r;
                }
            }
            if (max_abs < singular_tol) {
                return false;
            }
            if (pivot != col) {
                for (int c = col; c < 4; ++c) {
                    std::swap(M[col][c], M[pivot][c]);
                }
            }
            const double div = M[col][col];
            for (int c = col; c < 4; ++c) {
                M[col][c] /= div;
            }
            for (int r = 0; r < 3; ++r) {
                if (r == col) continue;
                const double factor = M[r][col];
                for (int c = col; c < 4; ++c) {
                    M[r][c] -= factor * M[col][c];
                }
            }
        }
        x[0] = M[0][3];
        x[1] = M[1][3];
        x[2] = M[2][3];
        return true;
    }

    inline double distance_weight(const double dx, const double dy, const double radius) {
        if (radius <= 0.0) return 1.0;
        const double r2 = (dx * dx + dy * dy) / (radius * radius);
        return std::exp(-r2);
    }

    inline std::vector<int> find_hosts(const BC_Particle& bp,
                                       const double support_radius,
                                       const int min_hosts,
                                       const int max_hosts) {
        struct Candidate { int id; double d2; };
        std::vector<Candidate> candidates;
        candidates.reserve(Config::mp_num);
        for (int i = 0; i < Config::mp_num; ++i) {
            const Particle& mp = particle_list[i];
            if (!mp.is_active) continue;
            const double dx = mp.Xp0[0] - bp.Xp0[0];
            const double dy = mp.Xp0[1] - bp.Xp0[1];
            candidates.push_back({i, dx * dx + dy * dy});
        }
        std::sort(candidates.begin(), candidates.end(), [](const Candidate& a, const Candidate& b) {
            return a.d2 < b.d2;
        });

        std::vector<int> host;
        const double r2 = support_radius * support_radius;
        for (const auto& c : candidates) {
            if (c.d2 <= r2) host.push_back(c.id);
        }
        if (static_cast<int>(host.size()) < min_hosts) {
            host.clear();
            const int n_take = std::min(min_hosts, static_cast<int>(candidates.size()));
            for (int i = 0; i < n_take; ++i) host.push_back(candidates[i].id);
        }
        if (static_cast<int>(host.size()) > max_hosts) {
            host.clear();
            const int n_take = std::min(max_hosts, static_cast<int>(candidates.size()));
            for (int i = 0; i < n_take; ++i) host.push_back(candidates[i].id);
        }
        return host;
    }

    inline bool compute_2d_weights(BC_Particle& bp,
                                   const std::vector<int>& host,
                                   const double support_radius,
                                   std::vector<double>& weights) {
        weights.assign(host.size(), 0.0);
        if (host.size() < 3) return false;
        const double h = Config::mesh_size;
        double A[3][3] = {};
        std::vector<double> xi(host.size(), 0.0);
        std::vector<double> eta(host.size(), 0.0);
        std::vector<double> omega(host.size(), 1.0);
        for (int k = 0; k < static_cast<int>(host.size()); ++k) {
            const Particle& mp = particle_list[host[k]];
            const double dx = mp.Xp0[0] - bp.Xp0[0];
            const double dy = mp.Xp0[1] - bp.Xp0[1];
            xi[k] = dx / h;
            eta[k] = dy / h;
            omega[k] = distance_weight(dx, dy, support_radius);
            const double q0 = 1.0, q1 = xi[k], q2 = eta[k];
            A[0][0] += omega[k] * q0 * q0;
            A[0][1] += omega[k] * q0 * q1;
            A[0][2] += omega[k] * q0 * q2;
            A[1][1] += omega[k] * q1 * q1;
            A[1][2] += omega[k] * q1 * q2;
            A[2][2] += omega[k] * q2 * q2;
        }
        A[1][0] = A[0][1];
        A[2][0] = A[0][2];
        A[2][1] = A[1][2];

        const double qb[3] = {1.0, 0.0, 0.0};
        double c[3] = {};
        if (!solve3x3(A, qb, c)) return false;
        for (int k = 0; k < static_cast<int>(host.size()); ++k) {
            weights[k] = omega[k] * (c[0] + c[1] * xi[k] + c[2] * eta[k]);
        }
        return true;
    }

    inline bool compute_1d_weights(BC_Particle& bp,
                                   const std::vector<int>& host,
                                   const double support_radius,
                                   const int direction,
                                   std::vector<double>& weights) {
        weights.assign(host.size(), 0.0);
        if (host.size() < 2) return false;
        const double h = Config::mesh_size;
        double A[2][2] = {};
        std::vector<double> s(host.size(), 0.0);
        std::vector<double> omega(host.size(), 1.0);
        for (int k = 0; k < static_cast<int>(host.size()); ++k) {
            const Particle& mp = particle_list[host[k]];
            const double dx = mp.Xp0[0] - bp.Xp0[0];
            const double dy = mp.Xp0[1] - bp.Xp0[1];
            s[k] = (direction == 0 ? dx : dy) / h;
            omega[k] = distance_weight(dx, dy, support_radius);
            const double q0 = 1.0, q1 = s[k];
            A[0][0] += omega[k] * q0 * q0;
            A[0][1] += omega[k] * q0 * q1;
            A[1][1] += omega[k] * q1 * q1;
        }
        A[1][0] = A[0][1];
        const double qb[2] = {1.0, 0.0};
        double c[2] = {};
        if (!solve2x2(A, qb, c)) return false;
        for (int k = 0; k < static_cast<int>(host.size()); ++k) {
            weights[k] = omega[k] * (c[0] + c[1] * s[k]);
        }
        return true;
    }

    inline void check_and_warn(const BC_Particle& bp) {
        double sum_w = 0.0;
        double x_rec = 0.0;
        double y_rec = 0.0;
        for (int k = 0; k < static_cast<int>(bp.mls_host_ids.size()); ++k) {
            const int pid = bp.mls_host_ids[k];
            const double w = bp.mls_weights[k];
            sum_w += w;
            x_rec += w * particle_list[pid].Xp0[0];
            y_rec += w * particle_list[pid].Xp0[1];
        }
        const double err = std::sqrt(sqr(x_rec - bp.Xp0[0]) + sqr(y_rec - bp.Xp0[1]));
        if (std::fabs(sum_w - 1.0) > 1.0e-8 || err > 1.0e-6 * Config::mesh_size) {
            std::cout << "Warning: BC MLS 权重重构误差偏大: sumW=" << sum_w
                      << ", err=" << err
                      << ", Xb=(" << bp.Xp0[0] << "," << bp.Xp0[1] << ")"
                      << ", Xrec=(" << x_rec << "," << y_rec << ")\n";
        }
    }
}

inline void Initialize_BC_MLS_Weights(const double support_radius_factor = 2.5,
                                      const int min_hosts = 6,
                                      const int max_hosts =10 ) {
    if (Config::bc_particle_num <= 0 || bc_particleList == nullptr) return;
    const double support_radius = support_radius_factor * Config::mesh_size;
    int mls_ok_count = 0;
    int mls_fallback_count = 0;
    for (int i = 0; i < Config::bc_particle_num; ++i) {
        BC_Particle& bp = bc_particleList[i];
        bp.mls_host_ids = BoundaryMLS::find_hosts(bp, support_radius, min_hosts, max_hosts);
        bp.mls_weights.clear();
        bp.mls_initialized = false;

        bool ok = BoundaryMLS::compute_2d_weights(bp, bp.mls_host_ids, support_radius, bp.mls_weights);
        if (!ok) {
            double mean_x = 0.0, mean_y = 0.0;
            for (const int pid : bp.mls_host_ids) {
                mean_x += particle_list[pid].Xp0[0];
                mean_y += particle_list[pid].Xp0[1];
            }
            mean_x /= static_cast<double>(bp.mls_host_ids.size());
            mean_y /= static_cast<double>(bp.mls_host_ids.size());
            double var_x = 0.0, var_y = 0.0;
            for (const int pid : bp.mls_host_ids) {
                var_x += BoundaryMLS::sqr(particle_list[pid].Xp0[0] - mean_x);
                var_y += BoundaryMLS::sqr(particle_list[pid].Xp0[1] - mean_y);
            }
            const int direction = (var_x > var_y) ? 0 : 1;
            ok = BoundaryMLS::compute_1d_weights(bp, bp.mls_host_ids, support_radius, direction, bp.mls_weights);
            if (ok) ++mls_fallback_count;
        } else {
            ++mls_ok_count;
        }
        if (!ok) {
            throw std::runtime_error("BC MLS 初始化失败：附近真实物质点退化，无法计算权重");
        }
        bp.mls_initialized = true;
        BoundaryMLS::check_and_warn(bp);
    }
    std::cout << "BC MLS 初始化完成：2D=" << mls_ok_count
              << ", 1D fallback=" << mls_fallback_count << std::endl;
}

inline void initBCParticles() {
    Config::bc_particle_num = 2;
    bc_particleList = new BC_Particle[Config::bc_particle_num];
    bc_gaussiansList = new BC_Gaussian[Config::bc_particle_num - 1];
    for (int i = 0; i < Config::bc_particle_num; i++) {
        bc_particleList[i].Xp0[0] = bc_particleList[i].Xp[0] = 0.02*i;
        bc_particleList[i].Xp0[1] = bc_particleList[i].Xp[1] = 1;
        bc_particleList[i].Xp0[2] = bc_particleList[i].Xp[2] = 0.01;
    }
    Initialize_BC_MLS_Weights();
}
// inline void initBCParticles() {
//     Config::bc_particle_num = 16;
//     bc_particleList = new BC_Particle[Config::bc_particle_num];
//     bc_gaussiansList = new BC_Gaussian[Config::bc_particle_num - 1];
//     for (int i = 0; i < Config::bc_particle_num; i++) {
//         bc_particleList[i].Xp0[0] = bc_particleList[i].Xp[0] =  0.2*i;
//         bc_particleList[i].Xp0[1] = bc_particleList[i].Xp[1] = 10;
//         bc_particleList[i].Xp0[2] = bc_particleList[i].Xp[2] = 0.1;
//     }
// }

inline void Update_BC_Particles() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::bc_particle_num; ++i) {
        BC_Particle &bc_particle = bc_particleList[i];

        if (bc_particle.mls_initialized && !bc_particle.mls_host_ids.empty()) {
            double x = 0.0, y = 0.0, z = 0.0;
            for (int k = 0; k < static_cast<int>(bc_particle.mls_host_ids.size()); ++k) {
                const int pid = bc_particle.mls_host_ids[k];
                const double w = bc_particle.mls_weights[k];
                const Particle& mp = particle_list[pid];
                x += w * mp.Xp[0];
                y += w * mp.Xp[1];
                z += w * mp.Xp[2];
            }
            bc_particle.Xp[0] = i*0.02;
            bc_particle.Xp[1] = y;
            bc_particle.Xp[2] = z;
            bc_particle.disp[0] = bc_particle.Xp[0] - bc_particle.Xp0[0];
            bc_particle.disp[1] = bc_particle.Xp[1] - bc_particle.Xp0[1];
            bc_particle.disp[2] = bc_particle.Xp[2] - bc_particle.Xp0[2];
        }
        //
        // // 兼容旧逻辑：如果没有初始化 MLS 权重，则仍按原来的节点速度积分更新。
        // double dvx(0), dvy(0), dvz(0);
        // bc_particle.compute_lin_shape_deriv();
        // // bc_particle.compute_gimp_shape_deriv();
        // for (int n = 0; n < bc_particle.support_num; ++n) {
        //     const Node *node = &nodeList[bc_particle.support_node_indices[n]];
        //     if (const double mass = node->mass[0]; mass > Config::truncation_quality) {
        //         dvx += bc_particle.shape[n] * node->mv[0][0] / mass;
        //         dvy += bc_particle.shape[n] * node->mv[0][1] / mass;
        //         dvz += bc_particle.shape[n] * node->mv[0][2] / mass;
        //     }
        // }
        // bc_particle.disp[0] += dvx * Config::dt;
        // bc_particle.disp[1] += dvy * Config::dt;
        // bc_particle.disp[2] += dvz * Config::dt;
        // bc_particle.Xp[0] = bc_particle.Xp0[0] + bc_particle.disp[0];
        // bc_particle.Xp[1] = bc_particle.Xp0[1] + bc_particle.disp[1];
        // bc_particle.Xp[2] = bc_particle.Xp0[2] + bc_particle.disp[2];
    }
}
inline void UpdateGaussianConditions(const int cur_step) {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::bc_particle_num - 1; ++i) {
        auto &bc_gauss = bc_gaussiansList[i];
        const auto &particle_pre_load = bc_particleList[i];
        const auto &particle_post_load = bc_particleList[i + 1];
        const auto x1 = particle_pre_load.Xp[0];
        const auto x2 = particle_post_load.Xp[0];
        const auto y1 = particle_pre_load.Xp[1];
        const auto y2 = particle_post_load.Xp[1];
        const auto z1 = particle_pre_load.Xp[2];
        const auto z2 = particle_post_load.Xp[2];
        bc_gauss.Xp[0] = 0.5 * (x1 + x2);
        bc_gauss.Xp[1] = 0.5 * (y1 + y2);
        bc_gauss.Xp[2] = 0.5 * (z1 + z2);
        const double length = sqrt((x1 - x2) * (x1 - x2) + (y1 - y2) * (y1 - y2) + (z1 - z2) * (z1 - z2));
        bc_gauss.weight = length * Poro::plane_strain_thickness;
        // std::cout << "bc_gauss.weight = " << bc_gauss.weight << std::endl;
        // bc_gauss.out_norm_dir[0] = -(y1 - y2) / length;
        // bc_gauss.out_norm_dir[1] = (x2 - x1) / length;
        bc_gauss.out_norm_dir[0] = 0.0;
        bc_gauss.out_norm_dir[1] = 1.0;
        bc_gauss.out_norm_dir[2] = 0.0;
    }
}
inline void initBC_Q_Nodes() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        nodeList[i].prescribed_q_constrain[0]=true;
        nodeList[i].prescribed_q_constrain[2]=true;
        // if ((nodeList[i].coord[1])<5e-5)
        //     nodeList[i].prescribed_q_constrain[1]=true;
        if (nodeList[i].coord[1]<5e-5)
            nodeList[i].prescribed_q_constrain[1]=true;
        // if ((60-nodeList[i].coord[0])<5e-5)
            // nodeList[i].prescribed_q_constrain[0]=true;
        // // if (abs(10-nodeList[i].coord[1])<5e-5&&nodeList[i].coord[0]>3-5e-5)
        // if (abs(10-nodeList[i].coord[1])<5e-5)
        //     nodeList[i].prescribed_q_constrain[1]=true;
    }

}
inline void BackMeshInitial(const int cur_step) {
    // 1. 重置背景网格节点
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        nodeList[i].reset();
    }
    // 2. 物质点到背景网格映射
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        Particle &mp = particle_list[i];
        mp.apply_particle_load(cur_step);

        if (!mp.is_active) {
            continue;
        }
        mp.compute_particle_shape();
        for (int n = 0; n < mp.support_num; ++n) {
            mp.map_to_node(n);
        }
    }
}

inline void IntegrateMomentum(const int cur_step) {
     const double factor = 1.0;
    // const bool judge=cur_step * Config::dt <= 1.0;
    const bool judge=false;
     // const double factor = cur_step == 0 ? 1.0 : 0.5;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        const Node *node = &nodeList[i];
        for (int body_index = 0; body_index < Config::body_num; ++body_index) {
            if (const double mass = node->mass[body_index]; mass > Config::truncation_quality) {
                const double fx = node->force[body_index][0] -= node->mv[body_index][0] * Config::ramping;
                const double fy = node->force[body_index][1] -= node->mv[body_index][1] * Config::ramping;
                const double fz = node->force[body_index][2] -= node->mv[body_index][2] * Config::ramping;
                node->mv[body_index][0] += fx * Config::dt * factor;
                node->mv[body_index][1] += fy * Config::dt * factor;
                node->mv[body_index][2] += fz * Config::dt * factor;
                node->accel[body_index][0] = fx / mass;
                node->accel[body_index][1] = fy / mass;
                node->accel[body_index][2] = fz / mass;
            }
            if (node->constrain[0]||judge)
                node->mv[body_index][0] = 0, node->accel[body_index][0] = 0,node->force[body_index][0] = 0;
            if (node->constrain[1]||judge)
                node->mv[body_index][1] = 0, node->accel[body_index][1] = 0,node->force[body_index][1] = 0;
            if (node->constrain[2]||judge)
                node->mv[body_index][2] = 0, node->accel[body_index][2] = 0,node->force[body_index][2] = 0;
        }
    }
}

inline bool judge_distance(const std::list<int> &list1, const std::list<int> &list2, const double threshold) {
    const double th2 = threshold * threshold;
    for (const int id1: list1) {
        const Particle &p1 = particle_list[id1];
        const double x1 = p1.Xp[0];
        const double y1 = p1.Xp[1];
        const double z1 = p1.Xp[2];
        for (const int id2: list2) {
            const Particle &p2 = particle_list[id2];
            const double dx = x1 - p2.Xp[0];
            const double dy = y1 - p2.Xp[1];
            const double dz = z1 - p2.Xp[2];
            if (const double dis2 = dx * dx + dy * dy + dz * dz; dis2 < th2) {
                return true;
            }
        }
    }
    return false;
}

inline void node_contact() {
    const double mass_cutoff = Config::truncation_quality;
    const double dt = Config::dt;
    const double threshold = 0.4 * Config::mesh_size;
    auto normalize_if_nonzero = [](double v[3]) {
        const double len = std::sqrt(
            v[0] * v[0] + v[1] * v[1] + v[2] * v[2]
        );
        if (len > 0.0) {
            const double inv_len = 1.0 / len;
            v[0] *= inv_len;
            v[1] *= inv_len;
            v[2] *= inv_len;
        }
    };
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        const Node &node = nodeList[i];
        for (int cont = 0; cont < Contact::contact_num; ++cont) {
            if (!Contact::contact_pair[cont]) {
                continue;
            }
            const int body1 = Contact::contact_body[cont][0] - 1;
            const int body2 = Contact::contact_body[cont][1] - 1;
            const double friction = Contact::contact_factor[cont];

            const double m1 = node.mass[body1];
            const double m2 = node.mass[body2];
            if (m1 <= mass_cutoff || m2 <= mass_cutoff)
                continue;

            double n1[3] = {node.mass_grad[body1][0], node.mass_grad[body1][1], node.mass_grad[body1][2]};
            double n2[3] = {node.mass_grad[body2][0], node.mass_grad[body2][1], node.mass_grad[body2][2]};
            normalize_if_nonzero(n1);
            normalize_if_nonzero(n2);
            double normal[3] = {n1[0] - n2[0], n1[1] - n2[1], n1[2] - n2[2]};
            normalize_if_nonzero(normal);
            const double rel_momentum[3] = {
                node.mv[body1][0] * m2 - node.mv[body2][0] * m1, node.mv[body1][1] * m2 - node.mv[body2][1] * m1,
                node.mv[body1][2] * m2 - node.mv[body2][2] * m1
            };
            const double crit = rel_momentum[0] * normal[0] + rel_momentum[1] * normal[1] + rel_momentum[2] * normal[2];
            if (crit <= 0.0 || !judge_distance(node.relatedMps[body1], node.relatedMps[body2], threshold)) {
                continue;
            }
            const double mt = (m1 + m2) * dt;
            const double normal_force = std::fabs(crit / mt);
            double contact_force[3] = {};
            if (friction > 0.0) {
                contact_force[0] = rel_momentum[0] / mt;
                contact_force[1] = rel_momentum[1] / mt;
                contact_force[2] = rel_momentum[2] / mt;

                const double force_stick[3] = {
                    contact_force[0] - normal_force * normal[0],
                    contact_force[1] - normal_force * normal[1],
                    contact_force[2] - normal_force * normal[2]
                };
                const double tangential_force = std::sqrt(
                    force_stick[0] * force_stick[0] +
                    force_stick[1] * force_stick[1] +
                    force_stick[2] * force_stick[2]
                );
                if (const double slip_limit = normal_force * friction; slip_limit < tangential_force) {
                    const double ratio = slip_limit / tangential_force;
                    contact_force[0] = normal_force * normal[0] + ratio * force_stick[0];
                    contact_force[1] = normal_force * normal[1] + ratio * force_stick[1];
                    contact_force[2] = normal_force * normal[2] + ratio * force_stick[2];
                }
            } else {
                contact_force[0] = normal_force * normal[0];
                contact_force[1] = normal_force * normal[1];
                contact_force[2] = normal_force * normal[2];
            }
            const double inv_m1 = 1.0 / m1;
            const double inv_m2 = 1.0 / m2;
            for (int d = 0; d < Constants::Dimension; ++d) {
                if (node.constrain[d]) {
                    continue;
                }
                const double impulse = contact_force[d] * dt;
                node.mv[body1][d] -= impulse;
                node.force[body1][d] -= contact_force[d];
                node.accel[body1][d] = node.force[body1][d] * inv_m1;
                node.mv[body2][d] += impulse;
                node.force[body2][d] += contact_force[d];
                node.accel[body2][d] = node.force[body2][d] * inv_m2;
            }
        }
    }
}

inline void MPUpdate(const int cur_step) {
    // const double factor = cur_step == 0 ? 1.0 : 0.5;
    const double factor = 1.0 ;
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        Particle *mp = &particle_list[i];
        if (!mp->is_active)
            continue;
        const int body_index = mp->body_num - 1;
        double dvx(0), dvy(0), dvz(0);
        mp->acc[0] = 0, mp->acc[1] = 0, mp->acc[2] = 0;
        for (int n = 0; n < mp->support_num; ++n) {
            const Node *node = &nodeList[mp->support_node_indices[n]];
            if (const double mass = node->mass[body_index]; mass > Config::truncation_quality) {
                dvx += mp->shape[n] * node->mv[body_index][0] / mass;
                dvy += mp->shape[n] * node->mv[body_index][1] / mass;
                dvz += mp->shape[n] * node->mv[body_index][2] / mass;
                mp->acc[0] += mp->shape[n] * node->accel[body_index][0];
                mp->acc[1] += mp->shape[n] * node->accel[body_index][1];
                mp->acc[2] += mp->shape[n] * node->accel[body_index][2];
            }
        }
        mp->disp[0] += dvx * Config::dt;
        mp->vel[0] += mp->acc[0] * Config::dt * factor;
        mp->disp[1] += dvy * Config::dt;
        mp->vel[1] += mp->acc[1] * Config::dt * factor;
        mp->disp[2] += dvz * Config::dt;
        mp->vel[2] += mp->acc[2] * Config::dt * factor;
    }
}

inline void MomentumMUSL(const int cur_step) {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        const Node *node = &nodeList[i];
        for (int body_index = 0; body_index < Config::body_num; ++body_index)
            for (int j = 0; j < Constants::Dimension; ++j)
                node->mv[body_index][j] = 0;
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        const Particle *mp = &particle_list[i];
        if (!mp->is_active)
            continue;
        const int body_index = mp->body_num - 1;
        for (int n = 0; n < mp->support_num; ++n) {
            const double mass = mp->shape[n] * mp->mass;
            if (mass <= Config::truncation_quality)
                continue;
            const auto node = &nodeList[mp->support_node_indices[n]];
            const double mvx = mp->vel[0] * mass;
            const double mvy = mp->vel[1] * mass;
            const double mvz = mp->vel[2] * mass;
            if (!node->constrain[0]) {
#pragma omp atomic
                node->mv[body_index][0] += mvx;
            }
            if (!node->constrain[1]) {
#pragma omp atomic
                node->mv[body_index][1] += mvy;
            }
            if (!node->constrain[2]) {
#pragma omp atomic
                node->mv[body_index][2] += mvz;
            }
        }
    }
}

/**
 * 应力更新：支持三维和平面应变
 * strain_rate: [xx, yy, zz, xy, yz, xz]
 * spin_rate:   [Wxy, Wyz, Wxz]
 */
inline void ParticleStressUpdate_plain() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        Particle &mp = particle_list[i];

        if (!mp.is_active) {
            continue;
        }
        const int body_index = mp.body_num - 1;

        double strain_rate[6] = {}; // [xx, yy, zz, xy, yz, xz]
        double spin_rate[3] = {}; // [Wxy, Wyz, Wxz]

        for (int n = 0; n < mp.support_num; ++n) {
            const int node_id = mp.support_node_indices[n];
            const Node &node = nodeList[node_id];

            const double mass = node.mass[body_index];

            if (mass <= Config::truncation_quality) {
                continue;
            }

            const double inv_mass = 1.0 / mass;

            const double vx = node.mv[body_index][0] * inv_mass;
            const double vy = node.mv[body_index][1] * inv_mass;

            // 平面应变时，z 向速度不参与应变率计算
            const double vz = 0.0;
            const double dN_dx = mp.shape_grad[0][n];
            const double dN_dy = mp.shape_grad[1][n];
            // 平面应变时，等价于使用二维形函数，不使用 z 向导数
            const double dN_dz = 0.0;
            const double Lxx = vx * dN_dx;
            const double Lxy = vx * dN_dy;
            const double Lxz = vx * dN_dz;
            const double Lyx = vy * dN_dx;
            const double Lyy = vy * dN_dy;
            const double Lyz = vy * dN_dz;
            const double Lzx = vz * dN_dx;
            const double Lzy = vz * dN_dy;
            const double Lzz = vz * dN_dz;
            // 应变率：D = 0.5 * (L + L^T)
            // 工程剪应变率 gamma_dot = Lij + Lji
            strain_rate[0] += Lxx; // exx_dot
            strain_rate[1] += Lyy; // eyy_dot
            strain_rate[2] += Lzz; // ezz_dot
            strain_rate[3] += Lxy + Lyx; // gamma_xy_dot
            strain_rate[4] += Lyz + Lzy; // gamma_yz_dot
            strain_rate[5] += Lxz + Lzx; // gamma_xz_dot

            // 旋量：W = 0.5 * (L - L^T)
            spin_rate[0] += 0.5 * (Lxy - Lyx); // Wxy
            spin_rate[1] += 0.5 * (Lyz - Lzy); // Wyz
            spin_rate[2] += 0.5 * (Lxz - Lzx); // Wxz
        }
        strain_rate[2] = 0.0; // ezz_dot = 0
        strain_rate[4] = 0.0; // gamma_yz_dot = 0
        strain_rate[5] = 0.0; // gamma_xz_dot = 0
        spin_rate[1] = 0.0; // Wyz = 0
        spin_rate[2] = 0.0; // Wxz = 0
        switch (const int mat_id = mp.mat_num; Mattype[mat_id - 1]) {
            case 3:
                update_dp_constitution(&mp, strain_rate, spin_rate, Config::dt);
                //Constitution3(&mp,strain_rate,spin_rate,Config::dt);
                break;

            case 1:
                update_lp_constitution(&mp, strain_rate, spin_rate, Config::dt);
                break;

            default:
                throw std::runtime_error("Invalid material type");
        }
        mp.Xp[0] = mp.Xp0[0] + mp.disp[0];
        mp.Xp[1] = mp.Xp0[1] + mp.disp[1];
        mp.Xp[2] = mp.Xp0[2] + mp.disp[2];
    }
}

/**
 * 这个地方应力分量有调整，加入焦曼
 */
inline void ParticleStressUpdate() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        Particle &mp = particle_list[i];
        if (!mp.is_active)
            continue;
        const int body_index = mp.body_num - 1;
        double strain_rate[6] = {}; // [xx, yy, zz, xy, yz, xz]
        double spin_rate[3] = {}; // [Wxy, Wyz, Wxz]
        for (int n = 0; n < mp.support_num; ++n) {
            const int node_id = mp.support_node_indices[n];
            const Node &node = nodeList[node_id];
            const double mass = node.mass[body_index];
            if (mass <= Config::truncation_quality) {
                continue;
            }
            const double inv_mass = 1.0 / mass;
            // 节点速度 = 节点动量 / 节点质量
            const double vx = node.mv[body_index][0] * inv_mass;
            const double vy = node.mv[body_index][1] * inv_mass;
            const double vz = node.mv[body_index][2] * inv_mass;
            // 形函数导数
            const double dN_dx = mp.shape_grad[0][n];
            const double dN_dy = mp.shape_grad[1][n];
            const double dN_dz = mp.shape_grad[2][n];

            const double Lxx = vx * dN_dx;
            const double Lxy = vx * dN_dy;
            const double Lxz = vx * dN_dz;

            const double Lyx = vy * dN_dx;
            const double Lyy = vy * dN_dy;
            const double Lyz = vy * dN_dz;

            const double Lzx = vz * dN_dx;
            const double Lzy = vz * dN_dy;
            const double Lzz = vz * dN_dz;
            // 应变率：D = 0.5 * (L + L^T)
            // 工程剪应变率 gamma_dot = 2Dij = Lij + Lji
            strain_rate[0] += Lxx; // exx_dot
            strain_rate[1] += Lyy; // eyy_dot
            strain_rate[2] += Lzz; // ezz_dot
            strain_rate[3] += Lxy + Lyx; // gamma_xy_dot
            strain_rate[4] += Lyz + Lzy; // gamma_yz_dot
            strain_rate[5] += Lxz + Lzx; // gamma_xz_dot
            // 旋量：W = 0.5 * (L - L^T)
            spin_rate[0] += 0.5 * (Lxy - Lyx); // Wxy
            spin_rate[1] += 0.5 * (Lyz - Lzy); // Wyz
            spin_rate[2] += 0.5 * (Lxz - Lzx); // Wxz
        }
        switch (const int mat_id = mp.mat_num; Mattype[mat_id - 1]) {
            case 3:
                // update_dp_constitution(&mp, strain_rate, spin_rate, Config::dt);
                Constitution3(&mp, strain_rate, spin_rate, Config::dt);
                break;
            case 1:
                update_lp_constitution(&mp, strain_rate, spin_rate, Config::dt);
                break;
            default:
                throw std::runtime_error("Invalid material type");
        }

        mp.Xp[0] = mp.Xp0[0] + mp.disp[0];
        mp.Xp[1] = mp.Xp0[1] + mp.disp[1];
        mp.Xp[2] = mp.Xp0[2] + mp.disp[2];
    }
}

inline void assemble_pressure_boundary_integral_weak(const int cur_step) {

     double factor=cur_step*Config::dt>0.10?1.0:cur_step*Config::dt*10.0;
  factor=1.0;
// const double factor=1.0;
#pragma omp parallel for schedule(static)
        for (int b = 0; b < Config::bc_particle_num-1; ++b) {
            auto &bc_gaussian = bc_gaussiansList[b];
            bc_gaussian.compute_lin_shape_deriv();
            // bc_gaussian.compute_gimp_shape_deriv();
            double active_N_sum = 0.0;
            for (int a = 0; a < bc_gaussian.support_num; ++a) {
                const int I = bc_gaussian.support_node_indices[a];
                const double N = bc_gaussian.shape[a];
                if (nodeList[I].mass[0] > Config::truncation_quality) {
                    active_N_sum += N;
                }
            }
            if (active_N_sum <= 1.0e-12) {
                std::cout << "边界施加出现错误" << std::endl;
                throw std::runtime_error("Fatal Error-LG");
            }
            for (int a = 0; a < bc_gaussian.support_num; ++a) {
                const int I = bc_gaussian.support_node_indices[a];
                const double N = bc_gaussian.shape[a];
                const Node &node = nodeList[I];
                if (node.mass[0] <= Config::truncation_quality) {
                    continue;
                }
                // const double N_eff = N / active_N_sum;
                const double N_eff = N ;
                const double coeff = bc_gaussian.pressure * N_eff * bc_gaussian.weight;

#pragma omp atomic
                node.force[0][0] -= factor*coeff * bc_gaussian.out_norm_dir[0];
#pragma omp atomic
                node.force[0][1] -= factor*coeff * bc_gaussian.out_norm_dir[1];
#pragma omp atomic
                node.force[0][2] -= factor*coeff * bc_gaussian.out_norm_dir[2];
            }
        }
}

// inline void initPressParticles() {
//     constexpr int marker_y_num = 6;
//     constexpr int marker_z_num = 1;
//     Config::poro_num = marker_y_num * marker_z_num;
//     poroList = new PoroParticle[Config::poro_num];
//     // const double x_right = Config::bs_conditions[1][0] + 1.0e-10;
//     int id = 0;
//     for (int j = 0; j < marker_y_num; ++j) {
//             PoroParticle& bm = poroList[id++];
//             bm.Xp0[0] = bm.Xp[0] = 0.6*j;
//             bm.Xp0[1] = bm.Xp[1] = 10.0;
//             bm.Xp0[2] = bm.Xp[2] = 0.5;
//             bm.disp[0] = bm.disp[1] = bm.disp[2] = 0.0;
//             // bm.pore_pressure_prescribed = 10000;
//     }
//     // const double x_left = Config::bs_conditions[0][0] - 1.0e-10;
//     // for (int j = 0; j < marker_y_num; ++j) {
//     //     const double y = y_min + (static_cast<double>(j) + 0.5) * dy;
//     //     const double z = 0.5 * (z_min + z_max);
//     //     PoroParticle& bm = poroList[id++];
//     //     bm.Xp0[0] = bm.Xp[0] = x_left;
//     //     bm.Xp0[1] = bm.Xp[1] = y;
//     //     bm.Xp0[2] = bm.Xp[2] = z;
//     //     bm.disp[0] = bm.disp[1] = bm.disp[2] = 0.0;
//     //     bm.pore_pressure_prescribed = 0.0;
//     // }
// }
