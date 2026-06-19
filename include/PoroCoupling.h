#pragma once
#include "Config.h"
#include "Particle.h"
#include "Node.h"
using namespace MPM;

inline void construct_node_Re_no_bc(int cur_step) {
    double gravity=0.0;
    if (Load::body_force_bool && Load::body_force_steps == 1) {
        gravity = Constants::g;
    }
    if (Load::body_force_steps > 1) {
        if (cur_step < Load::body_force_steps) {
            const double factor =static_cast<double>(cur_step) /static_cast<double>(Load::body_force_steps);
            gravity =Constants::g * factor;
        } else {
            gravity=Constants::g;
        }
    }

#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        const Particle *mp = &particle_list[i];
        const int body_index = mp->body_num - 1;
        if (!mp->is_active) continue;
        const double volume = mp->volume;
        const double pore_pressure = mp->pore_pressure;
        for (int n = 0; n < mp->support_num; ++n) {
            const int k = mp->support_node_indices[n];
            const double shape = mp->shape[n];
            const double dN_dx = mp->shape_grad[0][n];
            const double dN_dy = mp->shape_grad[1][n];
            const double dN_dz = mp->shape_grad[2][n];
            const Node *node = &nodeList[k];
#pragma omp atomic
            node->capacity[body_index] += volume * shape;
            double R_int_x = 0, R_int_y = 0, R_int_z = 0, R_ext_y = 0;
            R_int_x = volume * pore_pressure * dN_dx;
            R_int_y = volume * pore_pressure * dN_dy;
            R_int_z = volume * pore_pressure * dN_dz;
            R_ext_y = -volume * shape * 1000 * gravity;
#pragma omp atomic
            node->Re[body_index][0] += R_int_x;
#pragma omp atomic
            node->Re[body_index][1] += R_int_y + R_ext_y;
#pragma omp atomic
            node->Re[body_index][2] += R_int_z;
        }
    }
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        for (int body_index = 0; body_index < Config::body_num; ++body_index) {
            const Node *node = &nodeList[i];
            if (const double mass = node->mass[body_index]; mass > Config::truncation_quality) //认为m v等价
            {
                // node->Re[body_index][0] -=1000*node->capacity * node->force[body_index][0];
                // node->Re[body_index][1] -=1000/2116.666 * node->force[body_index][1];
                // node->Re[body_index][2] -=1000/2116.666 * node->force[body_index][2];

                node->Re[body_index][0] -= node->capacity[body_index] * 1000 * node->accel[body_index][0];
                node->Re[body_index][1] -= node->capacity[body_index] * 1000 * node->accel[body_index][1];
                node->Re[body_index][2] -= node->capacity[body_index] * 1000 * node->accel[body_index][2];
            }
        }
    }
}

inline void construct_node_Re_pore_bc() {
#pragma omp parallel for schedule(static)
    for (int b = 0; b < Config::bc_particle_num - 1; ++b) {
        const auto &bc_gaussian = bc_gaussiansList[b];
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
            const double coeff = bc_gaussian.pore_pressure * N_eff * bc_gaussian.weight;
#pragma omp atomic
            node.Re[0][0] -= coeff * bc_gaussian.out_norm_dir[0];
#pragma omp atomic
            node.Re[0][1] -= coeff * bc_gaussian.out_norm_dir[1];
#pragma omp atomic
            node.Re[0][2] -= coeff * bc_gaussian.out_norm_dir[2];
        }
    }
}

inline void construct_node_Re_q_bc() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::node_num; ++i) {
        const Node *node = &nodeList[i];
        if (const double mass = node->mass[0]; mass <= Config::truncation_quality) //认为m v等价
            continue;
        node->Re[0][0] = node->Re[0][0] / node->capacity[0];
        node->Re[0][1] = node->Re[0][1] / node->capacity[0];
        node->Re[0][2] = node->Re[0][2] / node->capacity[0];
        if (node->prescribed_q_constrain[0])
            node->Re[0][0] = 0;
        if (node->prescribed_q_constrain[1])
            node->Re[0][1] = 0;
        if (node->prescribed_q_constrain[2])
            node->Re[0][2] = 0;
    }}
// inline void construct_node_Re_q_bc() {
// #pragma omp parallel for schedule(static)
//     for (int i = 0; i < Config::node_num; ++i) {
//         const Node *node = &nodeList[i];
//         if (const double mass = node->mass[0]; mass <= Config::truncation_quality) //认为m v等价
//             continue;
//         node->Re[0][0] = node->Re[0][0] / node->capacity[0];
//         node->Re[0][1] = node->Re[0][1] / node->capacity[0];
//         node->Re[0][2] = node->Re[0][2] / node->capacity[0];
//         if (node->coord[0]<5e-5&&node->Re[0][0]<0)
//             node->Re[0][0] = 0;
//         if (node->coord[0]>10-5e-5&&node->Re[0][0]>0)
//             node->Re[0][0] = 0;
//         if (node->coord[1]<5e-5&&node->Re[0][1]<0)
//             node->Re[0][1] = 0;
//         // if (node->coord[0]>3+5e-5&&node->coord[0]>10-5e-5&&node->Re[0][1]>0)
//         //      node->Re[0][1] = 0;
//         if (node->coord[0]>3+5e-5&&node->coord[0]>10-5e-5&&node->Re[0][1]>0)
//              node->Re[0][1] = 0;
//         node->Re[0][2]=0;
//     }
// }

inline void do_update_particle_pore() {
#pragma omp parallel for schedule(static)
    for (int i = 0; i < Config::mp_num; ++i) {
        Particle *MP = &particle_list[i];
        if (!MP->is_active) continue;
        double divR = 0;
        constexpr double gamma_f = 10000;
        for (int n = 0; n < MP->support_num; ++n) {
            const int k = MP->support_node_indices[n];
            const double dN_dx = MP->shape_grad[0][n];
            const double dN_dy = MP->shape_grad[1][n];
            const double dN_dz = MP->shape_grad[2][n];
            const Node *node = &nodeList[k];
            divR += dN_dx * node->Re[0][0] + dN_dy * node->Re[0][1] + dN_dz * node->Re[0][2];
        }
        const double darcy_term = Poro::permeability / gamma_f * divR;
        const double compression_term = Poro::alpha * MP->delta_strain_sum / Config::dt;;
        const double p_dot = -Poro::Q * (darcy_term + compression_term);
        MP->pore_pressure += Config::dt * p_dot;
    }
}

inline void UpdateParticlePore(int cur_step) {
    construct_node_Re_no_bc(cur_step);
    construct_node_Re_pore_bc();
    construct_node_Re_q_bc();
    do_update_particle_pore();
}
