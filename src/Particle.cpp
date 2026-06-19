#include <Particle.h>
#include <Config.h>
#include <iostream>

using namespace MPM;

void Particle::compute_particle_shape() {
    switch (Config::shape_category) {
        case 0:
            // 线性形函数
            compute_lin_shape_deriv();
            break;
        case 1:
            // GIMP 形函数
            compute_gimp_shape_deriv();
            break;
        case 2:
            // x-y 二次样条，z 方向线性形函数
            compute_bspline_xy_linear_z_shape_deriv();
            break;
        default:
            // 未知形函数类型，保持不映射更新
            support_num = 0;
            break;
    }
}
void Particle::compute_lin_shape_deriv() {
         const auto &mesh= Data::meshList[locate_mesh()];
         const auto node_index=mesh.mesh_node[0];
         const double local_x = (Xp[0] - Data::nodeList[node_index].coord[0]) * Config::mesh_size_inv_two -1;
         const double local_y = (Xp[1] - Data::nodeList[node_index].coord[1]) * Config::mesh_size_inv_two -1;
         const double local_z = (Xp[2] - Data::nodeList[node_index].coord[2]) * Config::mesh_size_inv_two -1;
         for (int n = 0; n < support_num ;++n) {
             const double sx = Constants::snx[n] * local_x + 1;
             const double sy = Constants::sny[n] * local_y + 1;
             const double sz = Constants::snz[n] * local_z + 1;
             shape[n] = 0.125f * sx * sy * sz;
             shape_grad[0][n] = Constants::snx[n] * sy * sz * Config::grad_factor;
             shape_grad[1][n] = Constants::sny[n] * sx * sz * Config::grad_factor;
             shape_grad[2][n] = Constants::snz[n] * sy * sx * Config::grad_factor;
             // std::cout <<Data::nodeList[mesh.mesh_node[n]].coord[0]<<","<<Data::nodeList[mesh.mesh_node[n]].coord[1]<<","<< shape_grad[0][n] << std::endl;
             support_node_indices[n] = mesh.mesh_node[n];
         }
}
void Particle::apply_particle_load(const int cur_step) {
    force[0] = 0.0;
    force[1] = 0.0;
    force[2] = 0.0;
    // 重力
    if (Load::body_force_bool && Load::body_force_steps == 1) {
        force[1] = -mass * Constants::g;
    }
    if (Load::body_force_steps > 1) {
        if (cur_step < Load::body_force_steps) {
            const double factor =static_cast<double>(cur_step) /static_cast<double>(Load::body_force_steps);
            force[1] = -mass * Constants::g * factor;
        } else {
            force[1] = -mass * Constants::g;
        }
    }
    // 地震惯性力
    if (Load::seismic_bool_x) {
        force[0] -= mass * Load::seismic_force_x[cur_step][1];
    }
    if (Load::seismic_bool_y) {
        force[1] -= mass * Load::seismic_force_y[cur_step][1];
    }
    if (Load::seismic_bool_z) {
        force[2] -= mass * Load::seismic_force_z[cur_step][1];
    }
}

void Particle::compute_gimp_shape_deriv() {
    constexpr double left_limit  = 0.25;
    constexpr double right_limit = 0.75;
    const double h    = Config::mesh_size;
    const double inv_h = 1.0 / h;
    // 根据原来的节点编号规则：
    // y 方向相邻节点编号差为 1
    // x 方向相邻节点编号差为 Config::node_num_y
    // z 方向相邻节点编号差为 Config::node_num_xy
    const int stride_x = Config::node_num_y;
    const int stride_z = Config::node_num_xy;
    const int a1 = Data::meshList[locate_mesh()].mesh_node[0];
    const double x1 = Data::nodeList[a1].coord[0];
    const double y1 = Data::nodeList[a1].coord[1];
    const double z1 = Data::nodeList[a1].coord[2];
    // 粒子在当前单元内的局部位置，范围通常为 0~1
    const double rx = (Xp[0] - x1) * inv_h;
    const double ry = (Xp[1] - y1) * inv_h;
    const double rz = (Xp[2] - z1) * inv_h;

    int ox[3], oy[3], oz[3];
    int nx, ny, nz;

    auto set_offsets = [](const double r, int off[3], int& n) {
        if (r < left_limit) {
            off[0] = -1;
            off[1] =  0;
            off[2] =  1;
            n = 3;
        } else if (r > right_limit) {
            off[0] = 0;
            off[1] = 1;
            off[2] = 2;
            n = 3;
        } else {
            off[0] = 0;
            off[1] = 1;
            off[2] = 0;   // 第 3 个不用
            n = 2;
        }
    };
    set_offsets(rx, ox, nx);
    set_offsets(ry, oy, ny);
    set_offsets(rz, oz, nz);
    support_num = nx * ny * nz;
    auto gimp_1d = [](const double r, double& s, double& ds) {
        if (const double ar = std::fabs(r); ar <= 0.25) {
            s  = 0.125 * (7.0 - 16.0 * ar * ar);
            ds = -4.0 * r;
        } else if (ar <= 0.75) {
            s  = 1.0 - ar;
            ds = (r > 0.0) ? -1.0 : 1.0;
        } else if (ar <= 1.25) {
            const double tmp = 0.25 * (5.0 - 4.0 * ar);
            s  = tmp * tmp;
            ds = 2.0 * r - 2.5 * ((r > 0.0) ? 1.0 : -1.0);
        } else {
            s  = 0.0;
            ds = 0.0;
        }
    };
    int n = 0;
    for (int kz = 0; kz < nz; ++kz) {
        const int iz = oz[kz];
        for (int ix = 0; ix < nx; ++ix) {
            const int ixx = ox[ix];
            for (int iy = 0; iy < ny; ++iy) {
                constexpr int stride_y = 1;
                const int iyy = oy[iy];
                const int node_id =a1+ ixx * stride_x+ iyy * stride_y+ iz  * stride_z;
                support_node_indices[n] = node_id;
                // 均匀网格下可直接用局部偏移计算距离，避免再次读取节点坐标
                const double dxp = rx - static_cast<double>(ixx);
                const double dyp = ry - static_cast<double>(iyy);
                const double dzp = rz - static_cast<double>(iz);
                double sx, sy, sz;
                double dx, dy, dz;
                gimp_1d(dxp, sx, dx);
                gimp_1d(dyp, sy, dy);
                gimp_1d(dzp, sz, dz);
                shape[n] = sx * sy * sz;
                shape_grad[0][n] = dx * sy * sz * inv_h;
                shape_grad[1][n] = sx * dy * sz * inv_h;
                shape_grad[2][n] = sx * sy * dz * inv_h;
                ++n;
            }
        }
    }
}

void Particle::compute_bspline_xy_linear_z_shape_deriv() {
    const double h     = Config::mesh_size;
    const double inv_h = 1.0 / h;

    const int stride_x = Config::node_num_y;
    const int stride_z = Config::node_num_xy;

    const int a1 = Data::meshList[locate_mesh()].mesh_node[0];

    const double x1 = Data::nodeList[a1].coord[0];
    const double y1 = Data::nodeList[a1].coord[1];
    const double z1 = Data::nodeList[a1].coord[2];

    const double rx = (Xp[0] - x1) * inv_h;
    const double ry = (Xp[1] - y1) * inv_h;
    const double rz = (Xp[2] - z1) * inv_h;

    auto bspline2_1d = [](const double r, double& N, double& dN) {
        if (const double ar = std::fabs(r); ar < 0.5) {
            N  = 0.75 - r * r;
            dN = -2.0 * r;
        } else if (ar < 1.5) {
            const double t = 1.5 - ar;
            N  = 0.5 * t * t;
            dN = (r > 0.0) ? -t : t;
        } else {
            N  = 0.0;
            dN = 0.0;
        }
    };
    auto linear_1d = [](const double r, double& N0, double& N1, double& dN0, double& dN1) {
        N0  = 1.0 - r;
        N1  = r;
        dN0 = -1.0;
        dN1 =  1.0;
    };
    auto set_bspline2_offsets = [](const double r, int off[3]) {
        if (r <= 0.5) {
            off[0] = -1;
            off[1] =  0;
            off[2] =  1;
        } else {
            off[0] =  0;
            off[1] =  1;
            off[2] =  2;
        }
    };
    int ox[3], oy[3];
    set_bspline2_offsets(rx, ox);
    set_bspline2_offsets(ry, oy);
    double Nz[2], dNz[2];
    linear_1d(rz, Nz[0], Nz[1], dNz[0], dNz[1]);
    support_num = 18;
    int n = 0;
    for (int kz = 0; kz < 2; ++kz) {
        for (const int ix : ox) {
            for (const int iy : oy) {
                constexpr int oz[2] = {0, 1};
                constexpr int stride_y = 1;
                const int node_id =a1+ ix * stride_x+ iy * stride_y+ oz[kz] * stride_z;
                // 均匀网格下，直接用局部坐标差即可，不必重新读取节点坐标
                const double dxp = rx - static_cast<double>(ix);
                const double dyp = ry - static_cast<double>(iy);
                double Nx, Ny;
                double dNx, dNy;
                bspline2_1d(dxp, Nx, dNx);
                bspline2_1d(dyp, Ny, dNy);
                support_node_indices[n] = node_id;
                shape[n] = Nx * Ny * Nz[kz];
                shape_grad[0][n] = dNx * Ny  * Nz[kz] * inv_h;
                shape_grad[1][n] = Nx  * dNy * Nz[kz] * inv_h;
                shape_grad[2][n] = Nx  * Ny  * dNz[kz] * inv_h;
                ++n;
            }
        }
    }
}
int Particle::locate_mesh() {
    const double mesh_size = Config::mesh_size;
    const double gx = (Xp[0] - Config::x_lim+mesh_size) / mesh_size;
    const double gy = (Xp[1] - Config::y_lim+mesh_size) / mesh_size;
    const double gz = (Xp[2] - Config::z_lim) / mesh_size;
    if (gx < 0.0 || gy < 0.0 || gz < 0.0 || gx >= static_cast<double>(Config::cell_num_x) || gy >= static_cast<double>(
            Config::cell_num_y) || gz >= static_cast<double>(Config::cell_num_z)) {
        is_active = false;
        return -1;
    }
    const int ix = static_cast<int>(gx);
    const int iy = static_cast<int>(gy);
    const int iz = static_cast<int>(gz);
    is_active = true;
    return iz * Config::cell_num_xy + ix * Config::cell_num_y + iy;
}



void Particle::map_to_node(const int n) const {
    const int body = body_num - 1;
    const double Ni = shape[n];
    const double node_mass = Ni * mass;
    const auto &node=Data::nodeList[support_node_indices[n]];
    // 质量贡献太小，直接跳过，避免无效映射和无效接触记录
    if (node_mass <= Config::truncation_quality) {
        return;
    }
    const double dN[3] = {shape_grad[0][n],shape_grad[1][n],shape_grad[2][n]};

    const double momentum[3] = {vel[0] * node_mass,vel[1] * node_mass,vel[2] * node_mass};

    // ============================================================
    // 1. 计算内力 + 外力
    // ============================================================
    const double vol = volume;
    const double dN_vol[3] = {dN[0] * vol,dN[1] * vol,dN[2] * vol};

    const double pore_term = Poro::enabled ? Poro::alpha * pore_pressure : 0.0;
    const double sx  = stress[0] - pore_term - bulk_vis_stress;
    const double sy  = stress[1] - pore_term - bulk_vis_stress;
    const double sz  = stress[2] - pore_term - bulk_vis_stress;
    const double sxy = stress[3];
    const double syz = stress[4];
    const double sxz = stress[5];

    const double nodal_force[3] = {
        -(sx  * dN_vol[0] + sxy * dN_vol[1] + sxz * dN_vol[2]) + Ni * force[0],
        -(sxy * dN_vol[0] + sy  * dN_vol[1] + syz * dN_vol[2]) + Ni * force[1],
        -(sxz * dN_vol[0] + syz * dN_vol[1] + sz  * dN_vol[2]) + Ni * force[2]
    };

    // ============================================================
    // 2. 粒子信息映射到节点
    // ============================================================
    #pragma omp atomic update
    node.mass[body] += node_mass;
    for (int d = 0; d < 3; ++d) {
        #pragma omp atomic update
        node.mv[body][d] += momentum[d];
    }
    if (std::abs(nodal_force[0]) > Config::unbalanced_force ||std::abs(nodal_force[1]) > Config::unbalanced_force ||std::abs(nodal_force[2]) > Config::unbalanced_force) {
        for (int d = 0; d < 3; ++d) {
            #pragma omp atomic update
            node.force[body][d] += nodal_force[d];
        }
    }
    if (Config::contact_bool) {
        const double dx = node.coord[0] - Xp[0];
        const double dy = node.coord[1] - Xp[1];
        const double dz = node.coord[2] - Xp[2];
        const double dis2 = dx * dx + dy * dy + dz * dz;
        const double mass_gradient[3] = {
            dN[0] * mass,
            dN[1] * mass,
            dN[2] * mass
        };
        omp_set_lock(&node.omp_locks[body]);
        if (const double old_min_dis = node.min_dis[body]; dis2 < old_min_dis * old_min_dis) {
            node.min_dis[body] = std::sqrt(dis2);
            node.minMP[body] = mp_num - 1;
        }
        node.relatedMps[body].emplace_back(mp_num - 1);
        node.mass_grad[body][0] += mass_gradient[0];
        node.mass_grad[body][1] += mass_gradient[1];
        node.mass_grad[body][2] += mass_gradient[2];
        omp_unset_lock(&node.omp_locks[body]);
    }
}
void Particle::update_mapping_reuse_flag(const int cur_step) {
    const double abs_vx = std::abs(vel[0]);
    const double abs_vy = std::abs(vel[1]);
    const double abs_vz = std::abs(vel[2]);
    const double v_max = std::max(abs_vx, std::max(abs_vy, abs_vz));
    const double max_displacement = v_max * Config::dt;
    const double displacement_limit = Constants::small_def_factor * Config::mesh_size;
    const bool can_reuse_mapping =
        cur_step > 0 &&
        max_displacement < displacement_limit &&
        curr_un_update_count < Constants::Un_Update_Step;
    small_def= can_reuse_mapping;
    if (can_reuse_mapping) {
        ++curr_un_update_count;
    } else {
        curr_un_update_count= 0;
    }
}
