#pragma once
#include <Config.h>
#include "Node.h"
#include <vector>
using namespace MPM;
class BC_Particle {
public:
    double Xp[3] = {};        //当前位置
    double Xp0[3] = {};
    int support_node_indices[18] = {};    //支持域节点序号，目前支持线性、广义、二次样条
    double shape[18] = {};       //形函数
    int support_num=8;
	double disp[3] = {};       //位移
    double pore_pressure=0;//指定压
	double pressure=200000;
    std::vector<int> mls_host_ids;
    std::vector<double> mls_weights;
    bool mls_back[2]={false};
    bool mls_initialized = false;
	void compute_lin_shape_deriv();
	void compute_gimp_shape_deriv();
	//计算形函数，在这里提供形函数的不同计算方式
	[[nodiscard]] int  locate_mesh() const;
};
class BC_Gaussian{
	public:
	[[nodiscard]] int  locate_mesh() const;
	//计算线性形函数
	void compute_lin_shape_deriv();
    void compute_gimp_shape_deriv();
	double weight = 0.0;
	//单位外法向
	double out_norm_dir[3] = {};
	double Xp[3] = {};        //当前位置
	double pore_pressure=0;//指定压
	double pressure=200000;
	int support_num=8;
	int support_node_indices[18] = {};
	double shape[18] = {};       //形函数
};
inline int BC_Particle::locate_mesh() const {
    const double mesh_size = Config::mesh_size;
    const double gx = (Xp[0] - Config::x_lim+mesh_size) / mesh_size;
    const double gy = (Xp[1] - Config::y_lim+mesh_size) / mesh_size;
    const double gz = (Xp[2] - Config::z_lim) / mesh_size;
    const int ix = static_cast<int>(gx);
    const int iy = static_cast<int>(gy);
    const int iz = static_cast<int>(gz);
    return iz * Config::cell_num_xy + ix * Config::cell_num_y + iy;
}
inline int BC_Gaussian::locate_mesh() const {
    const double mesh_size = Config::mesh_size;
    const double gx = (Xp[0] - Config::x_lim+mesh_size) / mesh_size;
    const double gy = (Xp[1] - Config::y_lim+mesh_size) / mesh_size;
    const double gz = (Xp[2] - Config::z_lim) / mesh_size;
    const int ix = static_cast<int>(gx);
    const int iy = static_cast<int>(gy);
    const int iz = static_cast<int>(gz);
    return iz * Config::cell_num_xy + ix * Config::cell_num_y + iy;
}

inline void BC_Particle::compute_lin_shape_deriv() {
    const auto &mesh= Data::meshList[locate_mesh()];
    const auto node_index=mesh.mesh_node[0];
    const double local_x = (Xp[0] - nodeList[node_index].coord[0]) * Config::mesh_size_inv_two -1;
    const double local_y = (Xp[1] - nodeList[node_index].coord[1]) * Config::mesh_size_inv_two -1;
    const double local_z = (Xp[2] - nodeList[node_index].coord[2]) * Config::mesh_size_inv_two -1;
    for (int n = 0; n < support_num ;++n) {
        const double sx = Constants::snx[n] * local_x + 1;
        const double sy = Constants::sny[n] * local_y + 1;
        const double sz = Constants::snz[n] * local_z + 1;
        shape[n] = 0.125f * sx * sy * sz;
        support_node_indices[n] = mesh.mesh_node[n];
    }
}
inline void BC_Gaussian::compute_lin_shape_deriv() {
    const auto &mesh= Data::meshList[locate_mesh()];
    const auto node_index=mesh.mesh_node[0];
    const double local_x = (Xp[0] - nodeList[node_index].coord[0]) * Config::mesh_size_inv_two -1;
    const double local_y = (Xp[1] - nodeList[node_index].coord[1]) * Config::mesh_size_inv_two -1;
    const double local_z = (Xp[2] - nodeList[node_index].coord[2]) * Config::mesh_size_inv_two -1;
    for (int n = 0; n < support_num ;++n) {
        const double sx = Constants::snx[n] * local_x + 1;
        const double sy = Constants::sny[n] * local_y + 1;
        const double sz = Constants::snz[n] * local_z + 1;
        shape[n] = 0.125f * sx * sy * sz;
        support_node_indices[n] = mesh.mesh_node[n];
    }
}
void BC_Gaussian::compute_gimp_shape_deriv() {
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
                ++n;
            }
        }
    }
}
void BC_Particle::compute_gimp_shape_deriv() {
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
                ++n;
            }
        }
    }
}
