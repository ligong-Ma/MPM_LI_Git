#pragma once
#include <cmath>
#include <fstream>
class Particle;
class Node;
class Mesh;
class BC_Particle;
class BC_Gaussian;
namespace MPM::Constants {
    constexpr int Dimension = 3;
    constexpr int nStressDim = 6;
    // constexpr double g =10.0;
    constexpr double g =10.0;
    constexpr int MatParNum = 12;
    constexpr double cutoff = 1e-20;
    constexpr float error = 1e-3f;
    constexpr float Bq1 = 1.5;
    constexpr float Bq2 = 0.06;
    constexpr double Tiny = 1.0e-30;//这个难道有影响？

    constexpr double capacity_cutoff = 1.0e-15;

    constexpr int nBouDim = 6;
    constexpr double Pi = 3.141592653589793238462643383279502884;
    constexpr float One_Third = 0.3333333f;
    constexpr float Two_Nine = 0.22222222f;
    const double Root3 = std::sqrt(3);
    const double Root2 = std::sqrt(2);
    constexpr float CPU_Design = 0.05;
    constexpr int Small_Step = 50;
    constexpr double Unbalanced_Force_Factor = 0;



    constexpr int snx[8] = {-1, -1, 1, 1, -1, -1, 1, 1};
    constexpr int sny[8] = {-1, 1, -1, 1, -1, 1, -1, 1};
    constexpr int snz[8] = {-1, -1, -1, -1, 1, 1, 1, 1};
    constexpr int Un_Update_Step = 8;
    constexpr double small_def_factor = 0 ;//小变形系数
}
namespace MPM::Config {


    inline int bc_particle_num=0;
    inline int shape_category;
    inline int mp_num;
    inline int body_num;
    inline int mat_num;
    inline int node_num;
    //截断质量
    inline double truncation_quality;
    inline double grad_factor;
    inline int cell_num_x;
    inline int cell_num_y;
    inline int cell_num_z;
    inline int cell_num_xy;
    inline int node_num_x;
    inline int node_num_y;
    inline int node_num_z;
    inline int node_num_xy;
    inline double x_lim;
    inline double y_lim;
    inline double z_lim;
    inline double b1;
    inline double b2;
    //计算时间步数
    inline int steps;
    inline double dt;
    inline double unbalanced_force;
    //阻尼
    inline double ramping;
    inline bool contact_bool;
    inline double mesh_size;
    //网格单元尺寸导数的二倍
    inline double mesh_size_inv_two;
    inline double bs_conditions[6][5] = {};
}
namespace MPM::Contact {
    inline int contact_num;
    inline bool *contact_pair;
    inline double *contact_factor;
    inline int **contact_body;
}
namespace MPM::Output {
    inline std::ofstream tec("tecplot.dat");
    inline std::ofstream bc_tec("bc_tecplot.dat");
    inline bool tec_bool;
    inline int tec_interval;
    inline int *curve_indices;
    inline int curve_interval;
    inline int curve_num;
    inline std::ofstream *curve_files;
}
namespace MPM::Load {
    inline double **seismic_force_x;
    inline double **seismic_force_y;
    inline double **seismic_force_z;

    inline bool seismic_bool_x;
    inline bool seismic_bool_y;
    inline bool seismic_bool_z;
    inline bool body_force_bool;
    inline int body_force_steps;
    inline int conforce_num;



}

namespace MPM::Poro {
    inline bool enabled = false;
    inline bool use_gravity = true;
    inline bool use_skeleton_acceleration = true;

    inline double plane_strain_thickness = 1.0;
    inline double fluid_density = 1000.0;
    inline double fluid_unit_weight = 10000;
    inline double alpha = 1.0;
    inline double Q = 5.055e8;
    inline double permeability = 1.0e-3;

}

namespace MPM::Data {
    inline Particle *particle_list = nullptr;
    inline int *Mattype = nullptr;
    inline double **Matpar = nullptr;
    inline Node *nodeList = nullptr;
    inline Mesh *meshList = nullptr;

    inline BC_Particle *bc_particleList = nullptr;
    inline BC_Gaussian *bc_gaussiansList = nullptr;
}