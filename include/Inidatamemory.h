#pragma once
#include <iostream>
#include <fstream>
#include "Config.h"
#include "Particle.h"
#include "Node.h"
#include <vector>
#include <string>
using namespace MPM::Data;
inline void dynamicInput() {
    ifstream fin("dynamic.dat");
    fin >> Config::shape_category;
    if (Config::shape_category==0) {
        std::cout << "采用线性形函数" << std::endl;
    }
    if (Config::shape_category==1) {
        std::cout<<"采用广义形函数"<<std::endl;
    }
    if (Config::shape_category==2) {
        std::cout<<"采用二次样条形函数"<<std::endl;
    }
    fin >> Config::mp_num;
    fin >> Config::mat_num;
    fin >> Config::body_num;
    fin >> Config::dt, fin >> Config::steps;
    fin >> Config::ramping;
    fin >> Output::tec_bool, fin >>Output::tec_interval;
    fin >> Output::curve_num, fin >> Output::curve_interval;
    particle_list = new Particle[Config::mp_num];
    Mattype = new int[Config::mat_num];
    Matpar = new double *[Config::mat_num];
    Output::curve_indices = new int[Output::curve_num];
    Output::curve_files = new ofstream[Output::curve_num];
    for (int i = 0; i < Output::curve_num; i++)
        fin >>Output::curve_indices[i];
    for (int i = 0; i < Config::mat_num; i++)
        Matpar[i] = new double[Constants::MatParNum];

    fin.close();
    fin.close();
}
inline void particleInput() {
    ifstream fin("materialpoint.dat");
    double average_mass = 0;
    for (int i = 0; i < Config::mp_num; i++) {
        fin >> particle_list[i].mp_num;
        fin >> particle_list[i].mat_num;
        fin >> particle_list[i].body_num;
        fin >> particle_list[i].mass;
        fin >> particle_list[i].Xp[0], fin >> particle_list[i].Xp[1], fin >> particle_list[i].Xp[2];
        average_mass += particle_list[i].mass;
        particle_list[i].Xp0[0] = particle_list[i].Xp[0];
        particle_list[i].Xp0[1] = particle_list[i].Xp[1];
        particle_list[i].Xp0[2] = particle_list[i].Xp[2];
    }
    average_mass /= Config::mp_num;
    Config::truncation_quality = average_mass * Constants::cutoff* 0.05;
    Config::unbalanced_force = Constants::Unbalanced_Force_Factor * average_mass * Constants::g;
    for (auto &i: Config::bs_conditions)
        for (double &j: i)
            fin >> j;
    Config::x_lim = Config::bs_conditions[0][0];
    Config::y_lim = Config::bs_conditions[2][0];
    Config::z_lim = Config::bs_conditions[4][0];
    fin >> Config::mesh_size;
    Config::mesh_size_inv_two=2/Config::mesh_size;
    Config::grad_factor = 0.25 / Config::mesh_size;
    std::cout<< Config::truncation_quality<<std::endl;
    cout << "单元尺寸:" << Config::mesh_size << endl;
}

inline void materialInput() {
    ifstream fin("material.dat");
    for (int i = 0; i < Config::mat_num; i++) {
        fin >> Mattype[i];
        switch (Mattype[i]) {
            case(1): {
                fin >> Matpar[i][0], fin >> Matpar[i][1], fin >> Matpar[i][2], fin >> Matpar[i][3];
                const double E1 = Matpar[i][2];
                const double v1 = Matpar[i][3];
                Matpar[i][4] = E1 / (2 * (1 + v1)); //Gmod
                Matpar[i][5] = E1 * (1 - v1) / ((1 + v1) * (1 - 2 * v1)); //Kjj
                Matpar[i][6] = E1 * v1 / ((1 + v1) * (1 - 2 * v1)); //Kij
                break;
            }
            case(3): {
                fin >> Matpar[i][0], fin >> Matpar[i][1], fin >> Matpar[i][2], fin >> Matpar[i][3], fin >> Matpar[i][4],
                        fin >> Matpar[i][5], fin >> Matpar[i][6], fin >> Matpar[i][7];
                double E2 = Matpar[i][2];
                double v2 = Matpar[i][3];
                Matpar[i][8] = E2 / (2 * (1 + v2)); //Gmod
                Matpar[i][9] = E2 / (3 * (1 - 2 * v2)); //Kmod
                break;
            }
            default:
                throw runtime_error("材料种类不支持");
        }
    }

    fin.close();
    Config::b1 = Config::mesh_size * Config::mesh_size * Constants::Bq1;
    Config::b2 = Constants::Bq2 * Config::mesh_size;
}
//默认不要提供集中力
inline void loadInput() {
    std::ifstream fin("load.dat");
    fin >> Load::body_force_bool;
    fin >> Load::conforce_num;
    fin >> Load::body_force_steps;
    fin >> Load::seismic_bool_x;
    fin >> Load::seismic_bool_y;
    fin >> Load::seismic_bool_z;
    if (Load::body_force_bool && Load::body_force_steps == 1) {
        for (int i = 0; i < Config::mp_num; ++i) {
            particle_list[i].force[0] = 0.0;
            particle_list[i].force[1] = -particle_list[i].mass * Constants::g;
            particle_list[i].force[2] = 0.0;
        }
    }
    auto readSeismic = [&]() -> double** {
        int n = 0;
        fin >> n;
        std::vector<std::array<double, 2>> Load(n);
        for (int i = 0; i < n; ++i) {
            fin >> Load[i][0] >> Load[i][1];
        }
        auto** force = new double*[Config::steps];
        int j = 0;
        for (int i = 0; i < Config::steps; ++i) {
            force[i] = new double[2];
            const double t = i * Config::dt;
            force[i][0] = t;
            force[i][1] = 0.0;
            if (n == 0)
                continue;
            if (t <= Load.front()[0]) {
                force[i][1] = Load.front()[1];
                continue;
            }
            while (j + 1 < n && t > Load[j + 1][0])
                ++j;
            if (j + 1 < n) {
                const double t0 = Load[j][0];
                const double t1 = Load[j + 1][0];
                const double v0 = Load[j][1];
                const double v1 = Load[j + 1][1];
                force[i][1] = v0 + (v1 - v0) * (t - t0) / (t1 - t0);
            }
        }
        return force;
    };
    if (Load::seismic_bool_x)
        Load::seismic_force_x = readSeismic();
    if (Load::seismic_bool_y)
        Load::seismic_force_y = readSeismic();
    if (Load::seismic_bool_z)
        Load::seismic_force_z = readSeismic();
}
inline void iniInput() {
    ifstream fin("ini.dat");
    if (!fin.is_open()) {
        for (int i = 0; i < Config::mp_num; i++) {
            particle_list[i].vel[0] = particle_list[i].vel[1] = particle_list[i].vel[2] = 0;
            particle_list[i].stress[0] = particle_list[i].stress[1] = particle_list[i].stress[2] = 0;
            particle_list[i].stress[3] = particle_list[i].stress[4] = particle_list[i].stress[5] = 0;
            int tool = particle_list[i].mat_num;
            double rgh = Matpar[tool - 1][0];
            particle_list[i].volume = particle_list[i].ini_volume = particle_list[i].mass / rgh;
        }
        cout << "未读取初始文件" << endl;
    } else {
        for (int i = 0; i < Config::mp_num; i++) {
            // fin >> particle_list[i].vel[0], fin >> particle_list[i].vel[1], fin >> particle_list[i].vel[2];
            fin>>particle_list[i].pore_pressure;
            fin >> particle_list[i].stress[0], fin >> particle_list[i].stress[1];
            fin >> particle_list[i].stress[3];
            int tool = particle_list[i].mat_num;
            double rgh = Matpar[tool - 1][0];
            particle_list[i].volume = particle_list[i].ini_volume = particle_list[i].mass / rgh;
        }
        cout << "读取初始文件" << endl;
    }
    fin.close();
}


inline void poroInput() {
    std::ifstream fin("poro.dat");
    if (!fin.is_open()) {
        Poro::enabled = false;
        std::cout << "未读取 poro.dat，按普通单相 MPM 计算" << std::endl;
        return;
    }
    fin >> Poro::enabled;
    fin >> Poro::alpha;
    fin >> Poro::permeability;
    fin >> Poro::Q;
}

inline void contactInput() {
    if (ifstream fin("contact.dat"); fin.is_open()) {
        fin >> Contact::contact_num;
        Contact::contact_pair = new bool[Contact::contact_num];
        Contact::contact_factor = new double[Contact::contact_num];
        Contact::contact_body = new int *[Contact::contact_num];
        for (int i = 0; i < Contact::contact_num; i++)
            Contact::contact_body[i] = new int[2];
        for (int i = 0; i < Contact::contact_num; i++) {
            fin >> Contact::contact_body[i][0];
            fin >> Contact::contact_body[i][1];
            fin >> Contact::contact_pair[i];
            fin >> Contact::contact_factor[i];
        }
        Config::contact_bool = true;
    } else
        Config::contact_bool = false;
}

/**
 * 上下左右均延伸一个单元，对MPM无影响
 */
inline void setBackgroundMesh() {
    const double spx = (Config::bs_conditions[1][0] - Config::bs_conditions[0][0]+2*Config::mesh_size);
    const double spy = (Config::bs_conditions[3][0] - Config::bs_conditions[2][0]+2*Config::mesh_size);
    const double spz = (Config::bs_conditions[5][0] - Config::bs_conditions[4][0]);
    cout << "背景网格范围" << spx << "  " << spy << "  " << spz << endl;
    Config::cell_num_x = static_cast<int>(std::ceil(spx / Config::mesh_size));
    Config::cell_num_y = static_cast<int>(std::ceil(spy / Config::mesh_size));
    Config::cell_num_z = static_cast<int>(std::ceil(spz / Config::mesh_size));
    Config::node_num_x = Config::cell_num_x + 1;
    Config::node_num_y = Config::cell_num_y + 1;
    Config::node_num_z = Config::cell_num_z + 1;
    cout<<Config::node_num_x<<Config::node_num_y<<Config::node_num_z<<endl;
    Config::node_num_xy = Config::node_num_x * Config::node_num_y;
    Config::cell_num_xy = Config::cell_num_x * Config::cell_num_y;
    Config::node_num=Config::node_num_xy*Config::node_num_z;
    nodeList = new Node[Config::node_num];
    meshList = new Mesh[Config::cell_num_xy*Config::cell_num_z];
    for (int k = 0; k < Config::cell_num_z; k++)
        for (int i = 0; i < Config::cell_num_x; i++)
            for (int j = 0; j < Config::cell_num_y; j++) {
                const int k1 = k * Config::cell_num_xy + i * Config::cell_num_y + j;
                meshList[k1].mesh_node[0] = k * Config::node_num_xy + i * Config::node_num_y + j;
                meshList[k1].mesh_node[1] = k * Config::node_num_xy + i * Config::node_num_y + j + 1;
                meshList[k1].mesh_node[2] = k * Config::node_num_xy + (i + 1) * Config::node_num_y + j;
                meshList[k1].mesh_node[3] = k * Config::node_num_xy + (i + 1) * Config::node_num_y + j + 1;
                meshList[k1].mesh_node[4] = (k + 1) * Config::node_num_xy + i * Config::node_num_y + j;
                meshList[k1].mesh_node[5] = (k + 1) * Config::node_num_xy + i * Config::node_num_y + j + 1;
                meshList[k1].mesh_node[6] = (k + 1) * Config::node_num_xy + (i + 1) * Config::node_num_y + j;
                meshList[k1].mesh_node[7] = (k + 1) * Config::node_num_xy + (i + 1) * Config::node_num_y + j + 1;
            }
    for (int k = 0; k < Config::node_num_z; k++)
        for (int i = 0; i < Config::node_num_x; i++)
            for (int j = 0; j < Config::node_num_y; j++) {
                const int k2 = k * Config::node_num_xy + i * Config::node_num_y + j;
                //为了GIMP，上下左右均延伸一个单元
                nodeList[k2].coord[0] = (i-1) * Config::mesh_size + Config::bs_conditions[0][0];
                nodeList[k2].coord[1] = (j-1) * Config::mesh_size + Config::bs_conditions[2][0];
                nodeList[k2].coord[2] = k * Config::mesh_size + Config::bs_conditions[4][0];
                if (nodeList[k2].coord[0] - Config::bs_conditions[0][0] <= Config::bs_conditions[0][1]) {
                    if (static_cast<int>(Config::bs_conditions[0][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[0][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[0][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[0][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[0][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[0][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                }
                if (Config::bs_conditions[1][0] - nodeList[k2].coord[0] <= Config::bs_conditions[1][1]) {
                    if (static_cast<int>(Config::bs_conditions[1][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[1][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[1][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[1][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[1][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[1][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                }
                if (nodeList[k2].coord[1] - Config::bs_conditions[2][0] <= Config::bs_conditions[2][1]) {
                    if (static_cast<int>(Config::bs_conditions[2][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[2][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[2][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[2][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[2][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[2][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                    
                }
                if (Config::bs_conditions[3][0] - nodeList[k2].coord[1] <= Config::bs_conditions[3][1]) {
                    if (static_cast<int>(Config::bs_conditions[3][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[3][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[3][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[3][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[3][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[3][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                }
                if (nodeList[k2].coord[2] - Config::bs_conditions[4][0] <= Config::bs_conditions[4][1]) {
                    if (static_cast<int>(Config::bs_conditions[4][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[4][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[4][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[4][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[4][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[4][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                }
                if (Config::bs_conditions[5][0] - nodeList[k2].coord[2] <= Config::bs_conditions[5][1]) {
                    if (static_cast<int>(Config::bs_conditions[5][2]) == 1) nodeList[k2].constrain[0] = true;
                    if (static_cast<int>(Config::bs_conditions[5][3]) == 1) nodeList[k2].constrain[1] = true;
                    if (static_cast<int>(Config::bs_conditions[5][4]) == 1) nodeList[k2].constrain[2] = true;
                    if(static_cast<int>(Config::bs_conditions[5][5]==1)) nodeList[k2].prescribed_q_constrain[0]=true;
                    if(static_cast<int>(Config::bs_conditions[5][6]==1)) nodeList[k2].prescribed_q_constrain[1]=true;
                    if(static_cast<int>(Config::bs_conditions[5][7]==1)) nodeList[k2].prescribed_q_constrain[2]=true;
                }
            }
}
inline void inputFunction() {
    dynamicInput();
    particleInput();
    materialInput();
    loadInput();
    iniInput();
    poroInput();
    contactInput();
}