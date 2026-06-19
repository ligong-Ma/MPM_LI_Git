#pragma once
#include <iostream>
#include <fstream>
#include <thread>
#include <iomanip>
#include <string>
#include <chrono>
#include <format>
#include "Inidatamemory.h"
using namespace std;

// std::format_to wrapper for compact Tecplot/curve output.
template <typename... Args>
inline void write_fmt(std::ostream& os, std::format_string<Args...> fmt, Args&&... args) {
    std::format_to(
        std::ostreambuf_iterator<char>(os),
        fmt,
        std::forward<Args>(args)...
    );
}

inline void OutputSet() {
    if (!Output::tec.is_open()) {
        throw std::runtime_error("Failed to open tecplot.dat for writing");
    }
    // if (!Output::bc_tec.is_open()) {
    //     throw std::runtime_error("Failed to open bc_tecplot.dat for writing");
    // }

    Output::tec << std::format(
        "TITLE = ***MPM saturated porous medium***\n"
        "VARIABLES=\"X\", \"Y\", \"Z\", \"mat\", \"effect\", \"p\", "
        "\"sxx_eff\", \"syy_eff\", \"sxy_eff\", \"sxx_total\", \"syy_total\"\n"
    );
    // Output::bc_tec << std::format(
    //     "TITLE = ***MPM saturated porous medium***\n"
    //     "VARIABLES=\"X\", \"Y\", \"z\"\n"
    // );

    for (int i = 0; i < Output::curve_num; ++i) {
        const std::string filename = std::format("shicheng_{}.dat", Output::curve_indices[i]);
        Output::curve_files[i].open(filename);
        if (!Output::curve_files[i].is_open()) {
            throw std::runtime_error(std::format("Failed to open {}", filename));
        }
        Output::curve_files[i]
            << "ax ay az vx vy vz x y z "
            << "sxx_eff syy_eff szz_eff sxy syz sxz "
            << "p p_dot div_v div_Re\n";
    }
}

inline void TecAndCurve(
    const int cur_tep,
    const std::chrono::high_resolution_clock::time_point& start
) {
    // 1. 输出指定物质点时程
    if (cur_tep % Output::curve_interval == 0) {
        for (int i = 0; i < Output::curve_num; ++i) {
            const int particle_idx = Output::curve_indices[i] - 1;
            if (particle_idx < 0 || particle_idx >= Config::mp_num) {
                continue;
            }
            const Particle& mp = particle_list[particle_idx];
            write_fmt(
                Output::curve_files[i],
                "{:22.8e}{:22.8e}{:22.8e}"
                "{:22.8e}{:22.8e}"
                "{:22.8e}\n",
                mp.Xp[0],  mp.Xp[1],  mp.Xp[2],
                mp.stress[0],mp.stress[1],
                mp.pore_pressure
            );
        }
    }

    // 3. 输出 Tecplot 数据
    if (Output::tec_bool && (cur_tep % Output::tec_interval == 0)) {
        const double time = cur_tep * Config::dt;
        write_fmt(Output::tec, "ZONE T=\"time {:.10f}\"\n", time);

        for (int i = 0; i < Config::mp_num; ++i) {
            const Particle& mp = particle_list[i];
            if (!mp.is_active) {
                continue;
            }
            const double pore_term = Poro::enabled ? Poro::alpha * mp.pore_pressure : 0.0;
            write_fmt(
                Output::tec,
                "{:12.5f}   {:12.5f}    {:12.5f}  "
                "{:2d}   {:12.5f}   {:22.14e} "
                "{:22.14e}   {:22.14e}    {:22.14e}   {:22.14e}   {:22.14e}  \n",
                mp.Xp[0],
                mp.Xp[1],
                mp.Xp[2],
                mp.mat_num,
                mp.eq_plastic_strain,
                mp.pore_pressure,
                mp.stress[0],
                mp.stress[1],
                mp.stress[3],
                mp.stress[0] - pore_term,
                mp.stress[1] - pore_term);
        }
        for (int i = 0; i < Config::bc_particle_num; ++i) {
            const BC_Particle& mp = bc_particleList[i];
            write_fmt(
                Output::tec,
                "{:12.5f}   {:12.5f}    {:12.5f}  "
                "{:2d}   {:12.5f}   {:22.14e} "
         "{:22.14e}   {:22.14e}    {:22.14e}   {:22.14e}   {:22.14e}  \n",
                mp.Xp[0],
                mp.Xp[1],
                mp.Xp[2],
                2,0.00,0.00,0.00,0.00,0.00,0.00,0.00);
        }
        const auto end = std::chrono::high_resolution_clock::now();
        const auto duration_ms =
            std::chrono::duration_cast<std::chrono::milliseconds>(end - start).count();
        std::cout <<"程序执行步数:"<<cur_tep<<",耗时:" <<duration_ms << " ms" << std::endl;
    }
    // // 3. 输出 Tecplot 数据
    // if (Output::tec_bool && (cur_tep % Output::tec_interval == 0)) {
    //     const double time = cur_tep * Config::dt;
    //     write_fmt(Output::bc_tec, "ZONE T=\"time {:.10f}\"\n", time);
    //     for (int i = 0; i < Config::bc_particle_num; ++i) {
    //         const BC_Particle& mp = bc_particleList[i];
    //         write_fmt(
    //             Output::bc_tec,
    //             "{:12.5f}   {:12.5f}    {:12.5f} \n",
    //             mp.Xp[0],
    //             mp.Xp[1],
    //             mp.Xp[2]);
    //     }
    // }
}

inline void MemoryDelete() {
    Output::tec.close();
    for (int i = 0; i < Output::curve_num; ++i) {
        if (Output::curve_files[i].is_open()) {
            Output::curve_files[i].close();
        }
    }
    delete[] Output::curve_files;
    delete[] Output::curve_indices;
    delete[] Mattype;
    delete[] particle_list;
    delete[] nodeList;
    delete[] meshList;
    for (int i = 0; i < Config::mat_num; i++) {
        delete[] Matpar[i];
    }
    delete[] Matpar;
}
