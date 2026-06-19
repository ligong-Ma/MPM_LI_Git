#include <cassert>
#include <iostream>
#include <filesystem>
#include <future>
#include <windows.h>
#include "Inidatamemory.h"
#include "Calculatestep.h"
#include "Post.h"
#include <print>
#include "PoroCoupling.h"
int main()
{

    std::cout<<"hello world"<<std::endl;

    for(int i=0;i<5;i++){
        std::cout<<i<<std::endl;
    }
    std::cout<<"hello world"<<std::endl;

    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
    inputFunction();
    setBackgroundMesh();
    OutputSet();
    initBCParticles();
    initBC_Q_Nodes();
    const auto start = std::chrono::high_resolution_clock::now();
    for (int i = 0; i < Config::steps; ++i)
        {
        TecAndCurve(i,start);
            if (i % Output::tec_interval == 0)
                std::println("当前执行第{}step",i);
            BackMeshInitial(i);
            UpdateGaussianConditions(i);
           assemble_pressure_boundary_integral_weak(i);
            IntegrateMomentum(i);
            if (Config::contact_bool)
                node_contact();
            MPUpdate(i);
            MomentumMUSL(i);
            ParticleStressUpdate_plain();
            // ParticleStressUpdate();
            if (Poro::enabled) {
                UpdateParticlePore(i);
            }
          Update_BC_Particles();

        }
        MemoryDelete();
}


// int main()
// {
//     SetConsoleOutputCP(CP_UTF8);
//     SetConsoleCP(CP_UTF8);
//     inputFunction();
//     setBackgroundMesh();
//     OutputSet();
//     initLoadParticles();
//     const auto start = std::chrono::high_resolution_clock::now();
//     for (int i = 0; i < Config::steps; ++i)
//         {
//             if (i % Output::tec_interval == 0)
//                 std::println("当前执行第{}step",i);
//             BackMeshInitial(i);
//             // UpdateGaussianConditions(i);
//             // assemble_pressure_boundary_integral_weak();
//             IntegrateMomentum(i);
//             if (Config::contact_bool)
//                 node_contact();
//             MPUpdate(i);
//             MomentumMUSL();
//             ParticleStressUpdate_plain();
//             if (Poro::enabled) {
//                 // UpdateGaussianConditions(i);
//                 // update_particle_pore_pressure_main(i);
//             }
//             // update_load_particles();
//             TecAndCurve(i,start);
//         }
//         MemoryDelete();
//         std::cout << "程序正常结束\n";
// }
