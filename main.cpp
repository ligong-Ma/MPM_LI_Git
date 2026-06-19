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
    SetConsoleOutputCP(CP_UTF8);
    SetConsoleCP(CP_UTF8);
    inputFunction();
    setBackgroundMesh();
    OutputSet();
    init_additional();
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

