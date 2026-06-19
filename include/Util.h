#pragma once
#include "Config.h"
using namespace MPM;
inline void poro_domain_bounds(double mins[3], double maxs[3]) {
    mins[0] = Config::bs_conditions[0][0];
    maxs[0] = Config::bs_conditions[1][0];
    mins[1] = Config::bs_conditions[2][0];
    maxs[1] = Config::bs_conditions[3][0];
    mins[2] = Config::bs_conditions[4][0];
    maxs[2] = Config::bs_conditions[5][0];
}
