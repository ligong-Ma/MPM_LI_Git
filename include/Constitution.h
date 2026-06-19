#pragma once
#include <iostream>
#include<algorithm>
#include <Config.h>
using namespace MPM;

inline double artificial_bulk_stress(const double delta_strain[6], const double density, const int k,const double dt)
{
    double dd = (delta_strain[0] + delta_strain[1] + delta_strain[2]) /dt;
    dd = min(dd, 0.0);
    return density * dd * (Config::b1 * dd - Config::b2 * Matpar[k][1]);
}
/**
 * 更新线弹性材料物质点体积、应力、应变，额外增加焦曼应力率修正
 * @param MP :物质点指针
 * @param strain_rate :应变率矢量 [xx, yy, zz, xy, yz, xz]
* @param spin_rate :旋量矢量    // [Wxy,Wy,Wxz]
 * @param dt //时间步长
 */
inline void update_lp_constitution(
    Particle* MP,
    const double strain_rate[6],
    const double spin_rate[3],
    const double dt
) {
    const int k = MP->mat_num - 1;

    double delta_strain[6] = {};
    for (int i = 0; i < 6; ++i) {
        delta_strain[i] = strain_rate[i] * dt;
    }

    // ============================================================
    const auto t_strain = delta_strain[0] + delta_strain[1] + delta_strain[2];
    //孔压测试增加


    MP->delta_strain_sum=t_strain;

    const double volume_old = MP->volume;
    // 小变形体积更新
    MP->vol_ratio *= (1.0 + t_strain);
    MP->volume = MP->ini_volume * MP->vol_ratio;
    const double volume_new = MP->volume;
    const double volume_avg = 0.5 * (volume_old + volume_new);
    const double density = MP->mass / MP->volume;

    // ============================================================
    // 3. 保存旧应力
    //
    // 这里应力顺序也必须统一为：
    // MPstress = [sxx, syy, szz, sxy, syz, sxz]
    // ============================================================
    double stress_old[6] = {};

    for (int i = 0; i < 6; ++i) {
        stress_old[i] = MP->stress[i];
    }

    const double I1_old =
        stress_old[0] + stress_old[1] + stress_old[2];

    // ============================================================
    // 4. 材料参数
    //
    // G   : 剪切模量
    // Kjj : lambda + 2G
    // Kij : lambda
    // ============================================================
    const double G   = Matpar[k][4];
    const double Kjj = Matpar[k][5];
    const double Kij = Matpar[k][6];

    // ============================================================
    // 5. 线弹性应力增量 Δσe = C : Δε
    //
    // dstrain = [xx, yy, zz, xy, yz, xz]
    // stress  = [xx, yy, zz, xy, yz, xz]
    // ============================================================
    double delta_stress_el[6] = {};

    delta_stress_el[0] =
        Kjj * delta_strain[0]
      + Kij * delta_strain[1]
      + Kij * delta_strain[2];

    delta_stress_el[1] =
        Kij * delta_strain[0]
      + Kjj * delta_strain[1]
      + Kij * delta_strain[2];

    delta_stress_el[2] =
        Kij * delta_strain[0]
      + Kij * delta_strain[1]
      + Kjj * delta_strain[2];

    delta_stress_el[3] = G * delta_strain[3]; // sxy
    delta_stress_el[4] = G * delta_strain[4]; // syz
    delta_stress_el[5] = G * delta_strain[5]; // sxz

    // ============================================================
    // 6. Jaumann 旋量修正
    // spin_rate[0] = Wxy
    // spin_rate[1] = Wyz
    // spin_rate[2] = Wxz
    // ============================================================
    const double Wxy = spin_rate[0];
    const double Wyz = spin_rate[1];
    const double Wxz = spin_rate[2];

    const double W[3][3] = {
        { 0.0,  Wxy,  Wxz },
        {-Wxy,  0.0,  Wyz },
        {-Wxz, -Wyz,  0.0 }
    };

    const double S[3][3] = {
        { stress_old[0], stress_old[3], stress_old[5] },
        { stress_old[3], stress_old[1], stress_old[4] },
        { stress_old[5], stress_old[4], stress_old[2] }
    };

    double Spin[3][3] = {};

    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double WS = 0.0;
            double SW = 0.0;
            for (int c = 0; c < 3; ++c) {
                WS += W[a][c] * S[c][b];
                SW += S[a][c] * W[c][b];
            }
            Spin[a][b] = WS - SW;
        }
    }
    double delta_stress_spin[6] = {};

    delta_stress_spin[0] = dt * Spin[0][0]; // sxx
    delta_stress_spin[1] = dt * Spin[1][1]; // syy
    delta_stress_spin[2] = dt * Spin[2][2]; // szz
    delta_stress_spin[3] = dt * Spin[0][1]; // sxy
    delta_stress_spin[4] = dt * Spin[1][2]; // syz
    delta_stress_spin[5] = dt * Spin[0][2]; // sxz

    // ============================================================
    // 7. 更新应力和总应变
    //
    // σ_new = σ_old + Δσ_elastic + Δσ_spin
    // ============================================================
    for (int j = 0; j < Constants::nStressDim; ++j) {
        MP->stress[j] += delta_stress_el[j] + delta_stress_spin[j];
        MP->strain[j]   += delta_strain[j];
    }

    // ============================================================
    // 8. 人工体积黏性
    // 注意这里用的是体积应变增量 t_strain。
    // ============================================================
    if (I1_old < 0.0) {
        MP->bulk_vis_stress = artificial_bulk_stress(delta_strain, density, k,dt);
    } else {
        MP->bulk_vis_stress = 0.0;
    }
     MP->bulk_vis_stress=0.0;

    // ============================================================
    // 9. 内能更新
    // ΔU = Vavg * σavg : Δε
    // 旋量本身不产生内能；
    // 但应力平均值可以用更新后的总应力。
    // ============================================================
    double work_density = 0.0;

    for (int j = 0; j < Constants::nStressDim; ++j) {
        const double stress_avg =
            0.5 * (stress_old[j] + MP->stress[j]);
        work_density += stress_avg * delta_strain[j];
    }
    // 人工体积黏性修正
    work_density -= MP->bulk_vis_stress * t_strain;

    MP->energy += volume_avg * work_density;
}

inline void update_dp_constitution(
    Particle* MP,
    const double strain_rate[6],
    const double spin_rate[3],
    const double dt
) {
    const int k = MP->mat_num - 1;

    // ============================================================
    // 1. 应变增量
    // 与 ParticleStressUpdate_lg 保持一致：
    // strain_rate = [xx, yy, zz, xy, yz, xz]
    // 剪应变为工程剪应变 gamma。
    // ============================================================
    double delta_strain[6] = {};

    for (int i = 0; i < 6; ++i) {
        delta_strain[i] = strain_rate[i] * dt;
    }
    // ============================================================
    // 2. 保存旧应力
    //
    // 应力顺序：
    // MPstress = [sxx, syy, szz, sxy, syz, sxz]
    // ============================================================
    double stress_old[6] = {};
    for (int i = 0; i < 6; ++i) {
        stress_old[i] = MP->stress[i];
    }
    // ============================================================
    // 3. 体积应变增量与体积更新
    //
    // 体积变化只来自正应变，不来自旋量。
    // ============================================================
    const auto t_strain = delta_strain[0] + delta_strain[1] + delta_strain[2];
    // ============================================================
    //孔压测试增加


    MP->delta_strain_sum=t_strain;
    const double volume_old = MP->volume;

    // 小变形体积更新
    MP->vol_ratio *= (1.0 + t_strain);


    MP->volume = MP->ini_volume * MP->vol_ratio;

    const double volume_new = MP->volume;
    const double volume_avg = 0.5 * (volume_old + volume_new);

    const double density = MP->mass / MP->volume;

    // ============================================================
    // 4. 材料参数
    // ============================================================
    const double q_fai = Matpar[k][4];
    const double k_fai = Matpar[k][5];
    const double q_psi = Matpar[k][6];
    const double ten_f = Matpar[k][7];

    const double Gmod = Matpar[k][8];
    const double Kmod = Matpar[k][9];

    // ============================================================
    // 5. 弹性预测应力增量
    //
    // dstrain = [xx, yy, zz, xy, yz, xz]
    // stress  = [xx, yy, zz, xy, yz, xz]
    // ============================================================
    const double dem =
        (delta_strain[0] + delta_strain[1] + delta_strain[2]) * Constants::One_Third;

    const double G2 = 2.0 * Gmod;

    double delta_stress_el[6] = {};

    delta_stress_el[0] = G2 * (delta_strain[0] - dem) + Kmod * t_strain;
    delta_stress_el[1] = G2 * (delta_strain[1] - dem) + Kmod * t_strain;
    delta_stress_el[2] = G2 * (delta_strain[2] - dem) + Kmod * t_strain;

    delta_stress_el[3] = Gmod * delta_strain[3]; // sxy
    delta_stress_el[4] = Gmod * delta_strain[4]; // syz
    delta_stress_el[5] = Gmod * delta_strain[5]; // sxz

    // ============================================================
    // 6. Jaumann 旋量修正
    //
    // spin_rate[0] = Wxy
    // spin_rate[1] = Wyz
    // spin_rate[2] = Wxz
    //
    // 这里不要再乘 0.5。
    // ============================================================
    const double Wxy = spin_rate[0];
    const double Wyz = spin_rate[1];
    const double Wxz = spin_rate[2];

    const double W[3][3] = {
        { 0.0,  Wxy,  Wxz },
        {-Wxy,  0.0,  Wyz },
        {-Wxz, -Wyz,  0.0 }
    };

    const double S_old[3][3] = {
        { stress_old[0], stress_old[3], stress_old[5] },
        { stress_old[3], stress_old[1], stress_old[4] },
        { stress_old[5], stress_old[4], stress_old[2] }
    };

    double Spin[3][3] = {};

    for (int a = 0; a < 3; ++a) {
        for (int b = 0; b < 3; ++b) {
            double WS = 0.0;
            double SW = 0.0;

            for (int c = 0; c < 3; ++c) {
                WS += W[a][c] * S_old[c][b];
                SW += S_old[a][c] * W[c][b];
            }

            Spin[a][b] = WS - SW;
        }
    }

    double delta_stress_spin[6] = {};

    delta_stress_spin[0] = dt * Spin[0][0]; // sxx
    delta_stress_spin[1] = dt * Spin[1][1]; // syy
    delta_stress_spin[2] = dt * Spin[2][2]; // szz
    delta_stress_spin[3] = dt * Spin[0][1]; // sxy
    delta_stress_spin[4] = dt * Spin[1][2]; // syz
    delta_stress_spin[5] = dt * Spin[0][2]; // sxz

    // ============================================================
    // 7. 弹性预测应力 = 旧应力 + 弹性增量 + Jaumann旋量增量
    // ============================================================
    double stress_trial[6] = {};

    for (int i = 0; i < 6; ++i) {
        stress_trial[i] =
            stress_old[i]
          + delta_stress_el[i]
          + delta_stress_spin[i];
    }

    // ============================================================
    // 8. 分解预测应力：平均应力 + 偏应力
    // ============================================================
    double sm =
        (stress_trial[0] + stress_trial[1] + stress_trial[2])
        * Constants::One_Third;

    double sd[6] = {};

    sd[0] = stress_trial[0] - sm;
    sd[1] = stress_trial[1] - sm;
    sd[2] = stress_trial[2] - sm;

    sd[3] = stress_trial[3];
    sd[4] = stress_trial[4];
    sd[5] = stress_trial[5];

    double J2 =
        0.5 * (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2])
      + sd[3] * sd[3]
      + sd[4] * sd[4]
      + sd[5] * sd[5];

    J2 = std::max(J2, 0.0);

    const double Tau = std::sqrt(J2);

	//公式5.111，剪切屈服函数
    const double dpFi =Tau + q_fai * sm - k_fai;
    //公式5.115，拉伸屈服函数
    const double dp_sig =sm - ten_f;

    // ============================================================
    // 9. Drucker-Prager 塑性修正
    // ============================================================
    constexpr double tiny = 1.0e-14;

    if (dp_sig < 0.0) {
    	// ==========================================================
    	// 首先根据公式5.141计算剪应力
    	// 再根据公式5.132计算比例因子
    	// ==========================================================
        if (dpFi > 0.0) {//材料剪切屈服，需进行塑性修正
            const double scale_factor =dpFi / (Gmod + Kmod * q_fai * q_psi);//计算比例因子
            sm -= Kmod * q_psi * scale_factor;

            const double newTau =k_fai - q_fai * sm; //计算剪应力

            const double ratio =(Tau > tiny) ? (newTau / Tau) : 0.0;

            sd[0] *= ratio;
            sd[1] *= ratio;
            sd[2] *= ratio;
            sd[3] *= ratio;
            sd[4] *= ratio;
            sd[5] *= ratio;
            // MP->eq_plastic_strain += scale_factor / std::sqrt(3.0);//5.27塑性剪切应变
            MP->eq_plastic_strain +=
                scale_factor * std::sqrt(
                    Constants::One_Third
                  + Constants::Two_Nine * q_psi * q_psi
                );
        }
    } else {//材料拉伸屈服
        const double alpha_B =
            std::sqrt(1.0 + q_fai * q_fai) - q_fai;

        const double Taup =
            k_fai - q_fai * ten_f;

        const double dp_hai =
            Tau - Taup - alpha_B * dp_sig;

        if (dp_hai > 0.0) {
            const double scale_factor =
                dpFi / (Gmod + Kmod * q_fai * q_psi);

            sm -= Kmod * q_psi * scale_factor;

            const double newTau =
                k_fai - q_fai * sm;
            const double ratio =
                (Tau > tiny) ? (newTau / Tau) : 0.0;
            sd[0] *= ratio;
            sd[1] *= ratio;
            sd[2] *= ratio;
            sd[3] *= ratio;
            sd[4] *= ratio;
            sd[5] *= ratio;
            // MP->eq_plastic_strain += scale_factor / std::sqrt(3.0);//5.27塑性剪切应变
            MP->eq_plastic_strain +=
                scale_factor * std::sqrt(
                    Constants::One_Third
                  + Constants::Two_Nine * q_psi * q_psi
                );
        } else {
            // 拉伸截断
            const double scale_factor  =
                (sm - ten_f) / Kmod;

            sm = ten_f;

             MP->eq_plastic_strain +=
                 scale_factor * Constants::One_Third * Constants::Root2;
        }
    }

    // ============================================================
    // 10. 写回修正后的应力
    // ============================================================
    MP->stress[0] = sd[0] + sm;
    MP->stress[1] = sd[1] + sm;
    MP->stress[2] = sd[2] + sm;

    MP->stress[3] = sd[3];
    MP->stress[4] = sd[4];
    MP->stress[5] = sd[5];

    // ============================================================
    // 11. 更新总应变
    // ============================================================
    for (int j = 0; j < Constants::nStressDim; ++j) {
        MP->strain[j] += delta_strain[j];
    }

    // ============================================================
    // 12. 人工体积黏性
    // ============================================================
    if (sm < 0.0) {
        MP->bulk_vis_stress =
            artificial_bulk_stress(delta_strain, density, k,dt);
    } else {
        MP->bulk_vis_stress = 0.0;
    }
    // MP->bulk_vis_stress=0.0;


    // ============================================================
    // 13. 内能更新
    // ΔU = Vavg * σavg : Δε
    // 但平均应力可以用最终更新后的应力。
    // ============================================================
    double work_density = 0.0;

    for (int j = 0; j < Constants::nStressDim; ++j) {
        const double stress_avg =
            0.5 * (stress_old[j] + MP->stress[j]);

        work_density += stress_avg * delta_strain[j];
    }
    // 人工体积黏性修正
    work_density -= MP->bulk_vis_stress * t_strain;

    MP->energy += volume_avg * work_density;
}
//
// #pragma once
// void Constitution1(Particle* MP, double MPdstrain[6], double* MPdvort)
// {
// 	int k = MP->mat_num - 1;
// 	double MPdstress[6] = {};
// 	MP->volume = MP->ini_volume * MP->vol_ratio;
// 	double vold = MP->volume / (1 + t_strain);
// 	double I1 = (MP->stress[0] + MP->stress[1] + MP->stress[2]);
// 	double vavg = MP->volume + vold;
// 	double den_ = MP->mass / MP->volume;
// 	double ieinc(0);
// 	double G = Matpar[k][4];
// 	double Kjj = Matpar[k][5];
// 	double Kij = Matpar[k][6];
// 	ieinc = MP->stress[0] * MPdstrain[0] + MP->stress[1] * MPdstrain[1] + MP->stress[2] * MPdstrain[2] + MP->stress[3] * MPdstrain[3] + MP->stress[4] * MPdstrain[4] + MP->stress[5] * MPdstrain[5];//此处可注释掉
// 	double Dmat[6][6] = {};
// 	Dmat[0][0] = Kjj; Dmat[0][1] = Dmat[0][2] = Kij;
// 	Dmat[1][1] = Kjj; Dmat[1][0] = Dmat[1][2] = Kij;
// 	Dmat[2][2] = Kjj; Dmat[2][0] = Dmat[2][1] = Kij;
// 	Dmat[3][3] = Dmat[4][4] = Dmat[5][5] = G;
// 	MPdstress[0] = Dmat[0][0] * MPdstrain[0] + Dmat[0][1] * MPdstrain[1] + Dmat[0][2] * MPdstrain[2];
// 	MPdstress[1] = Dmat[1][0] * MPdstrain[0] + Dmat[1][1] * MPdstrain[1] + Dmat[1][2] * MPdstrain[2];
// 	MPdstress[2] = Dmat[2][0] * MPdstrain[0] + Dmat[2][1] * MPdstrain[1] + Dmat[2][2] * MPdstrain[2];
// 	MPdstress[3] = Dmat[3][3] * MPdstrain[3];
// 	MPdstress[4] = Dmat[4][4] * MPdstrain[4];
// 	MPdstress[5] = Dmat[5][5] * MPdstrain[5];
// 	for (int j = 0; j < Constants::nStressDim; ++j)
// 	{
// 		MP->stress[j] += MPdstress[j], MP->strain[j] += MPdstrain[j];
// 		ieinc += MP->stress[j] * MPdstrain[j];
// 	}
// 	if (I1 < 0)
// 		MP->bulk_vis_stress = artificial_bulk_stress(MPdstrain, den_, k,Config::dt);
// 	ieinc -= 2.0 * MP->bulk_vis_stress * t_strain;
// 	MP->energy += 0.25 * ieinc * vavg;
// }
void Constitution3(Particle* MP, double MPdstrain[6], double* MPdvort, double dt) {
    for (int j = 0; j < Constants::nStressDim; ++j) {
        MPdstrain[j]=MPdstrain[j]*Config::dt;
    }
    int k = MP->mat_num - 1;
    double sd[6] = {}; double MPdstress_q[6] = {};
    double qfai = Matpar[k][4]; double kfai = Matpar[k][5]; double qpsi = Matpar[k][6]; double tenf = Matpar[k][7];


    double sm_ = (MP->stress[0] + MP->stress[1] + MP->stress[2]) * Constants::One_Third;
    double ieinc = MP->stress[0] * MPdstrain[0] + MP->stress[1] * MPdstrain[1] + MP->stress[2] * MPdstrain[2] + MP->stress[3] * MPdstrain[3] + MP->stress[4] * MPdstrain[4] + MP->stress[5] * MPdstrain[5];//此处可注释掉

    double Gmod = Matpar[k][8];

    double Kmod = Matpar[k][9];

    double dem = (MPdstrain[0] + MPdstrain[1] + MPdstrain[2]) * Constants::One_Third;
    double sm = 3 * Kmod * dem + sm_;
    double Gmod2 = 2 * Gmod;

    MPdstress_q[0] = Gmod2 * (MPdstrain[0] - dem);
    MPdstress_q[1] = Gmod2 * (MPdstrain[1] - dem);
    MPdstress_q[2] = Gmod2 * (MPdstrain[2] - dem);
    MPdstress_q[3] = Gmod * MPdstrain[3];
    MPdstress_q[4] = Gmod * MPdstrain[4];
    MPdstress_q[5] = Gmod * MPdstrain[5];

    sd[0] = (MP->stress[0] - sm_) + MPdstress_q[0];
    sd[1] = (MP->stress[1] - sm_) + MPdstress_q[1];
    sd[2] = (MP->stress[2] - sm_) + MPdstress_q[2];
    sd[3] = MP->stress[3] + MPdstress_q[3];
    sd[4] = MP->stress[4] + MPdstress_q[4];
    sd[5] = MP->stress[5] + MPdstress_q[5];

    double J2 = 0.5 * (sd[0] * sd[0] + sd[1] * sd[1] + sd[2] * sd[2]) + sd[3] * sd[3] + sd[4] * sd[4] + sd[5] * sd[5];
    double Tau = sqrt(J2);
    double seqv = Tau * Constants::Root3;
    double dpFi = Tau + qfai * sm - kfai;
    double dpsig = sm - tenf;

    if (dpsig < 0.0)
    {
        if (dpFi > 0.0)
        {
            double dlamd = dpFi / (Gmod + Kmod * qfai * qpsi);
            sm -= Kmod * qpsi * dlamd;

            double newTau = kfai - qfai * sm;
            double ratio = newTau / Tau;
            sd[0] *= ratio;
            sd[1] *= ratio;
            sd[2] *= ratio;
            sd[3] *= ratio;
            sd[4] *= ratio;
            sd[5] *= ratio;

            MP->eq_plastic_strain += dlamd * sqrt(Constants::One_Third + Constants::Two_Nine * (qpsi * qpsi));
        }
    }
    else
    {
        double alphap = sqrt(1 + qfai * qfai) - qfai;
        double Taup = kfai - qfai * tenf;
        double dp_hfai = Tau - Taup - alphap * dpsig;
        if (dp_hfai > 0.0)
        {
            double dlamd = dpFi / (Gmod + Kmod * qfai * qpsi);
            sm -= Kmod * qpsi * dlamd;

            double newTau = kfai - qfai * sm;
            double ratio = newTau / Tau;
            sd[0] *= ratio;
            sd[1] *= ratio;
            sd[2] *= ratio;
            sd[3] *= ratio;
            sd[4] *= ratio;
            sd[5] *= ratio;

            MP->eq_plastic_strain += dlamd * sqrt(Constants::One_Third + Constants::Two_Nine * (qpsi * qpsi));
        }
        else
        {

            double dlamd = (sm - tenf) / Kmod;
            sm = tenf;

            MP->eq_plastic_strain += dlamd * Constants::One_Third * Constants::Root2;
        }
    }

    MP->stress[0] = sd[0] + sm;
    MP->stress[1] = sd[1] + sm;
    MP->stress[2] = sd[2] + sm;
    MP->stress[3] = sd[3];
    MP->stress[4] = sd[4];
    MP->stress[5] = sd[5];

    for (int j = 0; j < Constants::nStressDim; ++j)
    {
        MP->strain[j] += MPdstrain[j];
        ieinc += MP->stress[j] * MPdstrain[j];
    }
    const auto t_strain = MPdstrain[0] + MPdstrain[1] + MPdstrain[2];
    // ============================================================
    //孔压测试增加
    MP->vol_ratio *= (1.0 + t_strain);

    MP->delta_strain_sum=t_strain;
    MP->volume=MP->ini_volume*MP->vol_ratio;
    double vold = MP->volume / (1 + t_strain);
    double vavg = MP->volume + vold;
    double den_ = MP->mass / MP->volume;
    if (sm < 0)
        MP->bulk_vis_stress = artificial_bulk_stress(MPdstrain, den_, k,Config::dt);

    ieinc -= 2.0 * MP->bulk_vis_stress * t_strain;

    MP->energy += 0.25 * ieinc * vavg;
}
// }




