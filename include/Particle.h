#pragma once
#include <Node.h>
class Particle
{
    public:
	//物质点基本属性物理量
	int   mp_num = 0;               //物质点序号
	short int mat_num = 0;          //材料号
	short int body_num = 0;         //体号
	bool is_active = true;           //是否越界
	bool small_def = false; //是否开展小变形

	double Xp[3] = {};        //当前位置
	double Xp0[3] = {};
	int support_node_indices[27] = {};    //支持域节点序号，目前支持线性、广义、二次样条
	double shape[27] = {};       //形函数
	double shape_grad[3][27] = {};   //形函数梯度
	int support_num=8;
	//运动学相关物理量
	double mass = 0;         //质量
	double volume = 0;         //t时体积
	double ini_volume = 0;       //初始体积
	double energy = 0;        //内能
	double vel[3] = {0};       //速度
	double acc[3] = {0};       //加速度
	double disp[3] = {0};       //位移
	double force[3] = {0};       //受力
	//应力-应变相关
	double vol_ratio = 1;    //体积比
	double strain[6] = {};   //应变
	double stress[6] = {};   //有效应力；饱和多孔介质计算中总应力由 effective stress - alpha*p*I 得到
	mutable double delta_strain_sum=0.0;
	// 饱和多孔介质 u-p 形式变量
	double pore_pressure = 0.0;

	double bulk_vis_stress = 0;     //体积粘度应力
	double eq_plastic_strain = 0;        //等效塑性应变









	//计算形函数，在这里提供形函数的不同计算方式
	void compute_particle_shape();
	//计算线性形函数
	void compute_lin_shape_deriv();
	//计算广义形函数
	void compute_gimp_shape_deriv();
	void compute_bspline_xy_linear_z_shape_deriv() ;
	void update_mapping_reuse_flag(int cur_step);
	void apply_particle_load(int cur_step);
	int  locate_mesh();
	void map_to_node(int n) const;
	int curr_un_update_count = 0;
	Particle() = default;
};