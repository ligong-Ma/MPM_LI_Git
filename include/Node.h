#pragma once
#include <omp.h>
#include <list>
#include<Config.h>
using namespace MPM;
using namespace std;
class Node
{
	public:
	double coord[3];
	bool constrain[3]={false,false,false};
	bool prescribed_q_constrain[3]={false,false,false};
	double prescribed_q=0.0;
	double* mass;
	double** mv;
	double** accel;
	double** force;
	double** mass_grad;
	int* minMP;
	double* min_dis;
	omp_lock_t *omp_locks;
	list<int> *relatedMps;

	//6.1添加，张洪武
	double **Re;
	double *capacity;

	void reset() const;
	Node()
	{
		mass = new double[Config::body_num]();
		mv = new double* [Config::body_num];
		accel = new double* [Config::body_num];
		force = new double* [Config::body_num];
		mass_grad = new double* [Config::body_num];
		minMP = new int[Config::body_num]();
		min_dis = new double[Config::body_num]();
		omp_locks = new omp_lock_t[Config::body_num];
		relatedMps = new list<int>[Config::body_num];

		capacity = new double[Config::body_num]();
		Re= new double*[Config::body_num];
		for (int i = 0; i < Config::body_num; i++)
		{
			mv[i] = new double[3]();
			accel[i] = new double[3]();
			force[i] = new double[3]();
			mass_grad[i] = new double[3]();
			min_dis[i] = 1e6;
			Re[i] = new double[3]();


			omp_init_lock(&omp_locks[i]);
		}
	}
	~Node() {
		delete[] mass;
		delete[] relatedMps;
		for (int i = 0; i < Config::body_num; ++i) {
			delete[] mv[i];
			delete[] accel[i];
			delete[] force[i];
			delete[] mass_grad[i];
			omp_destroy_lock(&omp_locks[i]);
		}
		delete[] mv;
		delete[] accel;
		delete[] force;
		delete[] mass_grad;
	}
};

class Mesh
{
	public:
	int mesh_node[8] = {};
	Mesh() = default;
};
