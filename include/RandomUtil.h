#pragma once
#include <Eigen/Eigen>
#include <nlohmann/json.hpp>
#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <random>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>
#include<Particle.h>
#include <Util.h>
namespace MPM::RandomField {
    namespace fs = std::filesystem;
    struct FieldParam {
        double mean{};  // MU
        double cov{};   // COV
        double dx{};    // X 方向自相关距离
        double dy{};    // Y 方向自相关距离
        double dz{};    // Z 方向自相关距离
        [[nodiscard]] double sigma() const {
            return mean * cov;
        }
        [[nodiscard]] std::pair<double, double> lognormal_params() const {
            const double sig = sigma();
            const double s_ln = std::sqrt(std::log(1.0 + std::pow(sig / mean, 2.0)));
            const double m_ln = std::log(mean) - 0.5 * s_ln * s_ln;
            return {m_ln, s_ln};
        }
    };
    struct OutputOptions {
        bool enabled = false;
        fs::path dir = "SJ";
        bool write_summary_tables = true;
        bool write_particle_tecplot = true;
        bool write_grid_tecplot = false;
        bool write_materialpoint_dat = false;
    };
    struct Options {
        int sample_num = 1;         // 随机场样本数量
        unsigned long long seed = 0;
        double rxy = -0.5;        // c 与 phi 的互相关系数,后续从文件读入
        double epsilon = 1.0e-6;  // 相关矩阵正定修正
        double grid_dx = 0.25;
        double grid_dy = 0.25;
        double grid_dz = 0.25;
        FieldParam cohesion;
        FieldParam friction;
        OutputOptions output;
    };
    struct GridInfo {
        std::vector<double> xs;
        std::vector<double> ys;
        std::vector<double> zs;
        [[nodiscard]] int nx() const { return static_cast<int>(xs.size()); }
        [[nodiscard]] int ny() const { return static_cast<int>(ys.size()); }
        [[nodiscard]] int nz() const { return static_cast<int>(zs.size()); }
        [[nodiscard]] std::size_t total_size() const {
            return static_cast<std::size_t>(nx()) * ny() * nz();
        }
    };
    struct RandomFieldResult {
        std::vector<double> c;
        std::vector<double> phi;
        std::vector<double> q;
        std::vector<double> k;
    };
    struct GridFieldResult {
        std::vector<double> h_c;
        std::vector<double> h_phi;
    };
    inline FieldParam parse_field_param(const json& j, const std::string& name) {
        FieldParam p;
        p.mean = readJsonMustProvided(j, {"MU"}, name + ".MU");
        p.cov  = readJsonMustProvided(j, {"COV"}, name + ".COV");
        p.dx   = readJsonMustProvided(j, {"DX"}, name + ".DX");
        p.dy   = readJsonMustProvided(j, {"DY"}, name + ".DY");
        p.dz   = readJsonMustProvided(j, {"DZ"}, name + ".DZ");
        return p;
    }
    inline Options read_options_from_json(const fs::path& json_path) {
        std::ifstream fin(json_path);
        if (!fin) {
            throw std::runtime_error("无法打开随机场 JSON 文件：" + json_path.string());
        }
        json root;
        fin >> root;
        // 允许两种写法：
        // 1. 根节点就是随机场配置；
        // 2. 根节点含 random_field 字段。
        const json& rf = root.contains("random_field") ? root.at("random_field") : root;
        Options opt;
        opt.sample_num = static_cast<int>(readJsonMustProvided(rf, {"sample_num"}, "sample_num"));
        opt.rxy = readJsonMustProvided(rf, {"rxy"}, "rxy");
        opt.grid_dx = readJsonNotMustProvided(rf, {"grid_dx"}, "grid_dx", Config::mesh_size);
        opt.grid_dy = readJsonNotMustProvided(rf, {"grid_dy"}, "grid_dy", Config::mesh_size);
        opt.grid_dz = readJsonNotMustProvided(rf, {"grid_dz"}, "grid_dz", Config::mesh_size);
        opt.cohesion = parse_field_param(rf.at("cohesion"), "cohesion");
        opt.friction = parse_field_param(rf.at("friction"), "friction");
        return opt;
    }

    // ------------------------------------------------------------
    // 网格与相关矩阵,按照x、y、z顺序
    // ------------------------------------------------------------
    inline std::size_t grid_index(const int ix, const int iy, const int iz, const int nx, const int ny) {
        return static_cast<std::size_t>(iz) * static_cast<std::size_t>(nx) * static_cast<std::size_t>(ny)
             + static_cast<std::size_t>(iy) * static_cast<std::size_t>(nx)
             + static_cast<std::size_t>(ix);
    }

    inline std::vector<double> make_axis(double min_v, double max_v, const double step) {
        if (max_v < min_v) {
            std::swap(min_v, max_v);
        }
        std::vector<double> axis;
        for (double v = min_v; v <= max_v + 1.0e-12; v += step) {
            axis.push_back(v);
        }

        if (axis.empty()) {
            axis.push_back(min_v);
        }

        // 保证至少有两个点，便于 cell_lower 映射。
        if (axis.size() == 1) {
            axis.push_back(axis.front() + step);
        }

        return axis;
    }

    inline GridInfo build_grid(const std::vector<Particle>& points, const Options& opt) {
        GridInfo grid;
        grid.xs = make_axis(Config::bs_conditions[], max_x, opt.grid_dx);
        grid.ys = make_axis(min_y, max_y, opt.grid_dy);
        grid.zs = make_axis(min_z, max_z, opt.grid_dz);
        return grid;
    }


    inline Eigen::MatrixXd build_1d_correlation_matrix(const std::vector<double>& axis,
                                                       const double corr_distance,
                                                       const double epsilon) {
        if (corr_distance <= 0.0) {
            throw std::runtime_error("自相关距离必须大于 0");
        }

        const int n = static_cast<int>(axis.size());
        Eigen::MatrixXd p(n, n);

#pragma omp parallel for schedule(static)
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < n; ++j) {
                const double d = std::abs(axis[i] - axis[j]);
                p(i, j) = std::exp(-Constants::Pi * std::pow(d / corr_distance, 2.0));
            }
        }
        //后续注释掉试试
        p = 0.5 * (p + p.transpose()).eval();
        p.diagonal().array() += epsilon;
        return p;
    }

    inline Eigen::MatrixXd cholesky_lower_with_jitter(Eigen::MatrixXd matrix,
                                                      const std::string& name) {
        double jitter = 0.0;

        for (int attempt = 0; attempt < 8; ++attempt) {
            Eigen::LLT<Eigen::MatrixXd> llt(matrix);
            if (llt.info() == Eigen::Success) {
                if (attempt > 0) {
                    std::cerr << name << " Cholesky 成功，附加 jitter = " << jitter << ' ';
                }
                return llt.matrixL();
            }

            jitter = (jitter == 0.0) ? 1.0e-10 : jitter * 10.0;
            matrix.diagonal().array() += jitter;
        }

        throw std::runtime_error(name + " 无法 Cholesky 分解，请检查自相关距离、网格间距或增大 epsilon");
    }


    inline void apply_separable_cholesky(std::vector<double>& h,
                                         const GridInfo& grid,
                                         const Eigen::MatrixXd& lx,
                                         const Eigen::MatrixXd& ly,
                                         const Eigen::MatrixXd& lz) {
        const int nx = grid.nx();
        const int ny = grid.ny();
        const int nz = grid.nz();

#pragma omp parallel for schedule(static)
        for (int line = 0; line < nz * ny; ++line) {
            const int iz = line / ny;
            const int iy = line % ny;
            Eigen::VectorXd v(nx);
            for (int ix = 0; ix < nx; ++ix) {
                v(ix) = h[grid_index(ix, iy, iz, nx, ny)];
            }
            v = lx * v;
            for (int ix = 0; ix < nx; ++ix) {
                h[grid_index(ix, iy, iz, nx, ny)] = v(ix);
            }
        }
#pragma omp parallel for schedule(static)
        for (int iz = 0; iz < nz; ++iz) {
            for (int ix = 0; ix < nx; ++ix) {
                Eigen::VectorXd v(ny);
                for (int iy = 0; iy < ny; ++iy) {
                    v(iy) = h[grid_index(ix, iy, iz, nx, ny)];
                }
                v = ly * v;
                for (int iy = 0; iy < ny; ++iy) {
                    h[grid_index(ix, iy, iz, nx, ny)] = v(iy);
                }
            }
        }
#pragma omp parallel for schedule(static)
        for (int iy = 0; iy < ny; ++iy) {
            for (int ix = 0; ix < nx; ++ix) {
                Eigen::VectorXd v(nz);
                for (int iz = 0; iz < nz; ++iz) {
                    v(iz) = h[grid_index(ix, iy, iz, nx, ny)];
                }
                v = lz * v;
                for (int iz = 0; iz < nz; ++iz) {
                    h[grid_index(ix, iy, iz, nx, ny)] = v(iz);
                }
            }
        }
    }

    // ------------------------------------------------------------
    // 网格场映射到物质点
    // ------------------------------------------------------------

    inline int lower_index(const std::vector<double>& axis, const double x) {
        if (axis.size() <= 1) {
            return 0;
        }
        const auto it = ranges::upper_bound(axis, x);
        int i = static_cast<int>(std::distance(axis.begin(), it)) - 1;

        if (i < 0) {
            i = 0;
        }
        if (i >= static_cast<int>(axis.size()) - 1) {
            i = static_cast<int>(axis.size()) - 2;
        }
        return i;
    }

    inline double sample_cell_lower(const std::vector<double>& h,
                                    const GridInfo& grid,
                                    const double p[]) {
        const int nx = grid.nx();
        const int ny = grid.ny();
        const int nz = grid.nz();

        const int ix = lower_index(grid.xs, p[0]);
        const int iy = lower_index(grid.ys, p[1]);
        const int iz = (nz > 1) ? lower_index(grid.zs, p[2]) : 0;

        return h[grid_index(ix, iy, iz, nx, ny)];
    }

    inline double safe_ratio(double x0, double x1, double x) {
        const double den = x1 - x0;
        if (std::abs(den) < 1.0e-14) {
            return 0.0;
        }
        double t = (x - x0) / den;
        if (t < 0.0) t = 0.0;
        if (t > 1.0) t = 1.0;
        return t;
    }

    inline double sample_trilinear(const std::vector<double>& h,
                                   const GridInfo& grid,
                                   const double p[]) {
        const int nx = grid.nx();
        const int ny = grid.ny();
        const int nz = grid.nz();

        const int ix = lower_index(grid.xs, p[0]);
        const int iy = lower_index(grid.ys, p[1]);
        const int iz = (nz > 1) ? lower_index(grid.zs, p[2]) : 0;

        const double tx = safe_ratio(grid.xs[ix], grid.xs[ix + 1], p[0]);
        const double ty = safe_ratio(grid.ys[iy], grid.ys[iy + 1], p[1]);

        if (nz == 1) {
            const double h00 = h[grid_index(ix,     iy,     0, nx, ny)];
            const double h10 = h[grid_index(ix + 1, iy,     0, nx, ny)];
            const double h01 = h[grid_index(ix,     iy + 1, 0, nx, ny)];
            const double h11 = h[grid_index(ix + 1, iy + 1, 0, nx, ny)];

            const double hx0 = (1.0 - tx) * h00 + tx * h10;
            const double hx1 = (1.0 - tx) * h01 + tx * h11;
            return (1.0 - ty) * hx0 + ty * hx1;
        }

        const double tz = safe_ratio(grid.zs[iz], grid.zs[iz + 1], p[2]);

        auto at = [&](int a, int b, int c) -> double {
            return h[grid_index(a, b, c, nx, ny)];
        };

        const double c000 = at(ix,     iy,     iz);
        const double c100 = at(ix + 1, iy,     iz);
        const double c010 = at(ix,     iy + 1, iz);
        const double c110 = at(ix + 1, iy + 1, iz);
        const double c001 = at(ix,     iy,     iz + 1);
        const double c101 = at(ix + 1, iy,     iz + 1);
        const double c011 = at(ix,     iy + 1, iz + 1);
        const double c111 = at(ix + 1, iy + 1, iz + 1);

        const double c00 = (1.0 - tx) * c000 + tx * c100;
        const double c10 = (1.0 - tx) * c010 + tx * c110;
        const double c01 = (1.0 - tx) * c001 + tx * c101;
        const double c11 = (1.0 - tx) * c011 + tx * c111;

        const double c0 = (1.0 - ty) * c00 + ty * c10;
        const double c1 = (1.0 - ty) * c01 + ty * c11;

        return (1.0 - tz) * c0 + tz * c1;
    }

    inline double sample_grid(const std::vector<double>& h,
                              const GridInfo& grid,
                              const double p[3]) {

        return sample_cell_lower(h, grid, p);
        // return sample_trilinear(h, grid, p);
    }

    // ------------------------------------------------------------
    // 输出函数
    // ------------------------------------------------------------

    inline void ensure_output_dir(const OutputOptions& out) {
        if (out.enabled) {
            fs::create_directories(out.dir);
        }
    }

    inline void write_summary_tables(const std::vector<RandomFieldResult>& results,
                                     const OutputOptions& out) {
        if (!out.enabled || !out.write_summary_tables || results.empty()) {
            return;
        }

        const int n = static_cast<int>(results.front().c.size());
        const int file_num = static_cast<int>(results.size());

        {
            std::ofstream fout(out.dir / "C_output.dat");
            if (!fout) throw std::runtime_error("无法创建 C_output.dat");
            fout << "物质点序号	";
            for (int sim = 0; sim < file_num; ++sim) {
                fout << "C值_" << sim + 1 << '	';
            }
            fout << ' ' << std::fixed << std::setprecision(6);

            for (int i = 0; i < n; ++i) {
                fout << i + 1 << '	';
                for (int sim = 0; sim < file_num; ++sim) {
                    fout << results[sim].c[i] << '	';
                }
                fout << ' ';
            }
        }

        {
            std::ofstream fout(out.dir / "Phi_output.dat");
            if (!fout) throw std::runtime_error("无法创建 Phi_output.dat");
            fout << "物质点序号	";
            for (int sim = 0; sim < file_num; ++sim) {
                fout << "Phi值_" << sim + 1 << '	';
            }
            fout << ' ' << std::fixed << std::setprecision(6);

            for (int i = 0; i < n; ++i) {
                fout << i + 1 << '	';
                for (int sim = 0; sim < file_num; ++sim) {
                    fout << results[sim].phi[i] << '	';
                }
                fout << ' ';
            }
        }
    }

    inline void write_particle_tecplot(const std::vector<Particle>& points,
                                       const RandomFieldResult& result,
                                       const OutputOptions& out,
                                       int sim_id) {
        if (!out.enabled || !out.write_particle_tecplot) {
            return;
        }

        {
            const fs::path path = out.dir / ("C_tecplot_" + std::to_string(sim_id + 1) + ".dat");
            std::ofstream fout(path);
            if (!fout) throw std::runtime_error("无法创建 " + path.string());

            fout << "TITLE = ***MPM Random Field (C)***";
            fout << R"(VARIABLES="X", "Y", "Z", "C_val" )";
            fout << "ZONE T=\"time 0.0000000000\"";
            fout << std::fixed;
            for (std::size_t i = 0; i < points.size(); ++i) {
                fout << std::setw(10) << std::setprecision(5) << points[i].Xp[0] << ' '
                     << std::setw(10) << std::setprecision(5) << points[i].Xp[1] << ' '
                     << std::setw(10) << std::setprecision(5) << points[i].Xp[2] << ' '
                     << std::setw(10) << std::setprecision(6) << result.c[i] << ' ';
            }
        }

        {
            const fs::path path = out.dir / ("Phi_tecplot_" + std::to_string(sim_id + 1) + ".dat");
            std::ofstream fout(path);
            if (!fout) throw std::runtime_error("无法创建 " + path.string());

            fout << "TITLE = ***MPM Random Field (Phi)***";
            fout << R"(VARIABLES="X", "Y", "Z", "Phi_val")";
            fout << "ZONE T=\"time 0.0000000000\"";
            fout << std::fixed;
            for (std::size_t i = 0; i < points.size(); ++i) {
                fout << std::setw(10) << std::setprecision(5) << points[i].Xp[0] << ' '
                     << std::setw(10) << std::setprecision(5) << points[i].Xp[1] << ' '
                     << std::setw(10) << std::setprecision(5) << points[i].Xp[2] << ' '
                     << std::setw(10) << std::setprecision(6) << result.phi[i] << ' ';
            }
        }
    }

    inline void write_materialpoint_dat(const std::vector<Particle>& points,
                                        const RandomFieldResult& result,
                                        const Options& opt,
                                        int sim_id) {
        const auto& out = opt.output;
        if (!out.enabled || !out.write_materialpoint_dat) {
            return;
        }

        const fs::path path = out.dir / ("materialpoint_" + std::to_string(sim_id + 1) + ".dat");
        std::ofstream fout(path);
        if (!fout) throw std::runtime_error("无法创建 " + path.string());

        fout << std::fixed << std::setprecision(6);
        for (std::size_t i = 0; i < points.size(); ++i) {
            const auto& p = points[i];
            fout << p.mp_num << '	' << p.mat_num << '	' << p.mass << '	'
                 << p.Xp[0] << '	' << p.Xp[1] << '	' << p.Xp[2] << '	'
                 << result.q[i] << '	' << result.k[i] << ' ';

        }
    }

    inline void write_grid_tecplot(const GridInfo& grid,
                                   const GridFieldResult& gf,
                                   const Options& opt,
                                   int sim_id) {
        const auto& out = opt.output;
        if (!out.enabled || !out.write_grid_tecplot) {
            return;
        }

        const auto [m_ln_c, s_ln_c] = opt.cohesion.lognormal_params();
        const auto [m_ln_phi, s_ln_phi] = opt.friction.lognormal_params();

        const int nx = grid.nx();
        const int ny = grid.ny();
        const int nz = grid.nz();

        {
            const fs::path path = out.dir / ("立方体_C_" + std::to_string(sim_id + 1) + ".dat");
            std::ofstream fout(path);
            if (!fout) throw std::runtime_error("无法创建 " + path.string());

            fout << "TITLE = \"Random Field (Cohesion) - Realization " << sim_id + 1 << "\"";
            fout << R"(VARIABLES = "X", "Y", "Z", "C")";
            fout << "ZONE T=\"time 0.0000000000\"";
            fout << std::fixed;

            for (int iz = 0; iz < nz; ++iz) {
                for (int iy = 0; iy < ny; ++iy) {
                    for (int ix = 0; ix < nx; ++ix) {
                        const std::size_t id = grid_index(ix, iy, iz, nx, ny);
                        const double c_val = std::exp(m_ln_c + s_ln_c * gf.h_c[id]);
                        fout << std::setw(10) << std::setprecision(5) << grid.xs[ix] << ' '
                             << std::setw(10) << std::setprecision(5) << grid.ys[iy] << ' '
                             << std::setw(10) << std::setprecision(5) << grid.zs[iz] << ' '
                             << std::setw(10) << std::setprecision(6) << c_val << ' ';
                    }
                }
            }
        }

        {
            const fs::path path = out.dir / ("立方体_Phi_" + std::to_string(sim_id + 1) + ".dat");
            std::ofstream fout(path);
            if (!fout) throw std::runtime_error("无法创建 " + path.string());

            fout << "TITLE = \"Random Field (Friction Angle) - Realization " << sim_id + 1 << "\"";
            fout << R"(VARIABLES = "X", "Y", "Z", "Phi")";
            fout << "ZONE T=\"time 0.0000000000\"";
            fout << std::fixed;

            for (int iz = 0; iz < nz; ++iz) {
                for (int iy = 0; iy < ny; ++iy) {
                    for (int ix = 0; ix < nx; ++ix) {
                        const std::size_t id = grid_index(ix, iy, iz, nx, ny);
                        const double phi_val = std::exp(m_ln_phi + s_ln_phi * gf.h_phi[id]);
                        fout << std::setw(10) << std::setprecision(5) << grid.xs[ix] << ' '
                             << std::setw(10) << std::setprecision(5) << grid.ys[iy] << ' '
                             << std::setw(10) << std::setprecision(5) << grid.zs[iz] << ' '
                             << std::setw(10) << std::setprecision(6) << phi_val << ' ';
                    }
                }
            }
        }
    }

    // ------------------------------------------------------------
    // 随机场主函数：传入物质点，返回每个随机场样本的 c/phi/q/k
    // ------------------------------------------------------------

    inline std::vector<RandomFieldResult> generate_random_field(const std::vector<Particle>& points,
                                                                const Options& opt) {
        if (points.empty()) {
            throw std::runtime_error("物质点数量为 0");
        }

        ensure_output_dir(opt.output);
        const GridInfo grid = build_grid(points, opt);
        const int nx = grid.nx();
        const int ny = grid.ny();
        const int nz = grid.nz();
        const std::size_t total_grid_points = grid.total_size();

        std::cout << "随机场网格规模：nx=" << nx
                  << ", ny=" << ny
                  << ", nz=" << nz
                  << ", total=" << total_grid_points << ' ';

        const Eigen::MatrixXd px = build_1d_correlation_matrix(grid.xs, opt.cohesion.dx, opt.epsilon);
        const Eigen::MatrixXd py = build_1d_correlation_matrix(grid.ys, opt.cohesion.dy, opt.epsilon);
        const Eigen::MatrixXd lx = cholesky_lower_with_jitter(px, "X 方向相关矩阵");
        const Eigen::MatrixXd ly = cholesky_lower_with_jitter(py, "Y 方向相关矩阵");

        Eigen::MatrixXd lz_storage;
        const Eigen::MatrixXd* lz_ptr = nullptr;
        if (opt.dimension == 3 && nz > 1) {
            const Eigen::MatrixXd pz = build_1d_correlation_matrix(grid.zs, opt.cohesion.dz, opt.epsilon);
            lz_storage = cholesky_lower_with_jitter(pz, "Z 方向相关矩阵");
            lz_ptr = &lz_storage;
        }

        // 注意：这里默认 c 和 phi 共用空间相关结构。
        // 如果你希望 c 和 phi 使用不同 DX/DY/DZ，可把 lx/ly/lz 分成两套。
        // 你的 MATLAB 这版代码中 DX/DY/DZ 也是从 params_cohesion 读取并共用。

        const auto [fst, snd] = opt.cohesion.lognormal_params();
        const double m_ln_c = fst;
        const double s_ln_c = snd;
        const auto phi_ln_params = opt.friction.lognormal_params();
        const double m_ln_phi = phi_ln_params.first;
        const double s_ln_phi = phi_ln_params.second;

        std::mt19937_64 rng(opt.seed);
        std::normal_distribution normal(0.0, 1.0);
        const double sqrt_term = std::sqrt(1.0 - opt.rxy * opt.rxy);

        std::vector<RandomFieldResult> results;
        results.reserve(static_cast<std::size_t>(opt.sample_num));

        for (int sim = 0; sim < opt.sample_num; ++sim) {
            GridFieldResult gf;
            gf.h_c.resize(total_grid_points);
            gf.h_phi.resize(total_grid_points);

            // 1. 在规则网格上生成两组互相关标准正态白噪声。
            for (std::size_t i = 0; i < total_grid_points; ++i) {
                const double z1 = normal(rng);
                const double z2 = normal(rng);

                gf.h_c[i] = z1;
                gf.h_phi[i] = opt.rxy * z1 + sqrt_term * z2;
            }

            // 2. 分别沿 X/Y/Z 方向施加空间相关性。
            apply_separable_cholesky(gf.h_c, grid, lx, ly, lz_ptr);
            apply_separable_cholesky(gf.h_phi, grid, lx, ly, lz_ptr);

            // 3. 映射到物质点，并转换为 c、phi、q、k。
            RandomFieldResult res;
            const int n_mp = static_cast<int>(points.size());
            res.c.resize(points.size());
            res.phi.resize(points.size());
            res.q.resize(points.size());
            res.k.resize(points.size());

#pragma omp parallel for schedule(static)
            for (int ip = 0; ip < n_mp; ++ip) {
                const double h_c_mp = sample_grid(gf.h_c, grid, points[ip].Xp);
                const double h_phi_mp = sample_grid(gf.h_phi, grid, points[ip].Xp);

                const double c_val = std::exp(m_ln_c + s_ln_c * h_c_mp);
                const double phi_val = std::exp(m_ln_phi + s_ln_phi * h_phi_mp);
                const double phi_rad = phi_val * Constants::Pi / 180.0;
                const double tan_phi = std::tan(phi_rad);
                const double denom = std::sqrt(9.0 + 12.0 * tan_phi * tan_phi);
                res.c[ip] = c_val;
                res.phi[ip] = phi_val;
                res.q[ip] = 3.0 * tan_phi / denom;
                res.k[ip] = opt.dp_k_factor * c_val / denom;
            }
            write_particle_tecplot(points, res, opt.output, sim);
            write_materialpoint_dat(points, res, opt, sim);
            write_grid_tecplot(grid, gf, opt, sim);

            results.push_back(std::move(res));
            std::cout << "已生成随机场 " << sim + 1 << " / " << opt.sample_num << ' ';
        }

        write_summary_tables(results, opt.output);
        return results;
    }

    inline std::vector<RandomFieldResult> generate_random_field_from_json(
        const std::vector<Particle>& points,
        const fs::path& json_path
    ) {
        const Options opt = read_options_from_json(json_path);
        return generate_random_field(points, opt);
    }
}