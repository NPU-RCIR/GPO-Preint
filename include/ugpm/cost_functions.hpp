#pragma once

#include <ceres/ceres.h>

#include <ugpm/ugpm_types.hpp>
#include <ugpm/math_utils.hpp>


namespace ugpm {
    
class GpNormCostFunction: public ceres::CostFunction
{
private:
    MatX KK_inv_;
    int nb_data_;
    VecX weight_;
    MatX jacobian_;

public:
    GpNormCostFunction(const MatX& KK_inv, const VecX& var);
    
    // Combined cost function for SO3 integration
    bool Evaluate(double const* const* parameters, double* residuals, double** jacobians) const;
};


class RotCostFunction: public ceres::CostFunction
{
private:
    MatX* ang_vel_;
    std::vector<MatX> K_s_K_inv_;
    std::vector<MatX> K_s_int_K_inv_;
    VecX d_time_;
    Vec3 mean_;
    int nb_data_;
    int nb_state_;
    Mat3 weight_;

public:
    RotCostFunction(MatX* ang_vel, const VecX& ang_vel_time,
        const VecX& state_time, const std::vector<MatX>& K_inv,
        const double start_t, const std::vector<GPSeHyper>& hyper,
        const double gyr_var);

    // Combined cost function for SO3 integration
    bool Evaluate(double const* const* parameters, double* residuals, double** jacobians) const;

    inline Mat3_6 JacobianRes(Vec3 rot_vec, Vec3 d_r) const;
};


class AccCostFunction: public ceres::CostFunction {
private:
    MatX* acc_;
    std::vector<MatX> K_acc_K_inv_;
    std::vector<MatX> K_gyr_int_K_inv_;
    VecX d_time_;
    Vec3 mean_acc_;
    Vec3 mean_dr_;
    int nb_data_;
    int nb_state_;
    Mat3 weight_;

public:
    AccCostFunction(
        MatX* acc,
        const VecX& acc_time,
        const VecX& state_time,
        const std::vector<MatX>& K_inv,
        const double start_t,
        const std::vector<GPSeHyper>& hyper,
        const double acc_var);
    
    

    // Combined cost function for SO3 integration
    bool Evaluate(double const* const* parameters, double* residuals, double** jacobians) const;
};





} // namespace preint
