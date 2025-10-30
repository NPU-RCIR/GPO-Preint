/**
 * @file pre_opt_interp_pose3.hpp
 * @author Zhixiang Wang
 * @version 0.1
 * @date 2025-10-30
 * 
 * @copyright Copyright (c) 2025
 * 
 */

#pragma once

#include <memory>
#include <preopti/imu_pseudo_meas.hpp>

namespace preopt {

class PreOptInterpolator {

private:
    /* data */
    InterpPseuPreint interp_pseu_preint_;
    double delta_t_;
    double tau_;
    // double tsp_;

public:
    PreOptInterpolator(const InterpPseuPreint& interp_pseu_preint, double delta_t, double tau) : 
                        interp_pseu_preint_(interp_pseu_preint), delta_t_(delta_t), tau_(tau) {};
    PreOptInterpolator(double tsp, const ImuPseuMeas& imu_pseu_meas) : 
                        interp_pseu_preint_(imu_pseu_meas.interpPseuMeas(tsp)), 
                        delta_t_(imu_pseu_meas.deltaTij()), tau_(interp_pseu_preint_.deltaTij()) {};
    ~PreOptInterpolator() = default;

    gtsam::Pose3 interpolatedPose3(const gtsam::Pose3 &pose1, const gtsam::Vector3 &vel1, const gtsam::imuBias::ConstantBias& bias_i, 
        gtsam::OptionalJacobian<6, 6> H1 = boost::none, gtsam::OptionalJacobian<6, 3> H2 = boost::none, gtsam::OptionalJacobian<6, 6> H3 = boost::none) const;

    // gtsam::Vector9 biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H = boost::none) const;

    void CholeskyDecomposition(const gtsam::Matrix26& Jp, const gtsam::Matrix23 Jv, const gtsam::Matrix26& Jb, gtsam::Matrix22& U) const;

    double weight() const { return 100 * (1.0 - 0.5*((tau_ * tau_) / (delta_t_ * delta_t_))); }

    /// update jacobian based on interpolated jacobians
    static void updatePoseJacobians(const gtsam::Matrix& Hpose,
        const gtsam::Matrix& Hint1, const gtsam::Matrix& Hint2, const gtsam::Matrix& Hint3,
        boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
        boost::optional<gtsam::Matrix&> H3 = boost::none);

public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};


} // namespace preopt