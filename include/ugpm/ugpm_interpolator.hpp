#pragma once

#include <ugpm/ugpm.hpp>
#include <ugpm/imu_preint.hpp>
#include <ugpm/ugpm_types.hpp>

namespace ugpm{

class UGPMInterpolator{

public:
    UGPMInterpolator(const ugpm::UGPMeasurements & ugpm_measure, const double timestamp, const double tau):
        timestamp_(timestamp), tau_(tau), ugpm_meas_(ugpm_measure), interpolate_preint_(ugpm_measure.ugpm_preint_ptr_->interpolate(timestamp)){
    }

    ~UGPMInterpolator() = default;
    
    const double timestamp_;
    const double tau_;
    const ugpm::UGPMeasurements ugpm_meas_;
    const ugpm::PreintMeas interpolate_preint_;

public:

    gtsam::Pose3 UGPMInterpolatorPose3(const gtsam::Pose3 &pose1, const gtsam::Vector3 &vel1, const imuBias::ConstantBias& bias_i, 
        gtsam::OptionalJacobian<6, 6> H1 = boost::none, gtsam::OptionalJacobian<6, 3> H2 = boost::none, OptionalJacobian<6, 6> H3 = boost::none) const;

    gtsam::Vector9 biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H = boost::none) const;

    /// update jacobian based on interpolated jacobians
    static void updatePoseJacobians(const gtsam::Matrix& Hpose,
        const gtsam::Matrix& Hint1, const gtsam::Matrix& Hint2, const gtsam::Matrix& Hint3,
        boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
        boost::optional<gtsam::Matrix&> H3 = boost::none);
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

};


} // namespace ugpm
