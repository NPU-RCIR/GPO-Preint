/**
 * @file pre_opt_imu_factor.hpp
 * @author Zhixiang Wang
 * @version 0.1
 * @date 2025-10-30
 * 
 * @copyright Copyright (c) 2025
 * 
 */

#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/base/Matrix.h>
#include <gtsam/base/serialization.h>

#include <preopti/imu_pseudo_meas.hpp>

namespace preopt {

class PreOptIMUFactor: public gtsam::NoiseModelFactorN<gtsam::Pose3, gtsam::Vector3, gtsam::Pose3,
    gtsam::Vector3, gtsam::imuBias::ConstantBias, gtsam::imuBias::ConstantBias> {

private:

  typedef PreOptIMUFactor This;
  typedef gtsam::NoiseModelFactorN<gtsam::Pose3, gtsam::Vector3, gtsam::Pose3, gtsam::Vector3,
      gtsam::imuBias::ConstantBias, gtsam::imuBias::ConstantBias> Base;

  InterpPseuPreint _PIM_;

public:
  // Default constructor - only for serialization
  PreOptIMUFactor(){};

  // Main constructor
  PreOptIMUFactor(gtsam::Key pose_i, gtsam::Key vel_i, gtsam::Key pose_j, gtsam::Key vel_j,
                  gtsam::Key bias_i, gtsam::Key bias_j,
                  const InterpPseuPreint& pim) :
    Base(gtsam::noiseModel::Gaussian::Covariance(pim.combinedCov()), pose_i, vel_i, pose_j, vel_j, bias_i, bias_j), _PIM_(pim) {}

  // Virtual destructor
  ~PreOptIMUFactor() override {}

  // Clone function
  gtsam::NonlinearFactor::shared_ptr clone() const override {
    return boost::static_pointer_cast<gtsam::NonlinearFactor>(
        gtsam::NonlinearFactor::shared_ptr(new This(*this)));
  }

  // Error function calculation
  gtsam::Vector evaluateError(const gtsam::Pose3& pose_i,
                      const gtsam::Vector3& vel_i,
                      const gtsam::Pose3& pose_j,
                      const gtsam::Vector3& vel_j,
                      const gtsam::imuBias::ConstantBias& bias_i,
                      const gtsam::imuBias::ConstantBias& bias_j,
                      boost::optional<gtsam::Matrix&> H1 = boost::none,
                      boost::optional<gtsam::Matrix&> H2 = boost::none,
                      boost::optional<gtsam::Matrix&> H3 = boost::none,
                      boost::optional<gtsam::Matrix&> H4 = boost::none,
                      boost::optional<gtsam::Matrix&> H5 = boost::none,
                      boost::optional<gtsam::Matrix&> H6 = boost::none) const override;

  // Serialization function
private:
  friend class boost::serialization::access;
  template<class ARCHIVE>
  void serialize(ARCHIVE & ar, const unsigned int /*version*/) {
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Base);
    ar & BOOST_SERIALIZATION_NVP(_PIM_);
  }

public:
  GTSAM_MAKE_ALIGNED_OPERATOR_NEW

};

} // namespace preopt
