/**
 * @file gp_wnoa_interpolator_rot3.h
 * @brief Base and utils for Gaussian Process WNOA prior Interpolated measurement factor, SO(3). use W velocity representation (in Body frame)
 * @author Zhixiang Wang, Xudong Li
 */

#pragma once

#include <gtsam/geometry/Pose3.h>
#include <gtsam/base/Matrix.h>

#include <gp/utils/gp_utils.hpp>
#include <gp/utils/pose3_utils.hpp>


namespace gp {

/**
 * 4-way factor for Gaussian Process interpolator, SE(3) version
 * 6-DOF velocity is represented by 3-DOF translational and 3-DOF rotational velocities (in body frame).
 * interpolate pose and velocity given consecutive poses and velocities
 */
class GPWNOAInterpRot3 {

private:
  typedef GPWNOAInterpRot3 This;
  double delta_t_;		// t_{i+1} - t_i
  double tau_;			// tau - t_i. we use tau as time interval from t_i instead of from t_0 as in Barfoot papers
  double inter_bias_1_;
  double inter_bias_2_;
  gtsam::Matrix3 Qc_;
  gtsam::Matrix66 Lambda_;
  gtsam::Matrix66 Psi_;

public:
  using Ptr = std::shared_ptr<GPWNOAInterpRot3>;
  static Ptr MakeShared(const gtsam::SharedNoiseModel& Qc_model, double delta_t, double tau) {
    return std::make_shared<GPWNOAInterpRot3>(Qc_model, delta_t, tau);
  }

public:

  /// Default constructor: only for serialization
  GPWNOAInterpRot3() {}

  /**
   * Constructor
   * @param Qc noise model of Qc
   * @param delta_t the time between the two states
   * @param tau the time of interval status
   */
  GPWNOAInterpRot3(const gtsam::SharedNoiseModel& Qc_model, double delta_t, double tau) :
      delta_t_(delta_t), tau_(tau) {

    // Calcuate Lambda and Psi
    Qc_ = getQc(Qc_model);
    Lambda_ = calcLambda<3>(Qc_, delta_t_, tau_);
    Psi_ = calcPsi<3>(Qc_, delta_t_, tau_);
    inter_bias_1_ = (delta_t_ - tau_)/delta_t_;
    inter_bias_2_ = tau_/delta_t_;
  }

  /** Virtual destructor */
  virtual ~GPWNOAInterpRot3() {}


  /// interpolate rot3 with Jacobians
  gtsam::Rot3 interpolateRot3(
      const gtsam::Rot3& rot1, const gtsam::Vector3& omega1,
      const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
      gtsam::OptionalJacobian<3, 3> H1 = boost::none, gtsam::OptionalJacobian<3, 3> H2 = boost::none, 
      gtsam::OptionalJacobian<3, 3> H3 = boost::none, gtsam::OptionalJacobian<3, 3> H4 = boost::none) const;

  /// interpolate omega with Jacobians
  gtsam::Vector3 interpolateOmega(
    const gtsam::Rot3& rot1, const gtsam::Vector3& omega1,
    const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
    gtsam::OptionalJacobian<3, 3> H1 = boost::none, gtsam::OptionalJacobian<3, 3> H2 = boost::none, 
    gtsam::OptionalJacobian<3, 3> H3 = boost::none, gtsam::OptionalJacobian<3, 3> H4 = boost::none) const;

  /// update jacobian based on interpolated jacobians
  static void updateRotJacobians(const gtsam::Matrix& Hrot,
      const gtsam::Matrix& Hint1, const gtsam::Matrix& Hint2, 
      const gtsam::Matrix& Hint3, const gtsam::Matrix& Hint4,
      boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2, 
      boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4) {
    if (H1) *H1 = Hrot * Hint1;
    if (H2) *H2 = Hrot * Hint2;
    if (H3) *H3 = Hrot * Hint3;
    if (H4) *H4 = Hrot * Hint4;
  }

  /** equals specialized to this factor */
  virtual bool equals(const This& expected, double tol=1e-9) const {
    return fabs(this->delta_t_ - expected.delta_t_) < tol &&
        fabs(this->tau_ - expected.tau_) < tol &&
        gtsam::equal_with_abs_tol(this->Qc_, expected.Qc_, tol) &&
        gtsam::equal_with_abs_tol(this->Lambda_, expected.Lambda_, tol) &&
        gtsam::equal_with_abs_tol(this->Psi_, expected.Psi_, tol);
  }

  /** print contents */
  void print(const std::string& s="") const {
    std::cout << s << "GPWNOAInterpRot3" << std::endl;
    std::cout << "delta_t = " << delta_t_ << ", tau = " << tau_ << std::endl;
    //std::cout << "Qc = " << Qc_ << std::endl;
  }


private:

  /** Serialization function */
  friend class boost::serialization::access;
  template<class ARCHIVE>
  void serialize(ARCHIVE & ar, const unsigned int version) {
    ar & BOOST_SERIALIZATION_NVP(delta_t_);
    ar & BOOST_SERIALIZATION_NVP(tau_);
    using namespace boost::serialization;
    ar & make_nvp("Qc", make_array(Qc_.data(), Qc_.size()));
    ar & make_nvp("Lambda", make_array(Lambda_.data(), Lambda_.size()));
    ar & make_nvp("Psi", make_array(Psi_.data(), Psi_.size()));
  }
};

} // namespace gp


/// traits
namespace gtsam {
template<>
struct traits<gp::GPWNOAInterpRot3> : public Testable<
    gp::GPWNOAInterpRot3> {};
}
