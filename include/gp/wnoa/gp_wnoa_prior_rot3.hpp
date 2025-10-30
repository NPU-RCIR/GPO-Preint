/**
 *  @file  gp_wnoa_prior_rot3.h
 *  @brief Rot3 GP WNOA prior, use W velocity representation (in Body frame)
 *  @author Zhixiang Wang, Xudong Li
 **/

#pragma once

#include <ostream>
#include <boost/lexical_cast.hpp>

#include <gtsam/geometry/concepts.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/base/Testable.h>
#include <gtsam/base/Lie.h>

#include <gp/utils/gp_utils.hpp>
#include <gp/utils/pose3_utils.hpp>


namespace gp {

// TODO: use 2xVector6 to replace 4xVector3
class GPWNOAPriorRot3: public gtsam::NoiseModelFactorN<gtsam::Rot3, gtsam::Vector3,  
                                                    gtsam::Rot3, gtsam::Vector3> {

private:
  double delta_t_;
  typedef GPWNOAPriorRot3 This;
  typedef gtsam::NoiseModelFactorN<gtsam::Rot3, gtsam::Vector3,  
                                gtsam::Rot3, gtsam::Vector3> Base;

public:

  GPWNOAPriorRot3() {}	

  // Qc_model is Eigen::DiagonalMatrix<double, 6>, prior on jerk
  // vel, omega, dvel, domega is expressed in Body frame. ex. w_b^bw dw_b^bw
  GPWNOAPriorRot3(
      gtsam::Key rotKey1, gtsam::Key omegaKey1,
      gtsam::Key rotKey2, gtsam::Key omegaKey2,
      double delta_t, const gtsam::SharedNoiseModel& Qc_model) :
    Base(gtsam::noiseModel::Gaussian::Covariance(calcQ<3>(getQc(Qc_model), delta_t)),
        rotKey1, omegaKey1, rotKey2, omegaKey2) {
    delta_t_ = delta_t;
    // std::cout << calcQ_WNOJ<6>(getQc(Qc_model), delta_t)<< std::endl;
  }

  virtual ~GPWNOAPriorRot3() {}



  virtual gtsam::NonlinearFactor::shared_ptr clone() const {
    return boost::static_pointer_cast<gtsam::NonlinearFactor>(
        gtsam::NonlinearFactor::shared_ptr(new This(*this))); }

  gtsam::Vector evaluateError(
      const gtsam::Rot3&  rot1, const gtsam::Vector3& omega1,
      const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none, 
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none) const;

  size_t size() const {
    return 4;
  }

  virtual bool equals(const gtsam::NonlinearFactor& expected, double tol=1e-9) const {
    const This *e =  dynamic_cast<const This*> (&expected);
    return e != NULL && Base::equals(*e, tol) && fabs(this->delta_t_ - e->delta_t_) < tol;
  }

  void print(const std::string& s="", const gtsam::KeyFormatter& keyFormatter = gtsam::DefaultKeyFormatter) const {
    std::cout << s << "Expansion Gaussian Process WNOA Factor Rot3 VW" << std::endl;
    Base::print("", keyFormatter);
  }

private:

  friend class boost::serialization::access;
  template<class ARCHIVE>
  void serialize(ARCHIVE & ar, const unsigned int version) {
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Base);
    ar & BOOST_SERIALIZATION_NVP(delta_t_);
  }

public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW

};

namespace rot3 {
  gtsam::Vector computeErrorJacobians(const double delta_t,
      const gtsam::Rot3& rot1, const gtsam::Vector3& omega1,
      const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none, 
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none);
} // namespace rot3

} // namespace gp



/// traits
namespace gtsam {
template<>
struct traits<gp::GPWNOAPriorRot3> : public Testable<gp::GPWNOAPriorRot3> {};
}