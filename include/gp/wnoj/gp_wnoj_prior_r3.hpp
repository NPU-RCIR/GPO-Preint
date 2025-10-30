/**
 *  @file  gp_wnoj_prior_pose3vw.h
 *  @brief Pose3 GP WNOJ prior, use V/W velocity representation (in Body frame)
 *  @author Xudong Li, Zhixiang Wang
 **/

#pragma once

#include <ostream>
#include <boost/lexical_cast.hpp>

#include <gtsam/geometry/concepts.h>
#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/base/Testable.h>
#include <gtsam/base/Matrix.h>
#include <gp/utils/gp_utils.hpp>


namespace gp {

// TODO: use 2xVector6 to replace 4xVector3
class GPWNOJPriorR3: public gtsam::NoiseModelFactorN<gtsam::Vector3, gtsam::Vector3, gtsam::Vector3,  
                                                     gtsam::Vector3, gtsam::Vector3, gtsam::Vector3> {

private:
  double delta_t_;
  typedef GPWNOJPriorR3 This;
  typedef gtsam::NoiseModelFactorN<gtsam::Vector3, gtsam::Vector3, gtsam::Vector3,  
                                gtsam::Vector3, gtsam::Vector3, gtsam::Vector3> Base;

public:

  GPWNOJPriorR3() {}	

  // Qc_model is Eigen::DiagonalMatrix<double, 6>, prior on jerk
  // vel, omega, dvel, domega is expressed in Body frame. ex. w_b^bw dw_b^bw
  GPWNOJPriorR3(
      gtsam::Key rKey1, gtsam::Key velKey1, gtsam::Key dvelKey1,
      gtsam::Key rKey2, gtsam::Key velKey2, gtsam::Key dvelKey2,
      double delta_t, const gtsam::SharedNoiseModel& Qc_model) :
    Base(gtsam::noiseModel::Gaussian::Covariance(calcQ_WNOJ<3>(getQc(Qc_model), delta_t)),
        rKey1, velKey1, dvelKey1, rKey2, velKey2, dvelKey2) {
    delta_t_ = delta_t;
    // std::cout << calcQ_WNOJ<6>(getQc(Qc_model), delta_t)<< std::endl;
  }

  virtual ~GPWNOJPriorR3() {}



  virtual gtsam::NonlinearFactor::shared_ptr clone() const {
    return boost::static_pointer_cast<gtsam::NonlinearFactor>(
        gtsam::NonlinearFactor::shared_ptr(new This(*this))); }

  gtsam::Vector evaluateError(
      const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
      const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none, 
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none, 
      boost::optional<gtsam::Matrix&> H5 = boost::none, boost::optional<gtsam::Matrix&> H6 = boost::none) const;

  

  size_t size() const {
    return 6;
  }

  virtual bool equals(const gtsam::NonlinearFactor& expected, double tol=1e-9) const {
    const This *e =  dynamic_cast<const This*> (&expected);
    return e != NULL && Base::equals(*e, tol) && fabs(this->delta_t_ - e->delta_t_) < tol;
  }

  void print(const std::string& s="", const gtsam::KeyFormatter& keyFormatter = gtsam::DefaultKeyFormatter) const {
    std::cout << s << "Expansion Gaussian Process WNOJ Factor Pose3 VW" << std::endl;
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

namespace r3{
  gtsam::Vector computeErrorJacobians(const double delta_t,
      const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
      const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none, 
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none, 
      boost::optional<gtsam::Matrix&> H5 = boost::none, boost::optional<gtsam::Matrix&> H6 = boost::none);
}

} // namespace gp



/// traits
namespace gtsam {
template<>
struct traits<gp::GPWNOJPriorR3> : public Testable<gp::GPWNOJPriorR3> {};
}