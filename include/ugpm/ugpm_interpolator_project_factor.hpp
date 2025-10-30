#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/geometry/SimpleCamera.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/geometry/Point3.h>
#include <gtsam/navigation/ImuBias.h>

#include <ugpm/ugpm_interpolator.hpp>

namespace ugpm {

template <class CALIBRATION = gtsam::Cal3_S2>
class UGPMInterpolatedProjectionFactorPose3VW: public gtsam::NoiseModelFactorN<gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias, gtsam::Point3> {

protected:
  // interpolater
  UGPMInterpolator UGPMbase_;

  // Keep a copy of measurement and calibration for I/O
  gtsam::Point2 measured_;	                        ///< 2D measurement
  boost::shared_ptr<CALIBRATION> K_;        ///< shared pointer to calibration object
  boost::optional<gtsam::Pose3> body_P_sensor_;    ///< The pose of the sensor in the body frame, T_bc

  // verbosity handling for Cheirality Exceptions
  bool throwCheirality_;    ///< If true, rethrows Cheirality exceptions (default: false)
  bool verboseCheirality_;  ///< If true, prints text for Cheirality exceptions (default: false)

  // typedefs
  typedef UGPMInterpolatedProjectionFactorPose3VW<CALIBRATION> This;
  typedef gtsam::NoiseModelFactorN<gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias, gtsam::Point3> Base;
  typedef UGPMInterpolator UGPMBaseVW;

public:


  /// shorthand for a smart pointer to a factor
  typedef boost::shared_ptr<This> shared_ptr;

  /// Default constructor: do nothing
  UGPMInterpolatedProjectionFactorPose3VW() {}

  /**
   * Constructor
   * @param measured is the 2 dimensional location of point in image (the measurement)
   * @param meas_model is the standard deviation
   * @param pointKey is the index of the landmark
   * @param K shared pointer to the constant calibration
   */
  UGPMInterpolatedProjectionFactorPose3VW(const gtsam::Point2& measured, 
      const gtsam::SharedNoiseModel& cam_model, const ugpm::UGPMeasurements & ugpm_measure,
      gtsam::Key poseKey1, gtsam::Key velKey1, gtsam::Key biasKey, gtsam::Key pointKey,
      double timestamp, double tau, const boost::shared_ptr<CALIBRATION>& K,
      boost::optional<gtsam::Pose3> body_P_sensor = boost::none,
      bool throwCheirality = false, bool verboseCheirality = false) :

        Base(cam_model, poseKey1, velKey1, biasKey, pointKey),
        UGPMbase_(ugpm_measure, timestamp, tau), measured_(measured), K_(K),
        body_P_sensor_(body_P_sensor), throwCheirality_(throwCheirality),
        verboseCheirality_(verboseCheirality){}

  /** Virtual destructor */
  virtual ~UGPMInterpolatedProjectionFactorPose3VW() {}


  /// Evaluate error h(x)-z and optionally derivatives
  gtsam::Vector evaluateError(const gtsam::Pose3& pose1, const gtsam::Vector3& v1, const gtsam::imuBias::ConstantBias &b1, const gtsam::Point3& point,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none) const {

    using namespace gtsam;

    // interpolate pose
    Matrix Hint1, Hint2, Hint3, Hint4;
    Pose3 pose;
    if (H1 || H2 || H3)
      pose = UGPMbase_.UGPMInterpolatorPose3(pose1, v1, b1, Hint1, Hint2, Hint3);
    else
      pose = UGPMbase_.UGPMInterpolatorPose3(pose1, v1, b1);

    // jacobian of pose
    Matrix Hpose;

    try {
      if (body_P_sensor_) {
        // LOG(INFO)<<"body_P_sensor_"<<body_P_sensor_.value();
        // LOG(INFO)<<"T_W_B"<<pose;
        // LOG(INFO)<<"T_W_C"<<pose.compose(*body_P_sensor_);
        // assert(false);
        if (H1 || H2 || H3 || H4) {
          Matrix H0;
          PinholeCamera<CALIBRATION> camera(pose.compose(*body_P_sensor_, H0), *K_);
          Point2 reprojectionError(camera.project(point, Hpose, H4) - measured_);
          Hpose = Hpose * H0;//2x6
          UGPMBaseVW::updatePoseJacobians(Hpose, Hint1, Hint2, Hint3, H1, H2, H3);
          double weight = reprojectionError.norm() < 30.0 ? 1.0 : 0.0;
          if(H1) *H1 *= weight;
          if(H2) *H2 *= weight;
          if(H3) *H3 *= weight;
          if(H4) *H4 *= weight;
          return reprojectionError * weight;
        } else {
          PinholeCamera<CALIBRATION> camera(pose.compose(*body_P_sensor_), *K_);
          Point2 reprojectionError(camera.project(point, Hpose, H4) - measured_);
          double weight = reprojectionError.norm() < 30.0 ? 1.0 : 0.0;
          return reprojectionError * weight;
        }
      } else {
        // LOG(INFO)<<"body_P_sensor_ w "<<body_P_sensor_.value();
        // assert(false);
        if (H1 || H2 || H3 || H4) {
          PinholeCamera<CALIBRATION> camera(pose, *K_);
          Point2 reprojectionError(camera.project(point, Hpose, H4) - measured_);
          UGPMBaseVW::updatePoseJacobians(Hpose, Hint1, Hint2, Hint3, H1, H2, H3);
          double weight = reprojectionError.norm() < 30.0 ? 1.0 : 0.0;
          if(H1) *H1 *= weight;
          if(H2) *H2 *= weight;
          if(H3) *H3 *= weight;
          if(H4) *H4 *= weight;
          return reprojectionError * weight;
        } else {
          PinholeCamera<CALIBRATION> camera(pose, *K_);
          Point2 reprojectionError(camera.project(point, Hpose, H4) - measured_);
          double weight = reprojectionError.norm() < 30.0 ? 1.0 : 0.0;
          return reprojectionError * weight;
        }
      }

    } catch( CheiralityException& e) {
      // catch CheiralityException
      if (H1) *H1 = Matrix::Zero(2,6);
      if (H2) *H2 = Matrix::Zero(2,3);
      if (H3) *H3 = Matrix::Zero(2,6);
      if (H4) *H4 = Matrix::Zero(2,3);
      if (verboseCheirality_)
        std::cout << e.what() << ": Landmark "<< DefaultKeyFormatter(this->key2()) <<
            " moved behind camera " << DefaultKeyFormatter(this->key1()) << std::endl;
      if (throwCheirality_)
        throw e;
    }

    // no throw case
    return Vector::Zero(2);
  }

  /** return the measurement */
  const gtsam::Point2& measured() const {
    return measured_;
  }

  /** return the calibration object */
  inline const boost::shared_ptr<CALIBRATION> calibration() const {
    return K_;
  }


  /**
   * Testables
   */

  /// @return a deep copy of this factor
  virtual gtsam::NonlinearFactor::shared_ptr clone() const {
    return boost::static_pointer_cast<gtsam::NonlinearFactor>(
        gtsam::NonlinearFactor::shared_ptr(new This(*this))); }

  /**
   * print
   * @param s optional string naming the factor
   * @param keyFormatter optional formatter useful for printing Symbols
   */
  void print(const std::string& s = "", const gtsam::KeyFormatter& keyFormatter = gtsam::DefaultKeyFormatter) const {
    std::cout << s << "UGPMInterpolatedProjectionFactorVW, z = "; 
    traits<Point2>::Print(measured_);
    Base::print("", keyFormatter);
  }

  /// equals
  virtual bool equals(const gtsam::NonlinearFactor& p, double tol = 1e-9) const {
    const This *e = dynamic_cast<const This*>(&p);
    return e && Base::equals(p, tol)
        && traits<Point2>::Equals(this->measured_, e->measured_, tol)
        && this->K_->equals(*e->K_, tol)
        && this->throwCheirality_ == e->throwCheirality_
        && this->verboseCheirality_ == e->verboseCheirality_;
  }


private:
  /// Serialization function
  friend class boost::serialization::access;
  template<class ARCHIVE>
  void serialize(ARCHIVE & ar, const unsigned int version) {
    ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Base);
    ar & BOOST_SERIALIZATION_NVP(UGPMbase_);
    ar & BOOST_SERIALIZATION_NVP(measured_);
    ar & BOOST_SERIALIZATION_NVP(K_);
    ar & BOOST_SERIALIZATION_NVP(throwCheirality_);
    ar & BOOST_SERIALIZATION_NVP(verboseCheirality_);
  }

public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};


template <class CALIBRATION = gtsam::Cal3_S2>
gtsam::Vector reprojectError(const gtsam::Pose3& pose, const gtsam::Point3& point, const gtsam::Point2& measured, const boost::shared_ptr<CALIBRATION>& K) {

  gtsam::PinholeCamera<CALIBRATION> camera(pose, *K);
  gtsam::Point2 reprojectionError(camera.project(point) - measured);
  return reprojectionError;
}
    
}  // namespace ugpm

// namespace gtsam {
// template<class CALIBRATION>
// struct traits<ugpm::UGPMInterpolatedProjectionFactorPose3VW<CALIBRATION> > :
//     public Testable<ugpm::UGPMInterpolatedProjectionFactorPose3VW<CALIBRATION> > {};
// } // namespace gtsam
