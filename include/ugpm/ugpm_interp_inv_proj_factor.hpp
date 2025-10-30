#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gtsam/geometry/SimpleCamera.h>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/geometry/Point3.h>
#include <gtsam/navigation/ImuBias.h>

#include <ugpm/ugpm_interpolator.hpp>

namespace ugpm {

template <class CALIBRATION = gtsam::Cal3_S2>
class UGPMInterpInvProjFactor: public gtsam::NoiseModelFactorN<
                                    gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias, 
                                    gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias,
                                    double> {
protected:
  // interpolater
  UGPMInterpolator UGPMbasei_;
  UGPMInterpolator UGPMbasej_;
  // Keep a copy of measurement and calibration for I/O
  double sqrt_weight_;
  gtsam::Point2 host_measured_;	                        ///< 2D measurement
  gtsam::Point2 target_measured_;
  boost::shared_ptr<CALIBRATION> K_;        ///< shared pointer to calibration object
  boost::optional<gtsam::Pose3> body_P_sensor_;    ///< The pose of the sensor in the body frame, T_bc

  // verbosity handling for Cheirality Exceptions
  bool throwCheirality_;    ///< If true, rethrows Cheirality exceptions (default: false)
  bool verboseCheirality_;  ///< If true, prints text for Cheirality exceptions (default: false)

  // typedefs
  typedef UGPMInterpInvProjFactor<CALIBRATION> This;
  typedef gtsam::NoiseModelFactorN<gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias, 
                                  gtsam::Pose3, gtsam::Vector3, gtsam::imuBias::ConstantBias,
                                  double> Base;
  typedef UGPMInterpolator UGPMBaseVW;

public:


  /// shorthand for a smart pointer to a factor
  typedef boost::shared_ptr<This> shared_ptr;

  /// Default constructor: do nothing
  UGPMInterpInvProjFactor() {}

  /**
   * Constructor
   * @param measured is the 2 dimensional location of point in image (the measurement)
   * @param meas_model is the standard deviation
   * @param pointKey is the index of the landmark
   * @param K shared pointer to the constant calibration
   */
  UGPMInterpInvProjFactor(const gtsam::SharedNoiseModel& cam_model, 
      gtsam::Key poseKeyi, gtsam::Key velKeyi, gtsam::Key biasKeyi,
      gtsam::Key poseKeyj, gtsam::Key velKeyj, gtsam::Key biasKeyj, gtsam::Key rhoKey,
      const ugpm::UGPMeasurements & ugpm_measurei, double timestampi, double taui, 
      const ugpm::UGPMeasurements & ugpm_measurej, double timestampj, double tauj, 
      const gtsam::Point2& host_measured, const gtsam::Point2& target_measured, double weight,
      const boost::shared_ptr<CALIBRATION>& K, boost::optional<gtsam::Pose3> body_P_sensor = boost::none,
      bool throwCheirality = true, bool verboseCheirality = false) :
        Base(cam_model, poseKeyi, velKeyi, biasKeyi, poseKeyj, velKeyj, biasKeyj, rhoKey),
        UGPMbasei_(ugpm_measurei, timestampi, taui), UGPMbasej_(ugpm_measurej, timestampj, tauj),
        host_measured_(host_measured), target_measured_(target_measured), sqrt_weight_(sqrt(std::abs(weight))),
        K_(K), body_P_sensor_(body_P_sensor), throwCheirality_(throwCheirality),
        verboseCheirality_(verboseCheirality){}

  /** Virtual destructor */
  virtual ~UGPMInterpInvProjFactor() {}


  /// Evaluate error h(x)-z and optionally derivatives
  gtsam::Vector evaluateError(const gtsam::Pose3& posei, const gtsam::Vector3& vi, const gtsam::imuBias::ConstantBias &bi, 
      const gtsam::Pose3& posej, const gtsam::Vector3& vj, const gtsam::imuBias::ConstantBias &bj, const double& rho,
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none,
      boost::optional<gtsam::Matrix&> H5 = boost::none, boost::optional<gtsam::Matrix&> H6 = boost::none,
      boost::optional<gtsam::Matrix&> H7 = boost::none) const {

    using namespace gtsam;

    // interpolate pose
    Matrix Hint1, Hint2, Hint3, Hint4, Hint5, Hint6;
    Pose3 posei_interp, posej_interp;
    if (H1 || H2 || H3 || H4 || H5 || H6) {
      posei_interp = UGPMbasei_.UGPMInterpolatorPose3(posei, vi, bi, Hint1, Hint2, Hint3);
      posej_interp = UGPMbasej_.UGPMInterpolatorPose3(posej, vj, bj, Hint4, Hint5, Hint6);
    }
    else{
      posei_interp = UGPMbasei_.UGPMInterpolatorPose3(posei, vi, bi);
      posej_interp = UGPMbasej_.UGPMInterpolatorPose3(posej, vj, bj);
    }

    try {
      if (body_P_sensor_) {
        gtsam::Pose3 Tji_cam = (*body_P_sensor_).inverse() * posej_interp.inverse() * posei_interp * (*body_P_sensor_);
        const gtsam::Vector3 t_ji = Tji_cam.translation();
        const gtsam::Matrix3 R_ji = Tji_cam.rotation().matrix();
        const double fx = K_->fx(), fy = K_->fy(), cx = K_->px(), cy = K_->py();

        const gtsam::Vector3 XYZ1 = (gtsam::Vector3() << (host_measured_(0) - cx) / fx, (host_measured_(1) - cy) / fy, 1.0).finished();
        const gtsam::Vector3 XYZ = R_ji * XYZ1 + t_ji * rho;
        const double d = (std::abs(XYZ(2)) >= 0.002) ? 1.0 / XYZ(2) : 0.0;
        const double d2 = d * d;

        double xyz_z = XYZ(2);
        if(xyz_z <= 0.0) {
          xyz_z = 1e-4;
        }
        const gtsam::Vector2 rep_pixel = (gtsam::Vector2() << fx * (XYZ(0) / xyz_z) + cx, fy * (XYZ(1) / xyz_z) + cy).finished();
        gtsam::Vector2 reprojectionError = rep_pixel - target_measured_;

        // const bool in_bounds = (reprojectionError.norm() < 128) && (XYZ(2) > 0.2) &&
        // (rep_pixel(0) > -64) && (rep_pixel(1) > -64) && (rep_pixel(0) < 2*K_->px() + 64) && (rep_pixel(1) < 2*K_->py() + 64);
        // const double mask = in_bounds ? 1.0 : 0.0;
        const double mask = 1.0;

        const double applying_weight = sqrt_weight_ * mask;

        reprojectionError = reprojectionError * applying_weight;
        
        if (H1 || H2 || H3 || H4 || H5 || H6 || H7) {
          if(H7) {
            *H7 = applying_weight * (gtsam::Vector2() << fx * (t_ji(0) * d - t_ji(2) * (XYZ(0) * d2)) , fy * (t_ji(1) * d - t_ji(2) * (XYZ(1) * d2)) ).finished();
          }
          const gtsam::Matrix6 adjoint_Tbc = (*body_P_sensor_).inverse().AdjointMap();
          if(H1 || H2 || H3) {
            gtsam::Matrix26 Hr_posei = (Matrix26() 
                        << ((-R_ji(0,1)+R_ji(0,2)*XYZ1(1)) * d + (R_ji(2,1)-R_ji(2,2)*XYZ1(1)) * XYZ(0)*d2), 
                           ((R_ji(0,0)-R_ji(0,2)*XYZ1(0)) * d + (-R_ji(2,0)+R_ji(2,2)*XYZ1(0)) * XYZ(0)*d2),
                           ((-R_ji(0,0)*XYZ1(1) + R_ji(0,1)*XYZ1(0)) * d + (R_ji(2,0) * XYZ1(1) - R_ji(2,1) * XYZ1(0)) * XYZ(0)* d2),
                           (rho * R_ji(0,0) *d - rho *R_ji(2,0) * XYZ(0)*d2),
                           (rho * R_ji(0,1) *d - rho *R_ji(2,1) * XYZ(0)*d2),
                           (rho * R_ji(0,2) *d - rho *R_ji(2,2) * XYZ(0)*d2),
                           ((-R_ji(1,1)+R_ji(1,2)*XYZ1(1)) * d + (R_ji(2,1)-R_ji(2,2)*XYZ1(1)) * XYZ(1)*d2), 
                           ((R_ji(1,0)-R_ji(1,2)*XYZ1(0)) * d + (-R_ji(2,0)+R_ji(2,2)*XYZ1(0)) * XYZ(1)*d2),
                           ((-R_ji(1,0)*XYZ1(1) + R_ji(1,1)*XYZ1(0)) * d + (R_ji(2,0) * XYZ1(1) - R_ji(2,1) * XYZ1(0)) * XYZ(1)* d2),
                           (rho * R_ji(1,0) *d - rho *R_ji(2,0) * XYZ(1)*d2),
                           (rho * R_ji(1,1) *d - rho *R_ji(2,1) * XYZ(1)*d2),
                           (rho * R_ji(1,2) *d - rho *R_ji(2,2) * XYZ(1)*d2)
                        ).finished();
            Hr_posei.block<1,6>(0,0).noalias() = Hr_posei.block<1,6>(0,0) * fx;
            Hr_posei.block<1,6>(1,0).noalias() = Hr_posei.block<1,6>(1,0) * fy;
            Hr_posei = Hr_posei * adjoint_Tbc * applying_weight;
            if(H1)  *H1 = Hr_posei * Hint1;
            if(H2)  *H2 = Hr_posei * Hint2 * 0.0;
            if(H3)  *H3 = Hr_posei * Hint3 * 0.0;
            // if(H3)  *H3 = Hr_posei * Hint3;
          }


          if(H4 || H5 || H6) {
            gtsam::Matrix26 Hr_posej = (Matrix26() 
                        << XYZ(0)*XYZ(1)*d2, -1-XYZ(0)*XYZ(0)*d2, XYZ(1)*d, -rho*d, 0, rho*XYZ(0)*d2,
                           1+XYZ(1)*XYZ(1)*d2, -XYZ(0)*XYZ(1)*d2, -XYZ(0)*d, 0, -rho*d, rho*XYZ(1)*d2
                        ).finished();
            Hr_posej.block<1,6>(0,0).noalias() = Hr_posej.block<1,6>(0,0) * fx;
            Hr_posej.block<1,6>(1,0).noalias() = Hr_posej.block<1,6>(1,0) * fy;
            Hr_posej = Hr_posej * adjoint_Tbc * applying_weight;
            if(H4)  *H4 = Hr_posej * Hint4;
            if(H5)  *H5 = Hr_posej * Hint5 * 0.0;
            if(H6)  *H6 = Hr_posej * Hint6 * 0.0;
            // if(H6)  *H6 = Hr_posej * Hint6;
          }
        }
        return reprojectionError;
      } else {
        gtsam::Pose3 Tji_cam = posej_interp.inverse() * posei_interp;
        const gtsam::Vector3 t_ji = Tji_cam.translation();
        const gtsam::Matrix3 R_ji = Tji_cam.rotation().matrix();
        const double fx = K_->fx(), fy = K_->fy(), cx = K_->px(), cy = K_->py();

        const gtsam::Vector3 XYZ1 = (gtsam::Vector3() << (host_measured_(0) - cx) / fx, (host_measured_(1) - cy) / fy, 1.0).finished();
        const gtsam::Vector3 XYZ = R_ji * XYZ1 + t_ji * rho;
        const double d = (std::abs(XYZ(2)) >= 0.002) ? 1.0 / XYZ(2) : 0.0;
        const double d2 = d * d;

        double xyz_z = XYZ(2);
        if(xyz_z <= 0.0) {
          xyz_z = 1e-4;
        }
        const gtsam::Vector2 rep_pixel = (gtsam::Vector2() << fx * (XYZ(0) / xyz_z) + cx, fy * (XYZ(1) / xyz_z) + cy).finished();
        gtsam::Vector2 reprojectionError = rep_pixel - target_measured_;

        // const bool in_bounds = (reprojectionError.norm() < 128) && (XYZ(2) > 0.2) &&
        // (rep_pixel(0) > -64) && (rep_pixel(1) > -64) && (rep_pixel(0) < 2*K_->px() + 64) && (rep_pixel(1) < 2*K_->py() + 64);
        // const double mask = in_bounds ? 1.0 : 0.0;
        const double mask = 1.0;

        const double applying_weight = sqrt_weight_ * mask;

        reprojectionError = reprojectionError * applying_weight;
        
        if (H1 || H2 || H3 || H4 || H5 || H6 || H7) {
          if(H7) {
            *H7 = applying_weight * (gtsam::Vector2() << fx * (t_ji(0) * d - t_ji(2) * (XYZ(0) * d2)) , fy * (t_ji(1) * d - t_ji(2) * (XYZ(1) * d2)) ).finished();
          }
          if(H1 || H2 || H3) {
            gtsam::Matrix26 Hr_posei = (Matrix26() 
                        << ((-R_ji(0,1)+R_ji(0,2)*XYZ1(1)) * d + (R_ji(2,1)-R_ji(2,2)*XYZ1(1)) * XYZ(0)*d2), 
                           ((R_ji(0,0)-R_ji(0,2)*XYZ1(0)) * d + (-R_ji(2,0)+R_ji(2,2)*XYZ1(0)) * XYZ(0)*d2),
                           ((-R_ji(0,0)*XYZ1(1) + R_ji(0,1)*XYZ1(0)) * d + (R_ji(2,0) * XYZ1(1) - R_ji(2,1) * XYZ1(0)) * XYZ(0)* d2),
                           (rho * R_ji(0,0) *d - rho *R_ji(2,0) * XYZ(0)*d2),
                           (rho * R_ji(0,1) *d - rho *R_ji(2,1) * XYZ(0)*d2),
                           (rho * R_ji(0,2) *d - rho *R_ji(2,2) * XYZ(0)*d2),
                           ((-R_ji(1,1)+R_ji(1,2)*XYZ1(1)) * d + (R_ji(2,1)-R_ji(2,2)*XYZ1(1)) * XYZ(1)*d2), 
                           ((R_ji(1,0)-R_ji(1,2)*XYZ1(0)) * d + (-R_ji(2,0)+R_ji(2,2)*XYZ1(0)) * XYZ(1)*d2),
                           ((-R_ji(1,0)*XYZ1(1) + R_ji(1,1)*XYZ1(0)) * d + (R_ji(2,0) * XYZ1(1) - R_ji(2,1) * XYZ1(0)) * XYZ(1)* d2),
                           (rho * R_ji(1,0) *d - rho *R_ji(2,0) * XYZ(1)*d2),
                           (rho * R_ji(1,1) *d - rho *R_ji(2,1) * XYZ(1)*d2),
                           (rho * R_ji(1,2) *d - rho *R_ji(2,2) * XYZ(1)*d2)
                        ).finished();
            Hr_posei.block<1,6>(0,0).noalias() = Hr_posei.block<1,6>(0,0) * fx;
            Hr_posei.block<1,6>(1,0).noalias() = Hr_posei.block<1,6>(1,0) * fy;
            Hr_posei = Hr_posei * applying_weight;
            if(H1)  *H1 = Hr_posei * Hint1;
            if(H2)  *H2 = Hr_posei * Hint2 * 0.0;
            if(H3)  *H3 = Hr_posei * Hint3 * 0.0;
            // if(H3)  *H3 = Hr_posei * Hint3;
          }


          if(H4 || H5 || H6) {
            gtsam::Matrix26 Hr_posej = (Matrix26() 
                        << XYZ(0)*XYZ(1)*d2, -1-XYZ(0)*XYZ(0)*d2, XYZ(1)*d, -rho*d, 0, rho*XYZ(0)*d2,
                           1+XYZ(1)*XYZ(1)*d2, -XYZ(0)*XYZ(1)*d2, -XYZ(0)*d, 0, -rho*d, rho*XYZ(1)*d2
                        ).finished();
            Hr_posej.block<1,6>(0,0).noalias() = Hr_posej.block<1,6>(0,0) * fx;
            Hr_posej.block<1,6>(1,0).noalias() = Hr_posej.block<1,6>(1,0) * fy;
            Hr_posej = Hr_posej * applying_weight;
            if(H4)  *H4 = Hr_posej * Hint4;
            if(H5)  *H5 = Hr_posej * Hint5 * 0.0;
            if(H6)  *H6 = Hr_posej * Hint6 * 0.0;
            // if(H6)  *H6 = Hr_posej * Hint6;
          }
        }
        return reprojectionError;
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
    return Vector::Ones(2) * 2.0 * K_->fx();
  
  }

/** return the measurement */
const gtsam::Point2& measured() const {
  return target_measured_;
}

/** return the calibration object */
inline const boost::shared_ptr<CALIBRATION> calibration() const {
  return K_;
}

void setWeight(double weight) {
  sqrt_weight_ = sqrt(std::abs(weight));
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
  std::cout << s << "UGPMInterpInvProjFactor, z = "; 
  traits<Point2>::Print(target_measured_);
  traits<Point2>::Print(host_measured_);
  Base::print("", keyFormatter);
}

/// equals
virtual bool equals(const gtsam::NonlinearFactor& p, double tol = 1e-9) const {
  const This *e = dynamic_cast<const This*>(&p);
  return e && Base::equals(p, tol)
      && traits<Point2>::Equals(this->target_measured_, e->target_measured_, tol)
      && traits<Point2>::Equals(this->host_measured_, e->host_measured_, tol)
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
    ar & BOOST_SERIALIZATION_NVP(UGPMbasei_);
    ar & BOOST_SERIALIZATION_NVP(UGPMbasej_);
    ar & BOOST_SERIALIZATION_NVP(target_measured_);
    ar & BOOST_SERIALIZATION_NVP(host_measured_);
    ar & BOOST_SERIALIZATION_NVP(K_);
    ar & BOOST_SERIALIZATION_NVP(throwCheirality_);
    ar & BOOST_SERIALIZATION_NVP(verboseCheirality_);
  }

public:
  EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};


// template <class CALIBRATION = gtsam::Cal3_S2>
// gtsam::Vector reprojectError(const gtsam::Pose3& pose, const gtsam::Point3& point, const gtsam::Point2& measured, const boost::shared_ptr<CALIBRATION>& K) {

//   gtsam::PinholeCamera<CALIBRATION> camera(pose, *K);
//   gtsam::Point2 reprojectionError(camera.project(point) - measured);
//   return reprojectionError;
// }
    
}  // namespace ugpm

// namespace gtsam {
// template<class CALIBRATION>
// struct traits<ugpm::UGPMInterpolatedProjectionFactorPose3VW<CALIBRATION> > :
//     public Testable<ugpm::UGPMInterpolatedProjectionFactorPose3VW<CALIBRATION> > {};
// } // namespace gtsam
