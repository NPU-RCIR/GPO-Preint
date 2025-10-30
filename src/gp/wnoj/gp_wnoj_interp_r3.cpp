#include <gp/wnoj/gp_wnoj_interp_r3.hpp>

namespace gp {


/// interpolate pose with Jacobians
gtsam::Vector3 GPWNOJInterpR3::interpolateR3(
    const gtsam::Vector3& r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
    const gtsam::Vector3& r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
    gtsam::OptionalJacobian<3, 3> H1, gtsam::OptionalJacobian<3, 3> H2, 
    gtsam::OptionalJacobian<3, 3> H3, gtsam::OptionalJacobian<3, 3> H4, 
    gtsam::OptionalJacobian<3, 3> H5, gtsam::OptionalJacobian<3, 3> H6) const {

  using namespace gtsam;

  const Vector9 rr1 = (Vector9() << r1, vel1, dvel1).finished();
  const Vector9 rr2 = (Vector9() << r2, vel2, dvel2).finished();

  Vector3 interp_r = Lambda_.block<3, 9>(0, 0) * rr1 + Psi_.block<3, 9>(0, 0) * rr2;
 
  if(H1) *H1 = (Matrix3() << Lambda_.block<3, 3>(0, 0) ).finished();
  if(H2) *H2 = (Matrix3() << Lambda_.block<3, 3>(0, 3) ).finished();
  if(H3) *H3 = (Matrix3() << Lambda_.block<3, 3>(0, 6) ).finished();

  if(H4) *H4 = (Matrix3() << Psi_.block<3, 3>(0, 0) ).finished();
  if(H5) *H5 = (Matrix3() << Psi_.block<3, 3>(0, 3) ).finished();
  if(H6) *H6 = (Matrix3() << Psi_.block<3, 3>(0, 6) ).finished();

  return interp_r;
}

/// interpolate vel with Jacobians
gtsam::Vector3 GPWNOJInterpR3::interpolateVel3(
    const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
    const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
    gtsam::OptionalJacobian<3, 3> H1, gtsam::OptionalJacobian<3, 3> H2, 
    gtsam::OptionalJacobian<3, 3> H3, gtsam::OptionalJacobian<3, 3> H4, 
    gtsam::OptionalJacobian<3, 3> H5, gtsam::OptionalJacobian<3, 3> H6) const {
    
  using namespace gtsam;

  const Vector9 rr1 = (Vector9() << r1, vel1, dvel1).finished();
  const Vector9 rr2 = (Vector9() << r2, vel2, dvel2).finished();

  Vector3 interp_vel3 = Lambda_.block<3, 9>(3, 0) * rr1 + Psi_.block<3, 9>(3, 0) * rr2;
 
  if(H1) *H1 = (Matrix3() << Lambda_.block<3, 3>(3, 0) ).finished();
  if(H2) *H2 = (Matrix3() << Lambda_.block<3, 3>(3, 3) ).finished();
  if(H3) *H3 = (Matrix3() << Lambda_.block<3, 3>(3, 6) ).finished();

  if(H4) *H4 = (Matrix3() << Psi_.block<3, 3>(3, 0) ).finished();
  if(H5) *H5 = (Matrix3() << Psi_.block<3, 3>(3, 3) ).finished();
  if(H6) *H6 = (Matrix3() << Psi_.block<3, 3>(3, 6) ).finished();
  
  return interp_vel3;
}

/// interpolate acc with Jacobians
gtsam::Vector3 GPWNOJInterpR3::interpolateAcc3(
    const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
    const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
    gtsam::OptionalJacobian<3, 3> H1, gtsam::OptionalJacobian<3, 3> H2, 
    gtsam::OptionalJacobian<3, 3> H3, gtsam::OptionalJacobian<3, 3> H4, 
    gtsam::OptionalJacobian<3, 3> H5, gtsam::OptionalJacobian<3, 3> H6) const {

  using namespace gtsam;

  const Vector9 rr1 = (Vector9() << r1, vel1, dvel1).finished();
  const Vector9 rr2 = (Vector9() << r2, vel2, dvel2).finished();

  Vector3 interp_acc3 = Lambda_.block<3, 9>(6, 0) * rr1 + Psi_.block<3, 9>(6, 0) * rr2;
 
  if(H1) *H1 = (Matrix3() << Lambda_.block<3, 3>(6, 0) ).finished();
  if(H2) *H2 = (Matrix3() << Lambda_.block<3, 3>(6, 3) ).finished();
  if(H3) *H3 = (Matrix3() << Lambda_.block<3, 3>(6, 6) ).finished();

  if(H4) *H4 = (Matrix3() << Psi_.block<3, 3>(6, 0) ).finished();
  if(H5) *H5 = (Matrix3() << Psi_.block<3, 3>(6, 3) ).finished();
  if(H6) *H6 = (Matrix3() << Psi_.block<3, 3>(6, 6) ).finished();

  return interp_acc3;
}

} // namespace gp
