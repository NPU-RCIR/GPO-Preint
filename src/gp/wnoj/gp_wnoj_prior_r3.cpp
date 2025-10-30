#include <gp/wnoj/gp_wnoj_prior_r3.hpp>

namespace gp {

/// factor error function
gtsam::Vector GPWNOJPriorR3::evaluateError(
      const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
      const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
      boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2, 
      boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4, 
      boost::optional<gtsam::Matrix&> H5, boost::optional<gtsam::Matrix&> H6) const {

  using namespace gtsam;

  // jacobians
  if (H1) *H1 = (Matrix93() << -Matrix3::Identity(), Matrix3::Zero(), Matrix3::Zero()).finished();

  if (H2) *H2 = (Matrix93() << -delta_t_ * Matrix3::Identity(), -Matrix3::Identity(), Matrix3::Zero()).finished();
  if (H3) *H3 = (Matrix93() << -0.5*delta_t_ * delta_t_ * Matrix3::Identity(),  -delta_t_ * Matrix3::Identity(), -Matrix3::Identity()).finished();

  if (H4) *H4 = (Matrix93() << Matrix3::Identity(), Matrix3::Zero(), Matrix3::Zero()).finished();

  // Matrix6 J_Skew = jacobianSE3skewSymmetric(Jinv, v2);// Ref: [Barfoot] A White-Noise-on-Jerk Motion Prior for Continuous-Time Trajectory Estimation on SE(3) eq. (40)
  // Matrix6 J_Skew = 0.5 * jacobianMethodNumercialDiff(rightJacobianPose3inv, r, v2); // Numercial diff
  
  if (H5) *H5 = (Matrix93() << Matrix3::Zero(),  Matrix3::Identity(), Matrix3::Zero()).finished();
  if (H6) *H6 = (Matrix93() << Matrix3::Zero(),  Matrix3::Zero(), Matrix3::Identity()).finished();

//   if (H1) LOG(INFO) << "H1"  << *H1;
//   if (H2) LOG(INFO) << "H2"  << *H2;
//   if (H3) LOG(INFO) << "H3"  << *H3;
//   if (H4) LOG(INFO) << "H4"  << *H4;
//   if (H5) LOG(INFO) << "H5"  << *H5;
//   if (H6) LOG(INFO) << "H6"  << *H6;

  return (Vector(9) << (r2 - r1 - delta_t_ * vel1 - 0.5 * delta_t_ * delta_t_ * dvel1), 
                       (vel2 - vel1 - delta_t_ * dvel1), 
                       (dvel2 - dvel1)).finished();// derived Jacobian from residual, TODO: refine Jacobian to match eq

} 


namespace r3{
gtsam::Vector computeErrorJacobians(const double delta_t,
      const gtsam::Vector3&  r1, const gtsam::Vector3& vel1, const gtsam::Vector3& dvel1,
      const gtsam::Vector3&  r2, const gtsam::Vector3& vel2, const gtsam::Vector3& dvel2,
      boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2, 
      boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4, 
      boost::optional<gtsam::Matrix&> H5, boost::optional<gtsam::Matrix&> H6) {

  using namespace gtsam;

  // jacobians
  if (H1) *H1 = (Matrix93() << -Matrix3::Identity(), Matrix3::Zero(), Matrix3::Zero()).finished();

  if (H2) *H2 = (Matrix93() << -delta_t * Matrix3::Identity(), -Matrix3::Identity(), Matrix3::Zero()).finished();
  if (H3) *H3 = (Matrix93() << -0.5 * delta_t * delta_t * Matrix3::Identity(),  -delta_t * Matrix3::Identity(), -Matrix3::Identity()).finished();

  if (H4) *H4 = (Matrix93() << Matrix3::Identity(), Matrix3::Zero(), Matrix3::Zero()).finished();

  // Matrix6 J_Skew = jacobianSE3skewSymmetric(Jinv, v2);// Ref: [Barfoot] A White-Noise-on-Jerk Motion Prior for Continuous-Time Trajectory Estimation on SE(3) eq. (40)
  // Matrix6 J_Skew = 0.5 * jacobianMethodNumercialDiff(rightJacobianPose3inv, r, v2); // Numercial diff
  
  if (H5) *H5 = (Matrix93() << Matrix3::Zero(),  Matrix3::Identity(), Matrix3::Zero()).finished();
  if (H6) *H6 = (Matrix93() << Matrix3::Zero(),  Matrix3::Zero(), Matrix3::Identity()).finished();

  return (Vector(9) << (r2 - r1 - delta_t * vel1 - 0.5 * delta_t * delta_t * dvel1), 
                       (vel2 - vel1 - delta_t * dvel1), 
                       (dvel2 - dvel1)).finished();// derived Jacobian from residual, TODO: refine Jacobian to match eq

} 
} // namespace r3


} // namespace gp