#include <gp/wnoa/gp_wnoa_prior_rot3.hpp>
#include <gtsam/geometry/Rot3.h>
#include <gtsam/base/numericalDerivative.h>

namespace gp {

/// factor error function
gtsam::Vector GPWNOAPriorRot3::evaluateError(
      const gtsam::Rot3&  rot1, const gtsam::Vector3& omega1,
      const gtsam::Rot3&  rot2, const gtsam::Vector3& omega2,
      boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2, 
      boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4) const {

  using namespace gtsam;

  Matrix3 Hinv, Hcomp1, Hcomp2, Hlogmap;
  Vector3 r;// calcu the local state at i+1
  if (H1 || H4)
    r = Rot3::Logmap(rot1.inverse(Hinv).compose(rot2, Hcomp1, Hcomp2), Hlogmap);
  else
    r = Rot3::Logmap(rot1.inverse().compose(rot2));

  const Matrix3 Jinv = rightJacobianRot3inv(r);

  if(H1 || H2 || H3 || H4) {
    std::function<Vector3(const Vector3&, const Vector3&)> rightJacobinvOmega2 = [](const Vector3& r_tmp, const Vector3& omega_tmp) {
        Vector3 Jinv_r_omega_tmp = rightJacobianRot3inv(r_tmp) * omega_tmp;
        return Jinv_r_omega_tmp;
    };

    Matrix3 D_Jinv_omega2_r = numericalDerivative21(rightJacobinvOmega2, r, omega2);

    // jacobians
    if (H1)  {
      const Matrix3 J_Ri = Hlogmap * Hcomp1 * Hinv;
      const Matrix3 Jdiff_Ri = D_Jinv_omega2_r * J_Ri;// numercial diff of rightJacobianInv 
      *H1 = (Matrix63() << J_Ri, Jdiff_Ri).finished();
    }

    if (H2) *H2 = (Matrix63() << -delta_t_ * Matrix3::Identity(), -Matrix3::Identity()).finished();

    if (H3) {
      const Matrix3 J_Ri1 = Jinv;//rightJacobianPose3inv(r)
      const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * J_Ri1;//~- 0.5 * Pose3::adjointMap(v2) * rightJacobianPose3inv(r) eq.60 Psi_12 term
      *H3 = (Matrix63() << J_Ri1, Jdiff_Ri1).finished();
    }
    
    if (H4) {
      *H4 = (Matrix63() << Matrix::Zero(3,3), Jinv).finished();
    }

    // LOG(INFO) << "H1" << *H1;
    // LOG(INFO) << "H2" << *H2;
    // LOG(INFO) << "H3" << *H3;
    // LOG(INFO) << "H4" << *H4;
  }

  return (Vector(6) << (r - omega1 * delta_t_),
     (Jinv * omega2 - omega1)).finished();// derived Jacobian from residual, TODO: refine Jacobian to match eq
} 

namespace rot3 {
gtsam::Vector computeErrorJacobians(const double delta_t,
    const gtsam::Rot3&  rot1, const gtsam::Vector3& omega1,
    const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
    boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2, 
    boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4) {

    using namespace gtsam;

  Matrix3 Hinv, Hcomp1, Hcomp2, Hlogmap;
  Vector3 r;// calcu the local state at i+1
  if (H1 || H4)
    r = Rot3::Logmap(rot1.inverse(Hinv).compose(rot2, Hcomp1, Hcomp2), Hlogmap);
  else
    r = Rot3::Logmap(rot1.inverse().compose(rot2));

  const Matrix3 Jinv = rightJacobianRot3inv(r);

  if(H1 || H2 || H3 || H4) {
    std::function<Vector3(const Vector3&, const Vector3&)> rightJacobinvOmega2 = [](const Vector3& r_tmp, const Vector3& omega_tmp) {
        Vector3 Jinv_r_omega_tmp = rightJacobianRot3inv(r_tmp) * omega_tmp;
        return Jinv_r_omega_tmp;
    };

    Matrix3 D_Jinv_omega2_r = numericalDerivative21(rightJacobinvOmega2, r, omega2);

    // jacobians
    if (H1)  {
      const Matrix3 J_Ri = Hlogmap * Hcomp1 * Hinv;
      const Matrix3 Jdiff_Ri = D_Jinv_omega2_r * J_Ri;// numercial diff of rightJacobianInv 
      *H1 = (Matrix63() << J_Ri, Jdiff_Ri).finished();
    }

    if (H2) *H2 = (Matrix63() << -delta_t * Matrix3::Identity(), -Matrix3::Identity()).finished();

    if (H3) {
      const Matrix3 J_Ri1 = Jinv;//rightJacobianPose3inv(r)
      const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * J_Ri1;//~- 0.5 * Pose3::adjointMap(v2) * rightJacobianPose3inv(r) eq.60 Psi_12 term
      *H3 = (Matrix63() << J_Ri1, Jdiff_Ri1).finished();
    }
    
    if (H4) {
      *H4 = (Matrix63() << Matrix::Zero(3,3), Jinv).finished();
    }
  }

  return (Vector(6) << (r - omega1 * delta_t),
     (Jinv * omega2 - omega1)).finished();// derived Jacobian from residual, TODO: refine Jacobian to match eq
}
} // namespace rot3

} // namespace gp