#include <gp/wnoa/gp_wnoa_interp_rot3.hpp>
#include <gtsam/base/numericalDerivative.h>
#include <boost/bind/bind.hpp>


namespace gp {


/// interpolate pose with Jacobians
gtsam::Rot3 GPWNOAInterpRot3::interpolateRot3(
    const gtsam::Rot3& rot1, const gtsam::Vector3& omega1,
    const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
    gtsam::OptionalJacobian<3, 3> H1, gtsam::OptionalJacobian<3, 3> H2, 
    gtsam::OptionalJacobian<3, 3> H3, gtsam::OptionalJacobian<3, 3> H4) const {

  using namespace gtsam;

  Matrix3 Hinv, Hcomp11, Hcomp12, Hlogmap;
  Vector3 r;
  if (H1 || H4)
    r = Rot3::Logmap(rot1.inverse(Hinv).compose(rot2, Hcomp11, Hcomp12), Hlogmap);
  else
    r = Rot3::Logmap(rot1.inverse().compose(rot2));

  const Matrix3 Jinv = rightJacobianRot3inv(r);
  const Vector6 r1 = (Vector6() << Vector3::Zero(), omega1).finished();
  const Vector6 r2 = (Vector6() << r, Jinv * omega2).finished();
 
  // Rot
  Rot3 rot;
  if (H1 || H2 || H3 || H4) {
    std::function<Vector3(const Vector3&, const Vector3&)> rightJacobinvOmega2 = [](const Vector3& r_tmp, const Vector3& omega_tmp) {
        Vector3 tmp_Jinv_r_omega = rightJacobianRot3inv(r_tmp) * omega_tmp;
        return tmp_Jinv_r_omega;
    };

    Matrix3 D_Jinv_omega2_r = numericalDerivative21(rightJacobinvOmega2, r, omega2);
    Matrix3 Hcomp21, Hcomp22, Hexp;
    rot = rot1.compose(Rot3::Expmap(Lambda_.block<3, 6>(0, 0) * r1 + Psi_.block<3, 6>(0, 0) * r2, Hexp), Hcomp21, Hcomp22);
    const Matrix3 Hexpr1 = Hcomp22*Hexp;

    if (H1) {
        const Matrix3 tmp = Hlogmap * Hcomp11 * Hinv;// tmp = J_T1 = -rightJacobianPose3inv(-r)
        const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * tmp;
        const Matrix63 dr2_dT1 = (Matrix63() << tmp, Jdiff_Ri1).finished();//dr2_dT1 derived from r2
        *H1 = Hcomp21 + Hexpr1*Psi_.block<3, 6>(0, 0)*dr2_dT1;// interpose = T1*Exp(lambda*r1 +psi*r2) --> H1 = T1_part + Hcom*Hexp*psi(T1)*dr2_dT1;
    }

    if (H2) *H2 = Hexpr1*Lambda_.block<3, 3>(0, 3);

    if (H3) {
      const Matrix3 tmp = Hlogmap * Hcomp12;//J_R2

      const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * tmp;
      const Matrix63 dr2_dT2 = (Matrix63() << tmp, Jdiff_Ri1).finished();
      *H3 = Hexpr1*Psi_.block<3, 6>(0, 0)*dr2_dT2;
    }

    if (H4) {
        *H4 = Hexpr1*Psi_.block<3, 3>(0, 3) * Jinv; //eq. (62)
    }

  } else {
    rot = rot1.compose(Rot3::Expmap(Lambda_.block<3, 6>(0, 0) * r1 + Psi_.block<3, 6>(0, 0) * r2));
  }

  return rot;
}

gtsam::Vector3 GPWNOAInterpRot3::interpolateOmega(
  const gtsam::Rot3& rot1, const gtsam::Vector3& omega1,
  const gtsam::Rot3& rot2, const gtsam::Vector3& omega2,
  gtsam::OptionalJacobian<3, 3> H1, gtsam::OptionalJacobian<3, 3> H2, 
  gtsam::OptionalJacobian<3, 3> H3, gtsam::OptionalJacobian<3, 3> H4) const {

  using namespace gtsam;

  Matrix3 Hinv, Hcomp11, Hcomp12, Hlogmap;
  Vector3 r;
  if (H1 || H4)
    r = Rot3::Logmap(rot1.inverse(Hinv).compose(rot2, Hcomp11, Hcomp12), Hlogmap);
  else
    r = Rot3::Logmap(rot1.inverse().compose(rot2));

  const Matrix3 Jinv = rightJacobianRot3inv(r);
  const Vector6 r1 = (Vector6() << Vector3::Zero(), omega1).finished();
  const Vector6 r2 = (Vector6() << r, Jinv * omega2).finished();

  const Vector6 gamma = Lambda_ * r1 + Psi_ * r2;
  const Vector3 phi = gamma.head<3>();
  const Vector3 dot_phi = gamma.tail<3>();
  const Matrix3 J = rightJacobianRot3(phi);
  const Vector3 omega = J * dot_phi;

  // rot vel: omega
  
  if (H1 || H2 || H3 || H4) {

    std::function<Vector3(const Vector3&, const Vector3&)> rightJacobinvOmega2 = [](const Vector3& r_tmp, const Vector3& omega_tmp) {
        Vector3 tmp_Jinv_r_omega = rightJacobianRot3inv(r_tmp) * omega_tmp;
        return tmp_Jinv_r_omega;
    };

    std::function<Vector3(const Vector3&, const Vector3&)> rightJacobDotphi = [](const Vector3& r_tmp, const Vector3& dot_phi_tmp) {
        Vector3 tmp_J_omega_r = rightJacobianRot3(r_tmp) * dot_phi_tmp;
        return tmp_J_omega_r;
    };

    Matrix3 D_Jinv_omega2_r = numericalDerivative21(rightJacobinvOmega2, r, omega2);
    Matrix3 D_J_omega_r = numericalDerivative21(rightJacobDotphi, phi, dot_phi);

    if (H1) {
        const Matrix3 tmp = Hlogmap * Hcomp11 * Hinv;// tmp = J_T1 = -rightJacobianPose3inv(-r)
        const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * tmp;
        const Matrix63 dr2_dT1 = (Matrix63() << tmp, Jdiff_Ri1).finished();//dr2_dT1 derived from r2
        *H1 = (D_J_omega_r * Psi_.block<3, 6>(0, 0) + J * Psi_.block<3, 6>(3, 0) )*dr2_dT1;     
    }

    if (H2) *H2 = J * Lambda_.block<3, 3>(3, 3) + D_J_omega_r * Lambda_.block<3, 3>(0, 3);

    if (H3) {
      const Matrix3 tmp = Hlogmap * Hcomp12;//J_R2

      const Matrix3 Jdiff_Ri1 = D_Jinv_omega2_r * tmp;
      const Matrix63 dr2_dT2 = (Matrix63() << tmp, Jdiff_Ri1).finished();
      *H3 = (J*Psi_.block<3, 6>(3, 0) + D_J_omega_r * Psi_.block<3, 6>(0, 0)) *dr2_dT2;
    }

    if (H4) {
        *H4 = (D_J_omega_r * Psi_.block<3, 3>(0, 3) + J * Psi_.block<3, 3>(3, 3)) * Jinv; //eq. (62)
    }

  }

  return omega;
}


} // namespace gp
