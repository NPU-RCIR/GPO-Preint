#include <preopti/pre_opt_interp_gyr_factor.hpp>

namespace preopt{

gtsam::Vector PreOptInterpGyrFactor::evaluateError(const gtsam::Rot3& rot1, const gtsam::Vector3& omega1, const gtsam::Rot3& rot2,
                            const gtsam::Vector3& omega2, boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2,
                            boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4) const {

    using namespace gtsam;
    Vector3 omega;
    if(H1 || H2 || H3 || H4) {
        Matrix Hint1, Hint2, Hint3, Hint4;
        omega = GPbase_.interpolateOmega(rot1, omega1, rot2, omega2, Hint1, Hint2, Hint3, Hint4);

        Matrix3 H_r_omega = - Matrix3::Identity();
        gp::GPWNOAInterpRot3::updateRotJacobians(H_r_omega, Hint1, Hint2, Hint3, Hint4, H1, H2, H3, H4);
        // LOG(INFO) << "H1" << *H1;
        // LOG(INFO) << "H2" << *H2;
        // LOG(INFO) << "H3" << *H3;
        // LOG(INFO) << "H4" << *H4;
    } else {
        omega = GPbase_.interpolateOmega(rot1, omega1, rot2, omega2);
    }
    
    return (measured_ - omega);
}

} // namespace preopt   