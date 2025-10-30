#include <preopti/pre_opt_interp_acc_factor.hpp>

namespace preopt {
    
gtsam::Vector PreOptInterpAccFactor::evaluateError(const gtsam::Vector3& r1, const gtsam::Vector3& v1, const gtsam::Vector3& a1,
    const gtsam::Vector3& r2, const gtsam::Vector3& v2, const gtsam::Vector3& a2,  
    boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2,
    boost::optional<gtsam::Matrix&> H3, boost::optional<gtsam::Matrix&> H4,
    boost::optional<gtsam::Matrix&> H5, boost::optional<gtsam::Matrix&> H6) const {

    using namespace gtsam;
    Vector3 local_acc;
    if(H1 || H2 || H3 || H4 || H5 || H6) {
        Matrix Hint1, Hint2, Hint3, Hint4, Hint5, Hint6;
        local_acc = GPbase_.interpolateAcc3(r1, v1, a1, r2, v2, a2, Hint1, Hint2, Hint3, Hint4, Hint5, Hint6);

        Matrix3 H_r_acc = - Matrix3::Identity();
        gp::GPWNOJInterpR3::updateRotJacobians(H_r_acc, Hint1, Hint2, Hint3, Hint4, Hint5, Hint6, H1, H2, H3, H4, H5, H6);
        // LOG(INFO) << "H1" << *H1;
        // LOG(INFO) << "H2" << *H2;
        // LOG(INFO) << "H3" << *H3;
        // LOG(INFO) << "H4" << *H4;
    } else {
        local_acc = GPbase_.interpolateAcc3(r1, v1, a1, r2, v2, a2);
    }
    
    return interp_R_.rotate(measured_acc_) - local_acc;
}


} // namespace opt
