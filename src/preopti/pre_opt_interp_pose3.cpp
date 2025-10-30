#include <preopti/pre_opt_interp_pose3.hpp>

namespace preopt {

gtsam::Pose3 PreOptInterpolator::interpolatedPose3(const gtsam::Pose3 &pose1, const gtsam::Vector3 &vel1, const gtsam::imuBias::ConstantBias& bias_i, 
    gtsam::OptionalJacobian<6, 6> H1, gtsam::OptionalJacobian<6, 3> H2, gtsam::OptionalJacobian<6, 6> H3) const {

    gtsam::Matrix96 D_biasCorrected_bias;
    gtsam::Vector9 biasCorrected = this->interp_pseu_preint_.biasCorrectedDelta(bias_i,
                                        H3 ? &D_biasCorrected_bias : nullptr);// TODO: rewrite biasCorrectedDelta, don't rely on navstate

    gtsam::Matrix9 D_delta_state, D_delta_biasCorrected;
    gtsam::NavState prev_state(pose1, vel1);
    auto corr_xi = prev_state.correctPIM(biasCorrected, this->interp_pseu_preint_.deltaTij(), this->interp_pseu_preint_.p()->n_gravity, this->interp_pseu_preint_.p()->omegaCoriolis, 
                                    this->interp_pseu_preint_.p()->use2ndOrderCoriolis, H1 || H2 ? &D_delta_state : nullptr,H3 ? &D_delta_biasCorrected : nullptr);// TODO: rewrite correcPIM, don't rely on navstate

    gtsam::Matrix9 D_predict_state, D_predict_delta;
    gtsam::NavState interpolate_state = prev_state.retract(corr_xi,
                                        H1 || H2 ? &D_predict_state : nullptr,
                                        H1 || H2 || H3 ? &D_predict_delta : nullptr);
    if (H1)
        *H1 = D_predict_state.topLeftCorner(6,6) + D_predict_delta.topLeftCorner(6,9) * D_delta_state.topLeftCorner(9,6);
    if (H2)
        *H2 = D_predict_state.topRightCorner(6,3) + D_predict_delta.topLeftCorner(6,9) * D_delta_state.topRightCorner(9,3);
    if (H3)
        *H3 = D_predict_delta.topLeftCorner(6,9) * D_delta_biasCorrected * D_biasCorrected_bias;

    return interpolate_state.pose();
}

void PreOptInterpolator::CholeskyDecomposition(const gtsam::Matrix26& Jp, const gtsam::Matrix23 Jv, const gtsam::Matrix26& Jb, gtsam::Matrix22& U) const {
        const gtsam::Matrix99& preintMeasCov = interp_pseu_preint_.preintMeasCov();
        const gtsam::Matrix66& biasMeasCov = interp_pseu_preint_.biasMeasCov();
        gtsam::Matrix22 A = 1e-6 * gtsam::Matrix22::Identity() + Jp * preintMeasCov.block<6,6>(0,0) * Jp.transpose() + Jp * preintMeasCov.block<6,3>(0,6) * Jv.transpose() +
                            Jv * preintMeasCov.block<3,6>(6,0) * Jp.transpose() + Jv * preintMeasCov.block<3,3>(6,6) * Jv.transpose() +
                            Jb * biasMeasCov * Jb.transpose();
        
        gtsam::Matrix22 Ainv = A.inverse() + gtsam::Matrix22::Identity();

        Ainv = (Ainv + Ainv.transpose()) / 2;
        Eigen::LLT<gtsam::Matrix22> llt(Ainv);
        U = llt.matrixU();

        // gtsam::Matrix22 tmpAinv = U.transpose() * U - Ainv;
        // LOG(INFO) <<"tmpAinv--------------" << std::endl << tmpAinv;
        // LOG(INFO) <<"Ainv--------------" << std::endl << Ainv;
        // LOG(INFO) <<"U--------------" << std::endl << U;
        return;
}

/// update jacobian based on interpolated jacobians
void PreOptInterpolator::updatePoseJacobians(const gtsam::Matrix& Hpose,
    const gtsam::Matrix& Hint1, const gtsam::Matrix& Hint2, const gtsam::Matrix& Hint3,
    boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2,
    boost::optional<gtsam::Matrix&> H3) {
    if (H1) *H1 = Hpose * Hint1;
    if (H2) *H2 = Hpose * Hint2;
    if (H3) *H3 = Hpose * Hint3;
}    
    
} // namespace preopt
