#include <ugpm/ugpm_interpolator.hpp>

namespace ugpm{


gtsam::Pose3 UGPMInterpolator::UGPMInterpolatorPose3(const gtsam::Pose3 &pose1, const gtsam::Vector3 &vel1, const imuBias::ConstantBias& bias_i, 
    gtsam::OptionalJacobian<6, 6> H1, gtsam::OptionalJacobian<6, 3> H2, OptionalJacobian<6, 6> H3) const {
    
    // interpolate_preint_ = ugpm_meas_.ugpm_preint_ptr_->interpolate(timestamp_);
    // interpolate_preint_.cov = interpolate_preint.cov;
    // interpolate_preint_.printAll();


    gtsam::Matrix96 D_biasCorrected_bias;
    gtsam::Vector9 biasCorrected = this->biasCorrectedDelta(bias_i,
                                        H3 ? &D_biasCorrected_bias : nullptr);// TODO: rewrite biasCorrectedDelta, don't rely on navstate

    gtsam::Matrix9 D_delta_state, D_delta_biasCorrected;
    gtsam::NavState prev_state(pose1, vel1);
    auto corr_xi = prev_state.correctPIM(biasCorrected , tau_, ugpm_meas_.p().n_gravity, ugpm_meas_.p().omegaCoriolis, ugpm_meas_.p().use2ndOrderCoriolis,
                H1 || H2 ? &D_delta_state : nullptr,H3 ? &D_delta_biasCorrected : nullptr);// TODO: rewrite correcPIM, don't rely on navstate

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

gtsam::Vector9 UGPMInterpolator::biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H) const{
    // Correct deltaRij, derivative is delRdelBiasOmega_
    const gtsam::imuBias::ConstantBias biasIncr = bias_i - this->ugpm_meas_.biasHat();
    // std::cout<<"acc bias incr is "<<biasIncr.accelerometer()<<std::endl;
    // std::cout<<"gyr bias incr is "<<biasIncr.accelerometer()<<std::endl;
    gtsam::Matrix3 D_correctedRij_bias;
    const gtsam::Vector3 biasInducedOmega = -this->interpolate_preint_.d_delta_R_d_bw * biasIncr.gyroscope();
    const gtsam::Rot3 correctedRij = gtsam::Rot3(this->interpolate_preint_.delta_R).expmap(biasInducedOmega, boost::none,
        H ? &D_correctedRij_bias : 0);
    if (H)
        D_correctedRij_bias *= -this->interpolate_preint_.d_delta_R_d_bw;

    gtsam::Vector9 xi;
    gtsam::Matrix3 D_dR_correctedRij;
    // TODO(frank): could line below be simplified? It is equivalent to
    //   LogMap(deltaRij_.compose(Expmap(biasInducedOmega)))
    gtsam::NavState::dR(xi) = gtsam::Rot3::Logmap(correctedRij, H ? &D_dR_correctedRij : 0);
    gtsam::NavState::dP(xi) = this->interpolate_preint_.delta_p - this->interpolate_preint_.d_delta_p_d_bf * biasIncr.accelerometer()
        - this->interpolate_preint_.d_delta_p_d_bw * biasIncr.gyroscope();
    gtsam::NavState::dV(xi) = this->interpolate_preint_.delta_v - this->interpolate_preint_.d_delta_v_d_bf * biasIncr.accelerometer()
        - this->interpolate_preint_.d_delta_v_d_bw * biasIncr.gyroscope();

    if (H) {
        gtsam::Matrix36 D_dR_bias, D_dP_bias, D_dV_bias;
        D_dR_bias << Z_3x3, D_dR_correctedRij * D_correctedRij_bias;
        D_dP_bias << -this->interpolate_preint_.d_delta_p_d_bf, -this->interpolate_preint_.d_delta_p_d_bw;
        D_dV_bias << -this->interpolate_preint_.d_delta_v_d_bf, -this->interpolate_preint_.d_delta_v_d_bw;
        (*H) << D_dR_bias, D_dP_bias, D_dV_bias;
    }
    return xi;
}

/// update jacobian based on interpolated jacobians
void UGPMInterpolator::updatePoseJacobians(const gtsam::Matrix& Hpose,
    const gtsam::Matrix& Hint1, const gtsam::Matrix& Hint2, const gtsam::Matrix& Hint3,
    boost::optional<gtsam::Matrix&> H1, boost::optional<gtsam::Matrix&> H2,
    boost::optional<gtsam::Matrix&> H3) {
    if (H1) *H1 = Hpose * Hint1;
    if (H2) *H2 = Hpose * Hint2;
    if (H3) *H3 = Hpose * Hint3;
}
} // namespace ugpm
