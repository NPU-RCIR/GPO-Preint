#include <preopti/imu_pseudo_meas.hpp>
#include <types/tic_toc.hpp>

namespace preopt {

Eigen::Matrix<double, 15, 15> InterpPseuPreint::combinedCov() const { 
    Eigen::Matrix<double, 15, 15> combined = Eigen::Matrix<double, 15, 15>::Zero();
    combined.block<9,9>(0,0) = preintMeasCov_;
    combined.block<6,6>(9,9) = biasMeasCov_;    
    return combined;
}

gtsam::Vector9 InterpPseuPreint::biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H) const {
    // Correct deltaRij, derivative is delRdelBiasOmega_
    const gtsam::imuBias::ConstantBias biasIncr = bias_i - this->biasHat();
    // std::cout<<"acc bias incr is "<<biasIncr.accelerometer()<<std::endl;
    // std::cout<<"gyr bias incr is "<<biasIncr.accelerometer()<<std::endl;
    gtsam::Matrix3 D_correctedRij_bias;
    const gtsam::Vector3 biasInducedOmega = this->difRbg() * biasIncr.gyroscope();
    const gtsam::Rot3 correctedRij = this->pseuR().expmap(biasInducedOmega, boost::none,
        H ? &D_correctedRij_bias : 0);
    if (H)
        D_correctedRij_bias *= this->difRbg();

    gtsam::Vector9 xi;
    gtsam::Matrix3 D_dR_correctedRij;
    // TODO(frank): could line below be simplified? It is equivalent to
    //   LogMap(deltaRij_.compose(Expmap(biasInducedOmega)))
    gtsam::NavState::dR(xi) = gtsam::Rot3::Logmap(correctedRij, H ? &D_dR_correctedRij : 0);
    gtsam::NavState::dP(xi) = this->pseuP() + this->difPba() * biasIncr.accelerometer()
                            + this->difPbg() * biasIncr.gyroscope();
    gtsam::NavState::dV(xi) = this->pseuV() + this->difVba() * biasIncr.accelerometer()
                            + this->difVbg() * biasIncr.gyroscope();

    if (H) {
        gtsam::Matrix36 D_dR_bias, D_dP_bias, D_dV_bias;
        D_dR_bias << gtsam::Z_3x3, D_dR_correctedRij * D_correctedRij_bias;
        D_dP_bias << this->difPba(), this->difPbg();
        D_dV_bias << this->difVba(), this->difVbg();
        (*H) << D_dR_bias, D_dP_bias, D_dV_bias;
    }
    return xi;
}

/// Predict state at time j
gtsam::NavState InterpPseuPreint::predict(const gtsam::NavState& state_i, const gtsam::imuBias::ConstantBias& bias_i,
                   gtsam::OptionalJacobian<9, 9> H1,
                   gtsam::OptionalJacobian<9, 6> H2) const {

    gtsam::Matrix96 D_biasCorrected_bias;
    gtsam::Vector9 biasCorrected = this->biasCorrectedDelta(bias_i,
                                                H2 ? &D_biasCorrected_bias : nullptr);

    // Correct for initial velocity and gravity
    gtsam::Matrix9 D_delta_state, D_delta_biasCorrected;
    gtsam::Vector9 xi = state_i.correctPIM(biasCorrected, this->deltaTij(), this->p()->n_gravity,
                                    this->p()->omegaCoriolis, this->p()->use2ndOrderCoriolis, H1 ? &D_delta_state : nullptr,
                                    H2 ? &D_delta_biasCorrected : nullptr);

    // Use retract to get back to NavState manifold
    gtsam::Matrix9 D_predict_state, D_predict_delta;
    gtsam::NavState state_j = state_i.retract(xi,
                                        H1 ? &D_predict_state : nullptr,
                                        H2 || H2 ? &D_predict_delta : nullptr);
    if (H1)
        *H1 = D_predict_state + D_predict_delta * D_delta_state;
    if (H2)
        *H2 = D_predict_delta * D_delta_biasCorrected * D_biasCorrected_bias;
    return state_j;
}

  /// Calculate error given navStates
gtsam::Vector9 InterpPseuPreint::computeError(const gtsam::NavState& state_i, const gtsam::NavState& state_j,
                    const gtsam::imuBias::ConstantBias& bias_i,
                    gtsam::OptionalJacobian<9, 9> H1, gtsam::OptionalJacobian<9, 9> H2,
                    gtsam::OptionalJacobian<9, 6> H3) const {
                        
    // Predict state at time j
    gtsam::Matrix9 D_predict_state_i;
    gtsam::Matrix96 D_predict_bias_i;
    gtsam::NavState predictedState_j = this->predict(
        state_i, bias_i, H1 ? &D_predict_state_i : 0, H3 ? &D_predict_bias_i : 0);

    // Calculate error
    gtsam::Matrix9 D_error_state_j, D_error_predict;
    gtsam::Vector9 error =
        state_j.localCoordinates(predictedState_j, H2 ? &D_error_state_j : 0,
                                H1 || H3 ? &D_error_predict : 0);

    if (H1) *H1 << D_error_predict * D_predict_state_i;
    if (H2) *H2 << D_error_state_j;
    if (H3) *H3 << D_error_predict * D_predict_bias_i;

    return error;             
}

  /**
   * Compute errors w.r.t. preintegrated measurements and jacobians
   * wrt pose_i, vel_i, bias_i, pose_j, bias_j
   */
gtsam::Vector9 InterpPseuPreint::computeErrorAndJacobians(const gtsam::Pose3& pose_i, const gtsam::Vector3& vel_i,
    const gtsam::Pose3& pose_j, const gtsam::Vector3& vel_j,
    const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H1, gtsam::OptionalJacobian<9, 3> H2,
    gtsam::OptionalJacobian<9, 6> H3, gtsam::OptionalJacobian<9, 3> H4, gtsam::OptionalJacobian<9, 6> H5) const {

    // Note that derivative of constructors below is not identity for velocity, but
    // a 9*3 matrix == Z_3x3, Z_3x3, state.R().transpose()
    gtsam::NavState state_i(pose_i, vel_i);
    gtsam::NavState state_j(pose_j, vel_j);

    // Predict state at time j
    gtsam::Matrix9 D_error_state_i, D_error_state_j;
    gtsam::Vector9 error = this->computeError(state_i, state_j, bias_i,
                            H1 || H2 ? &D_error_state_i : 0, H3 || H4 ? &D_error_state_j : 0, H5);

    // Separate out derivatives in terms of 5 arguments
    // Note that doing so requires special treatment of velocities, as when treated as
    // separate variables the retract applied will not be the semi-direct product in NavState
    // Instead, the velocities in nav are updated using a straight addition
    // This is difference is accounted for by the R().transpose calls below
    if (H1) *H1 << D_error_state_i.leftCols<6>();
    if (H2) *H2 << D_error_state_i.rightCols<3>() * state_i.R().transpose();
    if (H3) *H3 << D_error_state_j.leftCols<6>();
    if (H4) *H4 << D_error_state_j.rightCols<3>() * state_j.R().transpose();

    return error;

}



/*----------------------------------------------------------------------------------------------------------------------------------------------------------------------*/

ImuPseuMeas::ImuPseuMeas(const gtsam::imuBias::ConstantBias& bias, const boost::shared_ptr<PreintParams>& p, const double start_tsp, const double end_tsp): 
            prior_bias_(bias), preint_params_ptr_(p), pimActual_(p, bias), start_tsp_(start_tsp), end_tsp_(end_tsp) {
    timestamps_.push_back(start_tsp);
    // TODO: check numerical problem
    pseu_gyr_.push_back(gtsam::Vector3::Zero());
    pseu_acc_.push_back(gtsam::Vector3::Zero());
    pseu_R_.push_back(gtsam::Rot3::Identity());
    pseu_P_.push_back(gtsam::Vector3::Zero());
    pseu_V_.push_back(gtsam::Vector3::Zero());

    dif_log_R_g_bias_.push_back(gtsam::Matrix3::Zero());
    dif_P_g_bias_.push_back(gtsam::Matrix3::Zero());
    dif_V_g_bias_.push_back(gtsam::Matrix3::Zero());
    dif_P_a_bias_.push_back(gtsam::Matrix3::Zero());
    dif_V_a_bias_.push_back(gtsam::Matrix3::Zero());

    preintMeasCov_.push_back(gtsam::Matrix99::Zero());
    biasMeasCov_.push_back(gtsam::Matrix66::Zero());
}

ImuPseuMeas::Ptr ImuPseuMeas::MakeShared(const gtsam::imuBias::ConstantBias& bias, const boost::shared_ptr<PreintParams>& p, const double start_tsp, const double end_tsp) {
    return std::make_shared<ImuPseuMeas>(bias, p, start_tsp, end_tsp);
}
    
void ImuPseuMeas::appendRawImuMeasurement(const double tsp, const gtsam::Vector3& gyr, const gtsam::Vector3& acc) {

    assert(tsp >= start_tsp_ && tsp <= end_tsp_ && timestamps_.size() > 0);

    pimActual_.integrateMeasurement(pseu_acc_.back(), pseu_gyr_.back(), tsp-timestamps_.back());

    timestamps_.push_back(tsp);
    pseu_gyr_.push_back(gyr);
    pseu_acc_.push_back(acc);

    pseu_R_.push_back(pimActual_.deltaRij());
    pseu_P_.push_back(pimActual_.deltaPij());
    pseu_V_.push_back(pimActual_.deltaVij());

    // Jacobians
    dif_log_R_g_bias_.push_back(pimActual_.delRdelBiasOmega());
    dif_P_g_bias_.push_back(pimActual_.delPdelBiasOmega());
    dif_V_g_bias_.push_back(pimActual_.delVdelBiasOmega());
    dif_P_a_bias_.push_back(pimActual_.delPdelBiasAcc());
    dif_V_a_bias_.push_back(pimActual_.delVdelBiasAcc());

    // Covariance
    const gtsam::Matrix covariance_15 = pimActual_.preintMeasCov();
    preintMeasCov_.push_back(covariance_15.block<9,9>(0,0));
    biasMeasCov_.push_back(covariance_15.block<6,6>(9,9));
}

/// @brief First time only add raw measurements, not integrate, the integration has a lag of one time interval
/// @param gyr 
/// @param acc  
void ImuPseuMeas::preAppendMeasurement(const gtsam::Vector3& gyr, const gtsam::Vector3& acc) {
    assert(timestamps_.size() == 1);
    pseu_gyr_[0] = gyr;
    pseu_acc_[0] = acc;
}

/// @brief Last time only integrate based on the end time and the previous time's pre-integrated value, if there is new measurement, add it, otherwise add the previous time's measurement value
/// @param gyr 
/// @param acc 
void ImuPseuMeas::postAppendMeasurement(const gtsam::Vector3& gyr, const gtsam::Vector3& acc) {
    if(timestamps_.back() == end_tsp_) return;
    this->appendRawImuMeasurement(end_tsp_, gyr, acc);
}


/// There may be a case where the timestamp at the beginning and end is not equal to the start and end timestamps
void ImuPseuMeas::appendImuBatch(const std::vector<ImuTypePtr>& imu_batch_ref) {
    assert(imu_batch_ref.front()->timestamp_ >= start_tsp_ && imu_batch_ref.back()->timestamp_ <= end_tsp_);

    this->preAppendMeasurement(imu_batch_ref.front()->gyo_, imu_batch_ref.front()->acc_);
    const size_t start_idx = (imu_batch_ref.front()->timestamp_ > start_tsp_) ? 0:1;
    const size_t final_idx = (imu_batch_ref.back()->timestamp_ < end_tsp_) ? imu_batch_ref.size() : imu_batch_ref.size()-1;
    for(size_t i=start_idx; i<final_idx; ++i) {
        this->appendRawImuMeasurement(imu_batch_ref[i]->timestamp_, imu_batch_ref[i]->gyo_, imu_batch_ref[i]->acc_);
    }
    this->postAppendMeasurement(imu_batch_ref.back()->gyo_, imu_batch_ref.back()->acc_);

    // LOG(INFO) << "Discrete Preint Rij" << pseu_R_.back().matrix();
    // LOG(INFO) << "Discrete Preint Vij" << pseu_V_.back().matrix();
    // LOG(INFO) << "Discrete Preint Pij" << pseu_P_.back().matrix();
}

void ImuPseuMeas::preOpti(const gtsam::SharedNoiseModel &acc_noise, const gtsam::SharedNoiseModel &gyr_noise, 
                        const gtsam::SharedNoiseModel &gp_prior_noise_a, const gtsam::SharedNoiseModel &gp_prior_noise_g) {

    // TicToc timer;
    // optimization 1
    // timer.tic();
    gtsam::Values init_values;
    gtsam::NonlinearFactorGraph graph;

    constexpr double time_coef = 0.0;

    init_values.insert(R(0), this->pseu_R_[0]);
    init_values.insert(O(0), this->prior_bias_.correctGyroscope(this->pseu_gyr_[0]));
    for(size_t i=0; i+1<timestamps_.size(); ++i) {
        init_values.insert(R(i+1), this->pseu_R_[i+1]);
        init_values.insert(O(i+1), this->prior_bias_.correctGyroscope(this->pseu_gyr_[i+1]));

        const double delta_t = this->timestamps_[i+1] - this->timestamps_[i];
        graph.add(PreOptInterpGyrFactor(this->prior_bias_.correctGyroscope(this->pseu_gyr_[i]), gyr_noise, R(i), O(i), R(i+1), O(i+1), gp_prior_noise_g, delta_t, time_coef*delta_t));
        graph.add(GyrGPPrior(R(i), O(i), R(i+1), O(i+1), delta_t, gp_prior_noise_g));
    }
    // const size_t states_num = timestamps_.size();
    // const double delta_t = this->timestamps_[states_num-1] - this->timestamps_[states_num-2];
    // init_values.insert(R(states_num-1), this->pseu_R_.back());
    // init_values.insert(O(states_num-1), this->pseu_gyr_.back());
    // graph.add(GyrGPPrior(R(states_num-2), O(states_num-2), R(states_num-1), O(states_num-1), delta_t, gp_prior_noise));

    gtsam::noiseModel::Isotropic::shared_ptr prior_noise = gtsam::noiseModel::Isotropic::Sigma(3, 1e-6);
    graph.add(gtsam::PriorFactor<gtsam::Rot3>(R(0), gtsam::Rot3::Identity(), prior_noise));
    // graph.print();
    
    // gtsam::LevenbergMarquardtParams parameters;
    // parameters.maxIterations = 20;
    // parameters.setVerbosity("ERROR");

    // gtsam::LevenbergMarquardtOptimizer optimizer1(graph, init_values, parameters);

    gtsam::DoglegParams parameters;
    parameters.maxIterations = 20;
    // parameters.setLinearSolverType("MULTIFRONTAL_QR");
    parameters.setLinearSolverType("MULTIFRONTAL_QR");
    parameters.setVerbosity("ERROR");
    gtsam::DoglegOptimizer optimizer1(graph, init_values, parameters);

    // const double time_cost_init_graph = timer.toc();
    // LOG(INFO) << "Time Cost for Factor Graph Initialize = " <<  time_cost_init_graph;
    // gtsam::GaussNewtonParams parameters;
    // parameters.maxIterations = 20;
    // // parameters.setLinearSolverType("MULTIFRONTAL_QR");
    // parameters.setVerbosity("ERROR");
    // gtsam::GaussNewtonOptimizer optimizer1(graph, init_values, parameters);

    // timer.tic();
    optimizer1.optimize();
    gtsam::Values results1 = optimizer1.values();
    for(size_t i=0; i<timestamps_.size(); ++i) {
        this->pseu_R_[i] = results1.at<gtsam::Rot3>(R(i));
        this->pseu_gyr_[i] = results1.at<gtsam::Vector3>(O(i));
    }
    // const double time_cost_solove_rot = timer.toc();
    // LOG(INFO) << "Time Cost for Solve Rot Integration = " << time_cost_solove_rot;

    // optimization 2
    // timer.tic();
    init_values.clear();
    graph.resize(0);

    init_values.insert(P(0), this->pseu_P_[0]);
    init_values.insert(V(0), this->pseu_V_[0]);
    init_values.insert(A(0), this->pseu_R_[0].rotate(this->prior_bias_.correctAccelerometer(this->pseu_acc_[0])));
    for(size_t i=0; i+1<timestamps_.size(); ++i) {
        init_values.insert(P(i+1), this->pseu_P_[i+1]);
        init_values.insert(V(i+1), this->pseu_V_[i+1]);
        init_values.insert(A(i+1), this->pseu_R_[i+1].rotate(this->prior_bias_.correctAccelerometer(this->pseu_acc_[i+1])));

        const double delta_t = this->timestamps_[i+1] - this->timestamps_[i];
        InterpRot GP_rot_interpolator = InterpRot(gp_prior_noise_g, delta_t, time_coef*delta_t);
        const gtsam::Rot3 interp_R = GP_rot_interpolator.interpolateRot3(this->pseu_R_[i], this->pseu_gyr_[i], this->pseu_R_[i+1], this->pseu_gyr_[i+1]);
        graph.add(PreOptInterpAccFactor(this->prior_bias_.correctAccelerometer(this->pseu_acc_[i]), interp_R, acc_noise, 
                                        P(i), V(i), A(i), P(i+1), V(i+1), A(i+1), gp_prior_noise_a, delta_t, time_coef*delta_t) );
        graph.add(AccGPPrior(P(i), V(i), A(i), P(i+1), V(i+1), A(i+1), delta_t, gp_prior_noise_a));
    }

    // LOG(INFO) << "Last factor index = " << (timestamps_.size() -1);

    // init_values.insert(P(states_num-1), this->pseu_P_.back());
    // init_values.insert(V(states_num-1), this->pseu_V_.back());
    // init_values.insert(A(states_num-1), this->pseu_R_[states_num-1].rotate(this->pseu_acc_[states_num-1]));
    // graph.add(AccGPPrior(P(states_num-2), V(states_num-2), A(states_num-2), P(states_num-1), V(states_num-1), A(states_num-1), delta_t, gp_prior_noise));

    graph.add(gtsam::PriorFactor<gtsam::Vector3>(P(0), gtsam::Vector3::Zero(), prior_noise));
    graph.add(gtsam::PriorFactor<gtsam::Vector3>(V(0), gtsam::Vector3::Zero(), prior_noise));
    // graph.print();

    // gtsam::LevenbergMarquardtOptimizer optimizer2(graph, init_values, parameters);
    // optimizer2.optimize();

    gtsam::DoglegOptimizer optimizer2(graph, init_values, parameters);
    // const double time_cost_init_graph2 = timer.toc();
    // LOG(INFO) << "Time Cost for Factor Graph2 Init = " << time_cost_init_graph2;
    // gtsam::GaussNewtonOptimizer optimizer2(graph, init_values, parameters);
    // timer.tic();
    optimizer2.optimize();

    gtsam::Values results2 = optimizer2.values();
    for(size_t i=0; i<timestamps_.size(); ++i) {
        this->pseu_P_[i] = results2.at<gtsam::Vector3>(P(i));
        this->pseu_V_[i] = results2.at<gtsam::Vector3>(V(i));
        this->pseu_acc_[i] = results2.at<gtsam::Vector3>(A(i));
    }
    // const double time_cost_solve_trans = timer.toc();
    // LOG(INFO) << "Time Cost for Solve Trans = " << time_cost_solve_trans;
    this->updateJacobians();

    return;
}

void ImuPseuMeas::updateJacobians() {
    for(size_t i=1; i<timestamps_.size(); ++i) {
        const double delta_t = this->timestamps_[i] - this->timestamps_[i-1];
        const double dt22 = 0.5 * delta_t * delta_t;

        const gtsam::Matrix3& old_delVdelBiasAcc_ = this->dif_V_a_bias_[i-1];
        const gtsam::Matrix3& old_delPdelBiasAcc_ = this->dif_P_a_bias_[i-1];

        this->dif_P_a_bias_[i] = old_delPdelBiasAcc_ + old_delVdelBiasAcc_ * delta_t - dt22 * this->pseu_R_[i-1].matrix();
        this->dif_V_a_bias_[i] = old_delVdelBiasAcc_ - 0.5 * delta_t * this->pseu_R_[i-1].matrix();
    }
}

size_t ImuPseuMeas::getIdxInWinFrontCurTsp(const double tsp) const {    
    auto it_tplus = std::lower_bound(this->timestamps_.begin(), this->timestamps_.end(), tsp,
                    [](const double& t1, const double &t2) { return t1 < t2; });
    assert(it_tplus - this->timestamps_.begin() > 0);
    auto it_minus = it_tplus-1;
    return it_minus - this->timestamps_.begin();
}

InterpPseuPreint ImuPseuMeas::interpPseuMeas(const double tsp) const {
    /// 1.Search the index of the two states on both sides
    const size_t front_idx = this->getIdxInWinFrontCurTsp(tsp);
    const double front_tsp = this->timestamps_[front_idx];
    const double delta_t = this->timestamps_[front_idx+1] - front_tsp; 
    const double tau = tsp - front_tsp;
    const gtsam::Rot3& R1 = this->pseu_R_[front_idx];
    const gtsam::Vector3& Omega1 = this->pseu_gyr_[front_idx];
    const gtsam::Vector3& P1 = this->pseu_P_[front_idx];
    const gtsam::Vector3& V1 = this->pseu_V_[front_idx];
    const gtsam::Vector3& Acc1 = this->pseu_acc_[front_idx];

    const gtsam::Rot3& R2 = this->pseu_R_[front_idx+1];
    const gtsam::Vector3& Omega2 = this->pseu_gyr_[front_idx+1];
    const gtsam::Vector3& P2 = this->pseu_P_[front_idx+1];
    const gtsam::Vector3& V2 = this->pseu_V_[front_idx+1];
    const gtsam::Vector3& Acc2 = this->pseu_acc_[front_idx+1];

    const gtsam::Matrix3& H_log_R1_g_bias = this->dif_log_R_g_bias_[front_idx];
    const gtsam::Matrix3& H_P1_g_bias = this->dif_P_g_bias_[front_idx];
    const gtsam::Matrix3& H_V1_g_bias = this->dif_V_g_bias_[front_idx];
    const gtsam::Matrix3& H_P1_a_bias = this->dif_P_a_bias_[front_idx];
    const gtsam::Matrix3& H_V1_a_bias = this->dif_V_a_bias_[front_idx];

    const gtsam::Matrix3& H_log_R2_g_bias = this->dif_log_R_g_bias_[front_idx+1];
    const gtsam::Matrix3& H_P2_g_bias = this->dif_P_g_bias_[front_idx+1];
    const gtsam::Matrix3& H_V2_g_bias = this->dif_V_g_bias_[front_idx+1];
    const gtsam::Matrix3& H_P2_a_bias = this->dif_P_a_bias_[front_idx+1];
    const gtsam::Matrix3& H_V2_a_bias = this->dif_V_a_bias_[front_idx+1];

    /// 2.Initialize the interpolator, R pre-integration one, PV use one
    const gtsam::SharedNoiseModel Qc_model =  gtsam::noiseModel::Gaussian::Covariance(gtsam::Matrix::Identity(3,3));
    InterpRot GP_rot_interpolator = InterpRot(Qc_model, delta_t, tau);
    InterpPV  GP_pv_interpolator  = InterpPV(Qc_model, delta_t, tau);
    /// 3.Get the pre-integration result of the interpolated value, and the Jacobian
    ///  const Matrix3 a_nav_H_theta = R.matrix() * skewSymmetric(-a_body) * local.dexp();
    const gtsam::Matrix3 D_acc1_R1 = gtsam::skewSymmetric(-Acc1) * R1.matrix();
    const gtsam::Matrix3 D_acc2_R2 = gtsam::skewSymmetric(-Acc2) * R2.matrix();

    gtsam::Matrix3 HintR_1, HintR_2, HintR_3, HintR_4;
    const gtsam::Rot3 interp_R = GP_rot_interpolator.interpolateRot3(R1, Omega1, R2, Omega2, HintR_1, HintR_2, HintR_3, HintR_4);

    gtsam::Matrix3 HintP_1, HintP_2, HintP_3, HintP_4, HintP_5, HintP_6;
    const gtsam::Vector3 interp_P = GP_pv_interpolator.interpolateR3(P1, V1, Acc1, P2, V2, Acc2, 
                                                                    HintP_1, HintP_2, HintP_3, HintP_4, HintP_5, HintP_6);

    gtsam::Matrix3 HintV_1, HintV_2, HintV_3, HintV_4, HintV_5, HintV_6;
    const gtsam::Vector3 interp_V = GP_pv_interpolator.interpolateVel3(P1, V1, Acc1, P2, V2, Acc2, 
                                                                    HintV_1, HintV_2, HintV_3, HintV_4, HintV_5, HintV_6);
    
    /// 4.Query the Jacobians on both sides, then combine the interpolated Jacobian, get the Jacobian of the interpolated result relative to the bias, the covariance is directly approximated by the covariance at the previous index (TODO:check!!!)

    const gtsam::Matrix3 HintR_bias_g = HintR_1 * H_log_R1_g_bias - HintR_2 + HintR_3 * H_log_R2_g_bias - HintR_4;

    const gtsam::Matrix3 HintP_bias_g = HintP_1 * H_P1_g_bias + HintP_2 * H_V1_g_bias + HintP_3 * D_acc1_R1 * H_log_R1_g_bias +
                                        HintP_4 * H_P2_g_bias +  HintP_5 * H_V2_g_bias + HintP_6 * D_acc2_R2 * H_log_R2_g_bias;
    
    const gtsam::Matrix3 HintV_bias_g = HintV_1 * H_P1_g_bias + HintV_2 * H_V1_g_bias + HintV_3 * D_acc1_R1 * H_log_R1_g_bias +
                                        HintV_4 * H_P2_g_bias +  HintV_5 * H_V2_g_bias + HintV_6 * D_acc2_R2 * H_log_R2_g_bias;
                                    
    const gtsam::Matrix3 HintP_bias_a = HintP_1 * H_P1_a_bias + HintP_2 * H_V1_a_bias + HintP_3 * (-R1.matrix()) +
                                        HintP_4 * H_P2_a_bias + HintP_5 * H_V2_a_bias + HintP_6 * (-R2.matrix());

    const gtsam::Matrix3 HintV_bias_a = HintV_1 * H_P1_a_bias + HintV_2 * H_V1_a_bias + HintV_3 * (-R1.matrix()) +
                                        HintV_4 * H_P2_a_bias + HintV_5 * H_V2_a_bias + HintV_6 * (-R2.matrix());

    const double lamd1 = tau / delta_t;
    const gtsam::Matrix99 interp_preintMeasCov = (1-lamd1) * this->preintMeasCov_[front_idx] + lamd1 * this->preintMeasCov_[front_idx+1];
    const gtsam::Matrix66 interp_biasMeasCov = (1-lamd1) * this->biasMeasCov_[front_idx] + lamd1 * this->biasMeasCov_[front_idx+1];

    /// Note: Here we do not consider the modification of the bias after update to the pre-integration value, only consider the value and the Jacobian of the pre-integration relative to the prior bias

    return InterpPseuPreint(tsp-this->start_tsp_, interp_R, interp_P, interp_V, HintR_bias_g, HintP_bias_g, HintV_bias_g, HintP_bias_a, HintV_bias_a, 
                            interp_preintMeasCov, interp_biasMeasCov, prior_bias_, preint_params_ptr_);
}

InterpPseuPreint ImuPseuMeas::preintMeas() const {
    return this->interpPseuMeas(this->end_tsp_);
}

} // namespace preop 


