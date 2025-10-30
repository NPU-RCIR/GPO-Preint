/**
 * @file imu_pseudo_meas.hpp
 * @author Zhixiang Wang
 * @version 0.1
 * @date 2025-10-30
 * 
 * @copyright Copyright (c) 2025
 * 
 */

#pragma once

#include <vector>
#include <memory>
#include <gtsam/base/Matrix.h>
#include <gtsam/geometry/Rot3.h>
#include <gtsam/base/Vector.h>
#include <gtsam/navigation/ImuBias.h>

#include <gtsam/nonlinear/NonlinearFactorGraph.h>
#include <gtsam/nonlinear/LevenbergMarquardtOptimizer.h>
#include <gtsam/nonlinear/LevenbergMarquardtParams.h>
#include <gtsam/nonlinear/DoglegOptimizer.h>
#include <gtsam/nonlinear/GaussNewtonOptimizer.h>
#include <gtsam/inference/Symbol.h>
#include <gtsam/navigation/NavState.h>

#include <glog/logging.h>

#include <types/imu_format.hpp>

#include <gtsam_ext/combined_IMU_factor_n.hpp>
#include <gp/wnoa/gp_wnoa_interp_rot3.hpp>
#include <gp/wnoa/gp_wnoa_prior_rot3.hpp>
#include <gp/wnoj/gp_wnoj_interp_r3.hpp>
#include <gp/wnoj/gp_wnoj_prior_r3.hpp>

#include <preopti/pre_opt_interp_acc_factor.hpp>
#include <preopti/pre_opt_interp_gyr_factor.hpp>

namespace preopt{

    using gtsam::symbol_shorthand::R;
    using gtsam::symbol_shorthand::O;
    using gtsam::symbol_shorthand::P;
    using gtsam::symbol_shorthand::V;
    using gtsam::symbol_shorthand::A;

    using PreintMeasurement = gtsam::PreintegratedCombinedMeasurementsN;
    using PreintParams = gtsam::PreintegrationCombinedParamsN;
    using GyrGPPrior = gp::GPWNOAPriorRot3;
    using AccGPPrior = gp::GPWNOJPriorR3;

class InterpPseuPreint{
public:

private:
    double deltaTij_;

    gtsam::Rot3     interp_R_;
    gtsam::Vector3  interp_P_;
    gtsam::Vector3  interp_V_;

    gtsam::Matrix3 dif_log_R_g_bias_;
    gtsam::Matrix3 dif_P_g_bias_;
    gtsam::Matrix3 dif_V_g_bias_;
    gtsam::Matrix3 dif_P_a_bias_;
    gtsam::Matrix3 dif_V_a_bias_;

    gtsam::Matrix99 preintMeasCov_;
    gtsam::Matrix66 biasMeasCov_;

    gtsam::imuBias::ConstantBias prior_bias_;

    boost::shared_ptr<PreintParams>  preint_params_ptr_;

public:
    InterpPseuPreint(){};

    InterpPseuPreint(double deltaTij, const gtsam::Rot3& interp_R, const gtsam::Vector3& interp_P, const gtsam::Vector3& interp_V,
                  const gtsam::Matrix3& H_log_R_bias_g, const gtsam::Matrix3& H_P_bias_g, const gtsam::Matrix3& H_V_bias_g, 
                  const gtsam::Matrix3& H_P_bias_a, const gtsam::Matrix3& H_V_bias_a, const gtsam::Matrix99& preintMeasCov, const gtsam::Matrix66& biasMeasCov,
                  const gtsam::imuBias::ConstantBias& prior_bias, const boost::shared_ptr<PreintParams> preint_params_ptr): deltaTij_(deltaTij), 
                  interp_R_(interp_R), interp_P_(interp_P), interp_V_(interp_V), dif_log_R_g_bias_(H_log_R_bias_g), dif_P_g_bias_(H_P_bias_g), 
                  dif_V_g_bias_(H_V_bias_g), dif_P_a_bias_(H_P_bias_a), dif_V_a_bias_(H_V_bias_a), preintMeasCov_(preintMeasCov), biasMeasCov_(biasMeasCov),
                  prior_bias_(prior_bias), preint_params_ptr_(preint_params_ptr) {};

    InterpPseuPreint(const InterpPseuPreint& interp_pseu_preint): deltaTij_(interp_pseu_preint.deltaTij_), interp_R_(interp_pseu_preint.interp_R_), interp_P_(interp_pseu_preint.interp_P_), 
                    interp_V_(interp_pseu_preint.interp_V_),  dif_log_R_g_bias_(interp_pseu_preint.dif_log_R_g_bias_), dif_P_g_bias_(interp_pseu_preint.dif_P_g_bias_), 
                    dif_V_g_bias_(interp_pseu_preint.dif_V_g_bias_), dif_P_a_bias_(interp_pseu_preint.dif_P_a_bias_), dif_V_a_bias_(interp_pseu_preint.dif_V_a_bias_), 
                    preintMeasCov_(interp_pseu_preint.preintMeasCov_), biasMeasCov_(interp_pseu_preint.biasMeasCov_), prior_bias_(interp_pseu_preint.prior_bias_), 
                    preint_params_ptr_(interp_pseu_preint.preint_params_ptr_) {};
    
    ~InterpPseuPreint() = default;

    const gtsam::imuBias::ConstantBias& biasHat() const { return this->prior_bias_; }
    const boost::shared_ptr<PreintParams> p() const { return preint_params_ptr_; }

    const gtsam::Matrix3& difRbg() const { return this->dif_log_R_g_bias_; }
    const gtsam::Matrix3& difPbg() const { return this->dif_P_g_bias_; }
    const gtsam::Matrix3& difVbg() const { return this->dif_V_g_bias_; }
    const gtsam::Matrix3& difPba() const { return this->dif_P_a_bias_; }
    const gtsam::Matrix3& difVba() const { return this->dif_V_a_bias_; }

    const gtsam::Rot3& pseuR() const { return interp_R_; }
    const gtsam::Vector3& pseuP() const { return interp_P_; }
    const gtsam::Vector3& pseuV() const { return interp_V_; }

    const double& deltaTij() const { return deltaTij_; }

    const gtsam::Matrix99& preintMeasCov() const { return preintMeasCov_; }
    const gtsam::Matrix66& biasMeasCov() const { return biasMeasCov_; }

    Eigen::Matrix<double, 15, 15> combinedCov() const;

    

    gtsam::Vector9 biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, 
                                      gtsam::OptionalJacobian<9, 6> H = boost::none) const;

    /// Predict state at time j
    gtsam::NavState predict(
        const gtsam::NavState& state_i, 
        const gtsam::imuBias::ConstantBias& bias_i,
        gtsam::OptionalJacobian<9, 9> H1 = boost::none,
        gtsam::OptionalJacobian<9, 6> H2 = boost::none) const;

    /// Calculate error given navStates
    gtsam::Vector9 computeError(
        const gtsam::NavState& state_i, 
        const gtsam::NavState& state_j,
        const gtsam::imuBias::ConstantBias& bias_i,
        gtsam::OptionalJacobian<9, 9> H1 = boost::none, 
        gtsam::OptionalJacobian<9, 9> H2 = boost::none,
        gtsam::OptionalJacobian<9, 6> H3 = boost::none) const;

    /**
     * Compute errors w.r.t. preintegrated measurements and jacobians
     * wrt pose_i, vel_i, bias_i, pose_j, bias_j
     */
    gtsam::Vector9 computeErrorAndJacobians(
        const gtsam::Pose3& pose_i, 
        const gtsam::Vector3& vel_i,
        const gtsam::Pose3& pose_j, 
        const gtsam::Vector3& vel_j,
        const gtsam::imuBias::ConstantBias& bias_i, 
        gtsam::OptionalJacobian<9, 6> H1 = boost::none,
        gtsam::OptionalJacobian<9, 3> H2 = boost::none,
        gtsam::OptionalJacobian<9, 6> H3 = boost::none, 
        gtsam::OptionalJacobian<9, 3> H4 = boost::none,
        gtsam::OptionalJacobian<9, 6> H5 = boost::none) const;
 

public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};

/* *************************************************************************************************/

class ImuPseuMeas{
public:

    using InterpRot = gp::GPWNOAInterpRot3;
    using InterpPV = gp::GPWNOJInterpR3;
    using ImuTypePtr = backend::ImuFormat::Ptr;

    using Ptr = std::shared_ptr<ImuPseuMeas>;
    static Ptr MakeShared(const gtsam::imuBias::ConstantBias& bias, const boost::shared_ptr<PreintParams>& p, const double start_tsp, const double end_tsp);
public:
    // timestamps
    std::vector<double>         timestamps_;

    // Pseudo measurements
    std::vector<gtsam::Vector3> pseu_gyr_;
    std::vector<gtsam::Vector3> pseu_acc_;

    std::vector<gtsam::Rot3>    pseu_R_;
    std::vector<gtsam::Vector3> pseu_P_;
    std::vector<gtsam::Vector3> pseu_V_;

    // Jacobians
    std::vector<gtsam::Matrix3> dif_log_R_g_bias_;
    std::vector<gtsam::Matrix3> dif_P_g_bias_;
    std::vector<gtsam::Matrix3> dif_V_g_bias_;
    std::vector<gtsam::Matrix3> dif_P_a_bias_;
    std::vector<gtsam::Matrix3> dif_V_a_bias_;

    // Covariance Matrices
    std::vector<gtsam::Matrix99> preintMeasCov_;
    std::vector<gtsam::Matrix66> biasMeasCov_;

    // Prior bias when preintegration, used if bias is updated.
    gtsam::imuBias::ConstantBias prior_bias_;

    boost::shared_ptr<PreintParams>  preint_params_ptr_;
    PreintMeasurement pimActual_;

    const double start_tsp_;
    const double end_tsp_;

public:
    ImuPseuMeas(const gtsam::imuBias::ConstantBias& bias, const boost::shared_ptr<PreintParams>& p, const double start_tsp, const double end_tsp);

    ~ImuPseuMeas() = default;

    // Vector3 acc = biasHat_.correctAccelerometer(measuredAcc);
    // Vector3 omega = biasHat_.correctGyroscope(measuredOmega);
    void appendRawImuMeasurement(const double tsp, const gtsam::Vector3& gyr, const gtsam::Vector3& acc);

    void preAppendMeasurement(const gtsam::Vector3& gyr, const gtsam::Vector3& acc);
    void postAppendMeasurement(const gtsam::Vector3& gyr, const gtsam::Vector3& acc);

    void appendImuBatch(const std::vector<ImuTypePtr>& imu_batch_ref);

    /// Use the acceleration and gyroscope factors to optimize, get a better pre-integration trajectory, here should use the covariance related to Qc
    void preOpti(const gtsam::SharedNoiseModel &acc_noise, const gtsam::SharedNoiseModel &gyr_noise,
                const gtsam::SharedNoiseModel &gp_prior_noise_a, const gtsam::SharedNoiseModel &gp_prior_noise_g);

    void updateJacobians();
    
    size_t getIdxInWinFrontCurTsp(const double tsp) const;

    /// @brief  
    /// @param tsp 
    /// @return 
    InterpPseuPreint interpPseuMeas(const double tsp) const;

    InterpPseuPreint preintMeas() const;

    const double deltaTij() const { return end_tsp_ - start_tsp_; }

public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};
} // namespace preopt