#pragma once

#include <gtsam/navigation/NavState.h>
#include <gtsam/navigation/ImuBias.h>

#include <ugpm/imu_preint.hpp>
#include <ugpm/preintegrationbase.hpp>
#include <ugpm/preintegrationparam.hpp>

namespace ugpm {

class UGPMeasurements: public PreintegrationBase
{
public:
    
    std::shared_ptr<ImuPreintegration> ugpm_preint_ptr_;

    gtsam::NavState deltaXij_;
    gtsam::Matrix3 delRdelBiasOmega_; ///< Jacobian of preintegrated rotation w.r.t. angular rate bias
    gtsam::Matrix3 delPdelBiasAcc_;   ///< Jacobian of preintegrated position w.r.t. acceleration bias
    gtsam::Matrix3 delPdelBiasOmega_; ///< Jacobian of preintegrated position w.r.t. angular rate bias
    gtsam::Matrix3 delVdelBiasAcc_;   ///< Jacobian of preintegrated velocity w.r.t. acceleration bias
    gtsam::Matrix3 delVdelBiasOmega_; ///< Jacobian of preintegrated velocity w.r.t. angular rate bias
    gtsam::Matrix9 preintMeasCov_; ///< COVARIANCE OF: [PreintROTATION PreintPOSITION PreintVELOCITY]
    ///< (first-order propagation from *measurementCovariance*).
    /// Default constructor for serialization and wrappers
    UGPMeasurements() {
        preintMeasCov_.setZero();
    }

    /**
     *  Constructor, initializes the class with no measurements
     *  @param p       Parameters, typically fixed in a single application
     *  @param biasHat Current estimate of acceleration and rotation rate biases
     */
    UGPMeasurements(const boost::shared_ptr<ugpm::UGPMParams>& p,
        const gtsam::imuBias::ConstantBias& biasHat = gtsam::imuBias::ConstantBias()): PreintegrationBase(p, biasHat){}

    /// Virtual destructor
    ~UGPMeasurements() override {
    }

    void updateValue(){
        auto temp_preint = ugpm_preint_ptr_->get(0, 0, p_->acc_bias_std, p_->gyr_bias_std);//acc_bias_std, gyr_bias_std
        // auto temp_preint = ugpm_preint_ptr_->get(0, 0, 0, 0);//acc_bias_std, gyr_bias_std
        deltaXij_ = gtsam::NavState(gtsam::Rot3(temp_preint.delta_R), temp_preint.delta_p, temp_preint.delta_v);
        delPdelBiasAcc_ = -temp_preint.d_delta_p_d_bf;
        delPdelBiasOmega_ = -temp_preint.d_delta_p_d_bw;
        delVdelBiasAcc_ = -temp_preint.d_delta_v_d_bf;
        delVdelBiasOmega_ = -temp_preint.d_delta_v_d_bw;
        delRdelBiasOmega_ = -temp_preint.d_delta_R_d_bw;
        preintMeasCov_ = temp_preint.cov;
        // p v cov
        // LOG(INFO) << "exchange p and v cov part";
        preintMeasCov_.block<3,3>(3,3) = temp_preint.cov.block<3,3>(6,6);
        preintMeasCov_.block<3,3>(6,6) = temp_preint.cov.block<3,3>(3,3);
        preintMeasCov_.block<3,3>(3,6) = temp_preint.cov.block<3,3>(6,3);
        preintMeasCov_.block<3,3>(6,3) = temp_preint.cov.block<3,3>(3,6);
        // R p v cov
        // LOG(INFO) << "exchange R and p, v cov part";
        preintMeasCov_.block<3,3>(0,3) = temp_preint.cov.block<3,3>(0,6);
        preintMeasCov_.block<3,3>(0,6) = temp_preint.cov.block<3,3>(0,3);
        preintMeasCov_.block<3,3>(3,0) = temp_preint.cov.block<3,3>(6,0);
        preintMeasCov_.block<3,3>(6,0) = temp_preint.cov.block<3,3>(3,0);
        
        deltaTij_ = temp_preint.dt;
    }

    /// @name Instance variables access
    /// @{
    NavState deltaXij() const override { return deltaXij_; }
    Rot3     deltaRij() const override { return deltaXij_.attitude(); }
    Vector3  deltaPij() const override { return deltaXij_.position(); }
    Vector3  deltaVij() const override { return deltaXij_.velocity(); }

    Matrix3  delRdelBiasOmega() const { return delRdelBiasOmega_; }
    Matrix3  delPdelBiasAcc() const { return delPdelBiasAcc_; }
    Matrix3  delPdelBiasOmega() const { return delPdelBiasOmega_; }
    Matrix3  delVdelBiasAcc() const { return delVdelBiasAcc_; }
    Matrix3  delVdelBiasOmega() const { return delVdelBiasOmega_; }

    /// print
    void print(const std::string& s = "Preintegrated Measurements:") const override{
        std::cout << "    preintMeasCov \n[" << preintMeasCov_ << "]" << std::endl;
        std::cout << "    preintMeas \n[" << deltaXij_ << "]" << std::endl;
        std::cout << "    delPdelBiasOmega_ \n[" << delPdelBiasOmega_ << "]" << std::endl;
        std::cout << "    delVdelBiasOmega_ \n[" << delVdelBiasOmega_ << "]" << std::endl;
    }

    /// equals
    bool equals(const UGPMeasurements& other, double tol = 1e-9) const{
        return p_->equals(*other.p_, tol) && std::abs(deltaTij_ - other.deltaTij_) < tol
        && biasHat_.equals(other.biasHat_, tol)
        && deltaXij_.equals(other.deltaXij_, tol)
        && gtsam::equal_with_abs_tol(delRdelBiasOmega_, other.delRdelBiasOmega_, tol)
        && gtsam::equal_with_abs_tol(delPdelBiasAcc_, other.delPdelBiasAcc_, tol)
        && gtsam::equal_with_abs_tol(delPdelBiasOmega_, other.delPdelBiasOmega_, tol)
        && gtsam::equal_with_abs_tol(delVdelBiasAcc_, other.delVdelBiasAcc_, tol)
        && gtsam::equal_with_abs_tol(delVdelBiasOmega_, other.delVdelBiasOmega_, tol);

    }

    gtsam::Vector9 biasCorrectedDelta(const gtsam::imuBias::ConstantBias& bias_i, gtsam::OptionalJacobian<9, 6> H = boost::none) const override{
        // Correct deltaRij, derivative is delRdelBiasOmega_
        const gtsam::imuBias::ConstantBias biasIncr = bias_i - biasHat_;
        // const gtsam::imuBias::ConstantBias biasIncr =  biasHat_ - bias_i;
        gtsam::Matrix3 D_correctedRij_bias;
        const gtsam::Vector3 biasInducedOmega = delRdelBiasOmega_ * biasIncr.gyroscope();
        const gtsam::Rot3 correctedRij = deltaRij().expmap(biasInducedOmega, boost::none,
            H ? &D_correctedRij_bias : 0);
        if (H)
            D_correctedRij_bias *= delRdelBiasOmega_;

        gtsam::Vector9 xi;
        gtsam::Matrix3 D_dR_correctedRij;
        // TODO(frank): could line below be simplified? It is equivalent to
        //   LogMap(deltaRij_.compose(Expmap(biasInducedOmega)))
        gtsam::NavState::dR(xi) = gtsam::Rot3::Logmap(correctedRij, H ? &D_dR_correctedRij : 0);
        gtsam::NavState::dP(xi) = deltaPij() + delPdelBiasAcc_ * biasIncr.accelerometer()
            + delPdelBiasOmega_ * biasIncr.gyroscope();
        gtsam::NavState::dV(xi) = deltaVij() + delVdelBiasAcc_ * biasIncr.accelerometer()
            + delVdelBiasOmega_ * biasIncr.gyroscope();

        if (H) {
            gtsam::Matrix36 D_dR_bias, D_dP_bias, D_dV_bias;
            D_dR_bias << Z_3x3, D_dR_correctedRij * D_correctedRij_bias;
            D_dP_bias << delPdelBiasAcc_, delPdelBiasOmega_;
            D_dV_bias << delVdelBiasAcc_, delVdelBiasOmega_;
            (*H) << D_dR_bias, D_dP_bias, D_dV_bias;
        }
        return xi;
    }
    
    /// Return pre-integrated measurement covariance
    gtsam::Matrix preintMeasCov() const { return preintMeasCov_; }


    private:
        /** Serialization function */
    friend class boost::serialization::access;
    template<class ARCHIVE>
    void serialize(ARCHIVE & ar, const unsigned int /*version*/) {
        namespace bs = ::boost::serialization;
        ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(PreintegrationBase);
        ar & BOOST_SERIALIZATION_NVP(deltaXij_);
        ar & BOOST_SERIALIZATION_NVP(delRdelBiasOmega_);
        ar & BOOST_SERIALIZATION_NVP(delPdelBiasAcc_);
        ar & BOOST_SERIALIZATION_NVP(delPdelBiasOmega_);
        ar & BOOST_SERIALIZATION_NVP(delVdelBiasAcc_);
        ar & BOOST_SERIALIZATION_NVP(delVdelBiasOmega_);
    }

    public:
    GTSAM_MAKE_ALIGNED_OPERATOR_NEW

};

    

}//namespace ugpm

