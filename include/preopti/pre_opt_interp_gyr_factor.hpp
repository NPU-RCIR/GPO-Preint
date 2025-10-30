/**
 * @file pre_opt_interp_gyr_factor.hpp
 * @author Zhixiang Wang
 * @version 0.1
 * @date 2025-10-30
 * 
 * @copyright Copyright (c) 2025
 * 
 */

#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>

#include <gp/wnoa/gp_wnoa_interp_rot3.hpp>
// #include <gp/wnoj/gp_wnoj_interp_r3.hpp>

namespace preopt{
    
class PreOptInterpGyrFactor: public gtsam::NoiseModelFactorN<gtsam::Rot3, gtsam::Vector3, gtsam::Rot3, gtsam::Vector3> {

protected:
    /* data */
    gp::GPWNOAInterpRot3 GPbase_;
    gtsam::Vector3 measured_;

    // verbosity handling for Cheirality Exceptions
    bool throwCheirality_;    ///< If true, rethrows Cheirality exceptions (default: false)
    bool verboseCheirality_;  ///< If true, prints text for Cheirality exceptions (default: false)

    typedef PreOptInterpGyrFactor This;
    typedef gtsam::NoiseModelFactorN<gtsam::Rot3, gtsam::Vector3, gtsam::Rot3, gtsam::Vector3> Base;
    typedef gp::GPWNOAInterpRot3 GPBase;
public:
    /// shorthand for a smart pointer to a factor
    typedef boost::shared_ptr<This> shared_ptr;

    PreOptInterpGyrFactor(){};
    PreOptInterpGyrFactor(const gtsam::Vector3& measured, const gtsam::SharedNoiseModel& gyr_nosise, 
                        gtsam::Key rot1, gtsam::Key omega1, gtsam::Key rot2, gtsam::Key omega2, 
                        const gtsam::SharedNoiseModel& Qc_model, double delta_t, double tau, 
                        bool throwCheirality = false, bool verboseCheirality = false) : 
                        Base(gyr_nosise, rot1, omega1, rot2, omega2), GPbase_(Qc_model, delta_t, tau), 
                        measured_(measured), throwCheirality_(throwCheirality), verboseCheirality_(verboseCheirality) {};
    virtual ~PreOptInterpGyrFactor() {};

    /// Evaluate error h(x)-z and optionally derivatives
    gtsam::Vector evaluateError(const gtsam::Rot3& rot1, const gtsam::Vector3& omega1, const gtsam::Rot3& rot2,
      const gtsam::Vector3& omega2, boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none) const;

      /** return the measurement */
    const gtsam::Vector3& measured() const {
        return measured_;
    }

      /// @return a deep copy of this factor
    virtual gtsam::NonlinearFactor::shared_ptr clone() const {
        return boost::static_pointer_cast<gtsam::NonlinearFactor>(
            gtsam::NonlinearFactor::shared_ptr(new This(*this))); 
    }

    void print(const std::string& s = "", const gtsam::KeyFormatter& keyFormatter = gtsam::DefaultKeyFormatter) const {
        std::cout << s << "PreOptInterpGyrFactor, z = "; 
        gtsam::traits<gtsam::Vector3>::Print(measured_);
        Base::print("", keyFormatter);
        GPbase_.print("Measurement taken from: ");
    }

    /// equals
    virtual bool equals(const gtsam::NonlinearFactor& p, double tol = 1e-9) const {
        const This *e = dynamic_cast<const This*>(&p);
        return e && Base::equals(p, tol)
            && GPbase_.equals(e->GPbase_)
            && gtsam::traits<gtsam::Vector3>::Equals(this->measured_, e->measured_, tol)
            && this->throwCheirality_ == e->throwCheirality_
            && this->verboseCheirality_ == e->verboseCheirality_;
    }

private:
    /// Serialization function
    friend class boost::serialization::access;
    template<class ARCHIVE>
    void serialize(ARCHIVE & ar, const unsigned int version) {
        ar & BOOST_SERIALIZATION_BASE_OBJECT_NVP(Base);
        ar & BOOST_SERIALIZATION_NVP(GPbase_);
        ar & BOOST_SERIALIZATION_NVP(measured_);
        ar & BOOST_SERIALIZATION_NVP(throwCheirality_);
        ar & BOOST_SERIALIZATION_NVP(verboseCheirality_);
    }

public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
};

} // namespace preopt

/// traits
namespace gtsam {
template<>
struct traits<preopt::PreOptInterpGyrFactor> :
    public Testable<preopt::PreOptInterpGyrFactor> {};
}

