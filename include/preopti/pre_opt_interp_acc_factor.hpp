/**
 * @file pre_opt_interp_acc_factor.hpp
 * @author Zhixiang Wang
 * @version 0.1
 * @date 2025-10-30
 * 
 * @copyright Copyright (c) 2025
 * 
 */

#pragma once

#include <gtsam/nonlinear/NonlinearFactor.h>
#include <gp/wnoj/gp_wnoj_interp_r3.hpp>

namespace preopt{
    
class PreOptInterpAccFactor: public gtsam::NoiseModelFactorN<gtsam::Vector3, gtsam::Vector3, gtsam::Vector3, 
                                                            gtsam::Vector3, gtsam::Vector3, gtsam::Vector3> {

protected:
    /* data */
    gp::GPWNOJInterpR3 GPbase_;
    gtsam::Vector3 measured_acc_;
    gtsam::Rot3 interp_R_;

    // verbosity handling for Cheirality Exceptions
    bool throwCheirality_;    ///< If true, rethrows Cheirality exceptions (default: false)
    bool verboseCheirality_;  ///< If true, prints text for Cheirality exceptions (default: false)

    typedef PreOptInterpAccFactor This;
    typedef gtsam::NoiseModelFactorN<gtsam::Vector3, gtsam::Vector3, gtsam::Vector3, 
                                    gtsam::Vector3, gtsam::Vector3, gtsam::Vector3> Base;
    typedef gp::GPWNOJInterpR3 GPBase;
public:
    /// shorthand for a smart pointer to a factor
    typedef boost::shared_ptr<This> shared_ptr;

    PreOptInterpAccFactor(){};
    PreOptInterpAccFactor(const gtsam::Vector3& measured_acc, const gtsam::Rot3& interp_R, const gtsam::SharedNoiseModel& acc_nosise, 
                        gtsam::Key r1, gtsam::Key v1, gtsam::Key a1, gtsam::Key r2,  gtsam::Key v2, gtsam::Key a2,
                        const gtsam::SharedNoiseModel& Qc_model, double delta_t, double tau,  bool throwCheirality = false, bool verboseCheirality = false) : 
                        Base(acc_nosise, r1, v1, a1, r2, v2, a2), GPbase_(Qc_model, delta_t, tau), measured_acc_(measured_acc), interp_R_(interp_R),
                        throwCheirality_(throwCheirality), verboseCheirality_(verboseCheirality) {};
    virtual ~PreOptInterpAccFactor() {};

    /// Evaluate error h(x)-z and optionally derivatives
    gtsam::Vector evaluateError(const gtsam::Vector3& r1, const gtsam::Vector3& v1, const gtsam::Vector3& a1,
      const gtsam::Vector3& r2, const gtsam::Vector3& v2, const gtsam::Vector3& a2,  
      boost::optional<gtsam::Matrix&> H1 = boost::none, boost::optional<gtsam::Matrix&> H2 = boost::none,
      boost::optional<gtsam::Matrix&> H3 = boost::none, boost::optional<gtsam::Matrix&> H4 = boost::none,
      boost::optional<gtsam::Matrix&> H5 = boost::none, boost::optional<gtsam::Matrix&> H6 = boost::none) const;

      /** return the measurement */
    const gtsam::Vector3& measured() const {
        return measured_acc_;
    }

      /// @return a deep copy of this factor
    virtual gtsam::NonlinearFactor::shared_ptr clone() const {
        return boost::static_pointer_cast<gtsam::NonlinearFactor>(
            gtsam::NonlinearFactor::shared_ptr(new This(*this))); 
    }

    void print(const std::string& s = "", const gtsam::KeyFormatter& keyFormatter = gtsam::DefaultKeyFormatter) const {
        std::cout << s << "PreOptInterpAccFactor, z = "; 
        gtsam::traits<gtsam::Vector3>::Print(measured_acc_);
        Base::print("", keyFormatter);
        GPbase_.print("Measurement taken from: ");
    }

    /// equals
    virtual bool equals(const gtsam::NonlinearFactor& p, double tol = 1e-9) const {
        const This *e = dynamic_cast<const This*>(&p);
        return e && Base::equals(p, tol)
            && GPbase_.equals(e->GPbase_)
            && gtsam::traits<gtsam::Vector3>::Equals(this->measured_acc_, e->measured_acc_, tol)
            && gtsam::traits<gtsam::Rot3>::Equals(this->interp_R_, e->interp_R_, tol)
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
        ar & BOOST_SERIALIZATION_NVP(measured_acc_);
        ar & BOOST_SERIALIZATION_NVP(interp_R_);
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
struct traits<preopt::PreOptInterpAccFactor> :
    public Testable<preopt::PreOptInterpAccFactor> {};
}

