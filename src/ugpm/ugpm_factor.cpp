#include <ugpm/ugpm_factor.hpp>

namespace ugpm {

UGPMFactor::UGPMFactor(Key pose_i, Key vel_i, Key pose_j, Key vel_j, Key bias,
const ugpm::UGPMeasurements& pim) :
Base(noiseModel::Gaussian::Covariance(pim.preintMeasCov_), pose_i, vel_i,
    pose_j, vel_j, bias), UGPM_(pim) {
}

//------------------------------------------------------------------------------
NonlinearFactor::shared_ptr UGPMFactor::clone() const {
return boost::static_pointer_cast<NonlinearFactor>(
    NonlinearFactor::shared_ptr(new This(*this)));
}

//------------------------------------------------------------------------------
std::ostream& operator<<(std::ostream& os, const UGPMFactor& f) {
    f.UGPM_.print("preintegrated measurements:\n");
    os << "  noise model sigmas: " << f.noiseModel_->sigmas().transpose();
    return os;
}

//------------------------------------------------------------------------------
void UGPMFactor::print(const std::string& s, const KeyFormatter& keyFormatter) const {
    std::cout << (s.empty() ? s : s + "\n") << "ImuFactor(" << keyFormatter(this->key<1>())
        << "," << keyFormatter(this->key<2>()) << "," << keyFormatter(this->key<3>())
        << "," << keyFormatter(this->key<4>()) << "," << keyFormatter(this->key<5>())
        << ")\n";
    std::cout << *this << std::endl;
}

//------------------------------------------------------------------------------
bool UGPMFactor::equals(const NonlinearFactor& other, double tol) const {
    const This *e = dynamic_cast<const This*>(&other);
    const bool base = Base::equals(*e, tol);
    const bool pim = UGPM_.equals(e->UGPM_, tol);
    return e != nullptr && base && pim;
}

//------------------------------------------------------------------------------
Vector UGPMFactor::evaluateError(const Pose3& pose_i, const Vector3& vel_i,
    const Pose3& pose_j, const Vector3& vel_j,
    const imuBias::ConstantBias& bias_i, boost::optional<Matrix&> H1,
    boost::optional<Matrix&> H2, boost::optional<Matrix&> H3,
    boost::optional<Matrix&> H4, boost::optional<Matrix&> H5) const {
return UGPM_.computeErrorAndJacobians(pose_i, vel_i, pose_j, vel_j, bias_i,
    H1, H2, H3, H4, H5);
}

} // namespace ugpm