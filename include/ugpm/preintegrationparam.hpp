#pragma once

#include <boost/make_shared.hpp>
#include <gtsam/geometry/Pose3.h>
#include <gtsam/base/Matrix.h>

#include <ugpm/ugpm_types.hpp>


namespace ugpm {

struct UGPMParams
{
    ugpm::PreintOption preint_opt;
    ugpm::PreintPrior preint_prior;
    gtsam::Vector3 n_gravity; ///< Gravity vector in nav frame
    double acc_bias_std;
    double gyr_bias_std;
    boost::optional<gtsam::Vector3> omegaCoriolis;  ///< Coriolis constant
    boost::optional<gtsam::Pose3> body_P_sensor;    ///< The pose of the sensor in the body frame
    bool use2ndOrderCoriolis; ///< Whether to use second order Coriolis integration
    UGPMParams(const gtsam::Vector3& n_gravity):n_gravity(n_gravity) {}
    // acc_var gyr_var setup in imu_data
    bool equals(const UGPMParams& other, double tol) const {
        return gtsam::equal_with_abs_tol(n_gravity, other.n_gravity, tol) && use2ndOrderCoriolis == other.use2ndOrderCoriolis;                   
    }

    static boost::shared_ptr<UGPMParams> MakeSharedU(double g = 9.81) {
        return boost::shared_ptr<UGPMParams>(new UGPMParams(gtsam::Vector3(0, 0, -g)));
    }
};

}  // namespace ugpm
