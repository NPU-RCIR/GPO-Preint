#pragma once

#include <iostream>
#include <algorithm>
#include <memory>
#include <numeric>
#include <gtsam/base/Vector.h>

namespace backend{

class ImuFormat{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    double timestamp_;
    gtsam::Vector3 acc_;
    gtsam::Vector3 gyo_;

    ImuFormat(const double time, const double a_x, const double a_y, const double a_z, const double g_x, const double g_y, const double g_z): timestamp_(time), 
            acc_(a_x, a_y, a_z), gyo_(g_x, g_y, g_z) {}

    ~ImuFormat() = default;

    inline double t() const { return timestamp_; }
    inline gtsam::Vector3 acc() const { return acc_; }
    inline gtsam::Vector3 gyo() const { return gyo_; }

public:
    using Ptr = std::shared_ptr<ImuFormat>;
    static Ptr MakeShared(const double time, const double a_x, const double a_y, const double a_z, const double g_x, const double g_y, const double g_z) {
        return std::make_shared<ImuFormat>(time, a_x, a_y, a_z, g_x, g_y, g_z);
    }

};

} // namespace backend