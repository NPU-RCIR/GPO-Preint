#pragma once

#include <iostream>
#include <algorithm>
#include <memory>
#include <numeric>
#include <Eigen/Dense>

namespace ugpm {

using Vec2 = Eigen::Matrix<double, 2, 1>;
using Vec3 = Eigen::Matrix<double, 3, 1>;
using Vec9 = Eigen::Matrix<double, 9, 1>;
using Vec18 = Eigen::Matrix<double, 18, 1>;
using VecX = Eigen::Matrix<double, Eigen::Dynamic, 1>;
using RowX = Eigen::Matrix<double, 1, Eigen::Dynamic>;

using Row9 = Eigen::Matrix<double, 1, 9>;

using Mat3 = Eigen::Matrix<double, 3, 3>;
using Mat6 = Eigen::Matrix<double, 6, 6>;
using Mat9 = Eigen::Matrix<double, 9, 9>;
using MatX = Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic>;

using Mat3_2 = Eigen::Matrix<double, 3, 2>;
using Mat3_6 = Eigen::Matrix<double, 3, 6>;
using Mat3_9 = Eigen::Matrix<double, 3, 9>;

using Mat9_3 = Eigen::Matrix<double, 9, 3>;
using Mat9_6 = Eigen::Matrix<double, 9, 6>;

// Preintegration methods
enum PreintType {LPM, UGPM};

// Data structure to store individual measurements (can be acc or gyr data)
struct ImuSample {
    double t;
    double data[3];
    const Vec3 toVec3() const {
        return Eigen::Map<const Vec3>(data);
    }
    double tsp() const {
        return t;
    }
};

struct PreintOption {
    double min_freq = 500;
    PreintType type = UGPM;
    double quantum = -1;
    double state_freq = 50.0;
    bool correlate = true;
};

struct PreintPrior {
    std::vector<double> acc_bias = {0,0,0};
    std::vector<double> gyr_bias = {0,0,0};
};

struct GPSeHyper {
    // Lengthscale squared (zhixiang wang: squared lengthscale)
    double l2;
    // Sigma squared of the signal (in front of exponential)
    double sf2;
    // Sigma squared of measurement noise
    double sz2;
    // Mean of signal
    double mean;
};

static inline PreintType strToPreintType(std::string type)
{
    std::transform(type.begin(), type.end(), type.begin(), [](unsigned char c){ return std::tolower(c); });
    PreintType output;
    if(type == "lpm") output = LPM;
    else if(type == "ugpm") output = UGPM;
    else
    {
        throw std::range_error("The type of preintegration method is unknown, program stopping now");
    }
    return output;
}

static inline Vec3 stdToVec3(const std::vector<double>& v)
{
    Vec3 output;
    output << v[0], v[1], v[2];
    return output;
}

// Function to sort indexes
// Function to sort indexes
template <typename T>
static std::vector<int> sortIndexes(const std::vector<T> &v) {

    // initialize original index locations
    std::vector<int> idx(v.size());
    std::iota(idx.begin(), idx.end(), 0); 

    // sort indexes based on comparing values in v
    std::sort(idx.begin(), idx.end(),
        [&v](int i1, int i2) {return v[i1] < v[i2];});

    return idx;
}

// Data structure to store a collection of IMU measurements
class ImuData {
public:
    ImuData() = default;
    ImuData(const ImuData& imu_data):
        t_offset(imu_data.t_offset), acc(imu_data.acc), gyr(imu_data.gyr),
        acc_var(imu_data.acc_var), gyr_var(imu_data.gyr_var) {};
    bool checkFrequency() const {
        bool output = true;
        // Get min and max delta t for both the acc and gyr data
        double min_acc_dt = 1e10;
        double max_acc_dt = -1e10;
        for(size_t i = 0; i < acc.size()-1; ++i)
        {
            double dt = acc[i+1].t - acc[i].t;
            if(dt < min_acc_dt) min_acc_dt = dt;
            if(dt > max_acc_dt) max_acc_dt = dt;
        }
        double min_gyr_dt = 1e10;
        double max_gyr_dt = -1e10;
        for(size_t i = 0; i < gyr.size()-1; ++i)
        {
            double dt = gyr[i+1].t - gyr[i].t;
            if(dt < min_gyr_dt) min_gyr_dt = dt;
            if(dt > max_gyr_dt) max_gyr_dt = dt;
        }

        if(min_acc_dt < 0)
        {
            std::cout << "WARNING: Accelerometer data is not sorted in time" << std::endl;
            output = false;
        }
        if(min_gyr_dt < 0)
        {
            std::cout << "WARNING: Gyroscope data is not sorted in time" << std::endl;
            output = false;
        }
        double range_acc_dt = max_acc_dt - min_acc_dt;
        double range_gyr_dt = max_gyr_dt - min_gyr_dt;
        if ( (range_acc_dt/max_acc_dt > 0.1) || (range_gyr_dt/max_gyr_dt > 0.1) )
        {
            std::cout << "WARNING: Accelerometer or gyroscope data is not sampled at a constant frequency" << std::endl;
            std::cout << "\tMin \\ max delta time for acc " << min_acc_dt << " \\ " << max_acc_dt << std::endl;
            std::cout << "\tMin \\ max delta time for gyr " << min_gyr_dt << " \\ " << max_gyr_dt << std::endl;
            output = false;
        }
        return output;
    }
    // Return the collection of samples in between the two timestamps
    ImuData get(double from, double to) const {
        // Check if the query interval makes sense
        if(from <= to)
        {
            ImuData output;

            output.t_offset = t_offset;
            output.acc_var = acc_var;
            output.gyr_var = gyr_var;
            output.acc = get(acc, from, to);
            output.gyr = get(gyr, from, to);
            return output;
        }
        // If the query inteval does not make sense throw an exception
        else
        {
            throw std::invalid_argument("The argument of ImuData::Get are not consistent");
        }
    }
    
    void print() const {
        std::cout << "Imu data with offset of " << t_offset << std::endl;
        std::cout << "  Accelerometer data (" << acc.size() << " samples with std = " << sqrt(acc_var) << ")" << std::endl;
        for(const auto& a : acc)
        {
            std::cout << "      t = " << a.t << ":    "
                    << a.data[0] << "    "
                    << a.data[1] << "    "
                    << a.data[2] << std::endl;
        }
        std::cout << "  Gyroscope data (" << gyr.size() << " samples with std = " << sqrt(gyr_var) << ")" << std::endl;
        for(const auto& g : gyr)
        {
            std::cout << "      t = " << g.t << ":    " 
                    << g.data[0] << "    "
                    << g.data[1] << "    "
                    << g.data[2] << std::endl;
        }
    }

public:
    // Offset in second for every sample timestamps
    double t_offset;
    // Vectors of samples
    std::vector<ImuSample> acc;
    std::vector<ImuSample> gyr;
    // Noise specification (assuming same on 3 axis)
    double acc_var;
    double gyr_var;

private:
    // Return the collection of samples in between the two timestamps
    std::vector<ImuSample> get(const std::vector<ImuSample>& samples, double from, double to) const
    {
        std::vector<ImuSample> output;
        if(from >= to)
        {
            std::cout << "WARNING: Trying to get IMU data from a time range null or negative" << std::endl;
            return output;
        }

        // TODO: could be optimised (keeping an internal pointer for repetitive calls instead for looping through all the data)
        size_t i = 0;
        bool loop = true;
        while(loop) {
            if(samples[i].t > from){
                if(samples[i].t < to){
                    output.push_back(samples[i]);
                }
                else{
                    loop = false;
                }
            }
            if(i < (samples.size() - 1) ){
                i++;
            }
            else{
                loop = false;
            }
        }
        return output;
    }
};

// Structure to store the different elements of a preintegrated measurement
class PreintMeasBasic{
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    Mat3 delta_R;
    Vec3 delta_v;
    Vec3 delta_p;
    double dt; 
    double dt_sq_half;

public:
    PreintMeasBasic() = default;
    PreintMeasBasic(Mat3 d_R, Vec3 d_v, Vec3 d_p, double dt, double dt_sq_half): 
                    delta_R(d_R), delta_v(d_v), delta_p(d_p), dt(dt), dt_sq_half(dt_sq_half) {}
    void print() const {
        std::cout << "Preintegrated measurement" << std::endl;
        std::cout << "  dt = " << dt << std::endl;
        std::cout << "  dt_sq_half = " << dt_sq_half << std::endl;
        std::cout << "  Delta R = " << std::endl
                << "    " << delta_R.row(0) << std::endl
                << "    " << delta_R.row(1) << std::endl
                << "    " << delta_R.row(2) << std::endl;
        std::cout << "  Delta v = " << std::endl 
                << "    " << delta_v.row(0) << std::endl
                << "    " << delta_v.row(1) << std::endl
                << "    " << delta_v.row(2) << std::endl;
        std::cout << "  Delta p = " << std::endl
                << "    " << delta_p.row(0) << std::endl
                << "    " << delta_p.row(1) << std::endl
                << "    " << delta_p.row(2) << std::endl;
    }
};

class PreintMeas : public PreintMeasBasic {
public:
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW
    Mat9 cov;

    Mat3 d_delta_R_d_bw;
    Vec3 d_delta_R_d_t;
    
    Mat3 d_delta_v_d_bw;
    Mat3 d_delta_v_d_bf;
    Vec3 d_delta_v_d_t;
    
    Mat3 d_delta_p_d_bw;
    Mat3 d_delta_p_d_bf;
    Vec3 d_delta_p_d_t;

public:
    PreintMeas()=default;
    PreintMeas(Mat3 d_R, Vec3 d_v, Vec3 d_p,
        double dt, double dt_sq_half, Mat9 cov_mat) :
        PreintMeasBasic(d_R, d_v, d_p, dt, dt_sq_half), cov(cov_mat) {};
    void printAll() const {
        print();
        std::cout << "  Covariance = " << std::endl
                << "    " << cov.row(0) << std::endl
                << "    " << cov.row(1) << std::endl
                << "    " << cov.row(2) << std::endl
                << "    " << cov.row(3) << std::endl
                << "    " << cov.row(4) << std::endl
                << "    " << cov.row(5) << std::endl
                << "    " << cov.row(6) << std::endl
                << "    " << cov.row(7) << std::endl
                << "    " << cov.row(8) << std::endl;
        std::cout << "  Jacobian Delta R / gyr bias = " << std::endl
                << "    " << d_delta_R_d_bw.row(0) << std::endl
                << "    " << d_delta_R_d_bw.row(1) << std::endl
                << "    " << d_delta_R_d_bw.row(2) << std::endl;
        std::cout << "  Jacobian Delta R / time-shift = " << std::endl
                << "    " << d_delta_R_d_t.transpose() << std::endl;
        std::cout << "  Jacobian Delta v / gyr bias = " << std::endl
                << "    " << d_delta_v_d_bw.row(0) << std::endl
                << "    " << d_delta_v_d_bw.row(1) << std::endl
                << "    " << d_delta_v_d_bw.row(2) << std::endl;
        std::cout << "  Jacobian Delta v / acc bias = " << std::endl
                << "    " << d_delta_v_d_bf.row(0) << std::endl
                << "    " << d_delta_v_d_bf.row(1) << std::endl
                << "    " << d_delta_v_d_bf.row(2) << std::endl;
        std::cout << "  Jacobian Delta v / time-shift = " << std::endl
                << "    " << d_delta_v_d_t.transpose() << std::endl;
        std::cout << "  Jacobian Delta p / gyr bias = " << std::endl
                << "    " << d_delta_p_d_bw.row(0) << std::endl
                << "    " << d_delta_p_d_bw.row(1) << std::endl
                << "    " << d_delta_p_d_bw.row(2) << std::endl;
        std::cout << "  Jacobian Delta p / acc bias = " << std::endl
                << "    " << d_delta_p_d_bf.row(0) << std::endl
                << "    " << d_delta_p_d_bf.row(1) << std::endl
                << "    " << d_delta_p_d_bf.row(2) << std::endl;
        std::cout << "  Jacobian Delta p / time-shift = " << std::endl
                << "    " << d_delta_p_d_t.transpose() << std::endl;
    }
};

// Tool to sort vector of vector and keep track of original indexes
template <class T>
class SortIndexTracker2{
public:
    SortIndexTracker2( std::vector<std::vector<T> >& data);
    T get(const int i) const;
    std::pair<int, int> getIndexPair(const int i) const;
    std::vector<int> getIndexVector(const int vec_i) const;
    template <class U>
    std::vector<U> getVector(const std::vector<U>& data, const int vec_i) const;
    // Get the 1D index corresponding to the 2D indices
    int getIndex(const int i, const int j) const;
    // Get from the 2D indices in a 1D structure
    template <class U>
    U get(const int i, const int j, const std::vector<U>& data) const;
    // Get from the 2D indices in a 1D structure
    template <class U>
    std::vector<U> applySort(const std::vector<std::vector<U> >& data) const;

    T back() const;
    int size() const;
    T getSmallestGap();

private:
    std::vector<std::vector<T> >* data_;
    std::vector<std::pair<int, int> > index_map_;
};

using PreintMeasPtr = std::shared_ptr<PreintMeas>;
using ImuDataPtr = std::shared_ptr<ImuData>;

} // namespace ugpm

#include "ugpm_types_impl.hpp"
