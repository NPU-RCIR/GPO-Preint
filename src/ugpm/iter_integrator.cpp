#include <ugpm/iter_integrator.hpp>


namespace ugpm {
    
IterativeIntegrator::IterativeIntegrator(
            const ImuData& imu_data,
            const double start_time,
            const PreintPrior bias_prior,
            const std::vector<std::vector<double> >& time,
            const double min_freq,
            const bool bare,
            const bool rot_only)
{
    start_t_ = start_time;
    bare_ = bare;

    size_t nb_infer_vec = time.size();
    
    // Fill the private structures and other variables
    nb_gyr_ = imu_data.gyr.size();
    nb_acc_ = imu_data.acc.size();
    gyr_var_ = imu_data.gyr_var;
    acc_var_ = imu_data.acc_var;
    gyr_data_.resize(3, nb_gyr_);
    acc_data_.resize(3, nb_acc_);
    gyr_time_.resize(nb_gyr_);
    acc_time_.resize(nb_acc_);
    for(size_t i = 0; i < nb_gyr_; ++i)
    {
        gyr_data_(0,i) = imu_data.gyr[i].data[0] - bias_prior.gyr_bias[0];
        gyr_data_(1,i) = imu_data.gyr[i].data[1] - bias_prior.gyr_bias[1];
        gyr_data_(2,i) = imu_data.gyr[i].data[2] - bias_prior.gyr_bias[2];
        gyr_time_(i) = imu_data.gyr[i].t;
    }
    for(size_t i = 0; i < nb_acc_; ++i)
    {
        acc_data_(0,i) = imu_data.acc[i].data[0] - bias_prior.acc_bias[0];
        acc_data_(1,i) = imu_data.acc[i].data[1] - bias_prior.acc_bias[1];
        acc_data_(2,i) = imu_data.acc[i].data[2] - bias_prior.acc_bias[2];
        acc_time_(i) = imu_data.acc[i].t;
    }



    // Create a vector of timestamps of interest includung the starting timestamp (and its shifted value) and the timestamps of the accerlerometer data
    std::vector<std::vector<double> > infer_t;
    for(const auto& v: time) infer_t.push_back(v);
    std::vector<double> temp_infer_t1;
    temp_infer_t1.push_back(start_t_);
    temp_infer_t1.push_back(start_t_+kNumDtJacobianDelta);
    infer_t.push_back(temp_infer_t1);
    std::vector<double> temp_infer_t2;
    for(size_t i = 0; i < nb_acc_; ++i) temp_infer_t2.push_back(acc_time_(i));
    infer_t.push_back(temp_infer_t2);

    // Sort the timestamps
    SortIndexTracker2<double> t(infer_t);

    // Check if the data has high enough frequency, otherwise add fake timestamps
    if(t.getSmallestGap() > (1.0/min_freq))
    {
        std::vector<double> fake_time;
        int nb_fake = std::floor((t.back() - t.get(0)) * min_freq);
        double offset = t.get(0);
        double quantum = (t.back() - t.get(0)) / ((double) nb_fake);
        for(int i = 0; i < nb_fake; ++i) fake_time.push_back(offset + (i*quantum));
        infer_t.push_back(fake_time);
        t = SortIndexTracker2<double>(infer_t);
    }

    start_index_ = t.getIndex(nb_infer_vec, 0);

    // Vector of flag of timestamp interest to later prevent unnecessary computations
    std::vector<bool> interest_t;
    {
        std::vector<std::vector<bool> > temp;
        for(size_t i = 0; i < nb_infer_vec; ++i) temp.push_back(std::vector<bool>(infer_t[i].size(), true));
        temp.push_back(std::vector<bool>(infer_t[nb_infer_vec].size(), true));
        temp.push_back(std::vector<bool>(infer_t[nb_infer_vec+1].size(), true));
        if( (nb_infer_vec+2) < infer_t.size()) temp.push_back(std::vector<bool>(infer_t[nb_infer_vec+2].size(), false));// check which case this will happen
        interest_t = t.applySort(temp);
    }


    // Compute the rotational part of the preintegration 
    std::vector<PreintMeas> preint = rotPreint(t, interest_t);

    // Demux the preintegrated mesurements
    for(size_t i = 0; i < nb_infer_vec; ++i)
    {
        preint_.push_back(t.getVector(preint, i));

    }

    if(rot_only)
    {
        return;
    }

    Mat3 delta_R_dt_start = t.get(nb_infer_vec, 1, preint).delta_R;


    // Reproject the accelerometer data (and apply the prior)
    std::vector<PreintMeas> acc_time_preint = t.getVector(preint, nb_infer_vec+1);
    if(!bare_)
    {
        std::vector<Eigen::MatrixXd> d_acc_d_bf;
        std::vector<Eigen::MatrixXd> d_acc_d_bw;
        std::vector<Eigen::VectorXd> d_acc_d_dt;
        acc_data_ = reprojectAccData(acc_time_preint, acc_data_, delta_R_dt_start, d_acc_d_bf, d_acc_d_bw, d_acc_d_dt);
        while(infer_t.size() != nb_infer_vec)
        {
            infer_t.pop_back();
        }
        velPosPreintLPM(infer_t, d_acc_d_bf, d_acc_d_bw, d_acc_d_dt, preint_);
    }
    else
    {
        acc_data_ = reprojectAccData(acc_time_preint, acc_data_);
        while(infer_t.size() != nb_infer_vec)
        {
            infer_t.pop_back();
        }
        SortIndexTracker2<double> temp_t(infer_t);
        velPosPreintLPMPartial(temp_t, preint_);

    }
}

std::vector<PreintMeas> IterativeIntegrator::rotPreint(const SortIndexTracker2<double>& t,
                    const std::vector<bool>& interest_t)
{
    std::vector<PreintMeas> output(t.size());//t.size() is the whole size of interest t
    MatX inter_w(3,t.size());
    MatX inter_var(3,t.size());
    MatX inter_w_shifted;
    VecX gyr_time_shifted;
    if(!bare_)
    {
        inter_w_shifted.resize(3,t.size());
        gyr_time_shifted = (gyr_time_.array() - kNumDtJacobianDelta).matrix();
    }

    for(int i = 0; i < 3; ++i)
    {
        auto [val, var] = linearInterpolation(gyr_data_.row(i).transpose(), gyr_time_, gyr_var_, t);
        inter_w.row(i) = val.transpose();
        inter_var.row(i) = var.transpose();
        if(!bare_)
        {
            VecX val_shifted = linearInterpolation(gyr_data_.row(i).transpose(), gyr_time_shifted, t);
            inter_w_shifted.row(i) = val_shifted.transpose();
        }
    }

    if(!bare_)
    {
        rotIterativeIntegration(inter_w, inter_var, t, output);

        // Compute the numerical Jacobians for post integration 
        std::vector<Mat3, Eigen::aligned_allocator<Mat3> > d_R_dt(output.size());
        std::vector<std::vector<Mat3, Eigen::aligned_allocator<Mat3>> > d_R_d_bw(3, std::vector<Mat3, Eigen::aligned_allocator<Mat3> >(output.size()));
        
        rotIterativeIntegration(inter_w_shifted, t, d_R_dt);
        for(int j = 0; j < t.size(); ++j)
        {
            if(interest_t[j])
            {
                output[j].d_delta_R_d_t = logMap(output[j].delta_R.transpose()*(d_R_dt[j]))/kNumDtJacobianDelta;
            }
        }

        for(int i = 0; i < 3; ++i)
        {
            MatX temp_data = inter_w;
            Vec3 offset = Vec3::Zero();
            offset(i) = kNumGyrBiasJacobianDelta;
            temp_data.colwise() += offset;// here plus delta_bw which means minus delta_bw in imu data () 
            rotIterativeIntegration(temp_data, t, d_R_d_bw[i]);
            for(int j = 0; j < t.size(); ++j)
            {
                if(interest_t[j])
                {
                    output[j].d_delta_R_d_bw.col(i) = logMap(output[j].delta_R.transpose()*(d_R_d_bw[i][j]))/kNumGyrBiasJacobianDelta;// from chains rule, looks like this is true jocabian(not negative to valuable)
                }
            }
        }
    }
    else
    {
        std::vector<Mat3, Eigen::aligned_allocator<Mat3> > temp_R(t.size());
        rotIterativeIntegration(inter_w, t, temp_R);
        for(int i = 0; i < t.size(); ++i)
        {
            output[i].delta_R = temp_R[i];
        }
    }
    return output;
}

template<typename T>
T IterativeIntegrator::minCovDiag(const T& cov, const double min_val)
{
    T output = cov;
    for(int i = 0; i < cov.rows(); ++i)
    {
        if(output(i,i) < min_val)
        {
            output(i,i) = min_val;
        }
    }
    return output;
}

void IterativeIntegrator::rotIterativeIntegration(const Eigen::MatrixXd& w, const Eigen::MatrixXd& var, const SortIndexTracker2<double>& t, std::vector<PreintMeas>& output)
{

    Mat3 rot_mat = Mat3::Identity();
    Mat9 cov = Mat9::Zero();

    output[0].delta_R = rot_mat;
    output[0].cov = minCovDiag(cov);

    output[0].dt = t.get(0) - start_t_;
    output[0].dt_sq_half = 0.5*(output[0].dt)*(output[0].dt);

    
    for(int i = 0; i < (t.size() - 1); ++i)
    {
        // Prepare some variables for convenience sake
        double dt = t.get(i+1)-t.get(i);
        Vec3 gyr_dt = w.col(i) * dt;
        
        double gyr_norm = gyr_dt.norm();

        Mat3 e_R = Mat3::Identity();
        Mat3 j_r = Mat3::Identity();

        // If the angular velocity norm is non-null
        if(gyr_norm > 0.0000000001){

            // Turn the angular velocity into skew-simmetric matrix
            Mat3 gyr_skew_mat;
            gyr_skew_mat <<     0, -gyr_dt[2],  gyr_dt[1],
                        gyr_dt[2],         0, -gyr_dt[0],
                        -gyr_dt[1],  gyr_dt[0],         0;

            
            double s_gyr_norm = std::sin(gyr_norm);
            double gyr_norm_sq = gyr_norm * gyr_norm;
            double scalar_2 = (1 - std::cos(gyr_norm)) / gyr_norm_sq;
            Mat3 skew_mat_sq = gyr_skew_mat * gyr_skew_mat;

            e_R = e_R + ( (s_gyr_norm / gyr_norm ) * gyr_skew_mat )
                        + ( scalar_2 * skew_mat_sq);

            j_r = j_r - (scalar_2 * gyr_skew_mat)
                        + ( ( (gyr_norm - s_gyr_norm)/ (gyr_norm_sq * gyr_norm) ) * skew_mat_sq);

        }


        if( (i+1) > start_index_ ){

            Mat3 A = e_R.transpose();
            Mat3 B = (j_r*dt);
            Mat3 imu_cov;
            imu_cov <<  var(0,i), 0.0, 0.0,
                        0.0, var(1,i), 0.0,
                        0.0, 0.0, var(2,i);
            cov.block<3,3>(0,0) = A*cov.block<3,3>(0,0)*A.transpose()
                + B*imu_cov*B.transpose();
        }

        rot_mat = rot_mat * e_R;
        output[i+1].delta_R = rot_mat;
        output[i+1].cov = minCovDiag(cov);
        output[i+1].dt = t.get(i+1) - start_t_;
        output[i+1].dt_sq_half = output[i+1].dt*output[i+1].dt*0.5;

        

        // Reproject the preintegrated measurements from in the starting frame
        if( (i+1) == start_index_)
        {
            for(int j = 0; j < (i+1); ++j)
            {                        
                output[j].delta_R = rot_mat.transpose()*output[j].delta_R;
            }
            rot_mat = Mat3::Identity();
            output[start_index_].delta_R = rot_mat;
        }
    }
}

void IterativeIntegrator::rotIterativeIntegration(const Eigen::MatrixXd& w, const SortIndexTracker2<double>& t, std::vector<Eigen::Matrix3d, Eigen::aligned_allocator<Eigen::Matrix3d> >& output)
{
    Mat3 rot_mat = Mat3::Identity();
    // Mat9 cov = Mat9::Zero();

    output[0] = rot_mat;
    
    for(int i = 0; i < (t.size() - 1); ++i)
    {
        // Prepare some variables for convenience sake
        double dt = t.get(i+1)-t.get(i);
        
        Vec3 gyr_dt = w.col(i) * dt;

        Mat3 e_R = expMap(gyr_dt);

        rot_mat = rot_mat * e_R;
        output[i+1] = rot_mat;

        // Reproject the preintegrated measurements from in the starting frame
        if( (i+1) == start_index_)
        {
            for(int j = 0; j < (i+1); ++j)
            {                        
                output[j] = rot_mat.transpose()*output[j];
            }
            rot_mat = Mat3::Identity();
            output[start_index_] = rot_mat;
        }
    }
}



// Compute the preintegration for the velocity and position part
void IterativeIntegrator::velPosPreintLPM(
            std::vector<std::vector<double> >& t,
            const std::vector<MatX>& d_acc_d_bf,
            const std::vector<MatX>& d_acc_d_bw,
            const std::vector<VecX>& d_acc_d_dt,
            std::vector<std::vector<PreintMeas> >& preint)
{

    SortIndexTracker2<double> time(t);

    // Compute with the time shift (could be optimised somehow I guess)
    MatX save_acc_data = acc_data_;
    VecX save_acc_time = acc_time_;
    for(size_t i = 0; i < nb_acc_; ++i)
    {
        Vec3 temp_d_acc_d_dt;
        temp_d_acc_d_dt <<  d_acc_d_dt[0].coeff(i), 
                            d_acc_d_dt[1].coeff(i), 
                            d_acc_d_dt[2].coeff(i);
        acc_data_.col(i) += kNumDtJacobianDelta*temp_d_acc_d_dt;
        acc_time_[i] -= kNumDtJacobianDelta;
    }
    velPosPreintLPMPartial(time, preint);

    acc_data_ = save_acc_data;
    acc_time_ = save_acc_time;


    size_t data_ptr = 0;

    // For each of the query points of the timeline
    size_t start_index = 0;
    while(time.get(start_index) < start_t_){
        start_index++;
        if(start_index == static_cast<size_t>(time.size())){
            throw "FullLPM: the start_time is not in the query domain";
        }
    }
    while(acc_time_[data_ptr+1] < start_t_){
        data_ptr++;
        if(data_ptr == (nb_acc_-1)){
            throw "FullLPM: the start_time is not in the data domain";
        }
    }



    // double data_ptr_save = data_ptr;
    // double start_index_save = start_index;

    for(int axis = 0; axis < 3; ++axis)
    {
        int ptr = data_ptr;
        double alpha = (acc_data_(axis,ptr+1) - acc_data_(axis,ptr)) /
            (acc_time_[ptr+1] - acc_time_[ptr]);
        double beta = acc_data_(axis,ptr) - alpha*acc_time_[ptr];
        double t_0 = start_t_;
        double t_1 = acc_time_[ptr+1];
        double d_0 = alpha*acc_time_[ptr] + beta;
        double d_1 = acc_data_(axis,ptr+1);
        double d_v_backup = 0;
        double d_p_backup = 0;


        double temp_t_ratio = (start_t_ - acc_time_[ptr]) /
            ( acc_time_[ptr+1] - acc_time_[ptr]);
        Vec3 d_d_0_d_bw = d_acc_d_bw[axis].row(ptr+1).transpose() * temp_t_ratio +
            d_acc_d_bw[axis].row(ptr).transpose() * (1 - temp_t_ratio);
        Vec3 d_d_0_d_bf = d_acc_d_bf[axis].row(ptr+1).transpose() * temp_t_ratio +
            d_acc_d_bf[axis].row(ptr).transpose() * (1 - temp_t_ratio);

        Vec3 d_v_d_bf_backup = Vec3::Zero();
        Vec3 d_p_d_bf_backup = Vec3::Zero();
        Vec3 d_v_d_bw_backup = Vec3::Zero();
        Vec3 d_p_d_bw_backup = Vec3::Zero();


        for(size_t i = start_index; i < static_cast<size_t>(time.size()); ++i){
            // Move the data pointer so that the query time is in between two data points
            if( time.get(i) > acc_time_[0] ){
                bool loop = true;
                while(loop){
                    if( (time.get(i) >= acc_time_[ptr])
                            && (time.get(i) <= acc_time_[ptr+1]) ){
                        loop = false;
                    }else{
                        if( ptr < static_cast<int>(nb_acc_ - 2) ){

                            d_p_backup = d_p_backup +  d_v_backup*(t_1 - t_0)
                                + ((t_0 - t_1)*(t_0 - t_1)*(2.0*d_0 + d_1)/6.0);
                            d_v_backup = d_v_backup + ((t_1 - t_0)*(d_0 + d_1)/2.0);

                            double dt = t_1 - t_0;
                            Vec3 d_d_1_d_bf = d_acc_d_bf[axis].row(ptr + 1).transpose();
                            Vec3 d_d_1_d_bw = d_acc_d_bw[axis].row(ptr + 1).transpose();
                            Vec3 temp_d_v_d_bf = dt*(d_d_0_d_bf + d_d_1_d_bf)/2.0;
                            Vec3 temp_d_v_d_bw = dt*(d_d_0_d_bw + d_d_1_d_bw)/2.0;
                            Vec3 temp_d_p_d_bf = dt*dt*(2.0*d_d_0_d_bf + d_d_1_d_bf)/6.0;
                            Vec3 temp_d_p_d_bw = dt*dt*(2.0*d_d_0_d_bw + d_d_1_d_bw)/6.0;

                            d_p_d_bf_backup = d_p_d_bf_backup + dt*d_v_d_bf_backup + temp_d_p_d_bf;
                            d_p_d_bw_backup = d_p_d_bw_backup + dt*d_v_d_bw_backup + temp_d_p_d_bw;
                            d_v_d_bf_backup = d_v_d_bf_backup + temp_d_v_d_bf;
                            d_v_d_bw_backup = d_v_d_bw_backup + temp_d_v_d_bw;


                            ptr++;
                            t_0 = acc_time_[ptr];
                            t_1 = acc_time_[ptr+1];
                            d_0 = acc_data_(axis,ptr);
                            d_1 = acc_data_(axis,ptr+1);

                            alpha = (d_1 - d_0) / (t_1 - t_0);
                            beta = d_0 - alpha*t_0;

                            d_d_0_d_bf = d_acc_d_bf[axis].row(ptr).transpose();
                            d_d_0_d_bw = d_acc_d_bw[axis].row(ptr).transpose();

                        }else{
                            loop=false;
                        }
                    }
                }
            }

            // Integrate
            double time_temp = time.get(i);
            double temp_d_1 = alpha*time_temp + beta;
            double temp_d_v = d_v_backup +
                ((time_temp - t_0)*(d_0 + temp_d_1 )/2.0);
            double temp_d_p = d_p_backup + d_v_backup*(time_temp - t_0) +
                ((t_0 - time_temp)*(t_0 - time_temp)*(2.0*d_0 + temp_d_1)/6.0);
            double temp_d_v_var = (time_temp-start_t_)*acc_var_;
            double temp_d_p_var = (time_temp-start_t_)*temp_d_v_var;
            std::pair<double, double> index = time.getIndexPair(i);

            preint[index.first][index.second].d_delta_v_d_t(axis) = (preint[index.first][index.second].delta_v(axis) - temp_d_v)/kNumDtJacobianDelta;
            preint[index.first][index.second].d_delta_p_d_t(axis) = (preint[index.first][index.second].delta_p(axis) - temp_d_p)/kNumDtJacobianDelta;
            preint[index.first][index.second].delta_v(axis) = temp_d_v;
            preint[index.first][index.second].delta_p(axis) = temp_d_p;
            preint[index.first][index.second].cov(3+axis, 3+axis) = temp_d_v_var;
            preint[index.first][index.second].cov(6+axis, 6+axis) = temp_d_p_var;

            // Jacobians for postintegration correction
            temp_t_ratio = (time_temp - acc_time_[ptr]) /
                ( acc_time_[ptr+1] - acc_time_[ptr]);
            Vec3 d_d_1_d_bw = d_acc_d_bw[axis].row(ptr+1).transpose() * temp_t_ratio +
                d_acc_d_bw[axis].row(ptr).transpose() * (1 - temp_t_ratio);
            Vec3 d_d_1_d_bf = d_acc_d_bf[axis].row(ptr+1).transpose() * temp_t_ratio +
                d_acc_d_bf[axis].row(ptr).transpose() * (1 - temp_t_ratio);

            double dt = time_temp - t_0;
            Vec3 temp_d_v_d_bf = dt*(d_d_0_d_bf + d_d_1_d_bf)/2.0;
            Vec3 temp_d_v_d_bw = dt*(d_d_0_d_bw + d_d_1_d_bw)/2.0;
            Vec3 temp_d_p_d_bf = dt*dt*(2.0*d_d_0_d_bf + d_d_1_d_bf)/6.0;
            Vec3 temp_d_p_d_bw = dt*dt*(2.0*d_d_0_d_bw + d_d_1_d_bw)/6.0;

            preint[index.first][index.second].d_delta_v_d_bf.row(axis) = d_v_d_bf_backup + temp_d_v_d_bf;
            preint[index.first][index.second].d_delta_v_d_bw.row(axis) = d_v_d_bw_backup + temp_d_v_d_bw;
            preint[index.first][index.second].d_delta_p_d_bf.row(axis) = d_p_d_bf_backup + dt*d_v_d_bf_backup + temp_d_p_d_bf;
            preint[index.first][index.second].d_delta_p_d_bw.row(axis) = d_p_d_bw_backup + dt*d_v_d_bw_backup + temp_d_p_d_bw;


        }
    }

}

void IterativeIntegrator::velPosPreintLPMPartial(
            const SortIndexTracker2<double>& time,
            std::vector<std::vector<PreintMeas> >& preint)
{
    int data_ptr = 0;

    // For each of the query points of the timeline
    int start_index = 0;
    while(time.get(start_index) < start_t_){
        start_index++;
        if(start_index == time.size()){
            throw std::range_error("LPM Partial: the start_time is not in the query domain");
        }
    }
    // std::cout<<"acc_time_ size is "<<acc_time_.size()<<std::endl;
    while(acc_time_[data_ptr+1] < start_t_){
        data_ptr++;
        // std::cout.precision(17);
        // std::cout<<"acc time is "<<acc_time_[data_ptr]<<" delta t meas is "<<acc_time_[data_ptr]-start_t_<<std::endl;
        if(data_ptr == static_cast<int>(nb_acc_-1)){
            throw std::range_error("LPM Partial: the start_time is not in the data domain");
        }
    }



    for(int axis = 0; axis < 3; ++axis)
    {
        int ptr = data_ptr;
        double alpha = (acc_data_(axis, ptr+1) - acc_data_(axis,ptr)) /
            (acc_time_[ptr+1] - acc_time_[ptr]);
        double beta = acc_data_(axis, ptr) - alpha*acc_time_[ptr];
        double t_0 = start_t_;
        double t_1 = acc_time_[ptr+1];
        double d_0 = alpha*acc_time_[ptr] + beta;
        double d_1 = acc_data_(axis,ptr+1);
        double d_v_backup = 0;
        double d_p_backup = 0;

        for(int i = start_index; i < time.size(); ++i){
            // Move the data pointer so that the query time is in between two data points
            if( time.get(i) > acc_time_[0] ){
                bool loop = true;
                while(loop){
                    if( (time.get(i) >= acc_time_[ptr])
                            && (time.get(i) <= acc_time_[ptr+1]) ){
                        loop = false;
                    }else{
                        if( ptr < static_cast<int>(nb_acc_ - 2) ){

                            d_p_backup = d_p_backup +  d_v_backup*(t_1 - t_0)
                                + ((t_0 - t_1)*(t_0 - t_1)*(2.0*d_0 + d_1)/6.0);
                            d_v_backup = d_v_backup + ((t_1 - t_0)*(d_0 + d_1)/2.0);

                            ptr++;
                            t_0 = acc_time_[ptr];
                            t_1 = acc_time_[ptr+1];
                            d_0 = acc_data_(axis,ptr);
                            d_1 = acc_data_(axis,ptr+1);

                            alpha = (d_1 - d_0) / (t_1 - t_0);
                            beta = d_0 - alpha*t_0;
                        }else{
                            loop=false;
                        }
                    }
                }
            }

            // Integrate
            double time_temp = time.get(i);
            double temp_d_1 = alpha*time_temp + beta;
            double temp_d_v = d_v_backup +
                ((time_temp - t_0)*(d_0 + temp_d_1 )/2.0);
            double temp_d_p = d_p_backup + d_v_backup*(time_temp - t_0) +
                ((t_0 - time_temp)*(t_0 - time_temp)*(2.0*d_0 + temp_d_1)/6.0);
            std::pair<double, double> index = time.getIndexPair(i);
            preint[index.first][index.second].delta_v(axis) = temp_d_v;
            preint[index.first][index.second].delta_p(axis) = temp_d_p;

        }
    }
}
}  // namespace ugpm