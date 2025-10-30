#include <ugpm/imu_preint.hpp>

namespace ugpm {

Se3Integrator::Ptr Se3Integrator::MakeShared(
            const ImuData& imu_data,
            const double start_time,
            const PreintPrior bias_prior,
            const double window_duration,
            const double state_freq,
            const int nb_overlap,
            const bool correlate){
    return std::make_shared<Se3Integrator>(imu_data, start_time, bias_prior, window_duration, state_freq, nb_overlap, correlate);
}

Se3Integrator::Se3Integrator(
            const ImuData& imu_data,
            const double start_time,
            const PreintPrior bias_prior,
            const double window_duration,
            const double state_freq,
            const int nb_overlap,
            const bool correlate):
                correlate_(correlate),
                state_freq_(state_freq),
                nb_overlap_(nb_overlap),
                hyper_(6),
                start_t_(start_time)   
{   

    double acc_freq = (imu_data.acc.size()-1) / (imu_data.acc.back().t - imu_data.acc[0].t);
    double gyr_freq =  (imu_data.gyr.size()-1) / (imu_data.gyr.back().t - imu_data.gyr[0].t);
    double imu_freq = std::min(acc_freq, gyr_freq);

    // std::cout<<"state_freq_ "<<state_freq_<<std::endl;

    state_freq_ = std::max(state_freq, 5.0/(window_duration));
    state_freq_ = std::min(state_freq_, imu_freq);

    std::cout<<"state_freq_ "<<state_freq_<<std::endl;


    // Create the state timeline
    // std::cout<<"nb_overlap_ "<<nb_overlap_<<std::endl;
    // std::cout<<"window_duration "<<window_duration<<std::endl;
    // std::cout<<"state_freq_ "<<state_freq_<<std::endl;
    nb_state_ = std::ceil(window_duration*state_freq_)+(2*nb_overlap_);
    // std::cout<<"nb_state_ "<<nb_state_<<std::endl;
    state_time_.resize(nb_state_);
    double temp_start_infer_t = start_t_ - (((double)nb_overlap_)/state_freq_);
    // double temp_infer_duration = (nb_state_ - 1)/state_freq_;
    std::vector<double> t_vect(nb_state_);
    std::vector<double> t_vect_dt(nb_state_);
    for(int i = 0; i < nb_state_; ++i)
    {
        state_time_(i) = temp_start_infer_t + ((double) i)/state_freq_;
        t_vect[i] = state_time_(i);
        std::cout.precision(17);
        // std::cout<<"t_vect "<<i<<" is "<<t_vect[i]<<std::endl;
        t_vect_dt[i] = state_time_(i) + kNumDtJacobianDelta;
    }

    auto temp_imu_data = imu_data.get(t_vect[0] , t_vect.back());

    // Fill the private structures and other variables
    nb_gyr_ = temp_imu_data.gyr.size();
    nb_acc_ = temp_imu_data.acc.size();
    gyr_data_.resize(3, nb_gyr_);
    acc_data_.resize(3, nb_acc_);
    gyr_time_.resize(nb_gyr_);
    acc_time_.resize(nb_acc_);
    for(int i = 0; i < nb_gyr_; ++i)
    {
        gyr_data_(0,i) = temp_imu_data.gyr[i].data[0] - bias_prior.gyr_bias[0];
        gyr_data_(1,i) = temp_imu_data.gyr[i].data[1] - bias_prior.gyr_bias[1];
        gyr_data_(2,i) = temp_imu_data.gyr[i].data[2] - bias_prior.gyr_bias[2];
        gyr_time_(i) = temp_imu_data.gyr[i].t;
    }
    for(int i = 0; i < nb_acc_; ++i)
    {
        acc_data_(0,i) = temp_imu_data.acc[i].data[0] - bias_prior.acc_bias[0];
        acc_data_(1,i) = temp_imu_data.acc[i].data[1] - bias_prior.acc_bias[1];
        acc_data_(2,i) = temp_imu_data.acc[i].data[2] - bias_prior.acc_bias[2];
        acc_time_(i) = temp_imu_data.acc[i].t;
    }




    // Get prior about the preintegrated measurements from LPM preintegration
    initialiseStateWithLPM(temp_imu_data, t_vect, t_vect_dt, bias_prior);


    initialiseStateDiff(temp_imu_data, t_vect, t_vect_dt, bias_prior);

    // Initialise the hyper parameters and substract the mean to the state
    initialiseHyperParam(temp_imu_data);

    // std::cout << "before optimization state_d_r_ =  " << std::endl;
    // std::cout << state_d_r_ << std::endl;
    // Compute the K inv and store them for efficiency
    VecX state_std(6*nb_state_);
    state_var_.resize(6*nb_state_);
    K_inv_.resize(6, MatX(nb_state_, nb_state_));
    KK_inv_.resize(6, MatX(nb_state_, nb_state_));
    K_int_K_inv_.resize(3, MatX(nb_state_, nb_state_));
    std::vector<VecX> d_r_var(3, VecX(nb_state_));
    std::vector<VecX> acc_var(3, VecX(nb_state_));
    for(int i = 0; i < 6; ++i)
    {
        MatX K = seKernel(state_time_, state_time_, hyper_[i].l2, hyper_[i].sf2);
        MatX temp_to_inv(nb_state_, nb_state_);
        temp_to_inv = K + hyper_[i].sz2*MatX::Identity(nb_state_,nb_state_);
        K_inv_[i] = temp_to_inv.inverse();
        KK_inv_[i] = K*K_inv_[i];
        
        if(i < 3)
        {
            MatX K_int = seKernelIntegral(start_t_, state_time_, state_time_, hyper_[i].l2, hyper_[i].sf2);
            K_int_K_inv_[i].resize(nb_state_, nb_state_);
            K_int_K_inv_[i] = K_int*K_inv_[i];

            d_r_var[i] = ((-KK_inv_[i]*K).diagonal().array() + hyper_[i].sf2 + hyper_[i].sz2).matrix();
            for(int j = 0; j < nb_state_; ++j)
            {
                if(d_r_var[i][j] <= 0) d_r_var[i][j] = hyper_[i].sz2;
            }
            if(correlate) state_std.segment(i*nb_state_,nb_state_) = d_r_var[i].array().sqrt().matrix();
            state_var_.segment(i*nb_state_,nb_state_) = d_r_var[i];
            d_r_var[i] = 1000.0*d_r_var[i];
        }
        else
        {
            acc_var[i-3] = ((-KK_inv_[i]*K).diagonal().array() + hyper_[i].sf2 + hyper_[i].sz2).matrix();
            for(int j = 0; j < nb_state_; ++j)
            {
                if(acc_var[i-3][j] <= 0) acc_var[i-3][j] = hyper_[i].sz2;
            }
            if(correlate) state_std.segment(i*nb_state_,nb_state_) = acc_var[i-3].array().sqrt().matrix();
            state_var_.segment(i*nb_state_,nb_state_) = acc_var[i-3];
            acc_var[i-3] = 1000.0*acc_var[i-3];
        }
    }


    // Create the cost functions and add to optimisation problem`
    std::vector< ceres::CostFunction* > cost_functions;
    ceres::Problem optimisation;
    for(int i = 0; i < 3; ++i)
    {
        GpNormCostFunction* cost_fun = new GpNormCostFunction(KK_inv_[i], d_r_var[i]);
        optimisation.AddResidualBlock(cost_fun, nullptr, &(state_d_r_(0,i)));
        cost_functions.push_back(cost_fun);
    }
    RotCostFunction* rot_cost_fun = new RotCostFunction(&gyr_data_, gyr_time_, state_time_, K_inv_, start_t_, hyper_, imu_data.gyr_var);
    optimisation.AddResidualBlock(rot_cost_fun, nullptr, &(state_d_r_(0,0)), &(state_d_r_(0,1)), &(state_d_r_(0,2)));
    cost_functions.push_back(rot_cost_fun);


    AccCostFunction* acc_cost_fun = new AccCostFunction(&acc_data_, acc_time_, state_time_, K_inv_, start_t_, hyper_, imu_data.acc_var);


    // Compute the state's corelation matrix (the LPM initialisation is good enough that doing it before or after optimisation does not really change the results)
    if(correlate)
    {
        state_cor_.resize(6*nb_state_,6*nb_state_);
        MatX state_J(3*nb_gyr_ + 3*nb_acc_, 6*nb_state_);
        state_J.setZero();
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_0_r(3*nb_gyr_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_1_r(3*nb_gyr_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_2_r(3*nb_gyr_, nb_state_);
        std::vector<double*> param;
        param.push_back(&(state_d_r_(0,0)));
        param.push_back(&(state_d_r_(0,1)));
        param.push_back(&(state_d_r_(0,2)));
        std::vector<double*> jacobian;
        jacobian.push_back(temp_J_0_r.data());
        jacobian.push_back(temp_J_1_r.data());
        jacobian.push_back(temp_J_2_r.data());
        VecX temp_res_r(3*nb_gyr_);
        rot_cost_fun->Evaluate(param.data(), temp_res_r.data(), jacobian.data());
        state_J.block(0, 0, 3*nb_gyr_,nb_state_) = temp_J_0_r;
        state_J.block(0, nb_state_, 3*nb_gyr_,nb_state_) = temp_J_1_r;
        state_J.block(0, 2*nb_state_, 3*nb_gyr_,nb_state_) = temp_J_2_r;

        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_0(3*nb_acc_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_1(3*nb_acc_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_2(3*nb_acc_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_3(3*nb_acc_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_4(3*nb_acc_, nb_state_);
        Eigen::Matrix<double, Eigen::Dynamic, Eigen::Dynamic, Eigen::RowMajor> temp_J_5(3*nb_acc_, nb_state_);
        param.clear();
        param.push_back(&(state_d_r_(0,0)));
        param.push_back(&(state_d_r_(0,1)));
        param.push_back(&(state_d_r_(0,2)));
        param.push_back(&(state_acc_(0,0)));
        param.push_back(&(state_acc_(0,1)));
        param.push_back(&(state_acc_(0,2)));
        jacobian.clear();
        jacobian.push_back(temp_J_0.data());
        jacobian.push_back(temp_J_1.data());
        jacobian.push_back(temp_J_2.data());
        jacobian.push_back(temp_J_3.data());
        jacobian.push_back(temp_J_4.data());
        jacobian.push_back(temp_J_5.data());
        VecX temp_res(3*nb_acc_);
        acc_cost_fun->Evaluate(param.data(), temp_res.data(), jacobian.data());
        state_J.block(3*nb_gyr_, 0, 3*nb_acc_,nb_state_) = temp_J_0;
        state_J.block(3*nb_gyr_, nb_state_, 3*nb_acc_,nb_state_) = temp_J_1;
        state_J.block(3*nb_gyr_, 2*nb_state_, 3*nb_acc_,nb_state_) = temp_J_2;
        state_J.block(3*nb_gyr_, 3*nb_state_, 3*nb_acc_,nb_state_) = temp_J_3;
        state_J.block(3*nb_gyr_, 4*nb_state_, 3*nb_acc_,nb_state_) = temp_J_4;
        state_J.block(3*nb_gyr_, 5*nb_state_, 3*nb_acc_,nb_state_) = temp_J_5;

        // Launch the correlation computation in a separate thread
        state_cor_thread_ = std::shared_ptr<std::thread>(new std::thread(&Se3Integrator::computeStateCorr, this, state_J, state_std));
    }

    // Solve the optimisation problem
    ceres::Solver::Options solver_opt;
    solver_opt.num_threads = 1;
    solver_opt.max_num_iterations = 50;

    solver_opt.linear_solver_type = ceres::DENSE_NORMAL_CHOLESKY;
    solver_opt.function_tolerance = 1e-10;
    ceres::Solver::Summary summary;
    ceres::Solve(solver_opt, &optimisation, &summary);

    optimisation.AddResidualBlock(acc_cost_fun, nullptr, &(state_d_r_(0,0)), &(state_d_r_(0,1)), &(state_d_r_(0,2)), &(state_acc_(0,0)), &(state_acc_(0,1)), &(state_acc_(0,2)));
    for(int i = 3; i < 6; ++i)
    {
        GpNormCostFunction* cost_fun = new GpNormCostFunction(KK_inv_[i], acc_var[i-3]);
        optimisation.AddResidualBlock(cost_fun, nullptr, &(state_acc_(0,i-3)));
        cost_functions.push_back(cost_fun);
    }
    cost_functions.push_back(acc_cost_fun);
    optimisation.SetParameterBlockConstant(&(state_d_r_(0,0)));
    optimisation.SetParameterBlockConstant(&(state_d_r_(0,1)));
    optimisation.SetParameterBlockConstant(&(state_d_r_(0,2)));

    solver_opt.function_tolerance = 1e-10;
    ceres::Solve(solver_opt, &optimisation, &summary);

    // std::cout << "After optimization state_d_r_ =  " << std::endl;
    // std::cout << state_d_r_ << std::endl;

    finishStateDiff();






    // Prepare object for later inference
    alpha_.resize(6,VecX(nb_state_));
    for(int i = 0; i < 6; ++i)
    {
        if(i < 3)
        {
            alpha_[i] = K_inv_[i] * state_d_r_.col(i);
        }
        else
        {
            alpha_[i] = K_inv_[i] * state_acc_.col(i-3);
        }
    }




    // Prepare some jacobians for the post integration correction jacobians
    d_acc_bf_.resize(3, MatX(nb_state_,3));
    d_acc_bw_.resize(3, MatX(nb_state_,3));
    d_acc_dt_.resize(3, VecX(nb_state_));
    std::vector<MatX> d_state_r_bw(3,MatX(nb_state_,3));
    MatX state_r(nb_state_,3);
    VecX dt_state = (state_time_.array() - start_t_).matrix();
    for(int axis = 0; axis < 12; ++axis)
    {
        if(axis < 3)
        {
            state_r.col(axis) = K_int_K_inv_[axis]*state_d_r_.col(axis) + (dt_state*hyper_[axis].mean);//(equation: 27)
        }
        else if(axis < 6)
        {
            // d_state_r_bw[0] = K_int_K_inv_[axis-3]*d_state_bw_[0]; //R12x3 = R12x12 R12x3
            d_state_r_bw[0] = K_int_K_inv_[0]*d_state_bw_[0];// K_int_K_inv_[0] = [k(r11,r11), k(r11,r12), ...; k(r12,r11), k(r12,r12), ...] 
            // d_state_bw_[0] = [d_e11_bw1, d_e11_bw2, d_e11_bw3; d_e12_bw1, d_e12_bw2, d_e12_bw3;...], so the shape and the meaning of d_state_r_bw is correct
        }
        else if(axis < 9)
        {
            // d_state_r_bw[1] = K_int_K_inv_[axis-6]*d_state_bw_[1];
            d_state_r_bw[1] = K_int_K_inv_[1]*d_state_bw_[1];
        }
        else
        {
            // d_state_r_bw[2] = K_int_K_inv_[axis-9]*d_state_bw_[2];
            d_state_r_bw[2] = K_int_K_inv_[2]*d_state_bw_[2];
        }
    }



    // Compute the jacobians of the state 
    Vec3 start_r_dt;
    VecX temp_t(1);
    temp_t[0] = start_t_ + kNumDtJacobianDelta;
    for(int i = 0; i < 3; ++i)
    {
        start_r_dt[i] = (seKernelIntegral(start_t_, temp_t, state_time_, hyper_[i].l2, hyper_[i].sf2) * alpha_[i])(0,0) + kNumDtJacobianDelta*hyper_[i].mean;
        
    }
    Mat3 delta_R_dt_start = expMap(start_r_dt);

    Vec3 mean_acc(hyper_[3].mean,hyper_[4].mean,hyper_[5].mean);

    for(int i = 0; i < nb_state_; ++i)
    {
        Mat3 temp_R = expMap(state_r.row(i));
        d_acc_bf_[0].row(i) = temp_R.row(0);//equation in appendix notation(the jocabian given by appendix is negative relative to true jocabian, so the increment in bias correct op is minus about this term.)
        d_acc_bf_[1].row(i) = temp_R.row(1);
        d_acc_bf_[2].row(i) = temp_R.row(2);

        // Vec3 temp_acc = temp_R.transpose()*(state_acc_.row(i).transpose() + mean_acc);
        Mat3 temp_d_r_bw;
        temp_d_r_bw.row(0) = d_state_r_bw[0].row(i);
        temp_d_r_bw.row(1) = d_state_r_bw[1].row(i);
        temp_d_r_bw.row(2) = d_state_r_bw[2].row(i);

        Mat3 temp_d_acc_bw = -toSkewSymMat(state_acc_.row(i).transpose() + mean_acc) * jacobianRighthandSO3(-state_r.row(i)) * temp_d_r_bw;// not match to equation in appendix
        d_acc_bw_[0].row(i) = temp_d_acc_bw.row(0);
        d_acc_bw_[1].row(i) = temp_d_acc_bw.row(1);
        d_acc_bw_[2].row(i) = temp_d_acc_bw.row(2);

        Vec3 acc_rot_dt = delta_R_dt_start.transpose()*(state_acc_.row(i).transpose() + mean_acc);
        Vec3 d_acc_d_t = (acc_rot_dt - (state_acc_.row(i).transpose() + mean_acc))/kNumDtJacobianDelta;
        (d_acc_dt_[0])[i] = d_acc_d_t(0);
        (d_acc_dt_[1])[i] = d_acc_d_t(1);
        (d_acc_dt_[2])[i] = d_acc_d_t(2);

    }

    if(correlate)
    {
        state_cor_thread_->join();
    }
}

PreintMeas Se3Integrator::get(const double t)
{
    PreintMeas preint;
    Vec3 r;
    Vec3 d_r_dt;
    Mat3 d_r_dw;
    Vec3 v;
    Vec3 d_v_dt;
    Mat3 d_v_dw;
    Mat3 d_v_df;
    Vec3 p;
    Vec3 d_p_dt;
    Mat3 d_p_dw;
    Mat3 d_p_df;
    VecX t_vec(1);
    t_vec[0] = t;

    double dt = t - start_t_;

    MatX state_ks(9, 6*nb_state_);
    state_ks.setZero();
    Vec9 var_vec = Vec9::Zero();
    for(int i = 0; i < 9; ++i)
    {
        // Rotation
        if(i<3)
        {
            MatX ks = seKernelIntegral(start_t_, t_vec, state_time_, hyper_[i].l2, hyper_[i].sf2);
            r[i] =  (ks*alpha_[i] )(0,0) + (t-start_t_)*hyper_[i].mean;


            MatX ks_K_inv = ks*K_inv_[i]; // ks R1x12 K_inv_[i] R12x12
            d_r_dw.row(i) = ks_K_inv*d_state_bw_[i];// euqation 39 ks_K_inv R1x12 d_state_bw_[i] R12x3
            state_ks.block(i, i*nb_state_, 1, nb_state_) = ks_K_inv;
            // std::cout << i << "th" << " ks_K_inv*d_state_bw_[i] = " << ks_K_inv*d_state_bw_[i] << std::endl;

            d_r_dt[i] = (ks_K_inv*d_d_r_dt_[i] )(0,0);
            var_vec(i) = kssInt(start_t_, t, hyper_[i].l2, hyper_[i].sf2) - (ks*K_inv_[i]*(ks.transpose()))(0,0);
            if(var_vec(i) <= 0) var_vec(i) = dt*dt*hyper_[i].sz2;

        }
        // Velocity
        else if(i < 6)
        {
            MatX ks = seKernelIntegral(start_t_, t_vec, state_time_, hyper_[i].l2, hyper_[i].sf2);
            MatX ks_dt = seKernelIntegralDt(start_t_, t_vec, state_time_, hyper_[i].l2, hyper_[i].sf2);
            v[i-3] =  (ks*alpha_[i] )(0,0) + (t-start_t_)*hyper_[i].mean;//
            d_v_dw.row(i-3) = ks*K_inv_[i]*d_acc_bw_[i-3];
            d_v_df.row(i-3) = ks*K_inv_[i]*d_acc_bf_[i-3];
            d_v_dt(i-3) = (ks_dt*alpha_[i])(0,0) + (ks*K_inv_[i]*d_acc_dt_[i-3])(0,0);
            state_ks.block(i, i*nb_state_, 1, nb_state_) = ks*K_inv_[i];

            var_vec(i) = kssInt(start_t_, t, hyper_[i].l2, hyper_[i].sf2) - (ks*K_inv_[i]*(ks.transpose()))(0,0);
            if(var_vec(i) <= 0) var_vec(i) = std::pow(dt,2.0)*hyper_[i].sz2;
        }
        // Position
        else
        {
            MatX ks = seKernelIntegral2(start_t_, t_vec, state_time_, hyper_[i-3].l2, hyper_[i-3].sf2);
            MatX ks_dt = seKernelIntegral2Dt(start_t_, t_vec, state_time_, hyper_[i-3].l2, hyper_[i-3].sf2);
            p[i-6] =  (ks*alpha_[i-3] )(0,0) + 0.5*(t-start_t_)*(t-start_t_)*hyper_[i-3].mean;//
            d_p_dw.row(i-6) = ks*K_inv_[i-3]*d_acc_bw_[i-6];
            d_p_df.row(i-6) = ks*K_inv_[i-3]*d_acc_bf_[i-6];
            d_p_dt(i-6) = (ks_dt*alpha_[i-3])(0,0) + (ks*K_inv_[i-3]*d_acc_dt_[i-6])(0,0);
            state_ks.block(i, (i-3)*nb_state_, 1, nb_state_) = ks*K_inv_[i-3];
        }
    }

    var_vec.segment<3>(6) = (state_ks.block(6,3*nb_state_,3,3*nb_state_)*(state_var_.segment(3*nb_state_, 3*nb_state_).asDiagonal())*(state_ks.block(6,3*nb_state_,3,3*nb_state_).transpose())).diagonal();
    for(int i = 6; i < 9; ++i)
    {
        if (var_vec(i) <= 0) var_vec(i) = 0.25*std::pow(dt,4.0)*hyper_[i-3].sz2;
    }

    Mat3 j_right = jacobianRighthandSO3(r);
    preint.dt = t - start_t_;
    preint.dt_sq_half = 0.5*std::pow(preint.dt,2);
    preint.delta_R = expMap(r);
    preint.d_delta_R_d_t = j_right*d_r_dt;
    preint.d_delta_R_d_bw = j_right*d_r_dw;
    preint.delta_v = v;
    preint.d_delta_v_d_t = d_v_dt;
    preint.d_delta_v_d_bw = d_v_dw;
    preint.d_delta_v_d_bf = d_v_df;
    preint.delta_p = p;
    preint.d_delta_p_d_t = d_p_dt;
    preint.d_delta_p_d_bw = d_p_dw;
    preint.d_delta_p_d_bf = d_p_df;

    if(correlate_)
    {   
        state_cor_mutex_.lock();
        preint.cov = state_ks*(state_cor_)*(state_ks.transpose());
        state_cor_mutex_.unlock();
    }
    else
    {
        preint.cov = state_ks*(state_var_.asDiagonal())*(state_ks.transpose());
    }
    Mat9 temp_inv_std = preint.cov.diagonal().array().sqrt().inverse().matrix().asDiagonal();
    Mat9 temp_std = var_vec.array().sqrt().matrix().asDiagonal();
    Mat9 temp_d = temp_std * temp_inv_std;
    preint.cov = temp_d * preint.cov * temp_d;
    

    preint.cov.block<3,3>(0,0) = j_right * preint.cov.block<3,3>(0,0) * j_right.transpose();
    preint.cov.block<3,6>(0,3) = j_right * preint.cov.block<3,6>(0,3);
    preint.cov.block<6,3>(3,0) = preint.cov.block<3,6>(0,3).transpose();

    return preint;
}

void Se3Integrator::initialiseStateWithLPM(ImuData& imu_data, std::vector<double>& t_vect, std::vector<double>& t_vect_dt, PreintPrior bias_prior)
{
    PreintOption preint_opt;
    preint_opt.min_freq = 500;
    preint_opt.type = LPM;
    std::vector<std::vector<double> > t;
    t.push_back(t_vect);
    t.push_back(t_vect_dt);
    t.push_back(std::vector<double>(1,start_t_));
    ImuPreintegration preint(imu_data, t_vect[0], t, preint_opt, bias_prior);


    state_d_r_.resize(nb_state_, 3);
    state_acc_.resize(nb_state_, 3);
    d_r_dt_local_.resize(3, nb_state_);
    state_r_temp_.resize(3, nb_state_);
    Mat3 start_R = preint.get(2,0).delta_R;
    // std::cout << "initialiseStateWithLPM start_R = " << start_R << std::endl;
    std::vector<double> revolution(2, 0.0);
    std::vector<Vec3, Eigen::aligned_allocator<Vec3> > prev(2, Vec3::Zero());
    for(int i = nb_overlap_; i < nb_state_; ++i)
    {
        for(int j = 0; j < 2; ++j)
        {
            Vec3 temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
            // std::cout << "i = " << i << "j = " << j << "temp_r delta_R = " << preint.get(j,i).delta_R << std::endl;
            std::vector<Vec3> r_candidates;
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
            auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
            prev[j] = r_adjusted;
            revolution[j] += (id_r-1);
        }
        state_d_r_.row(i) = ((prev[1] - prev[0])/kNumDtJacobianDelta).transpose();// state_d_r_ is the plus increment state_d_r_= [d_r11_t, d_r12_t, d_r13_t; d_r21_t, d_r22_t, d_r23_t;...]
        Vec3 temp_acc = start_R.transpose()*((preint.get(1,i).delta_v - preint.get(0,i).delta_v)/kNumDtJacobianDelta);
        state_acc_.row(i) = temp_acc.transpose();
        // std::cout << "i = " << i << " state_d_r_.row(i)= " << state_d_r_.row(i) << std::endl;
        // std::cout << "i = " << i << " prev[0]= " << prev[0].transpose() << std::endl;
        d_r_dt_local_.col(i) = jacobianRighthandSO3(prev[0]) * (state_d_r_.row(i).transpose());//d_r_dt_local_= [d_r11_t_local, d_r12_t_local, d_r13_t_local; d_r21_t_local, d_r22_t_local, d_r23_t_local;...]^T
        // std::cout << "i = " << i << " d_r_dt_local_.col(i)= " << d_r_dt_local_.col(i).transpose() << std::endl;
        state_r_temp_.col(i) = prev[0];
    }
    revolution[0] = 0.0;
    revolution[1] = 0.0;
    prev[0] = Vec3::Zero();
    prev[1] = Vec3::Zero();

    for(int i = (nb_overlap_ - 1); i >= 0; --i)
    {
        for(int j = 0; j < 2; ++j)
        {
            Vec3 temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
        
            std::vector<Vec3> r_candidates;
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
            r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
            auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
            prev[j] = r_adjusted;
            revolution[j] += (id_r-1);
        }
        state_d_r_.row(i) = ((prev[1] - prev[0])/kNumDtJacobianDelta).transpose();
        Vec3 temp_acc = start_R.transpose()*((preint.get(1,i).delta_v - preint.get(0,i).delta_v)/kNumDtJacobianDelta);
        state_acc_.row(i) = temp_acc.transpose();
        // std::cout << "i = " << i << " state_d_r_.row(i)= " << state_d_r_.row(i) << std::endl;
        // std::cout << "i = " << i << " prev[0]= " << prev[0].transpose() << std::endl;
        d_r_dt_local_.col(i) = jacobianRighthandSO3(prev[0]) * (state_d_r_.row(i).transpose());
        // std::cout << "i = " << i << " d_r_dt_local_.col(i)= " << d_r_dt_local_.col(i).transpose() << std::endl;
        state_r_temp_.col(i) = prev[0];
    }
}

void Se3Integrator::initialiseStateDiff(ImuData& imu_data, std::vector<double>& t_vect, std::vector<double>& t_vect_dt, PreintPrior bias_prior)
{

    // Prepare for the timeshift diff
    {
        ImuData temp_imu_data = imu_data;
        for(size_t i = 0; i < temp_imu_data.gyr.size(); ++i) temp_imu_data.gyr[i].t -= kNumDtJacobianDelta;// minus symbol, make the increment about timeshift terms minus in bias correct op.  
        for(size_t i = 0; i < temp_imu_data.acc.size(); ++i) temp_imu_data.acc[i].t -= kNumDtJacobianDelta;

        d_r_dt_local_shift_.resize(3, nb_state_);
        delta_r_time_.resize(3,nb_state_);

        PreintOption preint_opt;
        preint_opt.min_freq = 500;
        preint_opt.type = LPM;
        std::vector<std::vector<double> > t;
        t.push_back(t_vect);
        t.push_back(t_vect_dt);
        t.push_back(std::vector<double>(1,start_t_));
        // PreintPrior bias_prior;
        ImuPreintegration preint(temp_imu_data, t_vect[0], t, preint_opt, bias_prior);// here has a bug!! bias_prior should set as param to pass here. (Now it's settled )
        Eigen::Matrix3d start_R = preint.get(2,0).delta_R;

        std::array<double, 2> revolution = {0.0, 0.0};
        std::array<Eigen::Vector3d, 3> prev = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};
        for(int i = nb_overlap_; i < nb_state_; ++i)
        {
            for(int j = 0; j < 2; ++j)
            {
                Eigen::Vector3d temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
            
                std::vector<Eigen::Vector3d> r_candidates;
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
                auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
                prev[j] = r_adjusted;
                revolution[j] += (id_r-1);
            }
            Vec3 d_r_shift = (prev[1] - prev[0])/kNumDtJacobianDelta;

            d_r_dt_local_shift_.col(i) = jacobianRighthandSO3(prev[0]) * d_r_shift;
            delta_r_time_.col(i) = jacobianRighthandSO3(prev[0]) * (prev[0]-(state_r_temp_.col(i)));
        }
        revolution = {0.0, 0.0};
        prev = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};

        for(int i = nb_overlap_ - 1; i >= 0; --i)
        {
            for(int j = 0; j < 2; ++j)
            {
                Eigen::Vector3d temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
            
                std::vector<Eigen::Vector3d> r_candidates;
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
                r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
                auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
                prev[j] = r_adjusted;
                revolution[j] += (id_r-1);
            }
            Vec3 d_r_shift = (prev[1] - prev[0])/kNumDtJacobianDelta;

            d_r_dt_local_shift_.col(i) = jacobianRighthandSO3(prev[0]) * d_r_shift; //omega in equation 23
            delta_r_time_.col(i) = jacobianRighthandSO3(prev[0]) * (prev[0]-(state_r_temp_.col(i)));
        }
    }
    // Prepare for the gyr bias diff
    {
        d_r_bw_local_shift_.resize(3, MatX(3,nb_state_));
        delta_r_bw_.resize(3, MatX(3,nb_state_));
        for(int axis = 0; axis < 3; ++axis)
        {
            ImuData temp_imu_data = imu_data;
            for(int i = 0; i < static_cast<int>(temp_imu_data.gyr.size()); ++i) 
                temp_imu_data.gyr[i].data[axis] += kNumGyrBiasJacobianDelta; // here plus delta_bw which means minus delta_bw in imu data(w = w - (bw - delta_bw)), so the last jocabian about d_r_bw is minus perturbation 


            PreintOption preint_opt;
            preint_opt.min_freq = 500;
            preint_opt.type = LPM;
            std::vector<std::vector<double> > t;
            t.push_back(t_vect);
            t.push_back(t_vect_dt);
            t.push_back(std::vector<double>(1,start_t_));
            // PreintPrior bias_prior;
            IterativeIntegrator preint(temp_imu_data, t_vect[0], bias_prior, t, 500.0, true, true);
            Eigen::Matrix3d start_R = preint.get(2,0).delta_R;

            std::array<double, 2> revolution = {0.0, 0.0};
            std::array<Eigen::Vector3d, 3> prev = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};
            for(int i = nb_overlap_; i < nb_state_; ++i)
            {
                for(int j = 0; j < 2; ++j)
                {
                    Eigen::Vector3d temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
                
                    std::vector<Eigen::Vector3d> r_candidates;
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
                    auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
                    prev[j] = r_adjusted;
                    revolution[j] += (id_r-1);
                }
                Vec3 d_r_shift = (prev[1] - prev[0])/kNumDtJacobianDelta;

                d_r_bw_local_shift_[axis].col(i) = jacobianRighthandSO3(prev[0]) * d_r_shift;// R3xn 
                delta_r_bw_[axis].col(i) = jacobianRighthandSO3(prev[0]) * (prev[0]-(state_r_temp_.col(i)));
            }
            revolution = {0.0, 0.0};
            prev = {Eigen::Vector3d::Zero(), Eigen::Vector3d::Zero()};

            for(int i = nb_overlap_ - 1; i >= 0; --i)
            {
                for(int j = 0; j < 2; ++j)
                {
                    Eigen::Vector3d temp_r = logMap(start_R.transpose()*preint.get(j,i).delta_R);
                
                    std::vector<Eigen::Vector3d> r_candidates;
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]-1));
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]));
                    r_candidates.push_back(addN2Pi(temp_r, revolution[j]+1));
                    auto [r_adjusted, id_r] = getClosest(prev[j], r_candidates);
                    prev[j] = r_adjusted;
                    revolution[j] += (id_r-1);
                }
                Vec3 d_r_shift = (prev[1] - prev[0])/kNumDtJacobianDelta;

                d_r_bw_local_shift_[axis].col(i) = jacobianRighthandSO3(prev[0]) * d_r_shift;
                delta_r_bw_[axis].col(i) = jacobianRighthandSO3(prev[0]) * (prev[0]-(state_r_temp_.col(i))); // delta_r in euqation 41 
            }
        }
    }
    state_r_temp_.resize(0,0);
}

void Se3Integrator::finishStateDiff()
{
    MatX state_r(nb_state_,3);
    VecX dt_state = (state_time_.array() - start_t_).matrix();

    for(int axis = 0; axis < 3; ++axis)
    {
        if(axis < 3)
        {
            state_r.col(axis) = K_int_K_inv_[axis]*state_d_r_.col(axis) + (dt_state*hyper_[axis].mean);
        }
    }

    d_d_r_dt_.resize(3, VecX(nb_state_));
    d_state_bw_.resize(3, MatX(nb_state_,3));
    for(int i = 0; i < nb_state_; ++i)
    {
        Vec3 d_r = inverseJacobianRighthandSO3(state_r.row(i).transpose()) * d_r_dt_local_.col(i);


        // For the timeshift
        Vec3 temp_r = state_r.row(i).transpose() + inverseJacobianRighthandSO3(state_r.row(i).transpose())*delta_r_time_.col(i);
        Vec3 d_r_dt = inverseJacobianRighthandSO3(temp_r) * d_r_dt_local_shift_.col(i);
        Vec3 temp_d_d_r_d_t = (d_r_dt - d_r)/kNumDtJacobianDelta;
        d_d_r_dt_[0][i] = temp_d_d_r_d_t[0];
        d_d_r_dt_[1][i] = temp_d_d_r_d_t[1];
        d_d_r_dt_[2][i] = temp_d_d_r_d_t[2];

        // For the gyr bias
        for(int axis = 0; axis < 3; ++axis)
        {
            Vec3 temp_r_w = state_r.row(i).transpose() + inverseJacobianRighthandSO3(state_r.row(i).transpose())*delta_r_bw_[axis].col(i);// equation 41
            Vec3 d_r_dt = inverseJacobianRighthandSO3(temp_r_w) * d_r_bw_local_shift_[axis].col(i);// equation 23 , d_r_dt = state (ideally) 
            Vec3 temp_d_d_r_d_t = (d_r_dt - d_r)/kNumGyrBiasJacobianDelta;
            d_state_bw_[0](i,axis) = temp_d_d_r_d_t(0);
            d_state_bw_[1](i,axis) = temp_d_d_r_d_t(1);
            d_state_bw_[2](i,axis) = temp_d_d_r_d_t(2);

        }
    }
    // std::cout << "d_r_bw_local_shift_[0] = "<< d_r_bw_local_shift_[0] << std::endl;
    // std::cout << "d_r_bw_local_shift_[1] = "<< d_r_bw_local_shift_[1] << std::endl;
    // std::cout << "d_r_bw_local_shift_[2] = "<< d_r_bw_local_shift_[2] << std::endl;
    // std::cout << "d_r_dt_local_ = "<< d_r_dt_local_ << std::endl;

}


// TODO: 修改超参数
void Se3Integrator::initialiseHyperParam(ImuData& imu_data)
{
    for(int i = 0; i < 6; ++i)
    {
        if(i < 3)
        {
            hyper_[i].mean = state_d_r_.col(i).mean();
            hyper_[i].sf2 = ((state_d_r_.col(i).array() - hyper_[i].mean).square()).matrix().mean();
            hyper_[i].sf2 = std::max(hyper_[i].sf2, imu_data.gyr_var);
        }
        else
        {
            hyper_[i].mean = state_acc_.col(i-3).mean();
            hyper_[i].sf2 = ((state_acc_.col(i-3).array() - hyper_[i].mean).square()).matrix().mean();
            hyper_[i].sf2 = std::max(hyper_[i].sf2, imu_data.acc_var);
        }
    }

    Eigen::Vector3d mean_d_r(hyper_[0].mean,hyper_[1].mean,hyper_[2].mean);
    Eigen::Vector3d mean_acc(hyper_[3].mean,hyper_[4].mean,hyper_[5].mean);
    // std::cout << "intial hyper r mean = " << mean_d_r.transpose() << " acc mean = " << mean_acc.transpose() << std::endl;

    state_d_r_.rowwise() -= (mean_d_r.transpose());
    state_acc_.rowwise() -= (mean_acc.transpose());
    // Lengthscales  (现就就是按照3/state_freq_来设置的)
    double l2 = std::pow(3.0/state_freq_, 2);  // original

    // double l2 = std::pow(4.0/state_freq_, 2);  // lengthscale test
    // double l2 = std::pow(5.0/state_freq_, 2);  // lengthscale test
    // double l2 = std::pow(6.0/state_freq_, 2);  // lengthscale test
    // double l2 = std::pow(7.0/state_freq_, 2);  // lengthscale test
    // double l2 = std::pow(8.0/state_freq_, 2);  // lengthscale test

    for(int i = 0; i < 3; ++i)
    {
        hyper_[i].l2 = l2;
        hyper_[i+3].l2 = l2;

        hyper_[i].sz2 = imu_data.gyr_var;
        hyper_[i+3].sz2 = imu_data.acc_var;
    }
}

void Se3Integrator::computeStateCorr(const MatX& state_J, const VecX& state_std)
{
    state_cor_mutex_.lock();
    state_cor_ = state_J.transpose() * state_J;
    Eigen::LLT<MatX> cor_llt(state_cor_ + 0.00001*MatX::Identity(6*nb_state_,6*nb_state_));
    MatX L_cor = cor_llt.matrixL();
    state_cor_ = L_cor.triangularView<Eigen::Lower>().transpose().solve(L_cor.triangularView<Eigen::Lower>().solve(MatX::Identity(6*nb_state_,6*nb_state_)));


    VecX d_inv_cor = state_cor_.diagonal().array().sqrt().inverse();
    VecX temp_d_cor = state_std.array() * (d_inv_cor.array());
    state_cor_ = temp_d_cor.asDiagonal() * state_cor_ * (temp_d_cor.asDiagonal());

    state_cor_mutex_.unlock();
}

} // namespace ugpm