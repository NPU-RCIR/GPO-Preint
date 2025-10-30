#include <ugpm/imu_preint.hpp>

namespace ugpm {

ImuPreintegration::Ptr ImuPreintegration::MakeShared(
            const ImuData& imu_data,
            const double start_t,
            const double infer_t,
            const PreintOption opt,
            const PreintPrior prior,
            const bool rot_only,
            const int overlap) {
    return std::make_shared<ImuPreintegration>(imu_data, start_t, infer_t, opt, prior, rot_only, overlap);
}


ImuPreintegration::ImuPreintegration(const ImuData& imu_data,
                const double start_t,
                const std::vector<std::vector<double> >& infer_t,
                const PreintOption opt,
                const PreintPrior prior,
                const bool rot_only,
                const int overlap)
                    :imu_data_(imu_data) {
    // if(!imu_data.checkFrequency())
    // {
    //     std::cout << "WARNING: There might be an issue with the IMU data timestamps. This is not handled in the current version (can lead to undefined behavior or alter the performance of the preintegration)." << std::endl;
    //     exit(1);
    // }

    // If not by chunks
    if(opt.quantum < 0)
    {
        opt_ = opt;
        prior_ = prior;
        start_t_ = start_t;

        // size_t nb_infer_vec = infer_t.size();

        if(opt_.type == UGPM)
        {
            std::cout.precision(17);
            // Get the maximum timestamp of infering points
            std::vector<double> temp_max;
            for(size_t i = 0; i < infer_t.size(); ++i)
            {
                if(infer_t[i].size() > 0)
                {
                    temp_max.push_back(*max_element(infer_t[i].begin(), infer_t[i].end()));
                    // std::cout<<"temp max is "<<*max_element(infer_t[i].begin(), infer_t[i].end())<<std::endl;
                }
            }
            double duration = ( *max_element(temp_max.begin(), temp_max.end()) ) - start_t;
            
            // std::cout<<"start time is "<<start_t<<std::endl;
            // std::cout<<"duration time is "<<duration<<std::endl;
            // std::cout<<"state frequency is "<<opt_.state_freq<<std::endl;

            
            // Se3Integrator se3_int(imu_data, start_t, prior, duration, opt_.state_freq, overlap, opt_.correlate);
            Se3Inte_Ptr_ = Se3Integrator::MakeShared(imu_data, start_t, prior, duration, opt_.state_freq, overlap, opt_.correlate);
            preint_.resize(infer_t.size());
            for(size_t i = 0; i < infer_t.size(); ++i)
            {
                preint_[i].reserve(infer_t[i].size());
                for(size_t j = 0; j < infer_t[i].size(); ++j)
                {
                    // preint_[i].push_back(se3_int.get(infer_t[i][j]));
                    preint_[i].push_back(Se3Inte_Ptr_->get(infer_t[i][j]));
                }
            }
        }
        else
        {
            IterativeIntegrator integrator(imu_data, start_t, prior, infer_t, opt_.min_freq, false, false);


            preint_.resize(infer_t.size());
            for(size_t i = 0; i < infer_t.size(); ++i)
            {
                preint_[i].reserve(infer_t[i].size());
                for(size_t j = 0; j < infer_t[i].size(); ++j)
                {
                    preint_[i].push_back(integrator.get(i,j));
                }
            }
        }
    }
    // If per-chunck
    else
    {
    
        // Get last inferrence timestamp
        std::vector<double> temp_t;
        for(auto t:infer_t)
        {
            if(t.size()>0) temp_t.push_back(t.back());
        }
        double last_t = infer_t[0].back();
        if(temp_t.size()>1)
        {
            last_t = *std::max_element(temp_t.begin(), temp_t.end());
        }


        // Get the overlap value (check diff between )
        double acc_period = (imu_data.acc.back().t - imu_data.acc[0].t) / (imu_data.acc.size()-1);
        double gyr_period = (imu_data.gyr.back().t - imu_data.gyr[0].t) / (imu_data.gyr.size()-1);
        double imu_period = std::max(acc_period, gyr_period);
        double t_overlap = imu_period * overlap;
        


        int nb_chuncks = (int) std::ceil((last_t - start_t)/opt.quantum);
        if(nb_chuncks == 0) nb_chuncks = 1;

        // Create pointers for the inference times
        std::vector<int> pointers(infer_t.size(),0);
        PreintMeas prev_chunck_preint;
        preint_.resize(infer_t.size());
        for(int i = 0; i < nb_chuncks; ++i)
        {
            double chunck_start_t = start_t + (i*opt.quantum);
            double chunck_end_t = start_t + ((i+1)*opt.quantum);
            if(i == nb_chuncks-1) chunck_end_t = std::numeric_limits<double>::infinity();

            std::vector<std::vector<double> > temp_infer_t(infer_t.size());
            if(i != (nb_chuncks - 1))
            {
                std::vector<double> temp_temp_t;
                temp_temp_t.push_back(chunck_end_t);
                temp_infer_t.push_back(temp_temp_t);
            }
            for(size_t j = 0; j < infer_t.size(); ++j)
            {
                bool loop = true;
                while(loop)
                {
                    if(pointers[j] < static_cast<int>(infer_t[j].size()))
                    {
                        if(infer_t[j][pointers[j]] < chunck_end_t)
                        {
                            temp_infer_t[j].push_back(infer_t[j][pointers[j]]);
                            pointers[j]++;
                        }
                        else
                        {
                            loop = false;
                        }
                    }
                    else
                    {
                        loop = false;
                    }
                }

            }
            auto temp_imu_data = imu_data.get(chunck_start_t-t_overlap, chunck_end_t+t_overlap);
            auto temp_opt = opt;
            temp_opt.quantum = -1;
            ImuPreintegration preint(
                    temp_imu_data,
                    chunck_start_t,
                    temp_infer_t,
                    temp_opt,
                    prior,
                    rot_only,
                    overlap);

            if(i == 0)
            {
                if(nb_chuncks > 1)
                {
                    prev_chunck_preint = preint.get(infer_t.size(), 0, 0.0, 0.0);
                }
                for(size_t j = 0; j < infer_t.size(); ++j)
                {
                    for(size_t h = 0; h < temp_infer_t[j].size(); ++h)
                    {
                        preint_[j].push_back(preint.get(j,h, 0.0, 0.0));
                    }
                }
            }
            else
            {

                for(size_t j = 0; j < infer_t.size(); ++j)
                {
                    for(size_t h = 0; h < temp_infer_t[j].size(); ++h)
                    {
                        PreintMeas temp_preint = combinePreints(prev_chunck_preint, preint.get(j,h, 0.0, 0.0));

                        preint_[j].push_back(temp_preint);
                    }
                }
                if(i != (nb_chuncks-1))
                {
                    PreintMeas temp_chunck_preint = combinePreints(prev_chunck_preint,preint.get(infer_t.size(), 0, 0.0, 0.0));

                    prev_chunck_preint = temp_chunck_preint;


                }
            }
            
        }

    }
}

// Constructor overloading given only a vector of timestamps
ImuPreintegration::ImuPreintegration(const ImuData& imu_data,
        const double start_t,
        const std::vector<double>& infer_t,
        const PreintOption opt,
        const PreintPrior prior,
        const bool rot_only,
        const int overlap)
            : ImuPreintegration(imu_data, start_t, std::vector<std::vector<double> >(1,infer_t), opt, prior, rot_only, overlap) {
    query_type_ = kVec;
}

// Constructor overloading given only a one timestamp
ImuPreintegration::ImuPreintegration(const ImuData& imu_data,
        const double start_t,
        const double infer_t,
        const PreintOption opt,
        const PreintPrior prior,
        const bool rot_only,
        const int overlap)
            : ImuPreintegration(imu_data, start_t, std::vector<std::vector<double> >(1,std::vector<double>(1,infer_t)), opt, prior, rot_only, overlap) {
    query_type_ = kSingle;
}


// Get the preintegrated measurement as per indexed in the given inference times of the constructor
PreintMeas ImuPreintegration::get(const int index_1, const int index_2, double acc_bias_std, double gyr_bias_std) {
    if ((index_1 >= 0) && 
        (index_2 >= 0) &&
        (index_1 < static_cast<int>(preint_.size())) &&
        (index_2 < static_cast<int>(preint_[index_1].size())))
    {
        // To be checked
        
        
        PreintMeas out = preint_[index_1][index_2];

        if(acc_bias_std > 0.0 || gyr_bias_std > 0.0)
        {
            Mat9_6 J;
            Mat6 b_cov = Mat6::Zero();
            b_cov.block<3,3>(0,0) = Mat3::Identity() * gyr_bias_std * gyr_bias_std;
            b_cov.block<3,3>(3,3) = Mat3::Identity() * acc_bias_std * acc_bias_std;
            J.block<3,3>(0,0) = inverseJacobianRighthandSO3(Vec3::Zero());
            J.block<3,3>(0,3) = Mat3::Zero();
            J.block<3,3>(3,0) = out.d_delta_v_d_bw;
            J.block<3,3>(3,3) = out.d_delta_v_d_bf;
            J.block<3,3>(6,0) = out.d_delta_p_d_bw;
            J.block<3,3>(6,3) = out.d_delta_p_d_bf;// ?

            out.cov +=  J * b_cov * J.transpose();
        }
        return out;
    }
    else
    {
        throw std::range_error("ImuPreintegration::get: Trying to get precomputed preintegrated measurements (wrong index query?)");
    }

}
void ImuPreintegration::print(){
    for(auto i=preint_.begin(); i!=preint_.end();++i){
        for(auto j=i->begin(); j!=i->end();++j){
            j->printAll();
        }
    }
    std::cout<<"preint size is "<<preint_.size()<<std::endl;

}

// Overload of the get function when vector in the constructor
PreintMeas ImuPreintegration::get(const int index_1, double acc_bias_std, double gyr_bias_std) {
    if(query_type_ == kVec) return get(0, index_1, acc_bias_std, gyr_bias_std);
    else throw std::range_error("ImuPreintegration::get: The type of query does not math the type of constructor");
}


// Overload of the get function when single timestamp in the constructor
PreintMeas ImuPreintegration::get(double acc_bias_std, double gyr_bias_std) {
    if(query_type_ == kSingle) return get(0, 0, acc_bias_std, gyr_bias_std);
    else throw std::range_error("ImuPreintegration::get: The type of query does not math the type of constructor");
}

PreintMeas ImuPreintegration::interpolate(const double timestamp) const {
    return this->Se3Inte_Ptr_->get(timestamp);
}

}// namespace ugpm