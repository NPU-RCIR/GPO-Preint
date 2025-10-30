#include <io_utils/record_to_file.hpp>

namespace io_utils { // namespace io_utils

std::vector<double> Recorder::global_image_timestamps_;
std::vector<std::string> Recorder::global_image_paths_;
std::string Recorder::static_dataset_path_;

template<typename Event>
auto Recorder::recordFtsTraj(const std::string& file_path, std::vector<Event>& fts_traj) -> void {
    if(fts_traj.size() < 5) return;

    LOG(INFO) << "Recording Fts Traj (Format: traj_id event_id t x y p) to file " << file_path << " ...";
    std::ofstream file;
    file.open(file_path, std::ios_base::app);
    if (!file.is_open()) {
        LOG(ERROR) << "Error opening file. " << file_path;
        return;
    }

    for(size_t i=0; i<fts_traj.size(); ++i) {
        file << this->traj_counter_ <<"," << i << "," << fts_traj[i].t <<"," << fts_traj[i].x << "," << fts_traj[i].y <<"," <<fts_traj[i].p << std::endl;
    }

    ++this->traj_counter_;
}

template<typename FtsTrajPtr, typename TrajPoint>
void Recorder::alignToFrame(const std::map<uint64_t, FtsTrajPtr> &fts_map) {
    size_t min_start_index = std::numeric_limits<size_t>::max();
    size_t max_end_index = std::numeric_limits<size_t>::min();

    this->min_id_ = std::numeric_limits<double>::max();
    this->max_id_ = std::numeric_limits<double>::min();

    for(auto itter=fts_map.begin(); itter!=fts_map.end(); ++itter) {
        const int fts_key = itter->first;
        const double start_timestamp = itter->second->traj_points_.front().t_;
        const double end_timestamp = itter->second->traj_points_.back().t_;

        if(fts_key < this->min_id_) {
            this->min_id_ = fts_key;
        }

        if(this->max_id_ < fts_key) {
            this->max_id_ = fts_key;
        }
        // if(start_timestamp < min_start_tps) {
        //     min_start_tps = start_timestamp;
        // }

        // if(max_end_pts < end_timestamp) {
        //     max_end_pts = end_timestamp;
        // }

        auto it_t = std::lower_bound(this->image_timestamps_.begin(), this->image_timestamps_.end(), start_timestamp,
                            [](const double& tsp, const double &start_timestamp) { return tsp < start_timestamp; });

        const size_t start_index = it_t - this->image_timestamps_.begin();

        auto it_t_end = std::lower_bound(this->image_timestamps_.begin(), this->image_timestamps_.end(), end_timestamp,
                            [](const double& tsp, const double &end_timestamp) { return tsp < end_timestamp; });

        if((*it_t_end) > end_timestamp)  --it_t_end;
        
        const size_t end_index = it_t_end - this->image_timestamps_.begin();

        if(min_start_index > start_index) {
            min_start_index = start_index;
        }

        if(max_end_index < end_index) {
            max_end_index = end_index;
        }

        for(size_t i=start_index; i<=end_index; ++i) {
            auto back_end_itter = std::lower_bound(itter->second->traj_points_.begin(), itter->second->traj_points_.end(), this->image_timestamps_[i],
                            [](const TrajPoint& fts_pt, const double &timestamp) { return fts_pt.t_ < timestamp; });

            auto front_end_itter = back_end_itter - 1;

            double front_tps = (*front_end_itter).t_;
            float front_x = (*front_end_itter).x_;
            float front_y = (*front_end_itter).y_;

            double back_tps = (*back_end_itter).t_;
            float back_x = (*back_end_itter).x_;
            float back_y = (*back_end_itter).y_;

            double ratio_front = (back_tps - this->image_timestamps_[i]) / (back_tps - front_tps);
            double ratio_back = (this->image_timestamps_[i] - front_tps ) / (back_tps - front_tps);
            float interpo_x = front_x * ratio_front + back_x * ratio_back;
            float interpo_y = front_y * ratio_front + back_y * ratio_back;

            FtsPt pt;
            pt.fts_index = fts_key;
            pt.x = interpo_x;
            pt.y = interpo_y;

            if(this->stored_fts_.find(this->image_timestamps_[i]) != this->stored_fts_.end()) {
                this->stored_fts_[this->image_timestamps_[i]].push_back(pt);
            } else {
                std::vector<FtsPt> pts;
                pts.push_back(pt);
                this->stored_fts_[this->image_timestamps_[i]] = pts;
            }
        }
    }

    for(size_t i=min_start_index; i<=max_end_index; ++i) {
        const double tps = this->image_timestamps_[i];
        LOG(INFO) << "Current Image timestamp = " << tps;
        auto &fts_vec = this->stored_fts_[tps];

        std::string image_path = this->dataset_path_ + '/' + this->image_paths_[i];

        // TODO: OpenCV 读取图片， 并将特征点画入image
        cv::Mat grey_image = cv::imread(image_path, cv::IMREAD_GRAYSCALE);
        cv::imshow("Tracked Image", grey_image);
        cv::Mat cur_img_color;
        cv::cvtColor(grey_image, cur_img_color, cv::COLOR_GRAY2RGB, 3);
        
        for(auto &fts: fts_vec) {
            const float radius = 3.25;

            float r, g, b;
            Recorder::getcolor(static_cast<double>(fts.fts_index) - min_id_, max_id_ - min_id_, b, g, r);
            cv::circle(cur_img_color, cv::Point2f(fts.x, fts.y), radius,
                         cv::Scalar(r * 255, g * 255, b * 255), 1, cv::LINE_AA);
        }

        cv::imshow("Tracked Image",cur_img_color);

        cv::waitKey(0);
    }

    return;
}

bool Recorder::parseImageInfo(const std::string& file_path) {
    LOG(INFO) << "Loading Image File (Format: t image_path) from file " << file_path << " ...";
    std::string::size_type ipos = file_path.find_last_of('/') + 1;

    this->dataset_path_ = file_path.substr(0, ipos);

    std::ifstream file(file_path);
    if (file.fail()) {
    LOG(ERROR) << "Error opening file. " << file_path;
    return false;
    }
    // Preallocation.
    size_t num_images = Recorder::countLinesInFile(file);
    this->image_timestamps_.clear();
    this->image_timestamps_.reserve(num_images);
    this->image_paths_.clear();
    this->image_paths_.reserve(num_images);

    // Loop over lines parsing them as events.
    for (size_t i = 0; i < num_images && (!file.eof()); ++num_images) {
        // RPG event txt file: t: double, x: uint16_t, y: uint16_t, bool: p
        double t;
        std::string image_path;
        file >> t >> image_path;

        this->image_timestamps_.template emplace_back(t);
        this->image_paths_.template emplace_back(image_path);
    }

    file.close();
    LOG(INFO) << "Successfully loaded  " << this->image_timestamps_.size() << " images.";
    return true;
}

size_t Recorder::countLinesInFile(std::ifstream& file) {
    file.clear();
    file.seekg(0, std::ios::beg);  // Reset reading point
    size_t n_lines = 0;
    for (std::string line;!file.eof(); ++n_lines) {std::getline(file, line);}
    file.clear();
    file.seekg(0, std::ios::beg);  // Reset reading point
    return n_lines;
}


template<typename FtsTrajPtr, typename TrajPoint>
void Recorder::visualizeTrackedFts(const std::map<uint64_t, FtsTrajPtr> &fts_map, double curr_time, double duration) {
    std::vector<uint64_t> key_list;
    std::vector<cv::Point2f> point_list;

    //LOG(INFO) << "visualizeTrackedFts";

    for(auto itter=fts_map.begin(); itter!=fts_map.end(); ++itter) {
        auto tail_traj_pt = itter->second->traj_points_.back();
        if(tail_traj_pt.t_ < curr_time - duration) continue;

        auto key = itter->first;
        key_list.push_back(key);
        point_list.push_back(cv::Point2f(tail_traj_pt.x_, tail_traj_pt.y_));
    }

    if(key_list.size() < 2) 
        return;

    //LOG(INFO) << "visualizeTrackedFts" << key_list.size();

    auto min_it = std::min_element(key_list.begin(), key_list.end());
    auto max_it = std::max_element(key_list.begin(), key_list.end());

    //LOG(INFO) << "visualizeTrackedFts";

    uint64_t min_key = (*min_it);
    uint64_t max_key = (*max_it);

    //LOG(INFO) << "visualizeTrackedFts";

    auto it_t_end = std::lower_bound(Recorder::global_image_timestamps_.begin(), Recorder::global_image_timestamps_.end(), curr_time,
                            [](const double& tsp, const double &curr_time) { return tsp < curr_time; });
    
    size_t picked_index = it_t_end - Recorder::global_image_timestamps_.begin();
    LOG(INFO) << "visualizeTrackedFts";
    if(picked_index > 1) {
        auto front_idx = picked_index-1;
        picked_index = (curr_time - Recorder::global_image_timestamps_[front_idx] < Recorder::global_image_timestamps_[picked_index] - curr_time) ? front_idx : picked_index;
    }
    std::string image_path = Recorder::static_dataset_path_ + '/' + Recorder::global_image_paths_[picked_index];

    //LOG(INFO) << "visualizeTrackedFts";

    // TODO: OpenCV 读取图片， 并将特征点画入image
    cv::Mat grey_image = cv::imread(image_path, cv::IMREAD_GRAYSCALE);
    cv::imshow("Tracked Image", grey_image);
    cv::Mat cur_img_color;
    cv::cvtColor(grey_image, cur_img_color, cv::COLOR_GRAY2RGB, 3);
    
    for(size_t i=0; i<point_list.size(); ++i) {
        const float radius = 3.25;

        float r, g, b;
        Recorder::getcolor(static_cast<float>(key_list[i] - min_key), static_cast<float>(max_key - min_key), b, g, r);
        cv::circle(cur_img_color, point_list[i], radius,
                        cv::Scalar(r * 255, g * 255, b * 255), 1, cv::LINE_AA);
    }

    cv::imshow("Tracked Image", cur_img_color);

    //LOG(INFO) << "visualizeTrackedFts";

    cv::waitKey(1);
}

void Recorder::initImageFromDataset(const std::string& file_path) {
    LOG(INFO) << "Loading Image File (Format: t image_path) from file " << file_path << " ...";
    std::string::size_type ipos = file_path.find_last_of('/') + 1;

    Recorder::static_dataset_path_ = file_path.substr(0, ipos);

    std::ifstream file(file_path);
    if (file.fail()) {
    LOG(ERROR) << "Error opening file. " << file_path;
    return;
    }
    // Preallocation.
    size_t num_images = Recorder::countLinesInFile(file);
    LOG(INFO) << "Num of images = " <<num_images;
    Recorder::global_image_timestamps_.clear();
    Recorder::global_image_timestamps_.reserve(num_images);
    Recorder::global_image_paths_.clear();
    Recorder::global_image_paths_.reserve(num_images);

    // Loop over lines parsing them as events.
    for (size_t i = 0; i < num_images && (!file.eof()); ++num_images) {
        // RPG event txt file: t: double, x: uint16_t, y: uint16_t, bool: p
        double t;
        std::string image_path;
        file >> t >> image_path;

        Recorder::global_image_timestamps_.push_back(t);
        Recorder::global_image_paths_.push_back(image_path);
    }

    file.close();
    LOG(INFO) << "Successfully loaded  " << Recorder::global_image_timestamps_.size() << " image timestamps.";
    return;
}

void Recorder::getcolor(float p, float np, float& r, float& g, float& b) {
    float inc = 4.0 / np;
    float x = p * inc;
    r = 0.0f;
    g = 0.0f;
    b = 0.0f;

    if ((0 <= x && x <= 1) || (5 <= x && x <= 6))
        r = 1.0f;
    else if (4 <= x && x <= 5)
        r = x - 4;
    else if (1 <= x && x <= 2)
        r = 1.0f - (x - 1);

    if (1 <= x && x <= 3)
        g = 1.0f;
    else if (0 <= x && x <= 1)
        g = x - 0;
    else if (3 <= x && x <= 4)
        g = 1.0f - (x - 3);

    if (3 <= x && x <= 5)
        b = 1.0f;
    else if (2 <= x && x <= 3)
        b = x - 2;
    else if (5 <= x && x <= 6)
        b = 1.0f - (x - 5);
}


void Recorder::writeToFile(const std::string &file_path, const double tsp, const double tx, const double ty, const double tz, 
                 const double qx, const double qy, const double qz, const double qw, 
                 const double vx, const double vy, const double vz, const double rx, const double ry, const double rz) {
  std::ofstream file;
  file.open(file_path, std::ios_base::app);
  if (!file.is_open()) {
      LOG(ERROR) << "Error opening file. " << file_path;
      return;
  }

  file << std::fixed << std::setprecision(9) << tsp <<" " << tx << " " << ty << " " << tz << " " << qx << " " << qy << " " << qz << " " << qw << " " << vx << " " << vy << " " << vz 
       << " " << rx << " " << ry << " " << rz << std::endl;
  file.close();
  LOG(INFO) <<"Successfully write estimate results to "<<file_path;
}

void Recorder::writeToFileVec6(const std::string &file_path, const double tsp, const double rx, const double ry, const double rz, 
                 const double tx, const double ty, const double tz) {
  std::ofstream file;
  file.open(file_path, std::ios_base::app);
  if (!file.is_open()) {
      LOG(ERROR) << "Error opening file. " << file_path;
      return;
  }

  file << std::fixed << std::setprecision(9) << tsp <<" " << rx << " " << ry << " " << rz << " " << tx << " " << ty << " " << tz << std::endl;
  file.close();
  LOG(INFO) <<"Successfully write a vector 6 results to "<<file_path;
}

void Recorder::writeToFileLandmark(const std::string &file_path, const uint64_t ldm_idx, const double x, const double y, const double z) {
    std::ofstream file;
    file.open(file_path, std::ios_base::app);
    if (!file.is_open()) {
        LOG(ERROR) << "Error opening file. " << file_path;
        return;
    }
    file << std::fixed << std::setprecision(9) << ldm_idx << " " << x << " " << y << " " << z << std::endl;
    file.close();
    LOG(INFO) <<"Successfully write a landmark results to "<<file_path << " with ldm_idx: " << ldm_idx;
}

void Recorder::recordRuntime(const std::string &file_path, const double tsp, const double delta_t){
  std::ofstream file;
  file.open(file_path, std::ios_base::app);
  if (!file.is_open()) {
      LOG(ERROR) << "Error opening file. " << file_path;
      return;
  }
  file << std::fixed << std::setprecision(9) << tsp <<" " << delta_t << std::endl;
  file.close();
  LOG(INFO) <<"Successfully write runtime to "<<file_path;
}

void Recorder::writeTrackedFts(const std::string &file_path, uint64_t unique_id, double tsp, double x, double y) {
  std::ofstream file;
  file.open(file_path, std::ios_base::app);
  if (!file.is_open()) {
      LOG(ERROR) << "Error opening file.  path = " << file_path;
      return;
  }
  file << unique_id << " " << std::fixed << std::setprecision(9) << tsp << " " << x << " " << y << std::endl;
  file.close();
  // LOG(INFO) <<"Successfully write runtime to "<<file_path;
}


}  // namespace io_utils