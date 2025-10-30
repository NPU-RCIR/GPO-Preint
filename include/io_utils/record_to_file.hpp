#pragma once

#include <fstream>
#include <vector>
#include <map>
#include <string>
#include <opencv2/opencv.hpp>

#include <glog/logging.h>

namespace io_utils {

struct FtsPt{
  int fts_index;
  float x;
  float y;
};

class Recorder {
public:
    template<typename Event>
    auto recordFtsTraj(const std::string& file_path, std::vector<Event>& fts_traj) -> void;

    // std::map<int, FtsTraj::Ptr>
    template<typename FtsTrajPtr, typename TrajPoint>
    void alignToFrame(const std::map<uint64_t, FtsTrajPtr> &fts_map);

    bool parseImageInfo(const std::string& file_path);

    Recorder() = default;
    ~Recorder() = default;

private:
  size_t traj_counter_ = 0;
  std::vector<double> image_timestamps_;
  std::vector<std::string> image_paths_;
  std::map<double, std::vector<FtsPt>> stored_fts_;
  std::string dataset_path_;
  double min_id_;
  double max_id_;

public:
  template<typename FtsTrajPtr, typename TrajPoint>
  static void visualizeTrackedFts(const std::map<uint64_t, FtsTrajPtr> &fts_map, double curr_time, double duration);

  static void initImageFromDataset(const std::string& file_path);

  static std::vector<double> global_image_timestamps_;
  static std::vector<std::string> global_image_paths_;
  static std::string static_dataset_path_;

  static size_t countLinesInFile(std::ifstream& file);

  static void getcolor(float p, float np, float& r, float& g, float& b);

  static void writeToFile(const std::string &file_path, const double tsp, const double tx, const double ty, const double tz, 
                 const double qx, const double qy, const double qz, const double qw, 
                 const double vx, const double vy, const double vz, const double rx, const double ry, const double rz);

  static void writeToFileVec6(const std::string &file_path, const double tsp, const double rx, const double ry, const double rz, 
                  const double tx, const double ty, const double tz);

  static void writeToFileLandmark(const std::string &file_path, const uint64_t ldm_idx, const double x, const double y, const double z);

  static void recordRuntime(const std::string &file_path, const double tsp, const double delta_t);

  static void writeTrackedFts(const std::string &file_path, uint64_t unique_id, double tsp, double x, double y);
};

// namespace record {

// // static void writeToFile(const std::string &file_path, const double tsp, const double tx, const double ty, const double tz, 
// //                  const double qx, const double qy, const double qz, const double qw, 
// //                  const double vx, const double vy, const double vz, const double rx, const double ry, const double rz) {
// //   std::ofstream file;
// //   file.open(file_path, std::ios_base::app);
// //   if (!file.is_open()) {
// //       LOG(ERROR) << "Error opening file. " << file_path;
// //       return;
// //   }

// //   file << std::fixed << std::setprecision(9) << tsp <<" " << tx << " " << ty << " " << tz << " " << qx << " " << qy << " " << qz << " " << qw << " " << vx << " " << vy << " " << vz 
// //        << " " << rx << " " << ry << " " << rz << std::endl;
// //   file.close();
// //   LOG(INFO) <<"Successfully write estimate results to "<<file_path;
// // }

// // static void writeToFileVec6(const std::string &file_path, const double tsp, const double rx, const double ry, const double rz, 
// //                  const double tx, const double ty, const double tz) {
// //   std::ofstream file;
// //   file.open(file_path, std::ios_base::app);
// //   if (!file.is_open()) {
// //       LOG(ERROR) << "Error opening file. " << file_path;
// //       return;
// //   }

// //   file << std::fixed << std::setprecision(9) << tsp <<" " << rx << " " << ry << " " << rz << " " << tx << " " << ty << " " << tz << std::endl;
// //   file.close();
// //   LOG(INFO) <<"Successfully write a vector 6 results to "<<file_path;
// // }

// // static void writeToFileLandmark(const std::string &file_path, const uint64_t ldm_idx, const double x, const double y, const double z) {
// //     std::ofstream file;
// //     file.open(file_path, std::ios_base::app);
// //     if (!file.is_open()) {
// //         LOG(ERROR) << "Error opening file. " << file_path;
// //         return;
// //     }
// //     file << std::fixed << std::setprecision(9) << ldm_idx << " " << x << " " << y << " " << z << std::endl;
// //     file.close();
// //     LOG(INFO) <<"Successfully write a landmark results to "<<file_path << " with ldm_idx: " << ldm_idx;
// // }

// // static void recordRuntime(const std::string &file_path, const double tsp, const double delta_t){
// //   std::ofstream file;
// //   file.open(file_path, std::ios_base::app);
// //   if (!file.is_open()) {
// //       LOG(ERROR) << "Error opening file. " << file_path;
// //       return;
// //   }
// //   file << std::fixed << std::setprecision(9) << tsp <<" " << delta_t << std::endl;
// //   file.close();
// //   LOG(INFO) <<"Successfully write runtime to "<<file_path;
// // }

// // static void writeTrackedFts(const std::string &file_path, uint64_t unique_id, double tsp, double x, double y) {
// //   std::ofstream file;
// //   file.open(file_path, std::ios_base::app);
// //   if (!file.is_open()) {
// //       LOG(ERROR) << "Error opening file.  path = " << file_path;
// //       return;
// //   }
// //   file << unique_id << " " << std::fixed << std::setprecision(9) << tsp << " " << x << " " << y << std::endl;
// //   file.close();
// //   // LOG(INFO) <<"Successfully write runtime to "<<file_path;
// // }

// } // namespace record

}// namespace io_utils