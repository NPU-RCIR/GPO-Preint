#include <ugpm/stop_watch.hpp>

namespace ugpm {

StopWatch::StopWatch(){
    duration_ = std::chrono::high_resolution_clock::duration::zero();
}

//Start the counting (also used to get time while running);
double StopWatch::start(){
    double output = 0.0;
    auto temp = std::chrono::high_resolution_clock::now();
    if(!stopped_)
    {
        duration_ += (temp - last_);
        output = std::chrono::duration_cast<std::chrono::microseconds>(duration_).count();
    }
    last_ = temp;
    stopped_ = false;
    return output/1000.0;
}

// Since the first "start after the last reset"
double StopWatch::getTotal(){
    auto temp = std::chrono::high_resolution_clock::now();
    return std::chrono::duration_cast<std::chrono::microseconds>(duration_ + (temp - last_)).count()/1000.0;
}

// Since the 
double StopWatch::getLast(){
    auto temp = std::chrono::high_resolution_clock::now();
    return std::chrono::duration_cast<std::chrono::microseconds>(temp - last_).count()/1000.0;

}

double StopWatch::stop(){
    if(!stopped_)
    {
        auto temp = std::chrono::high_resolution_clock::now();
        stopped_ = true;
        duration_ += (temp - last_);
        return std::chrono::duration_cast<std::chrono::microseconds>(duration_).count()/1000.0;
    }
    else
    {
        std::cout << "WARNING: Stopping a StopWatch that is not running, returning negative time" << std::endl;
        return -1;
    }
}

void StopWatch::reset(){
    stopped_ = true;
    duration_ = std::chrono::high_resolution_clock::duration::zero();
}


void StopWatch::print(){
    print("Time elapsed:");
}

void StopWatch::print(std::string str){
    std::cout << str << " " << std::chrono::duration_cast<std::chrono::microseconds>(duration_).count()/1000.0 << " ms" << std::endl;
}

}