#pragma once

#include <chrono>
#include <string>
#include <iostream>

namespace ugpm
{

// Class to compute preintegrated measurements and potentially store the pre-computed meausrements

class StopWatch
{   
public:
    StopWatch();

    //Start the counting (also used to get time while running);
    double start();

    // Since the first "start after the last reset"
    double getTotal();

    // Since the 
    double getLast();

    double stop();
    void reset();


    void print();

    void print(std::string str);

private:
    double counter_ = 0;
    bool stopped_ = true;
    std::chrono::high_resolution_clock::duration duration_;
    std::chrono::high_resolution_clock::time_point last_;
};

} // namespace ugpm