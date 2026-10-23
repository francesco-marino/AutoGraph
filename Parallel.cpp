#include "Parallel.h"

#include <chrono>

double GetTime() {
    using Clock = std::chrono::steady_clock;
    return std::chrono::duration<double>(Clock::now().time_since_epoch()).count();
}
