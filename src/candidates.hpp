// The eight north and eight south candidates that may be issued at 435 s.
#pragma once

#include <string>
#include <vector>

#include "dispatch.hpp"

namespace ridge {

inline std::vector<GateCandidate> north_candidates() {
    return {
        {"N-0", 435, 475, 535, 0.00, 15}, {"N-1", 435, 480, 535, 0.05, 15},
        {"N-2", 435, 485, 535, 0.10, 15}, {"N-3", 435, 490, 535, 0.15, 15},
        {"N-4", 435, 495, 535, 0.18, 15}, {"N-5", 435, 500, 535, 0.20, 15},
        {"N-6", 435, 505, 535, 0.24, 15}, {"N-7", 435, 510, 535, 0.30, 15},
    };
}
inline std::vector<GateCandidate> south_candidates() {
    return {
        {"S-0", 435, 435, 602, 0.00, 15}, {"S-1", 435, 435, 602, 0.05, 15},
        {"S-2", 435, 435, 602, 0.10, 15}, {"S-3", 435, 445, 602, 0.15, 15},
        {"S-4", 435, 445, 602, 0.18, 15}, {"S-5", 435, 445, 602, 0.20, 15},
        {"S-6", 435, 455, 602, 0.22, 15}, {"S-7", 435, 455, 602, 0.24, 15},
    };
}

}  // namespace ridge
