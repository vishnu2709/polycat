#include "atomic_masses.hpp"

namespace atomic_masses {
    int returnAtomicNumber(double mass){
        if (std::abs(mass - 1.08) < 1e-1){
            return 1;
        } else if (std::abs(mass - 12.011) < 1e-1){
            return 6;
        } else if (std::abs(mass - 14.007) < 1e-1){
            return 7;
        } else if (std::abs(mass - 15.999) < 1e-1){
            return 8;
        } else if (std::abs(mass - 18.99840316) < 1e-1){
            return 9;
        } else if (std::abs(mass - 32.07) < 1e-1){
            return 16;
        } else if (std::abs(mass - 35.45) < 1e-1){
            return 17;
        }
        else {
            return 0;
        }
    }
}
