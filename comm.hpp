#include "mpi.h"

namespace comm {
    void start(int, char*[]);
    void end();
    int rank();
    int size();
    double time();
    double compute_time(double);
}
