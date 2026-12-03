#include "comm.hpp"

namespace comm {
    void start(int argc, char* argv[]){
        MPI_Init(&argc, &argv);
    }

    int rank(){
        int r;
        MPI_Comm_rank(MPI_COMM_WORLD, &r);
        return r;
    }

    int size(){
        int s;
        MPI_Comm_size(MPI_COMM_WORLD, &s);
        return s;
    }

    void end(){
        MPI_Finalize();
    }

    double time(){
        return MPI_Wtime();
    }

    double compute_time(double start_time){
        return MPI_Wtime() - start_time;
    }
}
