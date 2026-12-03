#include "comm.hpp"
#include "input.hpp"
#include "geometry.hpp"
#include "system.hpp"

int main(int argc, char* argv[]){
    // Initialize MPI and start the clock
    comm::start(argc, argv);
    double start_time = comm::time();

    // Here we do some MPI gymnastics
    // We don't want multiple processes trying to read the same file at the same time
    // So we make 1 process read it, and then distribute it
    json inputdata;
    std::vector <uint8_t> inputdata_byte;
    int inputdata_size;
    if (comm::rank() == 0){
        std::cerr << "Attempting to open: [" << argv[1] << "]\n";
        std::ifstream f(argv[1]);
        if (!f.is_open()) {
            throw std::runtime_error("could not open file:");
        }
        inputdata = json::parse(f);
        inputdata_byte = json::to_ubjson(inputdata);
        inputdata_size = inputdata_byte.size();
        f.close();
    }

    // Broadcast the size of the JSON input first
    MPI_Bcast(&inputdata_size, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (comm::rank() != 0) inputdata_byte.resize(inputdata_size);

    // Broadcast the data
    MPI_Bcast(inputdata_byte.data(), inputdata_size, MPI_CHAR, 0, MPI_COMM_WORLD);

    // Now we can use the broadcasted byte vector data and get it back to json format
    inputdata.clear();
    inputdata = json::from_ubjson(inputdata_byte);
    inputdata_byte.clear();
    MPI_Barrier(MPI_COMM_WORLD);
    // Now that all ranks have the json, let's proceed as regular
    Input inclass(inputdata);

    // initialize system (happens across all processes, no divergence here)
    System sys(inclass.num_molecules, inclass.num_static_charges, inclass.carrier_charge, inclass.reorg);

    // build the Ewald kernel G (one shared copy per node) and the static-charge potential
    if (inclass.electrostatics){
        sys.potential_refresh_interval = inclass.potential_refresh;
        sys.setUpElectrostatics(inclass.dielectric, inclass.ewald_tolerance);
    }

    // now the processes diverge, as each will start with a different occupancy
    sys.initializeRandomNumberGenerator(comm::rank());
    sys.randomizeOccupation();
    if (inclass.electrostatics) sys.calculateFullPotential(); // needs the carrier locations

    // calculate full rate list and build the fenwick tree (only done once)
    sys.calculateFullRates(inclass.temperature);
    sys.buildFenwickTree();

    // now do a set number of hops (say 5000)
    int nhops = inclass.num_hops;
    for (int i=0;i<nhops;i++){
        int chosen_hop = sys.identifyWhichHopToDo();
        sys.doHop(chosen_hop, inclass.temperature);
    }

    // output individual trajectories
    if (inclass.output_traj == true){
        std::string basename = "msd.dat_";
        std::string filename = basename+std::to_string(comm::rank());
        std::ofstream trajout(filename);
        for (int i=0;i<sys.msd.size();i++){
            trajout << sys.timelist[i] << "   " << sys.msd[i] << "\n";
        }
        trajout.close();
    }

    /*
    if (comm::rank() == 0){
        std::cout << "Trajectory\n";
        for (int i=0;i<sys.msd.size();i++){
            std::cout << sys.timelist[i] << "   " << sys.msd[i] << "\n";
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (comm::rank() == 1){
        std::cout << "Trajectory\n";
        for (int i=0;i<sys.msd.size();i++){
            std::cout << sys.timelist[i] << "   " << sys.msd[i] << "\n";
        }
    }
    */

    // Merging
    std::vector <double> msd_global;
    std::vector <double> time_global;

    msd_global.assign(nhops+1, 0.0);
    time_global.assign(nhops+1, 0.0);

    MPI_Allreduce(sys.msd.data(), msd_global.data(), nhops+1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
    MPI_Allreduce(sys.timelist.data(), time_global.data(), nhops+1, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    for (int i=0;i<nhops+1;i++){
        msd_global[i] = (1.0/comm::size())*msd_global[i];
        time_global[i] = (1.0/comm::size())*time_global[i];
    }

    if (comm::rank() == 0){
        std::cout << "Global values:\n";
        for (int i=0;i<nhops+1;i++){
            std::cout << time_global[i] << "    " << msd_global[i] << "\n";
        }
    }

    /*
    if (comm::rank() == 0){
        std::cout << "Occupancies:\n";
        for (int i=0;i<11;i++){
            std::cout << sys.occupancies[i] << "\n";
        }
        for (int i=0;i<3;i++){
           // std::cout << sys.box[i][0] << "   " << sys.box[i][1] << "    " << sys.box[i][2] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
           // std::cout << sys.positions[i][0] << "   " << sys.positions[i][1] << "    " << sys.positions[i][2] << "\n";
        }
        for (int i=0;i<sys.rates.size();i++){
            //std::cout << "  " << sys.reverse_pairs[i][0] << "  " << sys.reverse_pairs[i][1] << "   " << sys.reverse_pairs[i][2] << "  " << sys.rates[i] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
            std::cout << sys.which_carrier[i] << "\n";
        }
        for (int i=0;i<sys.num_carriers;i++){
            std::cout << sys.carrier_location[i] << "\n";
        }
        int chosen_hop = sys.identifyWhichHopToDo();
        sys.doHop(chosen_hop, inclass.temperature);
        std::cout << "Occupancies:\n";
        for (int i=0;i<11;i++){
            std::cout << sys.occupancies[i] << "\n";
        }
        for (int i=0;i<3;i++){
            //std::cout << sys.box[i][0] << "   " << sys.box[i][1] << "    " << sys.box[i][2] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
            //std::cout << sys.positions[i][0] << "   " << sys.positions[i][1] << "    " << sys.positions[i][2] << "\n";
        }
        for (int i=0;i<sys.rates.size();i++){
            std::cout << "  " << sys.pairs[i][0] << "  " << sys.pairs[i][1] << "   " << sys.pairs[i][2] << "  " << sys.rates[i] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
            std::cout << sys.which_carrier[i] << "\n";
        }
        for (int i=0;i<sys.num_carriers;i++){
            std::cout << sys.carrier_location[i] << "\n";
        }
        for (int i=0;i<sys.msd.size();i++){
            std::cout << sys.timelist[i] << "   " << sys.msd[i] << "\n";
        }
        chosen_hop = sys.identifyWhichHopToDo();
    }
    MPI_Barrier(MPI_COMM_WORLD);
    if (comm::rank() != 0){
        std::cout << "Occupancies:\n";
        for (int i=0;i<11;i++){
            std::cout << sys.occupancies[i] << "\n";
        }
        for (int i=0;i<sys.rates.size();i++){
            //std::cout << "  " << sys.pairs[i][0] << "  " << sys.pairs[i][1] << "   " << sys.pairs[i][2] << "   " << sys.rates[i] << "\n";
        }
        int chosen_hop = sys.identifyWhichHopToDo();
        sys.doHop(chosen_hop, inclass.temperature);
        std::cout << "Occupancies:\n";
        for (int i=0;i<11;i++){
            std::cout << sys.occupancies[i] << "\n";
        }
        for (int i=0;i<3;i++){
            //std::cout << sys.box[i][0] << "   " << sys.box[i][1] << "    " << sys.box[i][2] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
            //std::cout << sys.positions[i][0] << "   " << sys.positions[i][1] << "    " << sys.positions[i][2] << "\n";
        }
        for (int i=0;i<sys.rates.size();i++){
            //std::cout << "  " << sys.reverse_pairs[i][0] << "  " << sys.reverse_pairs[i][1] << "   " << sys.reverse_pairs[i][2] << "  " << sys.rates[i] << "\n";
        }
        for (int i=0;i<sys.num_sites;i++){
            std::cout << sys.which_carrier[i] << "\n";
        }
        for (int i=0;i<sys.num_carriers;i++){
            std::cout << sys.carrier_location[i] << "\n";
        }
        for (int i=0;i<sys.msd.size();i++){
            std::cout << sys.timelist[i] << "   " << sys.msd[i] << "\n";
        }
        chosen_hop = sys.identifyWhichHopToDo();
    }
    */

    sys.freeElectrostatics(); // the shared window must be freed before MPI_Finalize
    comm::end();
}
