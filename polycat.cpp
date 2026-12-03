#include "input.hpp"
#include "comm.hpp"
#include "geometry.hpp"
#include <iostream>

// The Polycat Program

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

    // read geometry file
    Geometry geoclass;
    geoclass.printPosition();
    geoclass.readLAMMPSDataFile(inclass.lammps_file, inclass.num_molecules,
        inclass.num_static_charges, inclass.xlo, inclass.ylo, inclass.zlo);

    // Determine which single-point calculations will happen on which processes
    int num_mol_per_rank = inclass.num_molecules / comm::size();
    int start_val = comm::rank()*num_mol_per_rank;
    int end_val = start_val+num_mol_per_rank;
    if (comm::rank() == comm::size() - 1){
        end_val = end_val + (inclass.num_molecules - num_mol_per_rank*comm::size());
    }

    // Do the single-point calculations in parallel
    std::vector<double> site_energy(inclass.num_molecules, 0.0);
    std::vector<double> site_energy_global(inclass.num_molecules, 0.0);

    for (int i=start_val;i<end_val;i++)
    {
        site_energy[i] = geoclass.doSinglePointCalculation(&geoclass.mols[i]);
    }

    // Ensure all processes have access to all the site energies
    MPI_Allreduce(site_energy.data(), site_energy_global.data(), site_energy.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    // Broadcast the single-point wavefunctions across processes
    int rank_mol_is_on=-1;

    for (int i=0;i<inclass.num_molecules;i++){
        rank_mol_is_on = std::min(i / num_mol_per_rank, comm::size()-1);
        MPI_Bcast(&geoclass.mols[i].numao, 1, MPI_INT, rank_mol_is_on, MPI_COMM_WORLD);
        if (geoclass.mols[i].phi.size() == 0){
            geoclass.mols[i].phi.resize(geoclass.mols[i].numao);
        }
    }

    for (int i=0;i<inclass.num_molecules;i++){
        rank_mol_is_on = std::min(i / num_mol_per_rank, comm::size()-1);
        MPI_Bcast(geoclass.mols[i].phi.data(), geoclass.mols[i].phi.size(), MPI_DOUBLE, rank_mol_is_on, MPI_COMM_WORLD);
    }

    if (comm::rank() == 0){
        for (int i=0;i<inclass.num_molecules;i++){
            std::cout << "Mol " << i << ", single-site energy " << site_energy_global[i] << "\n";
        }
    }

    // Calculate neighbor list and couplings
    double time1 = comm::time();
    geoclass.setUpNeighborList(inclass.search_radius);
    for (int i=0; i<inclass.num_molecules;i++){
        std::cout << "COMs: " << geoclass.mols[i].com[0] << "   " <<  geoclass.mols[i].com[1] << "   "  <<  geoclass.mols[i].com[2] << "\n";
    }

    // Determine which dimer calculations will happen on which processes
    int num_pairs_per_rank = geoclass.nlist.length / comm::size();
    int pairs_start_val = comm::rank()*num_pairs_per_rank;
    int pairs_end_val = pairs_start_val+num_pairs_per_rank;
    if (comm::rank() == comm::size() - 1){
        pairs_end_val = pairs_end_val + (geoclass.nlist.length - num_pairs_per_rank*comm::size());
    }


    // couplings calculation for neighbor list
    std::vector <double> couplings (geoclass.nlist.length, 0.0);
    std::vector <double> couplings_global (geoclass.nlist.length, 0.0);

    for (int i=pairs_start_val;i<pairs_end_val;i++){
        couplings[i] = geoclass.doDimerCalculation(&geoclass.mols[geoclass.nlist.pairs[i][0]],
            &geoclass.mols[geoclass.nlist.pairs[i][1]], geoclass.nlist.shifts[i]);
    }

    MPI_Allreduce(couplings.data(), couplings_global.data(), couplings.size(), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);

    if (comm::rank() == 0){
        for (int i=0;i<geoclass.nlist.length;i++){
            std::cout << "For pair " << geoclass.nlist.pairs[i][0] << "   "
                << geoclass.nlist.pairs[i][1] << "   " << "J = " << couplings_global[i] << "\n";
        }
    }

    double time2 = comm::compute_time(time1);
    if (comm::rank() == 0){
        std::cout << "Dimer time: " << time2 << "\n";

        // Write everything to files
        // First the coarse-grained structure with on-site energies
        std::ofstream geo_outfile("geo.xyz");
        for (int i=0;i<geoclass.box.size();i++){
            geo_outfile << geoclass.box[i][0] << "   " << geoclass.box[i][1] << "   " << geoclass.box[i][2] << "   " << "\n";
        }
        geo_outfile << "CGStruct\n";
        for (int i=0;i<inclass.num_molecules;i++){
            geo_outfile << geoclass.mols[i].com[0] << "  " << geoclass.mols[i].com[1] << "   " << geoclass.mols[i].com[2] <<  "    " << geoclass.mols[i].total_charge << "\n";
        }
        geo_outfile.close();

        // Second the static charges (dopants)
        std::ofstream charges_outfile("static_charges.xyz");
        for (int i=0;i<inclass.num_static_charges;i++){
            charges_outfile << geoclass.static_charges[i].com[0] << "   " << geoclass.static_charges[i].com[1] << "    "
                << geoclass.static_charges[i].com[2] << "   " << geoclass.static_charges[i].total_charge << "\n";
        }
        charges_outfile.close();

        // Third the onsite energies
        std::ofstream onsite_outfile("onsite.dat");
        for (int i=0;i<inclass.num_molecules;i++){
            onsite_outfile << site_energy_global[i] << "\n";
        }
        onsite_outfile.close();

        // Finally the couplings
        std::ofstream coupling_outfile("couplings.dat");
        for (int i=0;i<geoclass.nlist.length;i++){
            coupling_outfile << geoclass.nlist.pairs[i][0] << "   "
                << geoclass.nlist.pairs[i][1] << "   " << geoclass.nlist.distances[i] << "   " << couplings_global[i] << "\n";
        }
        coupling_outfile.close();
    }

    double compute_time = comm::compute_time(start_time);
    if (comm::rank() == 0){
        std::cout << "Time: " << compute_time << "\n";
    }

    comm::end();
    return 0;
}
