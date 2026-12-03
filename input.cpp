#include "input.hpp"

Input::Input(json inputdata){
    geofilename = inputdata.value("geofile", "geo.xyz");
    search_radius = inputdata.value("rc", 8);
    lammps_file = inputdata["lammps_data_file"];
    num_molecules = inputdata["num_molecules"];
    num_static_charges = inputdata.value("num_static_charges", 0);
    carrier_charge = inputdata.value("carrier_charge", 1);
    temperature = inputdata.value("temperature", 300);
    xlo = inputdata["xlo"];
    ylo = inputdata["ylo"];
    zlo = inputdata["zlo"];
    reorg = inputdata.value("reorganization_energy", 0.3);
    num_hops = inputdata.value("hops", 10000);
    output_traj = inputdata.value("output_all_traj", false);

    electrostatics = inputdata.value("electrostatics", true);
    dielectric = inputdata.value("dielectric", 3.5);
    ewald_tolerance = inputdata.value("ewald_tolerance", 1e-8);
    potential_refresh = inputdata.value("potential_refresh", 10000);
}
