#include <fstream>
#include <iostream>
#include "json.hpp"

using json = nlohmann::json;

class Input {
    public:
    std::string geofilename;
    std::string lammps_file;
    int num_molecules;
    int num_static_charges;
    int num_hops;
    double search_radius;
    double carrier_charge;
    double reorg;
    double temperature;
    double xlo, ylo, zlo;
    bool output_traj;
    bool electrostatics;     // switch the Ewald electrostatics on or off
    double dielectric;       // relative permittivity eps_r
    double ewald_tolerance;  // Ewald truncation tolerance
    int potential_refresh;   // hops between from-scratch refreshes of the potential
    Input(json);
};
