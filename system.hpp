#include <iostream>
#include <fstream>
#include <sstream>
#include <vector>
#include <numbers>
#include <algorithm>
#include <numeric>
#include <cmath>
#include <random>
#include <array>
#include <complex>
#include "mpi.h"

class System {
    private:
    // ---- Ewald parameters (filled by setUpElectrostatics) ----
    double ewald_alpha = 0.0;       // splitting parameter (1/Angstrom)
    double ewald_rc = 0.0;          // real-space cutoff (Angstrom)
    double ewald_bg = 0.0;          // background term pi/(alpha^2 V) (1/Angstrom)
    std::vector <std::array<int,3>> kvec_m; // integer triples (i,j,l) of the kept k-vectors (half space)
    std::vector <double> kvec_w;    // their weights, factor 2 for the -k partner included
    int kvec_mmax[3] = {0,0,0};     // largest |i|, |j|, |l| among the kept vectors
    void fillPhaseRow(const std::array<double,3>&, size_t, size_t, double*); // one row of the phase table A

    double starting_time=0;
    double starting_msd=0.0;
    std::array<double,3> starting_disp = {0.0,0.0,0.0};
    double kB = 8.6173e-5; // in units of eV/K
    double hbar = 0.6582119569; // in units of eV-fs
    std::mt19937 rng; // pseudorandom number generator, we will initialize it later
    std::random_device rd; // a random number generator we will use to seed our pseudo one
    // why not just use the random one and not bother with the pseudo rng? good question
    // answer is too long to give in comments, just google it and you'll see


    public:
    System(int, int, double, double);
    void calculateWolfPotential();
    // Rate and tree set up
    void calculateFullRates(double);
    void randomizeOccupation();
    double calculateSpecificRate(int, double);
    void buildFenwickTree();
    void updateFenwickTree(int, double);
    int doBinarySearch(double);
    void initializeRandomNumberGenerator(int);
    int identifyWhichHopToDo();
    int getRateIndexFromSiteIndices(int, int);
    void doHop(int, double);
    void captureTimeAndMSDInfo();
    double carrier_charge;
    double lambda; // reorganization energy
    double total_rate; // sum of all possible rates
    int num_sites;
    int num_static_charges;
    int num_carriers;
    int num_pairs;
    double current_time;

    // Site related data structures
    std::vector <std::array<double,3>> positions; // positions
    std::vector <std::array<double,3>> box; // box
    std::vector <std::array<double,4>> static_charges; // static charges
    std::vector <std::array<double,3>> pairs; // a list of all possible hops (neighbor list), will be sorted
    std::vector <std::array<double,3>> reverse_pairs; // same as pairs, but will be sorted by second index instead of first
    std::vector <double> site_energies; // site energies (why am i writing all this, it's obvious from the variable name)
    std::vector <double> distances; // list of distances for all pairs, in same index order as pairs vector
    std::vector <double> V_elec; // electric potential
    std::vector <double> rates; // all possible hopping rates
    std::vector <double> ft; // fenwick tree for rate calculation
    std::vector <int> num_neighbors_per_site;

    // Carrier data structures
    std::vector <int> occupancies; // occupancies
    std::vector <int> carrier_location; // carrier_location[i] gives site index for carrier i
    std::vector <int> carrier_starting_position; // same as carrier_starting_position, but it does not change
    std::vector <int> which_carrier; // which_carrier[i] gives carrier index at site i, gives -1 if no carrier there
    std::vector <std::array<double,3>> displacement; // add displacement vector after each hop
    std::vector <double> msd; // add msd value after each hop
    std::vector <double> timelist; // add timestep after each hop

    // carrier_flags gives image flags [x,y,z] for carrier i
    std::vector <int> carrier_flag_x;
    std::vector <int> carrier_flag_y;
    std::vector <int> carrier_flag_z;

    // ---- Electrostatics (3D-periodic Ewald, tin-foil boundaries) ----
    double coulomb_k = 14.39964548; // e^2/(4 pi eps0) in eV*Angstrom (positions are in Angstrom)
    double eps_r = 3.5;             // relative permittivity
    bool electrostatics_on = false;
    double G_self = 0.0;            // every diagonal element of G (eV)
    double* G = nullptr;            // num_sites x num_sites kernel (eV per e^2), row-major, one copy per node
    MPI_Win G_window = MPI_WIN_NULL;
    MPI_Comm node_comm = MPI_COMM_NULL;
    std::vector <double> V_static;  // potential from the static charges at each site (eV per e)
    // V_elec (above) holds the total potential: V_static + all carriers
    int potential_refresh_interval = 10000; // hops between from-scratch refreshes of V_elec and the tree
    int hops_since_refresh = 0;

    void setUpElectrostatics(double, double);   // (eps_r, tolerance): builds G and V_static
    void buildEwaldKernel(double);              // fills G (tolerance)
    void calculateStaticPotential();            // fills V_static
    void calculateFullPotential();              // V_elec from scratch
    void updatePotential(int, int);             // V_elec after a hop (from, to)
    double coulombEnergyChange(int, int);       // electrostatic part of delta_G for a hop (from, to)
    void recalculateCarrierRates(double);       // all outgoing rates of all carriers (T)
    void freeElectrostatics();                  // release G before MPI_Finalize
};
