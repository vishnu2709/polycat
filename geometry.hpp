#include <fstream>
#include <vector>
#include <sstream>
#include <array>
#include <math.h>
#include <iostream>
#include <vesin.h>
#include <chemfiles.hpp>
#include <cstring>
#include "atomic_masses.hpp"
#include "tblite.h"

class Geometry {
    private:
    VesinOptions options;
    size_t num_molecules;

    public:
     struct Molecule {
        std::vector<std::array<double, 3>> atom_positions;
        std::vector<double> atom_charges;
        std::vector<double> atom_masses;
        std::vector<int> atomic_numbers;
        std::vector<int> atom_index;
        std::array<double, 3> com;
        double total_charge;
        int numao;
        std::vector<double> phi;
    };
    Geometry() = default;
    void readLAMMPSDataFile(std::string, int, int, double, double, double);
    std::array<double, 3> calculateCOMs(std::vector<std::array<double,3>>&);
    double calculateTotalCharge(std::vector<double>);
    double doSinglePointCalculation(Molecule*);
    double doDimerCalculation(Molecule*, Molecule*, int[3]);
    double writeDimersToFile(Molecule*, Molecule*, int[3]);
    double calculateNaiveDistance(std::array<double,3>, std::array<double,3>);
    std::vector<double> getNormalToMolecule(Molecule*);
    double getAngleBetweenVectors(std::vector<double>, std::vector<double>);
    void setUpNeighborList(double);
    void printPosition();
    void generateOutputFiles();

    std::vector<std::array<double,3>> pos;
    std::vector<std::array<double,3>> box;
    std::array<double, 3> cell_lengths;
    VesinNeighborList nlist;
    Molecule *mols, *static_charges;
};
