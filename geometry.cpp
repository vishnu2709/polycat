#include "geometry.hpp"

void Geometry::readLAMMPSDataFile(std::string filename, int num_mol, int num_charges, double xlo, double ylo, double zlo){
        mols = new Molecule[num_mol];
        static_charges = new Molecule[num_charges];
        chemfiles::Trajectory file(filename, 'r', "LAMMPS");
        chemfiles::Frame frame = file.read();
        auto positions = frame.positions();
        int mol_id;
        std::array<double,3> atom_data;
        chemfiles::Vector3D cell = frame.cell().lengths();

        //Set origin
        std::array<double,3> origin;
        origin[0] = xlo; origin[1] = ylo; origin[2] = zlo;
        cell_lengths[0] = cell[0]; cell_lengths[1] = cell[1]; cell_lengths[2] = cell[2];

        // create a box data structure for vesin
        box = {
            {cell_lengths[0], 0.0, 0.0},
            {0.0, cell_lengths[1], 0.0},
            {0.0, 0.0, cell_lengths[2]}
        };

        for (int i=0;i<frame.size();i++)
        {
            auto molid_container = frame[i].get<chemfiles::Property::DOUBLE>("mol");
            mol_id = static_cast<int>(*molid_container);
            for (int j=0;j<3;j++){
                atom_data[j] = positions[i][j] - origin[j];
            }
            if (mol_id <= num_mol){
                mols[mol_id-1].atom_charges.push_back(frame[i].charge());
                mols[mol_id-1].atom_masses.push_back(frame[i].mass());
                mols[mol_id-1].atom_positions.push_back(atom_data);
                mols[mol_id-1].atomic_numbers.push_back(atomic_masses::returnAtomicNumber(frame[i].mass()));
                mols[mol_id-1].atom_index.push_back(i+1);
            }
            else {
                static_charges[mol_id-1-num_mol].atom_positions.push_back(atom_data);
                static_charges[mol_id-1-num_mol].atom_charges.push_back(frame[i].charge());
                static_charges[mol_id-1-num_mol].atom_masses.push_back(frame[i].mass());
                static_charges[mol_id-1-num_mol].atomic_numbers.push_back(atomic_masses::returnAtomicNumber(frame[i].mass()));
                static_charges[mol_id-1-num_mol].atom_index.push_back(i+1);
            }
        }

        // Molecule COM calculation
        for (int i=0;i<num_mol;i++)
        {
            mols[i].com = calculateCOMs(mols[i].atom_positions);
            mols[i].total_charge = calculateTotalCharge(mols[i].atom_charges);
            pos.push_back(mols[i].com);
        }

        // COM calculations for the static charges (also important)
        for (int i=0;i<num_charges;i++){
            static_charges[i].com = calculateCOMs(static_charges[i].atom_positions);
            static_charges[i].total_charge = calculateTotalCharge(static_charges[i].atom_charges);
        }

        num_molecules = pos.size();

        // Print test
        /*
        std::cout << "Here's all the " << mols[0].atom_index.size() << " atoms in molecule 1" << "\n";
        std::cout << "Cell vectors: " << cell_lengths[0] << "  " << cell_lengths[1] << "  " << cell_lengths[2] << "\n";
        std::cout << "Center of Mass: " << mols[0].com[0] << "   " << mols[0].com[1] << "   " << mols[0].com[2] << "\n";
        std::cout << "Total Charge: " << mols[0].total_charge << "\n";
        for (int i=0;i<mols[0].atom_index.size();i++){
            std::cout << mols[0].atom_masses[i] << "   "
            << mols[0].atomic_numbers[i] << "   "
            << mols[0].atom_charges[i] << "   "
            << mols[0].atom_positions[i][0] << "   "
            << mols[0].atom_positions[i][1] << "   "
            << mols[0].atom_positions[i][2] << "\n";
        }
        */
}


std::array<double,3> Geometry::calculateCOMs(std::vector<std::array<double,3>>& atoms)
{
    std::array<double,3> com, diff;
    com[0] = 0; com[1] = 0; com[2] = 0;
    diff[0] = 0; diff[1] = 0; diff[2] = 0;
    for (int i=0;i<atoms.size();i++){
        for (int j=0;j<3;j++){
            com[j] = com[j] + (1.0/atoms.size())*atoms[i][j];
        }
    }
    for (int j=0;j<3;j++){
        diff[j] = std::fmod(com[j], cell_lengths[j]) - com[j];
        com[j] = std::fmod(com[j], cell_lengths[j]);
    }

    // Now shift the atoms as well
    for (int i=0;i<atoms.size();i++){
        for (int j=0;j<3;j++){
            atoms[i][j] = atoms[i][j] + diff[j];
        }
    }
    return com;
}

double Geometry::calculateTotalCharge(std::vector<double> charges)
{
    double charge=0.0;
    for (int i=0;i<charges.size();i++){
        charge = charge + charges[i];
    }
    return charge;
}

void Geometry::printPosition(){
    for (int i=0;i<pos.size();i++)
    {
        std::array<double,3> atom = pos[i];
        //std::cout << atom[0] << "   " << atom[1] << "   " << atom[2] << "\n";
    }
}

double Geometry::doDimerCalculation(Molecule *molA, Molecule *molB, int shift[3]){
    int natoms_A = molA->atomic_numbers.size();
    int natoms_B = molB->atomic_numbers.size();
    int natoms_dimer = natoms_A + natoms_B;
    double ang_to_bohr = 1.0/0.529177;
    double shift_vector[3] = {0.0, 0.0, 0.0};
    shift_vector[0] = shift[0]*cell_lengths[0];
    shift_vector[1] = shift[1]*cell_lengths[1];
    shift_vector[2] = shift[2]*cell_lengths[2];

    // dimer atomic numbers
    std::vector<int> dimer_atomic_numbers;
    for (int i=0;i<natoms_A;i++){
        dimer_atomic_numbers.push_back(molA->atomic_numbers[i]);
    }
    for (int i=0;i<natoms_B;i++){
        dimer_atomic_numbers.push_back(molB->atomic_numbers[i]);
    }

    // dimer positions
    // Add a factor of 1/0.5291
    std::vector<double> dimer_positions;
    for (int i=0;i<natoms_A;i++){
        for (int k=0;k<3;k++){
            dimer_positions.push_back(ang_to_bohr*molA->atom_positions[i][k]);
        }
    }
    // Add shift to ensure that closest image is chosen for the couplings
    for (int i=0;i<natoms_B;i++){
        for (int k=0;k<3;k++){
            dimer_positions.push_back(ang_to_bohr*(molB->atom_positions[i][k] + shift_vector[k]));
        }
    }

    // print dimer positions
    for (int i=0;i<natoms_A+natoms_B;i++){
        for (int k=0;k<3;k++){
            //std::cout << dimer_positions[i*3 + k] << "   ";
        }
        //std::cout << "\n";
    }

    // set up tblite
    tblite_error error = tblite_new_error();
    tblite_context context = tblite_new_context();
    tblite_set_context_verbosity(context, 0);

    double charge=0;
    int uhf=0;

    // DO tblite single-point calculation
    tblite_structure system = tblite_new_structure(error, natoms_dimer, dimer_atomic_numbers.data(),
        dimer_positions.data(), &charge, &uhf, nullptr, nullptr);

    tblite_calculator calc = tblite_new_gfn2_calculator(context, system, nullptr);
    tblite_set_calculator_save_integrals(context, calc, 1);
    tblite_result res = tblite_new_result();
    tblite_get_singlepoint(context, system, calc, res);

    int num_ao_dimer;
    tblite_get_result_number_of_orbitals(error, res, &num_ao_dimer);

    std::vector<double> epsilon(num_ao_dimer);
    std::vector<double> dimer_coeff(num_ao_dimer*num_ao_dimer);
    std::vector<double> overlap_matrix(num_ao_dimer*num_ao_dimer);
    tblite_get_result_orbital_energies(error, res, epsilon.data());
    tblite_get_result_orbital_coefficients(error, res, dimer_coeff.data());
    tblite_get_result_overlap_matrix(error, res, overlap_matrix.data());

    // get the frontier orbitals of A and B in the correct dimensions
    std::vector<double> frontier_A, frontier_B;
    for (int i=0;i<molA->phi.size();i++){
        frontier_A.push_back(molA->phi[i]);
        frontier_B.push_back(0.0);
    }
    for (int i=0;i<molB->phi.size();i++){
        frontier_A.push_back(0.0);
        frontier_B.push_back(molB->phi[i]);
    }

    // Now the real coupling calculation starts
    double J_AB=0, S_AB=0, e_A=0, e_B=0;
    double gamma_A=0,gamma_B=0;
    /*
    std::cout << "Frontier A:\n";
    for (int i=0;i<num_ao_dimer;i++)
    {
        std::cout << frontier_A[i] << "  ";
    }
    std::cout << "\n";
    std::cout << "Frontier B:\n";
    for (int i=0;i<num_ao_dimer;i++)
    {
        std::cout << frontier_B[i] << "  ";
    }
    std::cout << "\n";
    */

    // Loop over all the dimer orbitals
    for (int i=0;i<num_ao_dimer;i++){
        gamma_A = 0; gamma_B=0;
        for (int k=0;k<num_ao_dimer;k++){
            for (int l=0;l<num_ao_dimer;l++){
                gamma_A = gamma_A + frontier_A[k]*overlap_matrix[k*num_ao_dimer + l]*dimer_coeff[i*num_ao_dimer+l];
                gamma_B = gamma_B + frontier_B[k]*overlap_matrix[k*num_ao_dimer + l]*dimer_coeff[i*num_ao_dimer+l];
            }
        }
        //std::cout << "For MO " << i << " Gammas are" << gamma_A << "  " << gamma_B << "\n";
        J_AB = J_AB + epsilon[i]*gamma_A*gamma_B;
        e_A = e_A + epsilon[i]*gamma_A*gamma_A;
        e_B = e_B + epsilon[i]*gamma_B*gamma_B;
        S_AB = S_AB + gamma_A*gamma_B;
    }
    //std::cout << "J_AB: " << J_AB << "\n";
    //std::cout << "e_A: " << e_A << "\n";
    //std::cout << "e_B: " << e_B << "\n";
    //std::cout << "S_AB: " << S_AB << "\n";

    // Now we calculate the effective values
    double J_AB_eff=0;
    J_AB_eff = fabs((J_AB - 0.5*S_AB*(e_A + e_B))/(1 - S_AB*S_AB));
    return J_AB_eff;
}

double Geometry::doSinglePointCalculation(Molecule *mol){
    tblite_error error = tblite_new_error();
    tblite_context context = tblite_new_context();
    tblite_set_context_verbosity(context, 0);
    double ang_to_bohr = 1.0/0.529177;
    double charge=0;
    int uhf=0;
    int natoms = mol->atomic_numbers.size();
    //std::cout << "Number of atoms: " << natoms << "\n";
    std::vector<double> positions;
    for (int j=0;j<natoms;j++)
    {
        for (int k=0;k<3;k++){
            positions.push_back(ang_to_bohr*mol->atom_positions[j][k]);
        }
    }
    //std::cout << "Pos size: " << positions.size() << "\n";
    //std::cout << "Fine till here\n";

    for (int j=0;j<natoms;j++)
    {
        //std::cout << positions[3*j] << "   " << positions[3*j+1] << "   " << positions[3*j+2] << "\n";
    }

    // Define structure for tblite
    tblite_structure system = tblite_new_structure(error, natoms, mol->atomic_numbers.data(),
    positions.data(), &charge, &uhf, nullptr, nullptr);
    char ermsg1[512] = {0};
    int bufsize1 = sizeof(ermsg1) - 1;
    tblite_get_error(error, ermsg1, &bufsize1);
    //std::cout << "tblite_new_structure error: " << ermsg1 << "\n";

    // Initialize GFN2-xTB calculation
    tblite_calculator calc = tblite_new_gfn2_calculator(context, system, nullptr);
    tblite_set_calculator_save_integrals(context, calc, 1);
    char ermsg2[512] = {0};
    int bufsize2 = sizeof(ermsg2) - 1;
    tblite_get_context_error(context, ermsg2, &bufsize2);
    //std::cout << "tblite_new_gfn2_calculator: " << ermsg2 << "\n";

    // Run
    tblite_result res = tblite_new_result();
    tblite_get_singlepoint(context, system, calc, res);

    // Get the single-point energy
    double neutral_energy, ionized_energy;
    tblite_get_result_energy(error, res, &neutral_energy);
    //std::cout << "Neutral single point energy: " << neutral_energy << "\n";

    // Get the number of atomic orbitals, and determine HOMO level
    int num_ao, num_spins;
    tblite_get_result_number_of_orbitals(error, res, &num_ao);
    tblite_get_result_number_of_spins(error, res, &num_spins);
    //std::cout << "Num AOs: " << num_ao << ", Num spins: " << num_spins << "\n";
    mol->numao = num_ao;

    // Get orbital occupations
    std::vector<double> occ(2*num_ao);
    std::vector<double> coeff(num_ao*num_ao);
    std::vector<double> epsilon(num_ao);
    tblite_get_result_orbital_occupations(error, res, occ.data());
    tblite_get_result_orbital_coefficients(error, res, coeff.data());
    tblite_get_result_orbital_energies(error, res, epsilon.data());

    //std::cout << "Orbital energies\n";
    for (int i=0;i<num_ao;i++)
    {
        //std::cout << i << "   " << epsilon[i] << "\n";
    }
    //Determine HOMO level
    int homo_level=-1;
    for (int i=num_ao-1;i>=0;i--){
        if (occ[i] > 0.5){
            homo_level = i;
            break;
        }
    }
    //std::cout << "HOMO Level: " << homo_level << "\n";
    // Copy over the HOMO coefficients
    for (int i=0;i<num_ao;i++){
        mol->phi.push_back(coeff[homo_level*num_ao+i]);
    }
    //Print all MOs
    /*
    for (int i=0;i<=homo_level+1;i++){
        //std::cout << "MO " << i << "\n";
        for (int k=0;k<num_ao;k++){
            std::cout << coeff[i*num_ao+k] << "   ";
        }
        std::cout << "\n";
    }
    std::vector<double> density(num_ao*num_ao, 0.0);
    for (int i=0;i<num_ao;i++){
        for (int j=0;j<num_ao;j++){
            for (int k=0;k<=homo_level;k++){
                density[i*num_ao+j] = density[i*num_ao+j] + 2*coeff[k*num_ao+i]*coeff[k*num_ao+j];
            }
        }
    }
    */

    std::vector<double> actual_density(num_ao*num_ao);
    tblite_get_result_density_matrix(error, res, actual_density.data());
    //std::cout << "MY density matrix" << "\n";
    for (int i=0;i<num_ao;i++){
        for (int j=0;j<num_ao;j++){
            //std::cout << density[i*num_ao+j] << "  ";
        }
       // std::cout << "\n";
    }
    //std::cout << "Actual density matrix" << "\n";
    for (int i=0;i<num_ao;i++){
        for (int j=0;j<num_ao;j++){
            //std::cout << actual_density[i*num_ao+j] << "   ";
        }
       // std::cout << "\n";
    }


    // Do excited state calculation
    charge=1; uhf=1;
    tblite_update_structure_charge(error, system, &charge);
    tblite_update_structure_uhf(error, system, &uhf);
    tblite_get_singlepoint(context, system, calc, res);
    tblite_get_result_energy(error, res, &ionized_energy);

    //std::cout << "Ionized energy: " << ionized_energy << "\n";
    double on_site = ionized_energy - neutral_energy;
    //std::cout << "On-site energy: " << on_site << "\n";


    tblite_delete_structure(&system);
    tblite_delete_result(&res);
    tblite_delete_context(&context);
    tblite_delete_error(&error);

    return on_site;
}


double Geometry::calculateNaiveDistance(std::array<double,3> r1, std::array<double,3> r2){
    std::vector<double> r_12(3, 0.0);
    r_12[0] = r2[0] - r1[0];
    r_12[1] = r2[1] - r1[1];
    r_12[2] = r2[2] - r1[2];
    return sqrt(r_12[0]*r_12[0] + r_12[1]*r_12[1] + r_12[2]*r_12[2]);
}

void Geometry::setUpNeighborList(double search_radius){
    options.cutoff = search_radius;
    options.full = false;
    options.sorted = true;
    options.algorithm = VesinAutoAlgorithm;
    const char* error_message = NULL;
    const bool periodic[3] = {true, true, true};

    // decide what quantities should be computed
    options.return_shifts = true;
    options.return_distances = true;
    options.return_vectors = true;

    memset(&nlist, 0, sizeof(VesinNeighborList));

    /*
    std::cout << num_molecules << "\n";
    std::cout << box[0][0] << "   " << box[0][1] << "    " << box[0][2] << "\n";
    std::cout << box[1][0] << "   " << box[1][1] << "    " << box[1][2] << "\n";
    std::cout << box[2][0] << "   " << box[2][1] << "    " << box[2][2] << "\n";
    std::cout << pos[0][0] << "   " << pos[0][1] << "    " << pos[0][2] << "\n";
    std::cout << pos[1][0] << "   " << pos[1][1] << "    " << pos[1][2] << "\n";
    */

    int status = vesin_neighbors(
        reinterpret_cast<double(*)[3]>(pos.data()),
        num_molecules,
        reinterpret_cast<double(*)[3]>(box.data()),
        periodic,
        {VesinCPU, 0},
        options,
        &nlist,
        &error_message);

    if (status != EXIT_SUCCESS) {
        std::cout << "error: " << error_message << "\n";
        return;
    }

    //std::cout << "Length: " << nlist.length << "\n";
    // use neighbors as needed
    for (int i=0;i<nlist.length;i++){
        //std::cout << "we have "  << nlist.pairs[i][0] << "   " << nlist.pairs[i][1] << " pairs\n";
        //std::cout << "Shift: " << nlist.shifts[i][0] << "   " << nlist.shifts[i][1] << "    " << nlist.shifts[i][2] << "\n";
        //std::cout << "Distance: " << nlist.distances[i] << "\n";
    }

}
