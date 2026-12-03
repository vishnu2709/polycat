#include "system.hpp"
#include "comm.hpp"

System::System(int num_molecules, int num_sc, double carrier_charge, double reorganization_energy){
    // Get number of molecules and charge of the carrier (hole (+1) or electron (-1))
    num_sites = num_molecules;
    num_static_charges = num_sc;
    this->carrier_charge = carrier_charge; // "this->": the parameter has the same name as the member
    lambda = reorganization_energy; // reorganization energy (in case it wasn't obvious from the variable name)

    // set all occupancies to 1, we will zero out the empty sites later
    occupancies.assign(num_sites, 1);
    num_neighbors_per_site.assign(num_sites, 0);
    num_pairs = 0;


    // some temp variables for file reading purposes
    double mol1,mol2;
    double posx,posy,posz,charge;
    double dist;
    double val;
    double coupling;
    int index=0;
    int line_number=0;
    std::array <double,4> single_charge;
    std::array <double,3> pos;
    std::array <double,3> lattice_vector;

    if (comm::rank() == 0){
        // read the actual positions and occupancies
        std::ifstream gfile("geo.xyz");
        std::string line;
        index=0;
        line_number=0;
        while(std::getline(gfile, line)){
            std::istringstream site(line);
            if (line_number <= 3) {
                if (site >> posx >> posy >> posz){
                    lattice_vector[0] = posx;
                    lattice_vector[1] = posy;
                    lattice_vector[2] = posz;
                    box.push_back(lattice_vector);
                }
                line_number=line_number+1;
            }
            else {
            if (site >> posx >> posy >> posz >> charge){
                pos[0] = posx;
                pos[1] = posy;
                pos[2] = posz;
                positions.push_back(pos);
                // Determine if the site is occupied or not
                if (fabs(charge) < 1e-3){ // safe to say not occupied
                    occupancies[index] = 0;
                }
                index++;
            }
            }
        }


        // Read couplings and neighbor list
        std::ifstream nfile("couplings.dat");

        std::vector<double> collect_line;
        while(std::getline(nfile, line)){
            std::istringstream iss(line);

            if (iss >> mol1 >> mol2 >> dist >> coupling){
                pairs.push_back({mol1, mol2, 27.2*coupling}); // converting Ha to eV
                pairs.push_back({mol2, mol1, 27.2*coupling}); // converting Ha to eV
                distances.push_back(dist);
                distances.push_back(dist);
                num_pairs=num_pairs+2;
                //couplings[mol1].push_back(coupling);
            }
        }
        nfile.close();

        // read the static charge positions and charge values
        std::ifstream scharges("static_charges.xyz");
        while(std::getline(scharges, line)){
            std::istringstream sc(line);
            if (sc >> posx >> posy >> posz >> charge){ // push only lines that parse (a blank line used to repeat the last charge)
                single_charge[0] = posx;
                single_charge[1] = posy;
                single_charge[2] = posz;
                single_charge[3] = charge;
                static_charges.push_back(single_charge);
            }
        }
        scharges.close();
        if (static_charges.size() != static_cast<size_t>(num_static_charges)){
            std::cerr << "Warning: static_charges.xyz has " << static_charges.size()
                      << " charges but num_static_charges is " << num_static_charges << "\n";
        }

        // now read the single site energies
        std::ifstream senergies("onsite.dat");
        while(std::getline(senergies, line)){
            std::istringstream se(line);
            while(se >> val){
                site_energies.push_back(27.2*val); // converting Ha to eV
            }
        }
        senergies.close();
    } // end of the 0-rank only block

    // would need to broadcast everything to all the processes here
    MPI_Bcast(&num_pairs, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if (comm::rank() != 0){
        site_energies.resize(num_sites);
        static_charges.resize(num_static_charges);
        positions.resize(num_sites);
        occupancies.resize(num_sites);
        pairs.resize(num_pairs);
        distances.resize(num_pairs);
        box.resize(3);
    }

    MPI_Bcast(site_energies.data(), num_sites, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(static_charges.data(), 4*num_static_charges, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(positions.data(), 3*num_sites, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(occupancies.data(), num_sites, MPI_INT, 0, MPI_COMM_WORLD);
    MPI_Bcast(pairs.data(), 3*num_pairs, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(distances.data(), num_pairs, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(box.data(), 9, MPI_DOUBLE, 0, MPI_COMM_WORLD);

    // Calculate number of carriers
    num_carriers = std::accumulate(occupancies.begin(), occupancies.end(), 0);
    carrier_location.resize(num_carriers);
    carrier_starting_position.resize(num_carriers);
    which_carrier.assign(num_sites, -1);
    carrier_flag_x.assign(num_carriers,0);
    carrier_flag_y.assign(num_carriers,0);
    carrier_flag_z.assign(num_carriers,0);

    // Sort pairs
    std::sort(pairs.begin(), pairs.end());
    for (int i=0;i<pairs.size();i++){
        num_neighbors_per_site[static_cast<int>(pairs[i][0])]++;
    }

    // replace num_neighbors_per_site with the cumulative sum since that is more useful
    std::partial_sum(num_neighbors_per_site.begin(),
        num_neighbors_per_site.end(), num_neighbors_per_site.begin());

    // make the reverse pair list (extremely useful for rate updates, when we have to find all rates that end in a given site)
    reverse_pairs = pairs;
    for (int i=0;i<reverse_pairs.size();i++){
        mol1 = reverse_pairs[i][0];
        mol2 = reverse_pairs[i][1];
        reverse_pairs[i][0] = mol2;
        reverse_pairs[i][1] = mol1;
    }

    timelist.push_back(starting_time);
    msd.push_back(starting_msd);
    displacement.push_back(starting_disp);
    current_time = starting_time;
}

void System::initializeRandomNumberGenerator(int rank){
    rng.seed(rd() + 99983*rank);
}

void System::randomizeOccupation(){
    // we need to randomly pick num_carrier number of sites between [0, num_sites-1]
    std::fill(occupancies.begin(), occupancies.end(), 0);

    std::vector <int> site_indices(num_sites);
    std::iota(site_indices.begin(), site_indices.end(), 0);

    // shuffle the indices
    std::shuffle(site_indices.begin(), site_indices.end(), rng);

    for (int i=0;i<num_carriers;i++){
        carrier_location[i] = site_indices[i];
        carrier_starting_position[i] = site_indices[i];
        which_carrier[site_indices[i]] = i;
        occupancies[site_indices[i]] = 1;
    }
}

// calculate Marcus rates for all neighbor pairs
void System::calculateFullRates(double T){
    // ensure rates vector is same size as pairs vector
    rates.resize(pairs.size());
    int site_1, site_2;
    double coupling;
    double delta_G, exponential_term, prefactor;
    // Loop over all pairs
    for (int i=0;i<pairs.size();i++){
        // get the site indices associated with the hop
        site_1 = static_cast<int>(pairs[i][0]);
        site_2 = static_cast<int>(pairs[i][1]);
        coupling = pairs[i][2];
        // check if this hop is physically possible i.e site_1 should have a carrier and site_2 should be empty
        if (occupancies[site_1] != 1 || occupancies[site_2] != 0){
            // this is not a possible hop, set rate to 0
            rates[i] = 0;
            continue;
        }
        else {
            delta_G = site_energies[site_2] - site_energies[site_1];
            if (electrostatics_on) delta_G += coulombEnergyChange(site_1, site_2);
            exponential_term = exp(-pow(delta_G + lambda, 2)/(4*lambda*kB*T));
            prefactor = (pow(coupling, 2.0)/hbar) * pow(std::numbers::pi/(lambda*kB*T), 0.5);
            rates[i] = prefactor * exponential_term;
        }
    }
    total_rate = std::accumulate(rates.begin(), rates.end(), 0.0); // 0.0, not 0: an int start truncates the sum
}

double System::calculateSpecificRate(int rate_index, double T){
    double delta_G, exponential_term, prefactor, coupling;
    int site_1, site_2;
    site_1 = static_cast<int>(pairs[rate_index][0]);
    site_2 = static_cast<int>(pairs[rate_index][1]);
    coupling = pairs[rate_index][2];
    if (occupancies[site_1] != 1 || occupancies[site_2] != 0){
        return 0;
    }
    else {
        delta_G = site_energies[site_2] - site_energies[site_1];
        if (electrostatics_on) delta_G += coulombEnergyChange(site_1, site_2);
        exponential_term = exp(-pow(delta_G + lambda, 2)/(4*lambda*kB*T));
        prefactor = (pow(coupling, 2)/hbar) * pow(std::numbers::pi/(lambda*kB*T), 0.5);
        return prefactor * exponential_term;
    }
}

// Now we build the Fenwick tree
void System::buildFenwickTree(){
    ft.assign(rates.size()+1, 0);
    ft[0] = 0; // Fenwick trees are 1 indexed
    int j;
    total_rate = 0.0;
    for (int i=1;i<ft.size();i++){
        total_rate = total_rate + rates[i-1];
        ft[i] = ft[i] + rates[i-1];
        j = i + (i & -i);
        if (j < ft.size()){
            ft[j] = ft[j] + ft[i];
        }
    }
}

// Update the rate that's at index k
void System::updateFenwickTree(int k, double new_rate){
    double diff = new_rate - rates[k];
    rates[k] = new_rate;
    total_rate = total_rate + diff;
    for (int i=k+1;i<ft.size();i=i + (i & -i)){
        ft[i] = ft[i] + diff;
    } // go up in binary increments
    // ft[k] will always have rates[k-1] in it, so if you change rates[k], ft[k+1] is guaranteed to change. So we start from there
    // Also, any cumulative sum <= k will never have rates[k] in it.
}


// more commentary for this function since it can be confusing to understand
// mainly for me the developer of this code, you might be smarter and not need all this
int System::doBinarySearch(double chosen_rate){
    int idx=0, bit=1, nxt;
    // Find the largest power of 2 lesser than the number of rates
    while (bit <= rates.size()){
        bit = bit*2; // multiply by 2,
                    // equivalently we could also do bit <<= 1
                    // i.e shift 1 to the left, in binary is the same as *2
    }
    while (bit > 0) { // bit == 0 means we've found the target
        nxt = idx + bit; // test at nxt
        if (nxt <= rates.size() && ft[nxt] < chosen_rate){ // nxt is a power of 2 so ft[nxt] will be cumulative sum till nxt
           // we are short of our target by target - ft[nxt]
           // Basically, we can treat this as a new search problem
           // with nxt being the start point and new target being target - ft[nxt]
           idx = nxt;
           chosen_rate = chosen_rate - ft[nxt];
        }
        // shift the bit down/ divide by 2, we are now in a smaller range
        bit = bit/2;
    }
    // now return the index we found
    return idx;
}

int System::identifyWhichHopToDo(){
    std::uniform_real_distribution dist(0.0,1.0);
    double sample = dist(rng);
    double chosen_rate = sample*total_rate;
    int corresponding_index = doBinarySearch(chosen_rate);
    return corresponding_index;
}

void System::captureTimeAndMSDInfo(){
    double average_msd=0.0;
    std::array<double,3> average_disp = {0.0,0.0,0.0};
    for (int i=0;i<num_carriers;i++){
        int carrier_site = carrier_location[i];
        int starting_site = carrier_starting_position[i];

        double dist_x = positions[carrier_site][0] + carrier_flag_x[i]*box[0][0] - positions[starting_site][0];
        double dist_y = positions[carrier_site][1] + carrier_flag_y[i]*box[1][1] - positions[starting_site][1];
        double dist_z = positions[carrier_site][2] + carrier_flag_z[i]*box[2][2] - positions[starting_site][2];
        average_disp[0] = average_disp[0] + (1.0/num_carriers)*dist_x;
        average_disp[1] = average_disp[1] + (1.0/num_carriers)*dist_y;
        average_disp[2] = average_disp[2] + (1.0/num_carriers)*dist_z;
        average_msd = average_msd + (1.0/num_carriers)*(pow(dist_x, 2) + pow(dist_y, 2) + pow(dist_z, 2));
    }
    msd.push_back(average_msd);
    displacement.push_back(average_disp);
    timelist.push_back(current_time);
}

int System::getRateIndexFromSiteIndices(int from, int to){
    int starting_index,num_neighbors,target_value,target_index=-1;
    if (from == 0){
        starting_index = 0;
        num_neighbors = num_neighbors_per_site[0];
    } else {
        starting_index = num_neighbors_per_site[from-1];
        num_neighbors = num_neighbors_per_site[from] - num_neighbors_per_site[from-1];
    }
    for (int i=0;i<num_neighbors;i++){
        target_value = pairs[starting_index+i][1];
        if (to == target_value){
            target_index=starting_index+i;
            break;
        }
    }
    return target_index;
}

void System::doHop(int chosen_index, double T){
    // Propagate time
    std::uniform_real_distribution dist(0.0,1.0);
    double rando = dist(rng);
    current_time = current_time - std::log(rando)/total_rate;

    // first get the actual to and from indices
    int from = static_cast<int>(pairs[chosen_index][0]);
    int to = static_cast<int>(pairs[chosen_index][1]);

    // change the occupancies
    occupancies[from] = 0;
    occupancies[to] = 1;

    // which carrier did we move
    int carrier_index = which_carrier[from];
    // update location of that carrier
    carrier_location[carrier_index] = to;
    which_carrier[from] = -1;
    which_carrier[to] = carrier_index;

    int x_image_flag=0;
    int y_image_flag=0;
    int z_image_flag=0;

    // update image flag of that carrier
    double dist_x = positions[to][0] - positions[from][0] - box[0][0]*std::round((positions[to][0] - positions[from][0])/box[0][0]);
    double dist_y = positions[to][1] - positions[from][1] - box[1][1]*std::round((positions[to][1] - positions[from][1])/box[1][1]);
    double dist_z = positions[to][2] - positions[from][2] - box[2][2]*std::round((positions[to][2] - positions[from][2])/box[2][2]);

    if (positions[from][0] + dist_x < 0){
        x_image_flag = - 1;
    } else if (positions[from][0] + dist_x >= box[0][0]){
        x_image_flag = 1;
    }

    if (positions[from][1] + dist_y < 0){
        y_image_flag = -1;
    } else if (positions[from][1] + dist_y >= box[1][1]){
        y_image_flag = 1;
    }

    if (positions[from][2] + dist_z < 0){
        z_image_flag = -1;
    } else if (positions[from][2] + dist_z >= box[2][2]){
        z_image_flag = 1;
    }

    carrier_flag_x[carrier_index] = carrier_flag_x[carrier_index] + x_image_flag;
    carrier_flag_y[carrier_index] = carrier_flag_y[carrier_index] + y_image_flag;
    carrier_flag_z[carrier_index] = carrier_flag_z[carrier_index] + z_image_flag;

    // Now for the serious stuff - rate updating
    // First, zero out rates that start from from
    // a technical detail first
    // - find the index in the sorted rates that marks the starting index for the set of hops that start from from
    int starting_index;
    int num_neighbors;
    if (from == 0) {
        starting_index=0;
        num_neighbors = num_neighbors_per_site[0];
    }
    else{
        starting_index = num_neighbors_per_site[from-1];
        num_neighbors = num_neighbors_per_site[from]-num_neighbors_per_site[from-1];
    }
    for (int i=0;i<num_neighbors;i++){
        updateFenwickTree(starting_index+i,0.0);
    }

    if (electrostatics_on){
        // With long-range Coulomb interactions the hop changes the potential at every site,
        // so every carrier's outgoing rates change, not just those around from and to.
        updatePotential(from, to);
        recalculateCarrierRates(T); // also covers hops into from (now free) and into to (now blocked)

        // Every so often, recompute V_elec and rebuild the tree from scratch to remove round-off drift
        hops_since_refresh++;
        if (hops_since_refresh >= potential_refresh_interval){
            calculateFullPotential();
            calculateFullRates(T);
            buildFenwickTree();
            hops_since_refresh = 0;
        }
        captureTimeAndMSDInfo();
        return;
    }

    // Without electrostatics only the rates around from and to change (original local update)
    // Second, recalculate rates that end in from - previously they must have been zero
    // here we don't need to recalculate the starting_index or number of neighbors. It's the same

    for (int i=0;i<num_neighbors;i++){
        int first_index = static_cast<int>(pairs[starting_index+i][1]);
        int target_index = getRateIndexFromSiteIndices(first_index, from);
        updateFenwickTree(target_index, calculateSpecificRate(target_index, T));
    }

    // Third, recalculate rates that start from to - previous they must have been zero
    // same technical detail first
    // - find the index in the sorted rates that marks the starting index for the set of hops that start from to
    if (to == 0){
        starting_index=0;
        num_neighbors = num_neighbors_per_site[0];
    }
    else {
        starting_index = num_neighbors_per_site[to-1];
        num_neighbors = num_neighbors_per_site[to] - num_neighbors_per_site[to-1];
    }
    for (int i=0;i<num_neighbors;i++){
        updateFenwickTree(starting_index+i, calculateSpecificRate(starting_index+i, T));
    }

    // Finally, zero out rates that end in to - to is now occupied so a carrier can't go there
    // use same starting_index and num_neighbors as the previous case
    for (int i=0;i<num_neighbors;i++){
        int first_index = static_cast<int>(pairs[starting_index+i][1]);
        int target_index = getRateIndexFromSiteIndices(first_index, to);
        updateFenwickTree(target_index, 0);
    }
    captureTimeAndMSDInfo();
}
