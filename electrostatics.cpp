// electrostatics.cpp -- 3D-periodic Ewald electrostatics for the System class.
//
// G[a*num_sites + b] is the periodic Coulomb energy (eV) of two unit charges on
// sites a and b, including all images, with tin-foil boundary conditions and a
// neutralizing background.  It is built once and shared by all MPI ranks on a node.
// V_elec[s] is the potential (eV per unit charge) at site s from the static
// charges and every carrier; it is updated after each hop.
//
// Lengths are in Angstrom (positions, box), energies in eV, charges in e.

#include "system.hpp"
#include "comm.hpp"

// ------------------------------------------------------------------ set-up
void System::setUpElectrostatics(double dielectric, double tolerance){
    eps_r = dielectric;
    buildEwaldKernel(tolerance);
    calculateStaticPotential();
    V_elec.assign(num_sites, 0.0);
    electrostatics_on = true;
}

// One row of the phase table A for position r and k-vectors [j0, j0+nc):
// out[2j] = sqrt(w_j) cos(k_j.r), out[2j+1] = sqrt(w_j) sin(k_j.r).
// exp(i k.r) = ux^i uy^j uz^l with ux = exp(2 pi i x/Lx) etc., so only 3 sincos per call.
void System::fillPhaseRow(const std::array<double,3>& r, size_t j0, size_t nc, double* out){
    const double pi = std::numbers::pi;
    const int mx = kvec_mmax[0], my = kvec_mmax[1], mz = kvec_mmax[2];
    std::vector<std::complex<double>> ex(mx+1), ey(2*my+1), ez(2*mz+1);
    const std::complex<double> ux = std::polar(1.0, 2*pi*r[0]/box[0][0]);
    const std::complex<double> uy = std::polar(1.0, 2*pi*r[1]/box[1][1]);
    const std::complex<double> uz = std::polar(1.0, 2*pi*r[2]/box[2][2]);
    ex[0] = 1.0;
    for (int i=1;i<=mx;i++) ex[i] = ex[i-1]*ux;
    ey[my] = 1.0;
    for (int j=1;j<=my;j++){ ey[my+j] = ey[my+j-1]*uy; ey[my-j] = std::conj(ey[my+j]); }
    ez[mz] = 1.0;
    for (int l=1;l<=mz;l++){ ez[mz+l] = ez[mz+l-1]*uz; ez[mz-l] = std::conj(ez[mz+l]); }
    for (size_t j=0;j<nc;j++){
        const std::array<int,3>& m = kvec_m[j0+j];
        const std::complex<double> e = ex[m[0]] * ey[my+m[1]] * ez[mz+m[2]];
        const double sw = std::sqrt(kvec_w[j0+j]);
        out[2*j]   = sw*e.real();
        out[2*j+1] = sw*e.imag();
    }
}

// ------------------------------------------------------------------ G
void System::buildEwaldKernel(double tolerance){
    const double pi = std::numbers::pi;
    const double L[3] = {box[0][0], box[1][1], box[2][2]};   // orthorhombic box
    const double V = L[0]*L[1]*L[2];
    const size_t N = num_sites;

    // Step 1: Ewald parameters and k-vectors
    ewald_rc = 0.5*std::min({L[0], L[1], L[2]});
    const double s = std::sqrt(-std::log(tolerance));
    ewald_alpha = s/ewald_rc;
    const double kmax = 2.0*ewald_alpha*s;
    int mmax[3];
    for (int d=0;d<3;d++) mmax[d] = static_cast<int>(std::ceil(kmax*L[d]/(2*pi)));
    kvec_m.clear(); kvec_w.clear();
    kvec_mmax[0] = kvec_mmax[1] = kvec_mmax[2] = 0;
    for (int i=0;i<=mmax[0];i++)
        for (int j=-mmax[1];j<=mmax[1];j++)
            for (int l=-mmax[2];l<=mmax[2];l++){
                if (i == 0 && (j < 0 || (j == 0 && l <= 0))) continue; // half space, no k = 0
                const double kx = 2*pi*i/L[0], ky = 2*pi*j/L[1], kz = 2*pi*l/L[2];
                const double k2 = kx*kx + ky*ky + kz*kz;
                if (k2 > kmax*kmax) continue;
                kvec_m.push_back({i, j, l});
                kvec_w.push_back(2.0*(4*pi/V)*std::exp(-k2/(4*ewald_alpha*ewald_alpha))/k2);
                kvec_mmax[0] = std::max(kvec_mmax[0], i);
                kvec_mmax[1] = std::max(kvec_mmax[1], std::abs(j));
                kvec_mmax[2] = std::max(kvec_mmax[2], std::abs(l));
            }
    ewald_bg = pi/(ewald_alpha*ewald_alpha*V);
    const double wsum = std::accumulate(kvec_w.begin(), kvec_w.end(), 0.0);
    const double pref = coulomb_k/eps_r;
    G_self = pref*(wsum - ewald_bg - 2*ewald_alpha/std::sqrt(pi));

    // Step 2: one shared copy of G per node. Node rank 0 owns the memory.
    MPI_Comm_split_type(MPI_COMM_WORLD, MPI_COMM_TYPE_SHARED, 0, MPI_INFO_NULL, &node_comm);
    int node_rank, node_size;
    MPI_Comm_rank(node_comm, &node_rank);
    MPI_Comm_size(node_comm, &node_size);
    MPI_Aint bytes = (node_rank == 0) ? static_cast<MPI_Aint>(N*N*sizeof(double)) : 0;
    MPI_Win_allocate_shared(bytes, sizeof(double), MPI_INFO_NULL, node_comm, &G, &G_window);
    if (node_rank != 0){
        MPI_Aint size; int disp_unit;
        MPI_Win_shared_query(G_window, 0, &size, &disp_unit, &G); // point at rank 0's memory
    }
    MPI_Win_fence(0, G_window);

    // Each rank on the node fills its own block of rows [r0, r1)
    const size_t r0 = N*node_rank/node_size, r1 = N*(node_rank+1)/node_size;
    std::fill(G + r0*N, G + r1*N, 0.0);

    // Step 3: reciprocal part, G_rec = A A^T, accumulated over chunks of k-vectors
    const size_t nk = kvec_w.size(), kchunk = 512;
    std::vector<double> A(N*2*std::min(kchunk, nk));
    for (size_t j0=0;j0<nk;j0+=kchunk){
        const size_t nc = std::min(kchunk, nk-j0), K = 2*nc;
        for (size_t a=0;a<N;a++) fillPhaseRow(positions[a], j0, nc, &A[a*K]); // all rows: b runs over all sites
        for (size_t a=r0;a<r1;a++){
            const double* Aa = &A[a*K];
            for (size_t b=0;b<N;b++){
                const double* Ab = &A[b*K];
                double dot = 0.0;
                for (size_t c=0;c<K;c++) dot += Aa[c]*Ab[c];
                G[a*N + b] += dot;
            }
        }
        // With BLAS this block of rows is one call:
        // cblas_dgemm(CblasRowMajor, CblasNoTrans, CblasTrans, r1-r0, N, K,
        //             1.0, &A[r0*K], K, A.data(), K, 1.0, G + r0*N, N);
    }

    // Step 4: real space, background, diagonal; then scale to eV
    const double self_real = -2*ewald_alpha/std::sqrt(pi);
    for (size_t a=r0;a<r1;a++){
        for (size_t b=0;b<N;b++){
            double v = -ewald_bg;
            if (a == b){
                v += self_real;
            } else {
                double r2 = 0.0;
                for (int d=0;d<3;d++){
                    double dx = positions[b][d] - positions[a][d];
                    dx -= L[d]*std::round(dx/L[d]);       // minimum image
                    r2 += dx*dx;
                }
                if (r2 < 1e-12) throw std::runtime_error("two hopping sites coincide");
                if (r2 < ewald_rc*ewald_rc){
                    const double r = std::sqrt(r2);
                    v += std::erfc(ewald_alpha*r)/r;
                }
            }
            G[a*N + b] = pref*(G[a*N + b] + v);
        }
    }
    MPI_Win_fence(0, G_window); // every row written and visible before anyone reads G
}

// ------------------------------------------------------------------ static charges
void System::calculateStaticPotential(){
    const double pi = std::numbers::pi;
    const double L[3] = {box[0][0], box[1][1], box[2][2]};
    const size_t N = num_sites, M = num_static_charges; // not static_charges.size(): see the note on reading static_charges.xyz
    V_static.assign(N, 0.0);
    if (M == 0) return;

    // reciprocal part through the structure factor of the static charges
    const size_t nk = kvec_w.size(), kchunk = 512;
    std::vector<double> row(2*std::min(kchunk, nk)), S(2*std::min(kchunk, nk));
    for (size_t j0=0;j0<nk;j0+=kchunk){
        const size_t nc = std::min(kchunk, nk-j0), K = 2*nc;
        std::fill(S.begin(), S.begin()+K, 0.0);
        for (size_t m=0;m<M;m++){
            const std::array<double,3> R = {static_charges[m][0], static_charges[m][1], static_charges[m][2]};
            fillPhaseRow(R, j0, nc, row.data());
            for (size_t c=0;c<K;c++) S[c] += static_charges[m][3]*row[c];
        }
        for (size_t s=0;s<N;s++){
            fillPhaseRow(positions[s], j0, nc, row.data());
            double dot = 0.0;
            for (size_t c=0;c<K;c++) dot += row[c]*S[c];
            V_static[s] += dot;
        }
    }

    // real space and background
    double Qsum = 0.0;
    for (size_t m=0;m<M;m++) Qsum += static_charges[m][3];
    for (size_t s=0;s<N;s++){
        for (size_t m=0;m<M;m++){
            double r2 = 0.0;
            for (int d=0;d<3;d++){
                double dx = static_charges[m][d] - positions[s][d];
                dx -= L[d]*std::round(dx/L[d]);
                r2 += dx*dx;
            }
            if (r2 < 1e-12) throw std::runtime_error("a static charge sits on a hopping site");
            if (r2 < ewald_rc*ewald_rc){
                const double r = std::sqrt(r2);
                V_static[s] += static_charges[m][3]*std::erfc(ewald_alpha*r)/r;
            }
        }
        V_static[s] = (coulomb_k/eps_r)*(V_static[s] - ewald_bg*Qsum);
    }
}

// ------------------------------------------------------------------ potential bookkeeping
void System::calculateFullPotential(){
    const size_t N = num_sites;
    V_elec = V_static;
    for (int c=0;c<num_carriers;c++){
        const double* row = G + static_cast<size_t>(carrier_location[c])*N;  // G is symmetric: row = column
        for (size_t s=0;s<N;s++) V_elec[s] += carrier_charge*row[s];
    }
}

void System::updatePotential(int from, int to){
    const size_t N = num_sites;
    const double* Gto   = G + static_cast<size_t>(to)*N;
    const double* Gfrom = G + static_cast<size_t>(from)*N;
    for (size_t s=0;s<N;s++) V_elec[s] += carrier_charge*(Gto[s] - Gfrom[s]);
}

// Electrostatic energy change for moving one carrier from site a to site b.
// V_elec still contains this carrier's own field; the second term removes it.
double System::coulombEnergyChange(int a, int b){
    const double q = carrier_charge;
    return q*(V_elec[b] - V_elec[a]) + q*q*(G_self - G[static_cast<size_t>(a)*num_sites + b]);
}

void System::recalculateCarrierRates(double T){
    for (int c=0;c<num_carriers;c++){
        const int site = carrier_location[c];
        const int start = (site == 0) ? 0 : num_neighbors_per_site[site-1];
        const int end = num_neighbors_per_site[site];
        for (int k=start;k<end;k++) updateFenwickTree(k, calculateSpecificRate(k, T));
    }
}

void System::freeElectrostatics(){
    if (G_window != MPI_WIN_NULL) MPI_Win_free(&G_window);
    G = nullptr;
    if (node_comm != MPI_COMM_NULL) MPI_Comm_free(&node_comm);
    electrostatics_on = false;
}
