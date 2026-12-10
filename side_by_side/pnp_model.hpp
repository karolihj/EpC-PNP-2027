// Model and solver shared by resting_state_2d.cpp and two_cells_3d.cpp:
// physical constants, ion properties, the membrane channel models (Grandi et
// al.) and the time stepping of the Poisson-Nernst-Planck (PNP) system.
//
// Units: length nm, time ms, potential mV, concentration mM,
// conductance per membrane area zS/nm^2.
#ifndef PNP_MODEL_HPP
#define PNP_MODEL_HPP

#include "mfem.hpp"
#include <memory>
#include <string>
#include <vector>

// Attributes in the 2D meshes
namespace attribute
{
// Boundary attributes
const int outer_boundary = 1;
// Membrane patches of the prejunctional (left) and postjunctional (right) cell,
// numbered centre, para, mid, bulk from the cleft to the far end of the cell
const int extra_pre[4] = {2, 3, 4, 5};      // Extracellular side
const int extra_post[4] = {6, 7, 8, 9};
const int intra_pre[4] = {10, 11, 12, 13};  // Intracellular side
const int intra_post[4] = {14, 15, 16, 17};
const int electrode = 100;                  // Holding electrode in the prejunctional cell
// The Na channel cluster: the part of the centre patches with z < the cluster
// edge (set in two_cells_3d.cpp)
const int cluster_extra_pre = 21;
const int cluster_intra_pre = 22;
const int cluster_extra_post = 23;
const int cluster_intra_post = 24;

// Domain attributes
const int extracellular_bulk = 14;
const int membrane = 15;
const int cells = 16;
const int cleft = 18;
}

// Physical constants
const double elementary_charge = 1.60217663e-19;  // C
const double boltzmann = 1.380649e-20;          // mJ/K
const double temperature = 310.0;                 // K
const double faraday = 96485.3321;                // C/mol
const double eps_0 = 8854.0;                      // Vacuum permittivity
const double eps_fluid = 80.0 * eps_0;
const double eps_membrane = 2.0 * eps_0;

// Ions
const int num_ions = 4;
const int ion_Na = 0, ion_K = 1, ion_Ca = 2, ion_Cl = 3;
const char *const ion_names[num_ions] = {"Na", "K", "Ca", "Cl"};
const double valence[num_ions] = {1.0, 1.0, 2.0, -1.0};
const double D_bulk[num_ions] = {1.33e6, 1.96e6, 0.71e6, 2.03e6};  // Diffusion coefficients (nm^2/ms)
const double c0_intra[num_ions] = {8.0, 120.0, 0.0001, 15.0};     // Initial concentrations (mM)
const double c0_extra[num_ions] = {140.0, 5.4, 1.8, 149.0};

// Channel conductances per membrane area (zS/nm^2)
const double g_Na_average = 36.8e4;         // Na, averaged over the membrane of a cell
const double g_Na_cluster = 20.0e9 / 100.0; // Na in the cluster: one 20 pS channel per 10x10 nm
const double g_K1 = 0.561e4;
const double g_CaL = 0.204e4;
const double g_to = 0.183e4;

// Nernst potential (mV) of an ion with valence z
double nernst_potential(double z, double c_extra, double c_intra);

// Gating variables of the Na, L-type Ca and transient outward K channels
struct GatingState
{
    double m = 0.0, h = 0.67, j = 0.67;     // Na
    double d = 0.0, f = 1.0, f_Ca = 0.0;    // L-type Ca
    double x = 0.0, y = 1.0;                // Transient outward K
};

// Forward Euler step of length dt for the gating variables at membrane potential V_m
void update_gates(GatingState &g, double V_m, double Ca_i, double dt);

// Steady state of the gating variables at membrane potential V_m
GatingState steady_state_gates(double V_m, double Ca_i);

// Open probability of the inward rectifier K channel
double K1_open_probability(double V_m, double K_i, double K_e);

// Holding potential: a time series (t in ms, potential in mV) read from a file,
// interpolated linearly and shifted by a constant
class HoldingPotential : public mfem::Coefficient
{
public:
    explicit HoldingPotential(const std::string &filename);
    void SetShift(double s) { shift = s; }
    double FirstValue() const { return v_data.front(); }
    double Eval(mfem::ElementTransformation &T, const mfem::IntegrationPoint &ip) override;

private:
    std::vector<double> t_data, v_data;
    double shift = 0.0;
};

// Ion fluxes through the membrane of one patch (out of the cell positive)
struct MembraneFlux
{
    double Na = 0.0, K = 0.0, Ca = 0.0;
};

// The PNP system in the cells and the extracellular space: Poisson's equation
// for the potential phi, and the Nernst-Planck equations for the four ion
// concentrations, solved together with linear finite elements and implicit
// Euler in time (the drift term uses the concentrations of the previous step).
// The membrane is a dielectric without ions; the ion fluxes through the
// channels are applied on its two sides, per membrane patch.
class PNPSystem
{
public:
    // kappa: diffusion in the cleft reduced by this factor.
    // clamp_electrode: the potential at the electrode is prescribed (set it with SetElectrodePotential).
    PNPSystem(mfem::Mesh &mesh, double dt, double kappa, bool clamp_electrode);

    mfem::GridFunction phi;
    mfem::GridFunction &c(int ion) { return *concentrations[ion]; }

    // Add a membrane patch given by the boundary attributes of its two sides; returns its number
    int AddPatch(int extra_attribute, int intra_attribute);
    int NumPatches() const { return (int) patches.size(); }
    double PatchArea(int patch) const { return patches[patch]->extra_area; }  // Extracellular side
    // Averages over the extracellular and intracellular side of a patch
    double ExtraAverage(int patch, const mfem::GridFunction &u) const;
    double IntraAverage(int patch, const mfem::GridFunction &u) const;
    // Average over all boundary elements with the given attribute
    double BoundaryAverage(int attribute, const mfem::GridFunction &u);

    void SetElectrodePotential(mfem::Coefficient &potential);

    // One time step with the given membrane fluxes (one per patch)
    void Step(const std::vector<MembraneFlux> &flux);

private:
    struct Patch
    {
        mfem::Array<int> extra_marker, intra_marker;
        mfem::Vector extra_weights, intra_weights;  // Integrals of the basis functions over the patch
        double extra_area, intra_area;
    };

    mfem::Array<int> BoundaryMarker(int attribute) const;
    mfem::Vector BoundaryWeights(mfem::Array<int> &marker);
    void AssembleRightHandSide(const std::vector<MembraneFlux> &flux, mfem::BlockVector &B);
    void SetEssentialRows(mfem::SparseMatrix &A, mfem::BlockVector &B, const mfem::BlockVector &X);
    void Solve(mfem::SparseMatrix *A, const mfem::BlockVector &B, mfem::BlockVector &X);

    mfem::Mesh &mesh;
    double dt;
    mfem::H1_FECollection fec;
    mfem::FiniteElementSpace space;
    mfem::Array<int> block_offsets;
    std::vector<std::unique_ptr<mfem::GridFunction>> concentrations;
    std::vector<std::unique_ptr<Patch>> patches;

    mfem::Array<int> fluid_marker, electrode_marker;
    mfem::Array<int> essential_phi, essential_c;

    // Coefficients and forms
    std::unique_ptr<mfem::PWConstCoefficient> eps_coeff, rho0_coeff;
    std::vector<std::unique_ptr<mfem::Coefficient>> coefficients;
    std::vector<std::unique_ptr<mfem::GridFunctionCoefficient>> c_coeff;
    std::unique_ptr<mfem::BilinearForm> a_phi_phi;
    std::unique_ptr<mfem::LinearForm> b_phi;
    std::vector<std::unique_ptr<mfem::MixedBilinearForm>> a_phi_c, a_c_phi;
    std::vector<std::unique_ptr<mfem::BilinearForm>> a_c_c;
    bool drift_assembled = false;

    // The LU factorisation of one step's matrix is the preconditioner for GMRES
    // in the following steps, and is recomputed when GMRES does not converge
    mfem::UMFPackSolver lu_solver;
    std::unique_ptr<mfem::SparseMatrix> A_factored;
};

#endif
