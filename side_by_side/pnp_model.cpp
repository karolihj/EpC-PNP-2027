#include "pnp_model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

double nernst_potential(double z, double c_extra, double c_intra)
{
    return (boltzmann * temperature / (z * elementary_charge)) * log(c_extra / c_intra);
}

// ============================================================================
// Membrane model (from Grandi et al.)
// ============================================================================

static void update_Na_gates(GatingState &g, double V_m, double dt)
{
    
    double mss = pow(1.0 + 0.00184221158117 * exp(-0.110741971207 * V_m), -2);
    double taum = 0.1292 * exp(-pow(2.94658944659 + 0.0643500643501 * V_m, 2)) +
                  0.06487 * exp(-pow(-0.0943466353678 + 0.0195618153365 * V_m, 2));

    double ah = (V_m >= -40.0) ? 0.0 : (4.43126792958e-07 * exp(-0.147058823529 * V_m));
    double bh = (V_m >= -40.0) ? (0.77 / (0.13 + 0.0497581410839 * exp(-0.0900900900901 * V_m)))
                               : (310000.0 * exp(0.3485 * V_m) + 2.7 * exp(0.079 * V_m));
    double tauh = 1.0 / (ah + bh);
    double hss = pow(1.0 + 15212.5932857 * exp(0.134589502019 * V_m), -2);

    double aj = (V_m >= -40.0) ? 0.0 : ((37.78 + V_m) * (-25428.0 * exp(0.2444 * V_m) - 6.948e-06 * exp(-0.04391 * V_m))
                                        / (1.0 + 50262745826.0 * exp(0.311 * V_m)));
    double bj = (V_m >= -40.0) ? (0.6 * exp(0.057 * V_m) / (1.0 + 0.0407622039784 * exp(-0.1 * V_m)))
                               : (0.02424 * exp(-0.01052 * V_m) / (1.0 + 0.0039608683399 * exp(-0.1378 * V_m)));
    double tauj = 1.0 / (aj + bj);
    double jss = pow(1.0 + 15212.5932857 * exp(0.134589502019 * V_m), -2);

    g.m += dt * (-g.m + mss) / taum;
    g.h += dt * (-g.h + hss) / tauh;
    g.j += dt * (-g.j + jss) / tauj;
}

static void update_CaL_gates(GatingState &g, double V_m, double Ca_i, double dt)
{
    
    double fss = 1.0 / (1.0 + exp(35.0 / 9.0 + V_m / 9.0)) + 0.6 / (1.0 + exp(5.0 / 2.0 - V_m / 20.0));
    double dss = 1.0 / (1.0 + exp(-5.0 / 6.0 - V_m / 6.0));

    double taud;
    if (std::abs(V_m + 5.0) < 1e-6) {
        taud = dss / 0.035;
    } else {
        taud = (1.0 - exp(-5.0 / 6.0 - V_m / 6.0)) * dss / (0.175 + 0.035 * V_m);
    }
    double tauf = 1.0 / (0.02 + 0.0197 * exp(-pow(0.48865 + 0.0337 * V_m, 2)));

    g.d += dt * (-g.d + dss) / taud;
    g.f += dt * (-g.f + fss) / tauf;
    g.f_Ca += dt * (-0.0119 * g.f_Ca + 1.7 * (1.0 - g.f_Ca) * Ca_i);
}

static void update_to_gates(GatingState &g, double V_m, double dt)
{
    
    double xtoss = 1.0 / (1.0 + exp(19.0 / 13.0 - V_m / 13.0));
    double ytoss = 1.0 / (1.0 + 49.4024491055 * exp(V_m / 5.0));
    double tauxtof = 0.5 + 8.5 * exp(-pow(0.9 + V_m / 50.0, 2));
    double tauytof = 7.0 + 85.0 * exp(-pow(40.0 + V_m, 2) / 220.0);

    g.x += dt * (-g.x + xtoss) / tauxtof;
    g.y += dt * (-g.y + ytoss) / tauytof;
}

void update_gates(GatingState &g, double V_m, double Ca_i, double dt)
{
    
    update_Na_gates(g, V_m, dt);
    update_CaL_gates(g, V_m, Ca_i, dt);
    update_to_gates(g, V_m, dt);
}

// Every gate obeys ds/dt = a + b*s, so the steady state is -a/b.
// One unit step from s = 0 gives a, and one from s = 1 gives 1 + a + b.
GatingState steady_state_gates(double V_m, double Ca_i)
{
    
    GatingState g0, g1;
    g0.m = g0.h = g0.j = g0.d = g0.f = g0.f_Ca = g0.x = g0.y = 0.0;
    g1.m = g1.h = g1.j = g1.d = g1.f = g1.f_Ca = g1.x = g1.y = 1.0;
    update_gates(g0, V_m, Ca_i, 1.0);
    update_gates(g1, V_m, Ca_i, 1.0);

    auto steady_state = [](double a, double s1) { return -a / (s1 - 1.0 - a); };
    GatingState g;
    g.m = steady_state(g0.m, g1.m);
    g.h = steady_state(g0.h, g1.h);
    g.j = steady_state(g0.j, g1.j);
    g.d = steady_state(g0.d, g1.d);
    g.f = steady_state(g0.f, g1.f);
    g.f_Ca = steady_state(g0.f_Ca, g1.f_Ca);
    g.x = steady_state(g0.x, g1.x);
    g.y = steady_state(g0.y, g1.y);
    return g;
}

double K1_open_probability(double V_m, double K_i, double K_e)
{
    
    double E_K = nernst_potential(1.0, K_e, K_i);
    double aki = 1.02 / (1.0 + 7.35454251046e-07 * exp(0.2385 * V_m - 0.2385 * E_K));
    double bki = (0.762624006506 * exp(0.08032 * V_m - 0.08032 * E_K) +
                  1.15340563519e-16 * exp(0.06175 * V_m - 0.06175 * E_K)) /
                 (1.0 + 0.0867722941577 * exp(0.5143 * E_K - 0.5143 * V_m));
    return aki / (aki + bki) * sqrt(K_e / 5.4);
}

// ============================================================================
// Holding potential
// ============================================================================

HoldingPotential::HoldingPotential(const string &filename)
{
    
    ifstream file(filename);
    double t, v;
    while (file >> t >> v) {
        t_data.push_back(t);
        v_data.push_back(v);
    }
    if (t_data.empty()) {
        cerr << "Error: could not read the holding potential from " << filename << endl;
        exit(1);
    }
}

double HoldingPotential::Eval(ElementTransformation &T, const IntegrationPoint &ip)
{
    
    double t = GetTime();
    if (t <= t_data.front()) return v_data.front() + shift;
    if (t >= t_data.back()) return v_data.back() + shift;

    int k = (int) (lower_bound(t_data.begin(), t_data.end(), t) - t_data.begin());
    double t0 = t_data[k - 1], t1 = t_data[k];
    double v0 = v_data[k - 1], v1 = v_data[k];
    return v0 + (v1 - v0) * (t - t0) / (t1 - t0) + shift;
}

// ============================================================================
// PNP system
// ============================================================================

PNPSystem::PNPSystem(Mesh &mesh_, double dt_, double kappa, bool clamp_electrode)
    : mesh(mesh_), dt(dt_), fec(1, mesh_.Dimension()), space(&mesh_, &fec), lu_solver(true)
{
    
    // Unknowns: phi and the four concentrations, all in the same space
    phi.SetSpace(&space);
    phi = 0.0;
    for (int i = 0; i < num_ions; i++) {
        concentrations.emplace_back(new GridFunction(&space));
        *concentrations[i] = 0.0;
        c_coeff.emplace_back(new GridFunctionCoefficient(concentrations[i].get()));
    }
    int n = space.GetVSize();
    block_offsets.SetSize(num_ions + 2);
    for (int k = 0; k < num_ions + 2; k++) block_offsets[k] = k * n;
    cout << "Unknowns: " << block_offsets.Last() << endl;

    // The ions move in the cells and the extracellular space, not in the membrane
    int num_attributes = mesh.attributes.Max();
    fluid_marker.SetSize(num_attributes);
    fluid_marker = 0;
    fluid_marker[attribute::extracellular_bulk - 1] = 1;
    fluid_marker[attribute::cleft - 1] = 1;
    fluid_marker[attribute::cells - 1] = 1;

    Array<int> fluid_dof(n);
    fluid_dof = 0;
    for (int e = 0; e < mesh.GetNE(); e++) {
        if (fluid_marker[mesh.GetAttribute(e) - 1]) {
            Array<int> dofs;
            space.GetElementDofs(e, dofs);
            for (int j = 0; j < dofs.Size(); j++) fluid_dof[dofs[j]] = 1;
        }
    }

    // Dirichlet boundary conditions: phi = 0 and the concentrations kept
    // at their initial values on the outer boundary, and phi prescribed at the
    // electrode if it is clamped. The concentrations at the dofs that only
    // belong to membrane elements are kept fixed (they carry no ions).
    Array<int> outer_marker = BoundaryMarker(attribute::outer_boundary);
    space.GetEssentialTrueDofs(outer_marker, essential_c);
    for (int j = 0; j < n; j++) {
        if (!fluid_dof[j]) essential_c.Append(j);
    }
    electrode_marker = BoundaryMarker(attribute::electrode);
    Array<int> phi_marker(outer_marker);
    if (clamp_electrode) phi_marker[attribute::electrode - 1] = 1;
    space.GetEssentialTrueDofs(phi_marker, essential_phi);

    // Poisson's equation: -div(eps grad phi) = F * sum_i z_i c_i + rho0, where
    // the background charge rho0 makes the initial concentrations electroneutral
    Vector eps(num_attributes);
    eps = eps_fluid;
    eps(attribute::membrane - 1) = eps_membrane;
    eps_coeff.reset(new PWConstCoefficient(eps));

    double rho0_intra = 0.0, rho0_extra = 0.0;
    for (int i = 0; i < num_ions; i++) {
        rho0_intra -= valence[i] * c0_intra[i];
        rho0_extra -= valence[i] * c0_extra[i];
    }
    Vector rho0(num_attributes);
    rho0 = 0.0;
    rho0(attribute::cells - 1) = rho0_intra * faraday;
    rho0(attribute::extracellular_bulk - 1) = rho0_extra * faraday;
    rho0(attribute::cleft - 1) = rho0_extra * faraday;
    rho0_coeff.reset(new PWConstCoefficient(rho0));

    a_phi_phi.reset(new BilinearForm(&space));
    a_phi_phi->AddDomainIntegrator(new DiffusionIntegrator(*eps_coeff));
    a_phi_phi->Assemble();
    a_phi_phi->Finalize(0);

    b_phi.reset(new LinearForm(&space));
    b_phi->AddDomainIntegrator(new DomainLFIntegrator(*rho0_coeff));
    b_phi->Assemble();

    // Nernst-Planck equations, implicit Euler:
    // c - c_prev - dt div(D grad c + D z e/(kB T) c_prev grad phi) = 0,
    // with D reduced by the factor kappa in the cleft
    const IntegrationRule &drift_rule = IntRules.Get(mesh.GetElementBaseGeometry(0), 3);
    for (int i = 0; i < num_ions; i++) {
        Vector diffusion(num_attributes), mobility(num_attributes), charge(num_attributes);
        for (int a = 0; a < num_attributes; a++) {
            double scale = (a == attribute::cleft - 1) ? 1.0 / kappa : 1.0;
            if (a == attribute::membrane - 1) {
                diffusion(a) = 0.0;
                mobility(a) = 0.0;
                charge(a) = 0.0;
            } else {
                diffusion(a) = D_bulk[i] * dt * scale;
                mobility(a) = valence[i] * D_bulk[i] * dt * scale * elementary_charge / (boltzmann * temperature);
                charge(a) = -valence[i] * faraday;
            }
        }
        Coefficient *diffusion_coeff = new PWConstCoefficient(diffusion);
        Coefficient *mobility_coeff = new PWConstCoefficient(mobility);
        Coefficient *charge_coeff = new PWConstCoefficient(charge);
        Coefficient *drift_coeff = new ProductCoefficient(*mobility_coeff, *c_coeff[i]);
        Coefficient *fluid_drift_coeff = new RestrictedCoefficient(*drift_coeff, fluid_marker);
        for (Coefficient *coeff : {diffusion_coeff, mobility_coeff, charge_coeff, drift_coeff, fluid_drift_coeff}) {
            coefficients.emplace_back(coeff);
        }

        a_phi_c.emplace_back(new MixedBilinearForm(&space, &space));
        a_phi_c[i]->AddDomainIntegrator(new MassIntegrator(*charge_coeff));
        a_phi_c[i]->Assemble();
        a_phi_c[i]->Finalize();

        a_c_c.emplace_back(new BilinearForm(&space));
        a_c_c[i]->AddDomainIntegrator(new MassIntegrator(), fluid_marker);
        a_c_c[i]->AddDomainIntegrator(new DiffusionIntegrator(*diffusion_coeff), fluid_marker);
        a_c_c[i]->Assemble();

        for (int j = 0; j < n; j++) {
            if (!fluid_dof[j]) a_c_c[i]->SpMat().Add(j, j, 1.0);
        }
        a_c_c[i]->Finalize(0);

        a_c_phi.emplace_back(new MixedBilinearForm(&space, &space));
        DiffusionIntegrator *drift_integrator = new DiffusionIntegrator(*fluid_drift_coeff);
        drift_integrator->SetIntRule(&drift_rule);
        a_c_phi[i]->AddDomainIntegrator(drift_integrator);
    }

    lu_solver.Control[UMFPACK_ORDERING] = UMFPACK_ORDERING_METIS;
    lu_solver.Control[UMFPACK_IRSTEP] = 0;
}

Array<int> PNPSystem::BoundaryMarker(int attribute) const
{
    
    Array<int> marker(mesh.bdr_attributes.Max());
    marker = 0;
    marker[attribute - 1] = 1;
    return marker;
}

// Integrals of the basis functions over the boundary elements in the marker,
// so that the integral of a grid function u over them is weights * u
Vector PNPSystem::BoundaryWeights(Array<int> &marker)
{
    
    ConstantCoefficient one(1.0);
    LinearForm weights(&space);
    weights.AddBoundaryIntegrator(new BoundaryLFIntegrator(one), marker);
    weights.Assemble();
    return Vector(weights);
}

int PNPSystem::AddPatch(int extra_attribute, int intra_attribute)
{
    
    patches.emplace_back(new Patch);
    Patch &patch = *patches.back();
    patch.extra_marker = BoundaryMarker(extra_attribute);
    patch.intra_marker = BoundaryMarker(intra_attribute);
    patch.extra_weights = BoundaryWeights(patch.extra_marker);
    patch.intra_weights = BoundaryWeights(patch.intra_marker);
    patch.extra_area = patch.extra_weights.Sum();
    patch.intra_area = patch.intra_weights.Sum();
    return NumPatches() - 1;
}

double PNPSystem::ExtraAverage(int patch, const GridFunction &u) const
{
    
    return (patches[patch]->extra_weights * u) / patches[patch]->extra_area;
}

double PNPSystem::IntraAverage(int patch, const GridFunction &u) const
{
    
    return (patches[patch]->intra_weights * u) / patches[patch]->intra_area;
}

double PNPSystem::BoundaryAverage(int attribute, const GridFunction &u)
{
    
    Array<int> marker = BoundaryMarker(attribute);
    Vector weights = BoundaryWeights(marker);
    return (weights * u) / weights.Sum();
}

void PNPSystem::SetElectrodePotential(Coefficient &potential)
{
    
    phi.ProjectBdrCoefficient(potential, electrode_marker);
}

void PNPSystem::Step(const vector<MembraneFlux> &flux)
{
    
    // The sparsity pattern of the drift term (all entries of the element
    // matrices, also those that are zero now) is set in the first step, and
    // its values are reassembled in the following steps
    for (int i = 0; i < num_ions; i++) {
        if (drift_assembled) {
            *a_c_phi[i] = 0.0;
            a_c_phi[i]->Assemble();
        } else {
            a_c_phi[i]->Assemble(0);
            a_c_phi[i]->Finalize(0);
        }
    }
    drift_assembled = true;

    BlockMatrix A(block_offsets);
    A.SetBlock(0, 0, &a_phi_phi->SpMat());
    for (int i = 0; i < num_ions; i++) {
        A.SetBlock(0, i + 1, &a_phi_c[i]->SpMat());
        A.SetBlock(i + 1, 0, &a_c_phi[i]->SpMat());
        A.SetBlock(i + 1, i + 1, &a_c_c[i]->SpMat());
    }
    SparseMatrix *A_mono = A.CreateMonolithic();

    BlockVector B(block_offsets);
    AssembleRightHandSide(flux, B);

    BlockVector X(block_offsets);
    X.GetBlock(0) = phi;
    for (int i = 0; i < num_ions; i++) X.GetBlock(i + 1) = c(i);

    SetEssentialRows(*A_mono, B, X);
    Solve(A_mono, B, X);

    phi = X.GetBlock(0);
    for (int i = 0; i < num_ions; i++) c(i) = X.GetBlock(i + 1);
}

// Right-hand side: the background charge in Poisson's equation, and for each
// ion c_prev plus the membrane fluxes (an ion leaving the cell is removed on
// the intracellular side of the membrane and added on the extracellular side)
void PNPSystem::AssembleRightHandSide(const vector<MembraneFlux> &flux, BlockVector &B)
{
    
    B.GetBlock(0) = *b_phi;
    for (int i = 0; i < num_ions; i++) {
        LinearForm b(&space);
        b.AddDomainIntegrator(new DomainLFIntegrator(*c_coeff[i]), fluid_marker);
        vector<ConstantCoefficient> intra_flux(NumPatches()), extra_flux(NumPatches());
        if (i != ion_Cl) {
            for (int p = 0; p < NumPatches(); p++) {
                double J = (i == ion_Na) ? flux[p].Na : (i == ion_K) ? flux[p].K : flux[p].Ca;
                intra_flux[p].constant = -J * dt;
                extra_flux[p].constant = J * dt;
                b.AddBoundaryIntegrator(new BoundaryLFIntegrator(intra_flux[p]), patches[p]->intra_marker);
                b.AddBoundaryIntegrator(new BoundaryLFIntegrator(extra_flux[p]), patches[p]->extra_marker);
            }
        }
        b.Assemble();
        B.GetBlock(i + 1) = b;
    }
}

// Dirichlet conditions: the rows of the essential dofs are replaced by the
// identity, with the current values of X on the right-hand side
void PNPSystem::SetEssentialRows(SparseMatrix &A, BlockVector &B, const BlockVector &X)
{
    
    int *I = A.GetI();
    int *J = A.GetJ();
    double *data = A.GetData();
    auto set_row = [&](int row) {
        B(row) = X(row);
        for (int k = I[row]; k < I[row + 1]; k++) data[k] = (J[k] == row) ? 1.0 : 0.0;
    };
    for (int j = 0; j < essential_phi.Size(); j++) set_row(block_offsets[0] + essential_phi[j]);
    for (int i = 0; i < num_ions; i++) {
        for (int j = 0; j < essential_c.Size(); j++) set_row(block_offsets[i + 1] + essential_c[j]);
    }
}

// GMRES preconditioned by the LU factorisation of an earlier matrix (the
// matrix only changes slowly, through the drift term). If GMRES does not
// converge, the matrix is factorised and GMRES is run again.
void PNPSystem::Solve(SparseMatrix *A, const BlockVector &B, BlockVector &X)
{
    
    unique_ptr<SparseMatrix> A_owned(A);
    BlockVector X0(X);
    bool factorise = !A_factored;
    while (true) {
        if (factorise) {
            lu_solver.SetOperator(*A);
            A_factored.reset(A_owned.release());   // UMFPACK uses the arrays of the matrix
        }
        X = X0;
        GMRESSolver gmres;
        gmres.SetOperator(*A);                 // Before SetPreconditioner: otherwise it refactorises
        gmres.SetPreconditioner(lu_solver);
        gmres.SetRelTol(1e-8);
        gmres.SetAbsTol(0.0);
        gmres.SetMaxIter(20);
        gmres.SetKDim(20);
        gmres.SetPrintLevel(-1);
        gmres.iterative_mode = true;
        gmres.Mult(B, X);
        if (gmres.GetConverged() || factorise) {
            if (!gmres.GetConverged()) cout << "Warning: GMRES did not converge" << endl;
            return;
        }
        factorise = true;
    }
}
