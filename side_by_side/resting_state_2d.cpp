// Resting state of the two cells, computed in the 2D cross-section.
//
// Starting from uniform concentrations (c0_intra in the cells and c0_extra
// outside) and phi = 0, the PNP system is solved for 30 ms with only the
// inward rectifier K channels open (open probability 1), which brings the
// potential and the concentrations to rest. The resting state does not depend
// on the position along the cells, so two_cells_3d copies it to all layers of
// the 3D mesh.
//
// Usage: ./resting_state_2d -mesh <2D mesh file> -o <output prefix>
// Writes <prefix>_phi.gf, <prefix>_Na.gf, <prefix>_K.gf, <prefix>_Ca.gf and <prefix>_Cl.gf

#include "pnp_model.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

static void save(const GridFunction &u, const string &filename)
{
    ofstream file(filename);
    file.precision(14);
    u.Save(file);
}

int main(int argc, char *argv[])
{
    const char *mesh_file = "";
    const char *output_prefix = "";
    OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mesh", "--mesh", "2D mesh file", true);
    args.AddOption(&output_prefix, "-o", "--output", "Prefix of the output files", true);
    args.Parse();
    if (!args.Good()) {
        args.PrintUsage(cout);
        return 1;
    }

    const double dt = 0.3;       // ms
    const double t_end = 30.0;   // ms
    const double kappa = 1.0;    // No reduction of the diffusion in the cleft

    Mesh mesh(mesh_file, 1, 1);
    PNPSystem system(mesh, dt, kappa, false);

    // Initial concentrations: c0_intra in the cells and c0_extra in the extracellular space
    for (int e = 0; e < mesh.GetNE(); e++) {
        int a = mesh.GetAttribute(e);
        if (a != attribute::cells && a != attribute::extracellular_bulk && a != attribute::cleft) continue;
        Array<int> dofs;
        system.phi.FESpace()->GetElementDofs(e, dofs);
        for (int i = 0; i < num_ions; i++) {
            double c0 = (a == attribute::cells) ? c0_intra[i] : c0_extra[i];
            for (int j = 0; j < dofs.Size(); j++) system.c(i)(dofs[j]) = c0;
        }
    }

    // Membrane patches: centre, para, mid and bulk of each cell
    for (int k = 0; k < 4; k++) system.AddPatch(attribute::extra_pre[k], attribute::intra_pre[k]);
    for (int k = 0; k < 4; k++) system.AddPatch(attribute::extra_post[k], attribute::intra_post[k]);

    vector<MembraneFlux> flux(system.NumPatches());
    int num_steps = (int) round(t_end / dt);
    for (int n = 1; n <= num_steps; n++) {
        for (int p = 0; p < system.NumPatches(); p++) {
            double V_m = system.IntraAverage(p, system.phi) - system.ExtraAverage(p, system.phi);
            double K_i = max(system.IntraAverage(p, system.c(ion_K)), 1e-6);
            double K_e = max(system.ExtraAverage(p, system.c(ion_K)), 1e-6);
            double E_K = nernst_potential(valence[ion_K], K_e, K_i);
            flux[p].K = g_K1 / (valence[ion_K] * faraday) * (V_m - E_K);
        }
        system.Step(flux);
        if (n % 10 == 0) cout << "t = " << n * dt << " ms" << endl;
    }

    string prefix(output_prefix);
    save(system.phi, prefix + "_phi.gf");
    for (int i = 0; i < num_ions; i++) save(system.c(i), prefix + "_" + ion_names[i] + ".gf");
    cout << "Resting state saved: " << prefix << "_*.gf" << endl;
    return 0;
}
