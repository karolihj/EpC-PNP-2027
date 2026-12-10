// Two cells side by side, coupled through the cleft between them (3D).
//
// The simulation starts at rest (from resting_state_2d on the same 2D mesh),
// with the gates at steady state, and the prejunctional cell is driven by a
// prescribed holding potential at the electrode near its far end.
//
// Output: a CSV file with the time t (ms) and phi (mV) and the Na, K, Ca and
// Cl concentrations (mM) at three points in the plane through the cluster
// centre (y = z = 0.5 nm):
//   pre:   in the prejunctional cell, 5 nm from the membrane at its far end
//   cleft: the centre of the cleft
//   post:  in the postjunctional cell, 5 nm from the membrane at its far end
//
// Usage: ./two_cells_3d -mesh <2D mesh file> -rest <resting state prefix>
//                       -fNa <percent> -kappa <factor> -o <output CSV file>
// Run ./two_cells_3d -h for all options.

#include "pnp_model.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <fstream>
#include <iostream>

using namespace std;
using namespace mfem;

// Length of the boundary elements with the given attribute
static double boundary_length(Mesh &mesh, int attribute)
{
    H1_FECollection fec(1, mesh.Dimension());
    FiniteElementSpace space(&mesh, &fec);
    Array<int> marker(mesh.bdr_attributes.Max());
    marker = 0;
    marker[attribute - 1] = 1;
    ConstantCoefficient one(1.0);
    LinearForm integral(&space);
    integral.AddBoundaryIntegrator(new BoundaryLFIntegrator(one), marker);
    integral.Assemble();
    return integral.Sum();
}

// z coordinates of the mesh layers in [0, H], with z_edge (the edge of the Na
// cluster) as a layer boundary. The layers are dz_min thick at the edge and
// grow by the factor growth away from it, up to dz_max.
static vector<double> make_z_layers(double z_edge, double H, double dz_min, double dz_max, double growth)
{
    vector<double> below, above;
    double z = z_edge, dz = dz_min;
    while (z > 1.5 * dz) {
        z -= dz;
        below.push_back(z);
        dz = min(dz * growth, dz_max);
    }
    z = z_edge;
    dz = dz_min;
    while (H - z > 1.5 * dz) {
        z += dz;
        above.push_back(z);
        dz = min(dz * growth, dz_max);
    }

    vector<double> layers = {0.0};
    layers.insert(layers.end(), below.rbegin(), below.rend());
    layers.push_back(z_edge);
    layers.insert(layers.end(), above.begin(), above.end());
    layers.push_back(H);
    return layers;
}

// Read a 2D grid function of the resting state and copy it to all layers of
// the extruded mesh (for linear elements the dofs are the vertices, and 3D
// vertex v is 2D vertex v / num_layer_vertices)
static void load_rest_state(const string &filename, Mesh &mesh2d, int num_layer_vertices, GridFunction &u)
{
    ifstream file(filename);
    if (!file) {
        cerr << "Error: could not open " << filename << endl;
        exit(1);
    }
    GridFunction u2d(&mesh2d, file);
    if (u2d.Size() * num_layer_vertices != u.Size()) {
        cerr << "Error: " << filename << " does not match the mesh" << endl;
        exit(1);
    }
    for (int v = 0; v < u.Size(); v++) u(v) = u2d(v / num_layer_vertices);
}

int main(int argc, char *argv[])
{
    const char *mesh_file = "";
    const char *rest_prefix = "";
    const char *output_file = "";
    const char *holding_file = "holding_potential/grandi_ap.txt";
    double fNa = 80.0;       // Percentage of the NaChs in the cluster
    double kappa = 3.0;      // Diffusion in the cleft reduced by this factor
    double dt = 0.01;        // Time step (ms)
    double t_end = 1.75;     // ms

    OptionsParser args(argc, argv);
    args.AddOption(&mesh_file, "-mesh", "--mesh", "2D mesh file", true);
    args.AddOption(&rest_prefix, "-rest", "--rest", "Prefix of the resting state files (from resting_state_2d)", true);
    args.AddOption(&output_file, "-o", "--output", "Output CSV file", true);
    args.AddOption(&holding_file, "-hold", "--holding_potential", "Holding potential file (t in ms, potential in mV)");
    args.AddOption(&fNa, "-fNa", "--fNa", "Percentage of the Na channels in the cluster");
    args.AddOption(&kappa, "-kappa", "--kappa", "Diffusion in the cleft reduced by this factor");
    args.AddOption(&dt, "-dt", "--dt", "Time step (ms)");
    args.AddOption(&t_end, "-T", "--t_end", "End time (ms)");
    args.Parse();
    if (!args.Good()) {
        args.PrintUsage(cout);
        return 1;
    }

    const double Lz = 1600.0;        // Length of the cell section with one cluster (nm)
    const double H = Lz / 2.0;       // Simulated half section, z in [0, H]
    const double dz_min = 50.0;      // Layer thickness at the cluster edge (nm)
    const double dz_max = 200.0;     // Largest layer thickness (nm)
    const double dz_growth = 1.3;    // Growth factor of the layer thickness away from the cluster edge
    const double dt_ode = 0.0001;    // Time step of the gating variables (ms)

    // ========================================================================
    // Size of the Na cluster, and the 3D mesh
    // ========================================================================
    Mesh mesh2d(mesh_file, 1, 1);

    // Perimeter of the prejunctional cell and length of its centre patch
    double perimeter = 0.0;
    for (int k = 0; k < 4; k++) perimeter += boundary_length(mesh2d, attribute::extra_pre[k]);
    double centre_length = boundary_length(mesh2d, attribute::extra_pre[0]);

    // Na conductance of the simulated part of a cell, and the half length of the cluster along z
    double G_Na_total = g_Na_average * perimeter * H;
    double cluster_area = (fNa / 100.0) * G_Na_total / g_Na_cluster;
    double z_edge = cluster_area / centre_length;
    if (z_edge <= 0.0 || z_edge >= H) {
        cerr << "Error: the cluster (half length " << z_edge << " nm) does not fit in z in (0, " << H << ")" << endl;
        return 1;
    }

    vector<double> z_layers = make_z_layers(z_edge, H, dz_min, dz_max, dz_growth);
    int num_layers = (int) z_layers.size() - 1;
    int num_layer_vertices = num_layers + 1;
    unique_ptr<Mesh> mesh3d(Extrude2D(&mesh2d, num_layers, H));
    Mesh &mesh = *mesh3d;
    for (int v = 0; v < mesh.GetNV(); v++) {
        mesh.GetVertex(v)[2] = z_layers[v % num_layer_vertices];  // 3D vertex v is in layer v % num_layer_vertices
    }

    // The cluster: the part of the centre patches with z < z_edge
    for (int b = 0; b < mesh.GetNBE(); b++) {
        int a = mesh.GetBdrAttribute(b);
        int cluster_attribute = (a == attribute::extra_pre[0]) ? attribute::cluster_extra_pre :
                                (a == attribute::intra_pre[0]) ? attribute::cluster_intra_pre :
                                (a == attribute::extra_post[0]) ? attribute::cluster_extra_post :
                                (a == attribute::intra_post[0]) ? attribute::cluster_intra_post : 0;
        if (cluster_attribute == 0) continue;
        Array<int> vertices;
        mesh.GetBdrElementVertices(b, vertices);
        double z_centre = 0.0;
        for (int j = 0; j < vertices.Size(); j++) z_centre += mesh.GetVertex(vertices[j])[2];
        z_centre /= vertices.Size();
        if (z_centre < z_edge) mesh.SetBdrAttribute(b, cluster_attribute);
    }
    mesh.SetAttributes();
    cout << "3D mesh: " << num_layers << " layers, " << mesh.GetNV() << " vertices, " << mesh.GetNE() << " elements" << endl;

    // ========================================================================
    // PNP system, resting state and membrane patches
    // ========================================================================
    PNPSystem system(mesh, dt, kappa, true);

    load_rest_state(string(rest_prefix) + "_phi.gf", mesh2d, num_layer_vertices, system.phi);
    for (int i = 0; i < num_ions; i++) {
        load_rest_state(string(rest_prefix) + "_" + ion_names[i] + ".gf", mesh2d, num_layer_vertices, system.c(i));
    }

    // Membrane patches of each cell: the cluster, and centre (outside the
    // cluster), para, mid and bulk. The cluster only has Na channels; the
    // other patches have Na channels at a lower density, and K1, CaL and to channels.
    vector<double> g_Na(10);
    vector<bool> other_channels(10);
    for (int cell = 0; cell < 2; cell++) {
        const int *extra = (cell == 0) ? attribute::extra_pre : attribute::extra_post;
        const int *intra = (cell == 0) ? attribute::intra_pre : attribute::intra_post;
        system.AddPatch((cell == 0) ? attribute::cluster_extra_pre : attribute::cluster_extra_post,
                        (cell == 0) ? attribute::cluster_intra_pre : attribute::cluster_intra_post);
        for (int k = 0; k < 4; k++) system.AddPatch(extra[k], intra[k]);
    }
    double membrane_area = 0.0;
    for (int p = 0; p < 5; p++) membrane_area += system.PatchArea(p);
    double cluster_area_mesh = system.PatchArea(0);
    double g_Na_outside = (G_Na_total - g_Na_cluster * cluster_area_mesh) / (membrane_area - cluster_area_mesh);
    for (int p = 0; p < 10; p++) {
        bool cluster = (p % 5 == 0);
        g_Na[p] = cluster ? g_Na_cluster : g_Na_outside;
        other_channels[p] = !cluster;
    }

    // ========================================================================
    // Start at rest: gates at steady state, and the holding potential shifted
    // to start at the resting potential at the electrode
    // ========================================================================
    vector<GatingState> gates(system.NumPatches());
    for (int p = 0; p < system.NumPatches(); p++) {
        double V_m = system.IntraAverage(p, system.phi) - system.ExtraAverage(p, system.phi);
        double Ca_i = max(system.IntraAverage(p, system.c(ion_Ca)), 1e-6);
        gates[p] = steady_state_gates(V_m, Ca_i);
    }

    HoldingPotential holding_potential(holding_file);
    double phi_electrode = system.BoundaryAverage(attribute::electrode, system.phi);
    holding_potential.SetShift(phi_electrode - holding_potential.FirstValue());

    // ========================================================================
    // Output points
    // ========================================================================
    // Far ends of the cells (smallest and largest x of the cell vertices)
    double x_pre_end = 0.0, x_post_end = 0.0;
    for (int e = 0; e < mesh.GetNE(); e++) {
        if (mesh.GetAttribute(e) != attribute::cells) continue;
        Array<int> vertices;
        mesh.GetElementVertices(e, vertices);
        for (int j = 0; j < vertices.Size(); j++) {
            double x = mesh.GetVertex(vertices[j])[0];
            x_pre_end = min(x_pre_end, x);
            x_post_end = max(x_post_end, x);
        }
    }
    const int num_points = 3;
    const char *point_names[num_points] = {"pre", "cleft", "post"};
    double point_x[num_points] = {x_pre_end + 5.0, 0.0, x_post_end - 5.0};
    DenseMatrix points(3, num_points);
    for (int k = 0; k < num_points; k++) {
        points(0, k) = point_x[k];
        points(1, k) = 0.5;   // Slightly off y = 0 and z = 0, which are element boundaries
        points(2, k) = 0.5;
    }
    Array<int> point_elements;
    Array<IntegrationPoint> point_ips;
    mesh.FindPoints(points, point_elements, point_ips);
    for (int k = 0; k < num_points; k++) {
        if (point_elements[k] < 0) {
            cerr << "Error: the point " << point_names[k] << " is not in the mesh" << endl;
            return 1;
        }
    }

    ofstream output(output_file);
    if (!output) {
        cerr << "Error: could not open " << output_file << endl;
        return 1;
    }
    output.precision(8);
    output << "t";
    for (int k = 0; k < num_points; k++) {
        output << ",phi_" << point_names[k];
        for (int i = 0; i < num_ions; i++) output << "," << ion_names[i] << "_" << point_names[k];
    }
    output << "\n";
    auto write_values = [&](double t) {
        output << t;
        for (int k = 0; k < num_points; k++) {
            output << "," << system.phi.GetValue(point_elements[k], point_ips[k]);
            for (int i = 0; i < num_ions; i++) output << "," << system.c(i).GetValue(point_elements[k], point_ips[k]);
        }
        output << "\n";
    };
    write_values(0.0);

    // ========================================================================
    // Time stepping
    // ========================================================================
    vector<MembraneFlux> flux(system.NumPatches());
    int num_steps = (int) round(t_end / dt);
    int num_ode_steps = (int) round(dt / dt_ode);
    auto start_time = chrono::steady_clock::now();
    for (int n = 1; n <= num_steps; n++) {
        double t = n * dt;
        holding_potential.SetTime(t);
        system.SetElectrodePotential(holding_potential);

        for (int p = 0; p < system.NumPatches(); p++) {
            double V_m = system.IntraAverage(p, system.phi) - system.ExtraAverage(p, system.phi);
            double Na_i = max(system.IntraAverage(p, system.c(ion_Na)), 1e-6);
            double Na_e = max(system.ExtraAverage(p, system.c(ion_Na)), 1e-6);
            double K_i = max(system.IntraAverage(p, system.c(ion_K)), 1e-6);
            double K_e = max(system.ExtraAverage(p, system.c(ion_K)), 1e-6);
            double Ca_i = max(system.IntraAverage(p, system.c(ion_Ca)), 1e-6);
            double Ca_e = max(system.ExtraAverage(p, system.c(ion_Ca)), 1e-6);
            double E_Na = nernst_potential(valence[ion_Na], Na_e, Na_i);
            double E_K = nernst_potential(valence[ion_K], K_e, K_i);
            double E_Ca = nernst_potential(valence[ion_Ca], Ca_e, Ca_i);

            GatingState &g = gates[p];
            for (int k = 0; k < num_ode_steps; k++) update_gates(g, V_m, Ca_i, dt_ode);
            double open_Na = pow(g.m, 3) * g.h * g.j;
            double open_CaL = g.d * g.f * (1.0 - g.f_Ca);
            double open_to = g.x * g.y;
            double open_K1 = K1_open_probability(V_m, K_i, K_e);

            flux[p].Na = (g_Na[p] / (valence[ion_Na] * faraday)) * open_Na * (V_m - E_Na);
            if (other_channels[p]) {
                flux[p].Ca = (g_CaL / (valence[ion_Ca] * faraday)) * open_CaL * (V_m - E_Ca);
                flux[p].K = (g_to / (valence[ion_K] * faraday)) * open_to * (V_m - E_K) +
                            (g_K1 / (valence[ion_K] * faraday)) * open_K1 * (V_m - E_K);
            }
        }

        system.Step(flux);
        write_values(t);

        double elapsed = chrono::duration<double>(chrono::steady_clock::now() - start_time).count();
        double remaining = elapsed / n * (num_steps - n);
        cout << "t = " << t << " ms, estimated remaining time: " << round(remaining / 60.0) << " min" << endl;
    }
    cout << "Output written to " << output_file << endl;
    return 0;
}
