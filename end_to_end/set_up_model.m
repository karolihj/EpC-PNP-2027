function [G, mesh, channels] = set_up_model(num_clusters, cleft_width, fNa, fK1, N_gj, Tstop, dt, dt_ode)
%[G, mesh, channels] = set_up_model(num_clusters, cleft_width, fNa, fK1, N_gj, Tstop, dt, dt_ode)
% Geometry, channels, parameters and mesh of the two-cell model.
% All lengths are in nm and times in ms.

% Geometry
G.Lix = 50e3;           % length of each cell
G.Ley = 1000;           % extracellular space on each side (y)
G.Liy = 18e3;           % cell width (y)
G.Lez = 1000;           % extracellular space on each side (z)
G.Liz = 18e3;           % cell width (z)
G.Lm = 5;               % membrane thickness
G.L_cleft = cleft_width;

G.num_clusters = num_clusters;
G.fNa = fNa/100;
G.fK1 = fK1/100;
G.N_gj = N_gj;

channels = set_up_lateral_channels(G);
channels = set_up_ICD_channels(channels, G);

G.dt_ode = dt_ode;
G = model_parameters(G, Tstop, dt, channels);
G.DT = dt;

if N_gj > 0
    G.gj = set_up_gap_junctions(G);
end
[mesh, channels, G] = set_up_mesh(G, channels);

end
