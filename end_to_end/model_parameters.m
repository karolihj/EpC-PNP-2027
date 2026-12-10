function G = model_parameters(G, Tstop, dt, channels)
%G = model_parameters(G, Tstop, dt, channels)
% Physical constants, the time steps and the mesh.

G.Lx = 2*G.Lix + 2*G.Lm + G.L_cleft;
G.Ly = 2*G.Ley + 2*G.Lm + G.Liy;
G.Lz = 2*G.Lez + 2*G.Lm + G.Liz;

% Time steps (ms)
G.dt = dt;
G.Nt = round(Tstop/dt);
G.Tstop = Tstop;
G.nt = round(G.dt/G.dt_ode);

% Mesh (nm)
G.dx_min = 0.5; % Near membrane
G.dy_min = 0.5; % Near lateral membrane
G.dz_min = 0.5; % Near lateral membrane
G.x_grading = 4; % Cells grow by this factor from the ID into the bulk

[G.dx_values, G.Nx] = set_up_dx(G);
[G.dy_values, G.Ny] = set_up_dy(G, channels);
[G.dz_values, G.Nz] = set_up_dz(G, channels);

% Quarter of the domain, using the symmetry in y and z. The mesh is kept up
% to and including the centre cell, and one ghost cell is added outside it
% (see set_up_mesh and apply_symmetry). G.Ly and G.Lz are not changed.
G.Ny_full = G.Ny;
G.Nz_full = G.Nz;
G.Ny = (G.Ny_full+1)/2 + 1;
G.Nz = (G.Nz_full+1)/2 + 1;
G.dy_values = G.dy_values(1:G.Ny);
G.dz_values = G.dz_values(1:G.Nz);
G.N = G.Nx*G.Ny*G.Nz;

% Physical constants
G.num_c = 4; % Number of ions
G.rho0 = zeros(G.N, 1);

G.e = 1.60217663e-19;   % C
G.kB = 1.380649e-20;    % mJ/K
G.T = 310;              % K
G.F = 96485.3321;       % C/mol

G.eps_0 = 8854; % fF/m
G.eps_r = 80;
G.eps_m = 2;
G.eps = G.eps_r*G.eps_0;
G.eps_mem = G.eps_m*G.eps_0;
G.eps_func = @permittivity;

G.D = [1.33e6; 1.96e6; 0.71e6; 2.03e6]; % nm^2/ms
G.c0e = [140; 5.4; 1.8; 149];           % mM
G.c0i = [8; 120; 0.0001; 15];           % mM
G.z = [1, 1, 2, -1];
G.D_func = @diffusion_coefficient;
G.kappa_cleft = [1; 1; 1; 1];
G.initial_conditions = @initial_conditions;


end
