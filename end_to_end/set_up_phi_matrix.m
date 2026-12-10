function A = set_up_phi_matrix(G, mesh)
%A = set_up_phi_matrix(G, mesh)
% Matrix of the Poisson equation for the potential, used to compute the
% potential from given concentrations.

% Load parameters
N = G.N;
Nx = G.Nx;
Ny = G.Ny;
eps_func = G.eps_func;

% Load grid point mesh
e_lsw = mesh.e_lsw;
e_lse = mesh.e_lse;
e_lnw = mesh.e_lnw;
e_lne = mesh.e_lne;
e_hsw = mesh.e_hsw;
e_hse = mesh.e_hse;
e_hnw = mesh.e_hnw;
e_hne = mesh.e_hne;

e_hw = mesh.e_hw;
e_he = mesh.e_he;
e_hs = mesh.e_hs;
e_hn = mesh.e_hn;
e_lw = mesh.e_lw;
e_le = mesh.e_le;
e_ls = mesh.e_ls;
e_ln = mesh.e_ln;
e_ne = mesh.e_ne;
e_sw = mesh.e_sw;
e_se = mesh.e_se;
e_nw = mesh.e_nw;

e_w = mesh.e_w;
e_e = mesh.e_e;
e_s = mesh.e_s;
e_n = mesh.e_n;
e_h = mesh.e_h;
e_l = mesh.e_l;

e = mesh.e;

vec = zeros(N, 1);
vec_kp = zeros(N, 1);
vec_km = zeros(N, 1);
vec_jp = zeros(N, 1);
vec_jm = zeros(N, 1);
vec_qp = zeros(N, 1);
vec_qm = zeros(N, 1);

%%%%%%% BOUNDARY %%%%%%%

index = [e_h, e_l, e_n, e_s, e_nw, e_sw, e_se, e_ne, e_ln, e_hn, e_ls, e_hs, ...
        e_hw, e_lw, e_he, e_le, e_lsw, e_lse, e_lnw, e_lne, e_hsw, e_hse, e_hnw, e_hne];
vec(index) = 1;

% Neumann east and west
index = e_e;
[x, y, z, xi, yi, zi] = x_y_z_from_idx(index, G);
dx = G.dx_values(xi);
dy = G.dy_values(yi);
dz = G.dz_values(zi);

vec(index) = -eps_func(x-dx/2, y, z, G)./dx;
vec_km(index-1) = eps_func(x-dx/2, y, z, G)./dx;

if isfield(G, 'V_hold_data')
    index = mesh.e_w_not_hold;
    [x, y, z, xi, yi, zi] = x_y_z_from_idx(index, G);
    dx = G.dx_values(xi);
    dy = G.dy_values(yi);
    dz = G.dz_values(zi);

    vec(index) = -eps_func(x+dx/2, y, z, G)./dx;
    vec_kp(index+1) = eps_func(x+dx/2, y, z, G)./dx;

    index = mesh.hold;
    vec(index) = 1;
else
    index = e_w;
    [x, y, z, xi, yi, zi] = x_y_z_from_idx(index, G);
    dx = G.dx_values(xi);
    dy = G.dy_values(yi);
    dz = G.dz_values(zi);

    vec(index) = -eps_func(x+dx/2, y, z, G)./dx;
    vec_kp(index+1) = eps_func(x+dx/2, y, z, G)./dx;
end

%%%%%%% INNER DOMAIN %%%%%%%
index = e;
[x, y, z, xi, yi, zi] = x_y_z_from_idx(index, G);
dx = G.dx_values(xi);
dy = G.dy_values(yi);
dz = G.dz_values(zi);
vec(index) = -(eps_func(x+dx/2, y, z, G)./(dx.*0.5.*(dx+G.dx_values(xi+1))) ...
    + eps_func(x-dx/2, y, z, G)./(dx.*0.5.*(dx+G.dx_values(xi-1))) ...
    + eps_func(x, y+dy/2, z, G)./(dy.*0.5.*(dy+G.dy_values(yi+1))) ...
    + eps_func(x, y-dy/2, z, G)./(dy.*0.5.*(dy+G.dy_values(yi-1))) ...
    + eps_func(x, y, z+dz/2, G)./(dz.*0.5.*(dz+G.dz_values(zi+1))) ...
    + eps_func(x, y, z-dz/2, G)./(dz.*0.5.*(dz+G.dz_values(zi-1))));
vec_kp(index+1) = eps_func(x+dx/2, y, z, G)./(dx.*0.5.*(dx+G.dx_values(xi+1)));
vec_km(index-1) = eps_func(x-dx/2, y, z, G)./(dx.*0.5.*(dx+G.dx_values(xi-1)));
vec_jp(index+Nx) = eps_func(x, y+dy/2, z, G)./(dy.*0.5.*(dy+G.dy_values(yi+1)));
vec_jm(index-Nx) = eps_func(x, y-dy/2, z, G)./(dy.*0.5.*(dy+G.dy_values(yi-1)));
vec_qp(index+Nx*Ny) = eps_func(x, y, z+dz/2, G)./(dz.*0.5.*(dz+G.dz_values(zi+1)));
vec_qm(index-Nx*Ny) = eps_func(x, y, z-dz/2, G)./(dz.*0.5.*(dz+G.dz_values(zi-1)));

%%%%%%% SET UP THE MATRIX %%%%%%%
A = spdiags(vec, 0, N, N);
A = A + spdiags(vec_kp, 1, N, N);
A = A + spdiags(vec_km, -1, N, N);
A = A + spdiags(vec_jp, Nx, N, N);
A = A + spdiags(vec_jm, -Nx, N, N);
A = A + spdiags(vec_qp, Nx*Ny, N, N);
A = A + spdiags(vec_qm, -Nx*Ny, N, N);

end

