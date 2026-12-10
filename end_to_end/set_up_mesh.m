function [mesh, channels, G] = set_up_mesh(G, channels)
%[mesh, channels, G] = set_up_mesh(G, channels)
% Indices of the different types of mesh nodes

% Read geometry
Nx = G.Nx;
Ny = G.Ny;
Nz = G.Nz;
N = G.N;

% Set up indices for outer boundary
% Set up indices for outer boundary (corners)
mesh.e_lsw = 1;
mesh.e_lse = Nx;
mesh.e_lnw = (Ny-1)*Nx + 1;
mesh.e_lne = Nx*Ny;
mesh.e_hsw = (Nz-1)*Ny*Nx+1;
mesh.e_hse = (Nz-1)*Ny*Nx+Nx;
mesh.e_hnw = ((Nz-1)*Ny+Ny-1)*Nx + 1;
mesh.e_hne = Nx*Ny*Nz;

% Set up indices for outer boundary (lines)
mesh.e_lw = ((2:Ny-1)-1)*Nx + 1;
mesh.e_le = ((2:Ny-1)-1)*Nx + Nx;
mesh.e_ls = 2:Nx-1;
mesh.e_ln = (Ny-1)*Nx + (2:Nx-1);
mesh.e_hw = ((Nz-1)*Ny+(2:Ny-1)-1)*Nx + 1;
mesh.e_he = ((Nz-1)*Ny+(2:Ny-1)-1)*Nx + Nx;
mesh.e_hs = (Nz-1)*Ny*Nx+(2:Nx-1);
mesh.e_hn = ((Nz-1)*Ny+Ny-1)*Nx + (2:Nx-1);
mesh.e_sw = (1:Nz-2)*Ny*Nx+1;
mesh.e_se = (1:Nz-2)*Ny*Nx+Nx;
mesh.e_nw = ((1:Nz-2)*Ny+Ny-1)*Nx+1;
mesh.e_ne = ((1:Nz-2)*Ny+Ny-1)*Nx+Nx;

% Set up indices for outer boundary (sides)
[x, y] = meshgrid(2:Nx-1, 2:Ny-1);
mesh.e_l = sort(reshape(sub2ind([Nx,Ny,Nz], x, y, ones((Ny-2),(Nx-2))), (Nx-2)*(Ny-2), 1))';
mesh.e_h = sort(reshape(sub2ind([Nx,Ny,Nz], x, y, Nz*ones((Ny-2),(Nx-2))), (Nx-2)*(Ny-2), 1))';
[x, z] = meshgrid(2:Nx-1, 2:Nz-1);
mesh.e_s = sort(reshape(sub2ind([Nx,Ny,Nz], x, ones((Nz-2), (Nx-2)), z), (Nx-2)*(Nz-2), 1))';
mesh.e_n = sort(reshape(sub2ind([Nx,Ny,Nz], x, Ny*ones((Nz-2), (Nx-2)), z), (Nx-2)*(Nz-2), 1))';
[y, z] = meshgrid(2:Ny-1, 2:Nz-1);
mesh.e_w = sort(reshape(sub2ind([Nx,Ny,Nz], ones((Nz-2), (Ny-2)), y, z), (Ny-2)*(Nz-2), 1))';
mesh.e_e =  sort(reshape(sub2ind([Nx,Ny,Nz], Nx*ones((Nz-2), (Ny-2)), y, z), (Ny-2)*(Nz-2), 1))';

% Set up channel indices
% Channel indices
[x, y, z] = x_y_z_from_idx(1:G.N, G);
for i=1:length(channels)
    if strcmp(channels{i}.coordinate, 'x') && strcmp(channels{i}.direction, 'ei')
        channels{i}.m_e = find((x > channels{i}.channel_start_x-G.dx_min/2-G.dx_min/2).*(x < channels{i}.channel_start_x-G.dx_min/2+G.dx_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
        channels{i}.m_i = find((x > channels{i}.channel_start_x+G.Lm+G.dx_min/2-G.dx_min/4).*(x < channels{i}.channel_start_x+G.Lm+G.dx_min/2+G.dx_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
    elseif strcmp(channels{i}.coordinate, 'x') && strcmp(channels{i}.direction, 'ie')
        channels{i}.m_i = find((x > channels{i}.channel_start_x-G.dx_min/2-G.dx_min/2).*(x < channels{i}.channel_start_x-G.dx_min/2+G.dx_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
        channels{i}.m_e = find((x > channels{i}.channel_start_x+G.Lm+G.dx_min/2-G.dx_min/4).*(x < channels{i}.channel_start_x+G.Lm+G.dx_min/2+G.dx_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
    elseif strcmp(channels{i}.coordinate, 'y') && strcmp(channels{i}.direction, 'ei')
        channels{i}.m_e = find((y > channels{i}.channel_start_y-G.dy_min/2-G.dy_min/2).*(y < channels{i}.channel_start_y-G.dy_min/2+G.dy_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx));
        channels{i}.m_i = find((y > channels{i}.channel_start_y+G.Lm+G.dy_min/2-G.dy_min/4).*(y < channels{i}.channel_start_y+G.Lm+G.dy_min/2+G.dy_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx));
    elseif strcmp(channels{i}.coordinate, 'y') && strcmp(channels{i}.direction, 'ie')
        channels{i}.m_i = find((y > channels{i}.channel_start_y-G.dy_min/2-G.dy_min/2).*(y < channels{i}.channel_start_y-G.dy_min/2+G.dy_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx));
        channels{i}.m_e = find((y > channels{i}.channel_start_y+G.Lm+G.dy_min/2-G.dy_min/4).*(y < channels{i}.channel_start_y+G.Lm+G.dy_min/2+G.dy_min/4).*...
            (z >= channels{i}.channel_start_z).*(z <= channels{i}.channel_start_z+channels{i}.lz).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx));
    elseif strcmp(channels{i}.coordinate, 'z') && strcmp(channels{i}.direction, 'ei')
        channels{i}.m_e = find((z > channels{i}.channel_start_z-G.dz_min/2-G.dz_min/2).*(z < channels{i}.channel_start_z-G.dz_min/2+G.dz_min/4).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
        channels{i}.m_i = find((z > channels{i}.channel_start_z+G.Lm+G.dz_min/2-G.dz_min/4).*(z < channels{i}.channel_start_z+G.Lm+G.dz_min/2+G.dz_min/4).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
    elseif strcmp(channels{i}.coordinate, 'z') && strcmp(channels{i}.direction, 'ie')
        channels{i}.m_i = find((z > channels{i}.channel_start_z-G.dz_min/2-G.dz_min/2).*(z < channels{i}.channel_start_z-G.dz_min/2+G.dz_min/4).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
        channels{i}.m_e = find((z > channels{i}.channel_start_z+G.Lm+G.dz_min/2-G.dz_min/4).*(z < channels{i}.channel_start_z+G.Lm+G.dz_min/2+G.dz_min/4).*...
            (x >= channels{i}.channel_start_x).*(x <= channels{i}.channel_start_x+channels{i}.lx).*...
            (y >= channels{i}.channel_start_y).*(y <= channels{i}.channel_start_y+channels{i}.ly));
    end

    % State variables
    channels{i}.states = zeros(length(channels{i}.m_i), channels{i}.num_states);
    for j = 1:channels{i}.num_states
        channels{i}.states(:,j) = channels{i}.init_states(j);
    end

end

if isfield(G, 'gj')
    for i=1:length(G.gj)
        G.gj{i}.c1 = find((x > G.gj{i}.channel_start_x-G.dx_min/2-G.dx_min/2).*(x < G.gj{i}.channel_start_x-G.dx_min/2+G.dx_min/4).*...
            (z >= G.gj{i}.channel_start_z).*(z <= G.gj{i}.channel_start_z+G.gj{i}.lz).*...
            (y >= G.gj{i}.channel_start_y).*(y <= G.gj{i}.channel_start_y+G.gj{i}.ly));
        G.gj{i}.c2 = find((x > G.gj{i}.channel_start_x+G.gj{i}.lx+G.dx_min/2-G.dx_min/4).*(x < G.gj{i}.channel_start_x+G.gj{i}.lx+G.dx_min/2+G.dx_min/4).*...
            (z >= G.gj{i}.channel_start_z).*(z <= G.gj{i}.channel_start_z+G.gj{i}.lz).*...
            (y >= G.gj{i}.channel_start_y).*(y <= G.gj{i}.channel_start_y+G.gj{i}.ly));
    end
end

% Set up indices for holding potential: the nodes on the left boundary
% within about 5 um of the centre in y and z. With 100 clusters these are
% the nodes with y and z within 5 um of the centre. With 16 clusters the
% patch goes from row 3 to row 8 of a 10 x 10 grid of clusters of the same
% size, and set_up_dy and set_up_dz put cell edges there.
if G.num_clusters == 16
    ly = channels{end}.ly;
    DY = (G.Liy-2*G.Lm-10*ly)/11;
    lz = channels{end}.lz;
    DZ = (G.Liz-2*G.Lm-10*lz)/11;
    y_lo = G.Ley + 2*G.Lm + 3*DY + 2*ly;
    y_hi = G.Ley + 2*G.Lm + 8*DY + 8*ly;
    z_lo = G.Lez + 2*G.Lm + 3*DZ + 2*lz;
    z_hi = G.Lez + 2*G.Lm + 8*DZ + 8*lz;
    mesh.hold  = find((x < G.dx_min).*(z > z_lo).*(z < z_hi).*(y > y_lo).*(y < y_hi));
else
    mesh.hold  = find((x < G.dx_min).*(z >= G.Lz/2-5e3).*(z <= G.Lz/2+5e3).*...
        (y >= G.Ly/2-5e3).*(y <= G.Ly/2+5e3));
end
all = zeros(G.N,1);
all(mesh.e_w) = 1;
all(mesh.hold) = 0;
mesh.e_w_not_hold = find(all);

% Set up indices for the remaining extracellular cells
indices = ones(1, N);
indices([mesh.e_lsw, mesh.e_lse, mesh.e_lnw, mesh.e_lne, mesh.e_hsw, mesh.e_hse, ...
            mesh.e_hnw, mesh.e_hne, mesh.e_hw, mesh.e_he, mesh.e_hs, mesh.e_hn, ...
            mesh.e_lw, mesh.e_le, mesh.e_ls, mesh.e_ln, mesh.e_ne, mesh.e_sw, ...
            mesh.e_se, mesh.e_nw, mesh.e_w, mesh.e_e, mesh.e_s, mesh.e_n, mesh.e_h, ...
            mesh.e_l]) = 0;
indices(mesh.hold) = 0;
mesh.e = round(find(indices));

% Quarter domain (see model_parameters):
% mesh.ghost  - ghost cells (y index Ny or z index Nz)
% mesh.mirror - the cells they mirror (y index Ny-2 or z index Nz-2)
% mesh.weight - number of times each cell occurs in the full domain
[~, ~, ~, x_idx, y_idx, z_idx] = x_y_z_from_idx((1:G.N)', G);

mesh.ghost = find((y_idx == G.Ny) | (z_idx == G.Nz));
y_m = y_idx(mesh.ghost);
z_m = z_idx(mesh.ghost);
y_m(y_m == G.Ny) = G.Ny-2;
z_m(z_m == G.Nz) = G.Nz-2;
mesh.mirror = ((z_m-1)*G.Ny + y_m-1)*G.Nx + x_idx(mesh.ghost);

wy = 2*ones(G.Ny, 1);
wy(G.Ny-1) = 1;
wy(G.Ny) = 0;
wz = 2*ones(G.Nz, 1);
wz(G.Nz-1) = 1;
wz(G.Nz) = 0;
mesh.weight = wy(y_idx).*wz(z_idx);

end
