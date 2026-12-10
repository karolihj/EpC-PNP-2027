function nodes = measurement_nodes(G, channels)
%nodes = measurement_nodes(G, channels)
% Mesh nodes of the measurement points.
%
% Points (node indices):
%   pre:     in the prejunctional cell, at its far end (left boundary)
%   post:    in the postjunctional cell, at its far end (right boundary)
% Na channel cluster (node indices and equal weights, as for the sheets):
%   pre_ID:  the nodes in the cleft next to the prejunctional ID membrane,
%            at the Na channel cluster nearest the middle of the ID
%   post_ID: the same, next to the postjunctional ID membrane
% Sheets (node indices, and weights proportional to the area of each node
% in the full domain):
%   pre_ID_avg:  the layer of nodes in the cleft next to the prejunctional
%                ID membrane, over the area of the ID
%   cleft_avg:   the layer of nodes closest to the middle of the cleft
%   post_ID_avg: the layer of nodes next to the postjunctional ID membrane

Nx = G.Nx;
Ny = G.Ny;
Nz = G.Nz;

% Far ends of the cells, at the centre cell in y and z (index Ny-1 and
% Nz-1 in the quarter domain, see model_parameters)
nodes.pre = ((Nz-2)*Ny + Ny-2)*Nx + 1;
nodes.post = ((Nz-2)*Ny + Ny-2)*Nx + Nx;

% Na channel cluster nearest the middle of the ID, in the quarter domain
% (the grid has no centre cluster): row and column 5 of the 10 x 10 grid
% with 100 clusters, and 2 of the 4 x 4 grid with 16 clusters
if G.num_clusters == 100
    grid = [5, 5];
else
    grid = [2, 2];
end
for i=1:length(channels)
    ch = channels{i};
    if isfield(ch, 'grid') && ch.ion(1) == 1 && isequal(ch.grid, grid)
        cluster.idx = ch.m_e;
        cluster.w = ones(length(ch.m_e), 1)/length(ch.m_e);
        if strcmp(ch.direction, 'ie')
            nodes.pre_ID = cluster;
        else
            nodes.post_ID = cluster;
        end
    end
end

% Sheets
x = cumsum(G.dx_values) - G.dx_values/2;
y = cumsum(G.dy_values) - G.dy_values/2;
z = cumsum(G.dz_values) - G.dz_values/2;
y_idx = find((y >= G.Ley+G.Lm).*(y <= G.Ly-G.Ley-G.Lm));
z_idx = find((z >= G.Lez+G.Lm).*(z <= G.Lz-G.Lez-G.Lm));
[Y, Z] = ndgrid(y_idx, z_idx);

% Each cell of the quarter occurs twice in y and twice in z in the full
% domain, except the centre cell (once) and the ghost cell (not at all)
wy = 2*ones(Ny, 1);
wy(Ny-1) = 1;
wy(Ny) = 0;
wz = 2*ones(Nz, 1);
wz(Nz-1) = 1;
wz(Nz) = 0;
w = wy(Y(:)).*G.dy_values(Y(:)).*wz(Z(:)).*G.dz_values(Z(:));
w = w/sum(w);

x_pos = [G.Lix+G.Lm+G.dx_min/2, G.Lix+G.Lm+G.L_cleft/2, G.Lix+G.Lm+G.L_cleft-G.dx_min/2];
names = {'pre_ID_avg', 'cleft_avg', 'post_ID_avg'};
for k=1:3
    [~, x_idx] = min(abs(x - x_pos(k)));
    nodes.(names{k}).idx = x_idx + (Y(:)-1)*Nx + (Z(:)-1)*Nx*Ny;
    nodes.(names{k}).w = w;
end

end
