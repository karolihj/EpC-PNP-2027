function [dz_values, Nz] = set_up_dz(G, channels)
% [dz_values, Nz] = set_up_dz(G, channels)
% Set up adaptive mesh

%% Close to membrane (both sides), ordered from the membrane and outwards.
dz_valuesNM = [G.dz_min; G.Lm-G.dz_min];

%% Extracellular
dz_valuesE = [dz_valuesNM; G.Lez-2*G.Lm; G.Lm];

%% Membrane
dz_valuesM = G.Lm;

%% Intracellular
dz = channels{end}.lz; % width of the ID clusters
if G.num_clusters == 16
    % 4 x 4 clusters with equal gaps (set_up_ICD_channels). Each cluster is
    % split in two, and each gap in cells no wider than h, half the gap of
    % a 10 x 10 grid of clusters of this size. The centre gap has an odd
    % number of cells, so that the quarter domain keeps a centre cell, and
    % the second and fourth gaps have a cell edge at the edge of the
    % holding patch (set_up_mesh).
    DZ = (G.Liz-2*G.Lm-4*dz)/5;
    h = (G.Liz-2*G.Lm-10*dz)/22;
    a = 3*(2*h) + 2*dz - (DZ+dz);   % holding patch edge in gap 2
    n = ceil(DZ/h);
    gap = (DZ/n)*ones(n,1);
    n1 = ceil(a/h);
    n2 = ceil((DZ-a)/h);
    gap2 = [(a/n1)*ones(n1,1); ((DZ-a)/n2)*ones(n2,1)];
    n = 2*ceil((DZ/h-1)/2) + 1;
    gap_c = (DZ/n)*ones(n,1);
    cl = (dz/2)*ones(2,1);
    dz_valuesI = [gap; cl; gap2; cl; gap_c; cl; flip(gap2); cl; gap];
else
    % 10 x 10 clusters, one cell for each cluster and each gap
    DZ = (G.Liz-2*G.Lm-10*dz)/11;
    dz_valuesI = [repmat([DZ; dz], 10, 1); DZ];
end

%% Collect all
dz_values = [flip(dz_valuesE); dz_valuesM; dz_valuesNM; dz_valuesI; ...
    flip(dz_valuesNM); dz_valuesM; dz_valuesE];
Nz = length(dz_values);

end
