function [dy_values, Ny] = set_up_dy(G, channels)
% [dy_values, Ny] = set_up_dy(G, channels)
% Set up adaptive mesh

%% Close to membrane (both sides), ordered from the membrane and outwards.
dy_valuesNM = [G.dy_min; G.Lm-G.dy_min];

%% Extracellular
dy_valuesE = [dy_valuesNM; G.Ley-2*G.Lm; G.Lm];

%% Membrane
dy_valuesM = G.Lm;

%% Intracellular
dy = channels{end}.ly; % width of the ID clusters
if G.num_clusters == 16
    % 4 x 4 clusters with equal gaps (set_up_ICD_channels). Each cluster is
    % split in two, and each gap in cells no wider than h, half the gap of
    % a 10 x 10 grid of clusters of this size. The centre gap has an odd
    % number of cells, so that the quarter domain keeps a centre cell, and
    % the second and fourth gaps have a cell edge at the edge of the
    % holding patch (set_up_mesh).
    DY = (G.Liy-2*G.Lm-4*dy)/5;
    h = (G.Liy-2*G.Lm-10*dy)/22;
    a = 3*(2*h) + 2*dy - (DY+dy);   % holding patch edge in gap 2
    n = ceil(DY/h);
    gap = (DY/n)*ones(n,1);
    n1 = ceil(a/h);
    n2 = ceil((DY-a)/h);
    gap2 = [(a/n1)*ones(n1,1); ((DY-a)/n2)*ones(n2,1)];
    n = 2*ceil((DY/h-1)/2) + 1;
    gap_c = (DY/n)*ones(n,1);
    cl = (dy/2)*ones(2,1);
    dy_valuesI = [gap; cl; gap2; cl; gap_c; cl; flip(gap2); cl; gap];
else
    % 10 x 10 clusters, one cell for each cluster and each gap
    DY = (G.Liy-2*G.Lm-10*dy)/11;
    dy_valuesI = [repmat([DY; dy], 10, 1); DY];
end

%% Collect all
dy_values = [flip(dy_valuesE); dy_valuesM; dy_valuesNM; dy_valuesI; ...
    flip(dy_valuesNM); dy_valuesM; dy_valuesE];
Ny = length(dy_values);

end
