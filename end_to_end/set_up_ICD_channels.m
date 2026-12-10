function channels = set_up_ICD_channels(channels, G)
%channels = set_up_ICD_channels(channels, G)
% Channels in the intercalated disc (ID) membranes facing the cleft.

NC = length(channels);

% Size of the clusters and the distance between them. The clusters sit on
% an n x n grid (4 x 4 for 16 clusters, 10 x 10 for 100 clusters), with the
% same gap between the clusters and to the edge of the ID.
if G.num_clusters == 100
    n_grid = 10;
elseif G.num_clusters == 16
    n_grid = 4;
else
    error('num_clusters must be 16 or 100.')
end
grid = 1:n_grid;
N_ch = G.fNa*144500/2;
N_ch_per = N_ch/G.num_clusters;
ly = round(sqrt(N_ch_per))*10;
DY = (G.Liy-n_grid*ly-2*G.Lm)/(n_grid+1);

% Na channel clusters, first in the prejunctional and then in the
% postjunctional cell
membranes = {'ie', G.Lix; 'ei', G.Lix+G.Lm+G.L_cleft};
k = 1;
for n=1:2
    for i=grid
        for j=grid
            channels{NC+k}.g = 20;       % pS
            channels{NC+k}.lx = G.Lm;    % nm
            channels{NC+k}.ly = ly;      % nm
            channels{NC+k}.lz = ly;      % nm
            channels{NC+k}.coordinate = 'x';
            channels{NC+k}.direction = membranes{n,1};
            channels{NC+k}.A = channels{NC+k}.ly*channels{NC+k}.lz;
            channels{NC+k}.channel_start_x = membranes{n,2};
            channels{NC+k}.channel_start_y = G.Ley+2*G.Lm+i*(DY+ly)-ly;
            channels{NC+k}.channel_start_z = G.Lez+2*G.Lm+j*(DY+ly)-ly;
            channels{NC+k}.nc = N_ch_per;
            channels{NC+k}.flux = @ion_channel_flux;
            channels{NC+k}.ion = 1;
            channels{NC+k}.open = false;
            channels{NC+k}.num_states = 3;
            channels{NC+k}.init_states = [0; 0.67; 0.67];
            channels{NC+k}.rhs_states = @NaCh_kinetics;
            channels{NC+k}.open_func = @NaCh_open_probability;
            channels{NC+k}.grid = [i, j];
            k = k + 1;
        end
    end
end

% K1 channels at the same places as the Na clusters
if G.fK1 > 0
    NC_Na = length(channels);
    for k=NC+1:NC_Na
        K1 = rmfield(channels{k}, 'rhs_states');
        K1.g = 5;       % pS
        K1.nc = G.fK1*4400/G.num_clusters;
        K1.ion = 2;
        K1.open = true;
        K1.num_states = 0;
        K1.init_states = [];
        K1.open_func = @K1Ch_open_probability;
        channels{end+1} = K1;
    end
end

end
