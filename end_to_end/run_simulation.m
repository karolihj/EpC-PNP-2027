function run_simulation(num_clusters, cleft_width, fNa, kappa, opts)
%run_simulation(num_clusters, cleft_width, fNa, kappa)
%run_simulation(..., 'N_gj', N_gj, 'fK1', fK1, 'Tstop', Tstop)
%
% Simulate two cells placed end to end at an intercalated disc (ID). 
%
%   num_clusters: number of Na channel clusters in each ID (16 or 100)
%   cleft_width:  distance between the two ID membranes (nm)
%   fNa:          percentage of the Na channels of each cell in the ID
%   kappa:        factor by which diffusion is reduced in the cleft
%
% Options:
%   'N_gj':  number of 100 pS gap junction channels (default 0, no gap
%            junctions)
%   'fK1':   percentage of the K1 channels of each cell in the ID
%            (default 0)
%   'Tstop': simulated time (ms). The default is 1.75 ms, and
%            2.5*sqrt(100/N_gj) ms with gap junctions (25 ms with N_gj < 20
%            and a cleft of 30 nm or more).
%
% The resting state is computed first if rest_states/ has no resting state
% for the case. The solution is saved in results/.
%
% Example:
%   run_simulation(16, 15, 80, 3)

arguments
    num_clusters
    cleft_width
    fNa
    kappa
    opts.N_gj = 0
    opts.fK1 = 0
    opts.Tstop = NaN
end

N_gj = opts.N_gj;
fK1 = opts.fK1;
Tstop = opts.Tstop;
if isnan(Tstop) && N_gj > 0 && N_gj < 20 && cleft_width >= 30
    Tstop = 25;
elseif isnan(Tstop) && N_gj > 0
    Tstop = 2.5*sqrt(100/N_gj);
elseif isnan(Tstop)
    Tstop = 1.75;
end

dt = 0.01;          % ms
dt_ode = 0.0001;    % ms, time step of the gating equations

filename = sprintf('%dclusters_cleft_%gnm_fNa_%g_kappa_%g', ...
    num_clusters, cleft_width, fNa, kappa);
if fK1 > 0
    filename = sprintf('%s_fK1_%g', filename, fK1);
end
if N_gj > 0
    filename = sprintf('%s_Ngj_%g', filename, N_gj);
end

% Resting state
rest_file = sprintf('rest_states/%dclusters_cleft_%gnm_fNa_%g', num_clusters, cleft_width, fNa);
if fK1 > 0
    rest_file = sprintf('%s_fK1_%g', rest_file, fK1);
end
rest_file = [rest_file, '.mat'];
if ~isfile(rest_file)
    resting_state(num_clusters, cleft_width, fNa, fK1);
end
load(rest_file, 'C_start', 'phi_rest')

% Model
[G, mesh, channels] = set_up_model(num_clusters, cleft_width, fNa, fK1, N_gj, Tstop, dt, dt_ode);
for i=1:length(channels)
    channels{i}.open = true;
end
G.kappa_cleft = kappa*ones(G.num_c, 1);

load('holding_potential/grandi_ap.mat', 'V_hold_data')
G.V_hold_data = V_hold_data;
G.C_init = C_start;

% Start gating states and holding potential at the resting state
[G, channels] = start_at_rest(G, mesh, channels, C_start, phi_rest);

t1 = tic;
[phi, C, channels] = solve_system(G, mesh, channels);
cpu_time = toc(t1);

G.nodes = measurement_nodes(G, channels);
fprintf('Activation delay: %.3f ms\n', activation_delay(phi, G));

if ~isfolder('results')
    mkdir('results')
end
save(sprintf('results/%s.mat', filename), 'G', 'channels', 'phi', 'C', 'cpu_time', '-v7.3')

end
