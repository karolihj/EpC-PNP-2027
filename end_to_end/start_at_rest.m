function [G, channels] = start_at_rest(G, mesh, channels, C_start, phi_rest)
%[G, channels] = start_at_rest(G, mesh, channels, C_start, phi_rest)
% Start the simulation from the resting state (C_start, phi_rest):

% Steady-state gating states
channels = steady_state_gates(channels, phi_rest, C_start, G);

% Shift the holding potential trace (mean over the holding patch of the
% full domain, using the weights of the quarter domain)
w = mesh.weight(mesh.hold);
G.V_hold_shift = sum(w.*phi_rest(mesh.hold))/sum(w) - G.V_hold_data.ui(1);
G.V_hold_data.ui = G.V_hold_data.ui + G.V_hold_shift;

end
