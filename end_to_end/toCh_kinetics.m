function ds = toCh_kinetics(states, V_m, c, G)
%ds = toCh_kinetics(states, V_m, c, G)
% Right-hand side of the gating equations of the transient outward K
% channels (x, y), from Grandi et al. (2010).

xtoss = 1.0./(1 + exp(19/13 - V_m/13));
ytoss = 1.0./(1 + 49.4024491055*exp(V_m/5));
tauxtof = 0.5 + 8.5*exp(-(9/10 + V_m/50).^2);
tauytof = 7 + 85*exp(-(40 + V_m).^2/220);

ds = zeros(size(states));

% Load states
x = states(:,1);
y = states(:,2);

% Temporal derivatives
ds(:,1) = (-x + xtoss)./tauxtof;      % x
ds(:,2) = (-y + ytoss)./tauytof;      % y

end
