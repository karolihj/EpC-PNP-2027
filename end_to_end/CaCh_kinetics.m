function ds = CaCh_kinetics(states, V_m, c, G)
%ds = CaCh_kinetics(states, V_m, c, G)
% Right-hand side of the gating equations of the L-type Ca channels
% (d, f, f_Ca), from Grandi et al. (2010).

Ca = c(:,3);

fss = 1.0./(1 + exp(35/9 + V_m/9)) + 0.6./(1 + exp(5/2 - V_m/20));
dss = 1.0./(1 + exp(-5/6 - V_m/6));
taud = (1 - exp(-5/6 - V_m/6)).*dss./(0.175 + 0.035*V_m);
tauf = 1.0./(0.02 + 0.0197*exp(-(0.48865 + 0.0337*V_m).^2));

ds = zeros(size(states));

% Load states
d = states(:,1);
f = states(:,2);
f_Ca = states(:,3);

% Temporal derivatives
ds(:,1) = (-d + dss)./taud;                           % d
ds(:,2) = (-f + fss)./tauf;                           % f
ds(:,3) = -0.0119*f_Ca + 1.7*(1 - f_Ca).*Ca;          % f_Ca

end
