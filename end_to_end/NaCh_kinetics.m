function ds = NaCh_kinetics(states, V_m, c, G)
%ds = NaCh_kinetics(states, V_m, c, G)
% Right-hand side of the gating equations of the Na channels (m, h, j),
% from Grandi et al. (2010).

mss = (1 + 0.00184221158117*exp(-0.110741971207*V_m)).^(-2);
taum = 0.1292*exp(-(2.94658944659 + 0.0643500643501.*V_m).^2) +...
    0.06487*exp(-(-0.0943466353678 + 0.0195618153365*V_m).^2);
ah = ((V_m >= -40)*(0) + ~(V_m >=...
    -40).*(4.43126792958e-07*exp(-0.147058823529*V_m)));
bh = ((V_m >= -40).*(0.77./(0.13 +...
    0.0497581410839*exp(-0.0900900900901*V_m))) + ~(V_m >=...
    -40).*(310000.0*exp(0.3485*V_m) + 2.7*exp(0.079*V_m)));
tauh = 1.0./(ah + bh);
hss = (1 + 15212.5932857.*exp(0.134589502019*V_m)).^(-2);
aj = ((V_m >= -40)*(0) + ~(V_m >= -40).*((37.78 +...
    V_m).*(-25428.0*exp(0.2444*V_m) - 6.948e-06*exp(-0.04391*V_m))./(1 +...
    50262745826.0*exp(0.311*V_m))));
bj = ((V_m >= -40).*(0.6*exp(0.057*V_m)./(1 + 0.0407622039784*exp(-0.1*V_m)))...
    + ~(V_m >= -40).*(0.02424*exp(-0.01052*V_m)./(1 +...
    0.0039608683399*exp(-0.1378*V_m))));
tauj = 1.0./(aj + bj);
jss = (1 + 15212.5932857*exp(0.134589502019*V_m)).^(-2);

ds = zeros(size(states));

% Load states
m = states(:,1);
h = states(:,2);
j = states(:,3);

% Temporal derivatives
ds(:,1) = (-m + mss)./taum;   % m
ds(:,2) = (-h + hss)./tauh;   % h
ds(:,3) = (-j + jss)./tauj;   % j

end
