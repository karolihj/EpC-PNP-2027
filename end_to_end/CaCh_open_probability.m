function o = CaCh_open_probability(states)
%o = CaCh_open_probability(states)
% Open probability for the CaL channels

% Load states
d = states(:,1,:);
f = states(:,2,:);
f_Ca = states(:,3,:);

% Compute probability
o = d.*f.*(1-f_Ca);

end
