function o = NaCh_open_probability(states)
%o = NaCh_open_probability(states)
% Open probability of the Na channels

% Load states
m = states(:,1,:);
h = states(:,2,:);
j = states(:,3,:);

% Compute probability
o = m.^3.*h.*j;
end
