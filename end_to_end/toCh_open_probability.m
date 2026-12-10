function o = toCh_open_probability(states)
%o = toCh_open_probability(states)
% Open probability for the to channels

% Load states
x = states(:,1,:);
y = states(:,2,:);

% Compute probability
o = x.*y;

end
