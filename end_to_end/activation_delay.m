function tau = activation_delay(phi, G)
%tau = activation_delay(phi, G)
% Activation delay (ms): the time from when the intracellular potential at
% the far end of the prejunctional cell crosses -30 mV until the potential
% at the far end of the postjunctional cell crosses -30 mV (first upward
% crossings, linear interpolation between the saved time points). NaN if
% one of them does not cross -30 mV.

t = (0:size(phi,2)-1)*G.DT;
nodes = [G.nodes.pre, G.nodes.post];
t_cross = [NaN, NaN];

for i=1:2
    v = phi(nodes(i),:);
    n = find(v(1:end-1) < -30 & v(2:end) >= -30, 1);
    if ~isempty(n)
        t_cross(i) = t(n) + (-30 - v(n))*(t(n+1) - t(n))/(v(n+1) - v(n));
    end
end

tau = t_cross(2) - t_cross(1);

end
