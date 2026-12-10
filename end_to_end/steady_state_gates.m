function channels = steady_state_gates(channels, U, c, G)
%channels = steady_state_gates(channels, U, c, G)
% Set the gating states of all gated channels to steady state for the
% local transmembrane potential U(m_i)-U(m_e) and intracellular
% concentrations c(m_i,:).
% Each state equation in NaCh_kinetics, CaCh_kinetics and toCh_kinetics
% is of the form ds_k/dt = a_k + b_k*s_k, so the steady state is found
% from the right-hand side evaluated at s = 0 and s = 1:
% s_k = -a_k/b_k (e.g. m = mss, h = hss, j = jss for the Na channels).

for i=1:length(channels)
    if channels{i}.num_states > 0 && ~isempty(channels{i}.m_i)
        V_m = U(channels{i}.m_i) - U(channels{i}.m_e);
        ci = c(channels{i}.m_i,:);
        n = length(channels{i}.m_i);
        ns = channels{i}.num_states;
        a = channels{i}.rhs_states(zeros(n, ns), V_m, ci, G);
        b = channels{i}.rhs_states(ones(n, ns), V_m, ci, G) - a;
        states = -a./b;
        res = channels{i}.rhs_states(states, V_m, ci, G);
        if any(abs(res(:)) > 1e-8*max(abs(b(:))))
            error('Steady state not found for channel %d', i)
        end
        channels{i}.states = states;
    end
end

end
