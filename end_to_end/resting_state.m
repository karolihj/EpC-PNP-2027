function rest_file = resting_state(num_clusters, cleft_width, fNa, fK1)
%rest_file = resting_state(num_clusters, cleft_width, fNa, fK1)
% Compute the resting state and save it in rest_states/. Only the K1
% channels are open, with open probability 1, and diffusion is not reduced
% in the cleft.

rest_file = rest_state_filename(num_clusters, cleft_width, fNa, fK1);
if ~isfolder('rest_states')
    mkdir('rest_states')
end

if fK1 == 0
    [G, mesh, channels] = set_up_model(num_clusters, cleft_width, fNa, 0, 0, 6, 0.5, 0.001);
    G.K1_always_open = 1;

    [phi, C] = solve_system(G, mesh, channels);
    C_start = C(:,:,end);
    phi_rest = phi(:,end);
    save(rest_file, 'C_start', 'phi_rest', '-v7.3')

else
    [G, mesh, channels] = set_up_model(num_clusters, cleft_width, fNa, fK1, 0, 3, 0.3, 0.001);
    G.K1_always_open = 1;

    % Start from the resting state without K1 channels at the ID
    base_file = rest_state_filename(num_clusters, cleft_width, fNa, 0);
    if ~isfile(base_file)
        resting_state(num_clusters, cleft_width, fNa, 0);
    end
    base = load(base_file, 'C_start');
    G.C_init = base.C_start;

    % Run until the resting state has converged
    tol = 0.1;      % mV
    T_max = 150;    % ms
    t_rest = 0;
    while true
        [phi, C] = solve_system(G, mesh, channels);
        t_rest = t_rest + G.Tstop;
        G.C_init = C(:,:,end);

        [res, res_info] = rest_residual(G, channels, phi(:,end), C(:,:,end));
        fprintf('Rest t = %g ms: max |V_m - E_K| = %.3g mV, max cleft dmu = %.3g mV\n', ...
            t_rest, res_info.VmEK_max, max(res_info.dmu_cleft));
        if res < tol
            break
        elseif t_rest >= T_max
            warning('Resting state not converged after %g ms (residual %.3g mV).', t_rest, res)
            break
        end
    end

    rest_info.t_rest = t_rest;
    rest_info.res = res;
    rest_info.res_info = res_info;

    C_start = C(:,:,end);
    phi_rest = phi(:,end);
    save(rest_file, 'C_start', 'phi_rest', 'rest_info', '-v7.3')
end

end

function filename = rest_state_filename(num_clusters, cleft_width, fNa, fK1)
    filename = sprintf('rest_states/%dclusters_cleft_%gnm_fNa_%g', num_clusters, cleft_width, fNa);
    if fK1 > 0
        filename = sprintf('%s_fK1_%g', filename, fK1);
    end
    filename = [filename, '.mat'];
end

function [res, info] = rest_residual(G, channels, U, c)
%[res, info] = rest_residual(G, channels, U, c)
% Measure how far a resting state is from equilibrium (mV).

    kT = G.kB*G.T/G.e; % mV
    
    % V_m - E_K at the open K1 channels
    dV = [];
    for i=1:length(channels)
        ch = channels{i};
        if ch.ion(1) == 2 && ch.num_states == 0 && ~isempty(ch.m_i) && ch.open
            V = U(ch.m_i) - U(ch.m_e);
            E = kT*log(c(ch.m_e,2)./c(ch.m_i,2));
            dV = [dV; V - E];
        end
    end
    info.VmEK_max = max(abs(dV));
    
    % Electrochemical potentials at the cleft mid-plane (inside the disc area)
    [~, y, z, xi] = x_y_z_from_idx(1:G.N, G);
    x_mid = G.Lix + G.Lm + G.L_cleft/2;
    [~, i_mid] = min(abs(cumsum(G.dx_values) - G.dx_values/2 - x_mid));
    sel = find(xi(:) == i_mid & y > G.Ley+G.Lm & y < G.Ley+G.Lm+G.Liy & ...
        z > G.Lez+G.Lm & z < G.Lez+G.Lm+G.Liz);
    info.dmu_cleft = zeros(1, G.num_c);
    for k=1:G.num_c
        info.dmu_cleft(k) = max(abs((kT/G.z(k))*log(c(sel,k)/G.c0e(k)) + U(sel)));
    end
    
    res = max([info.VmEK_max, info.dmu_cleft]);

end
