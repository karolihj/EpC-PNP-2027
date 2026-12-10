function [phi, C, channels] = solve_system(G, mesh, channels)
%[phi, C, channels] = solve_system(G, mesh, channels)
% Solve the PNP system from t = 0 to G.Tstop with the time step G.dt.
% The concentrations start from G.C_init if it is set, and from the uniform
% initial conditions otherwise. phi (mV) and C (mM) are returned every G.DT
% ms, and the gating states of each channel in channels{i}.states_t.

% Set up initial conditions
if isfield(G, 'C_init')
    c = G.C_init;
else
    [x, y, z] = x_y_z_from_idx(1:G.N, G);
    c = zeros(G.N, G.num_c);
    for i=1:G.num_c
        c(:, i) = G.initial_conditions(x, y, z, G, i);
    end
end

% Background charge, so that the uniform initial conditions are neutral
c0 = zeros(G.N, G.num_c);
[x, y, z] = x_y_z_from_idx(1:G.N, G);
for i=1:G.num_c
    c0(:, i) = G.initial_conditions(x, y, z, G, i);
end
for i=1:G.N
    G.rho0(i) = G.rho0(i)-G.F*sum(G.z.*c0(i,:));
end

% Set up matrices for saving the solution
G.num_save = round(G.Tstop/G.DT) + 1;
G.save_step = round(G.DT/G.dt);
phi = zeros(G.N, G.num_save);
C = zeros(G.N, G.num_c, G.num_save);
C(:,:,1) = c;
t = 0;

for i=1:length(channels)
    channels{i}.states_t = zeros(length(channels{i}.m_i), size(channels{i}.states, 2), G.num_save);
    channels{i}.states_t(:,:,1) = channels{i}.states;
end

% Initial potential
Bmat = set_up_phi_matrix(G, mesh);
b_rhs = G.rho0;
for i=1:G.num_c
    b_rhs = b_rhs + G.F*G.z(i)*c(:,i);
end
b_rhs = -b_rhs;
b_phi = zeros(G.N, 1);
b_phi(mesh.e) = b_rhs(mesh.e);
if isfield(G, 'V_hold_data')
    b_phi(mesh.hold) = G.V_hold_data.ui(1);
end
[Bmat, b_phi] = apply_symmetry(Bmat, b_phi, G, mesh);
U = Bmat\b_phi;
phi(:, 1) = U;

% Run simulation
fprintf('Starting simulation...\n')
t1 = tic;
for n = 1:G.Nt

    t = t + G.dt;
    c_prev = c;

    % Potential for the gates: extrapolated to the middle of the time step
    % from the two last steps (the potential at the start of the step gives
    % a first-order lag)
    if n == 1
        U_gate = U;
    else
        U_gate = 1.5*U - 0.5*U_old;
    end

    % Step 1: Update the gating states (forward Euler with the step G.dt_ode)
    for i=1:length(channels)
        if channels{i}.num_states > 0 && channels{i}.open
            for k=1:G.nt
                channels{i}.states = channels{i}.states + G.dt_ode*channels{i}.rhs_states(channels{i}.states, U_gate(channels{i}.m_i)-U_gate(channels{i}.m_e), c(channels{i}.m_i,:), G);
            end
        end
    end

    % Step 2: PNP
    % Channel fluxes
    bc = c_prev;

    A = set_up_matrix(G, mesh, c);
    for i=1:length(channels)

        if channels{i}.open
            if strcmp(channels{i}.coordinate, 'x')
                dx = G.dx_min;
            elseif strcmp(channels{i}.coordinate, 'y')
                dx = G.dy_min;
            else
                dx = G.dz_min;
            end
            for k=1:length(channels{i}.ion)

                ion = channels{i}.ion(k);
                if channels{i}.num_states > 0
                    ch_open = channels{i}.open_func(channels{i}.states);
                else
                    ch_open = channels{i}.open_func(G, U(channels{i}.m_i)-U(channels{i}.m_e), c(channels{i}.m_i,:), c(channels{i}.m_e,:));
                end
                [J_rhs, J_factor] = channels{i}.flux(c, G, channels{i}, k, ch_open);
                for j=1:length(channels{i}.m_e)
                    if ch_open(j) > 0
                        bc(channels{i}.m_e(j), ion) = bc(channels{i}.m_e(j), ion) + G.dt*J_rhs(j)/dx;
                        bc(channels{i}.m_i(j), ion) = bc(channels{i}.m_i(j), ion) - G.dt*J_rhs(j)/dx;

                        A((ion-1)*G.N+channels{i}.m_e(j), G.num_c*G.N+channels{i}.m_e(j)) = A((ion-1)*G.N+channels{i}.m_e(j), G.num_c*G.N+channels{i}.m_e(j)) + G.dt*J_factor(j)/dx;
                        A((ion-1)*G.N+channels{i}.m_e(j), G.num_c*G.N+channels{i}.m_i(j)) = A((ion-1)*G.N+channels{i}.m_e(j), G.num_c*G.N+channels{i}.m_i(j)) - G.dt*J_factor(j)/dx;
                        A((ion-1)*G.N+channels{i}.m_i(j), G.num_c*G.N+channels{i}.m_e(j)) = A((ion-1)*G.N+channels{i}.m_i(j), G.num_c*G.N+channels{i}.m_e(j)) - G.dt*J_factor(j)/dx;
                        A((ion-1)*G.N+channels{i}.m_i(j), G.num_c*G.N+channels{i}.m_i(j)) = A((ion-1)*G.N+channels{i}.m_i(j), G.num_c*G.N+channels{i}.m_i(j)) + G.dt*J_factor(j)/dx;

                        A((ion-1)*G.N+channels{i}.m_e(j), (ion-1)*G.N+channels{i}.m_e(j)) = A((ion-1)*G.N+channels{i}.m_e(j), (ion-1)*G.N+channels{i}.m_e(j)) + G.dt*(J_factor(j)*(G.kB*G.T/(G.z(ion)*G.e))./c(channels{i}.m_e(j), ion))/dx;
                        A((ion-1)*G.N+channels{i}.m_e(j), (ion-1)*G.N+channels{i}.m_i(j)) = A((ion-1)*G.N+channels{i}.m_e(j), (ion-1)*G.N+channels{i}.m_i(j)) - G.dt*(J_factor(j)*(G.kB*G.T/(G.z(ion)*G.e))./c(channels{i}.m_i(j), ion))/dx;
                        A((ion-1)*G.N+channels{i}.m_i(j), (ion-1)*G.N+channels{i}.m_e(j)) = A((ion-1)*G.N+channels{i}.m_i(j), (ion-1)*G.N+channels{i}.m_e(j)) - G.dt*(J_factor(j)*(G.kB*G.T/(G.z(ion)*G.e))./c(channels{i}.m_e(j), ion))/dx;
                        A((ion-1)*G.N+channels{i}.m_i(j), (ion-1)*G.N+channels{i}.m_i(j)) = A((ion-1)*G.N+channels{i}.m_i(j), (ion-1)*G.N+channels{i}.m_i(j)) + G.dt*(J_factor(j)*(G.kB*G.T/(G.z(ion)*G.e))./c(channels{i}.m_i(j), ion))/dx;

                    end
                end
            end
        end
    end

    % Gap junction fluxes
    if isfield(G, 'gj')
        dx = G.dx_min;
        for i=1:length(G.gj)
            for k=1:length(G.gj{i}.ion)
                J = G.gj{i}.flux(c, U, G, G.gj{i}, G.gj{i}.ion(k));
                for j=1:length(G.gj{i}.c1)
                    bc(G.gj{i}.c2(j), G.gj{i}.ion(k)) = bc(G.gj{i}.c2(j), G.gj{i}.ion(k)) + G.dt*J(j)/dx;
                    bc(G.gj{i}.c1(j), G.gj{i}.ion(k)) = bc(G.gj{i}.c1(j), G.gj{i}.ion(k)) - G.dt*J(j)/dx;
                end
            end
        end
    end

    % Right-hand side of the potential equation, with the holding potential
    bc_phi = zeros(G.N, 1);
    bc_phi(mesh.e) = -G.rho0(mesh.e);
    if isfield(G, 'V_hold_data')
        if t >= max(G.V_hold_data.t)
            bc_phi(mesh.hold) = G.V_hold_data.ui(end);
        else
            bc_phi(mesh.hold) = interp1(G.V_hold_data.t, G.V_hold_data.ui, t);
        end
    end
    bc_tot = [reshape(bc, G.num_c*G.N, 1); bc_phi];
    [A, bc_tot] = apply_symmetry(A, bc_tot, G, mesh);
    X = A\bc_tot;

    U_old = U;
    c = reshape(X(1:G.N*G.num_c), G.N, G.num_c);
    U = X(G.N*G.num_c+1:end);

    % Save the solution
    if rem(n, G.save_step) == 0
        phi(:, round(n/G.save_step)+1) = U;
        C(:, :, round(n/G.save_step)+1) = c;
        for i=1:length(channels)
            channels{i}.states_t(:,:,round(n/G.save_step)+1) = channels{i}.states;
        end
    end

    % Print the time and the estimated remaining simulation time
    fprintf('t = %.3g ms. ', t);
    t2 = toc(t1);
    t_rem = t2*(G.Nt-n);
    fprintf('EstRemSimTime: ');
    if t_rem > 86400*2
        fprintf('%.1f days \n', t_rem/86400);
    elseif t_rem > 3600
        fprintf('%.1f h \n', t_rem/3600);
    elseif t_rem > 60
        fprintf('%.1f min \n', t_rem/60);
    else
        fprintf('%.1f sec \n', t_rem);
    end
    t1 = tic;
end

end
