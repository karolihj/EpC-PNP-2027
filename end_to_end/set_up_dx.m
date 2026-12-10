function [dx_values, Nx] = set_up_dx(G)
% [dx_values, Nx] = set_up_dx(G)
% Set up adaptive mesh

increase_factor = 2;
num_boundary_layer_dx = 3;

%% Extracellular space
dx_valuesE = G.dx_min*ones(min(num_boundary_layer_dx, round(G.L_cleft/(2*G.dx_min))), 1);

x = min(num_boundary_layer_dx, round(G.L_cleft/(2*G.dx_min)))*G.dx_min + G.dx_min/2;
current_dx = G.dx_min*increase_factor;
while x < G.L_cleft/2
    dx_valuesE = [dx_valuesE; current_dx];
    x = x + current_dx;
    current_dx = current_dx*increase_factor;
end

if 2*sum(dx_valuesE) - G.L_cleft == dx_valuesE(end)
    dx_valuesE = [dx_valuesE(1:end-1); flip(dx_valuesE)];
elseif 2*sum(dx_valuesE) - G.L_cleft > 0
    if G.L_cleft-sum([dx_valuesE(1:end-1); dx_valuesE(1:end-1)]) > 0
        dx_valuesE = [dx_valuesE(1:end-1); G.L_cleft-sum([dx_valuesE(1:end-1); dx_valuesE(1:end-1)]); flip(dx_valuesE(1:end-1))];
    else
        error('Not able to generate adaptive mesh. Please update the code.')
    end
elseif 2*sum(dx_valuesE) - G.L_cleft == 0
    dx_valuesE = [dx_valuesE; flip(dx_valuesE)];
elseif 2*sum(dx_valuesE) - G.L_cleft < 0
    dx_valuesE = [dx_valuesE; G.L_cleft-2*sum(dx_valuesE); flip(dx_valuesE)];
end

%% Membrane
dx_valuesM = G.Lm;

%% Intracellular close to membrane
dx_valuesIM = [G.dx_min*ones(num_boundary_layer_dx, 1); 2*G.dx_min; 4*G.dx_min; 8*G.dx_min];

%% Graded from there into the bulk (cells grow by G.x_grading, up to 5 um)
if G.x_grading > 1
    current_dx = 8*G.dx_min*G.x_grading;
    while current_dx <= 5e3
        dx_valuesIM = [dx_valuesIM; current_dx];
        current_dx = current_dx*G.x_grading;
    end
end
LIM = sum(dx_valuesIM);

%% Bulk intracellular
dx_valuesI = ((G.Lix-LIM-G.dx_min)/4)*ones(4,1);

%% Collect all
dx_values = [G.dx_min; dx_valuesI; flip(dx_valuesIM); dx_valuesM; ...
    dx_valuesE; dx_valuesM; dx_valuesIM; dx_valuesI; G.dx_min];
Nx = length(dx_values);

end
