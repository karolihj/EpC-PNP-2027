function D = diffusion_coefficient(x, y, z, G, c_idx)
%D = diffusion_coefficient(x, y, z, G, c_idx)
% Diffusion coefficient of ion c_idx: zero in the membrane, and divided by
% kappa in the cleft.

D = G.D(c_idx)*ones(size(x));
D(find(in_membrane(x,y,z,G))) = 0;
D(find(in_cleft(x,y,z,G))) = G.D(c_idx)/G.kappa_cleft(c_idx);

end
