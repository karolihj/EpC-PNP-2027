function [A, b] = apply_symmetry(A, b, G, mesh)
%[A, b] = apply_symmetry(A, b, G, mesh)
% Replace the equations for the ghost cells of the quarter domain by
% u(ghost) = u(mirror), for all concentrations and phi.

n = size(A, 1);
num_fields = round(n/G.N);

ghost = [];
mirror = [];
for k=1:num_fields
    ghost = [ghost; mesh.ghost + (k-1)*G.N];
    mirror = [mirror; mesh.mirror + (k-1)*G.N];
end

keep = ones(n, 1);
keep(ghost) = 0;
A = spdiags(keep, 0, n, n)*A;
A = A + sparse(ghost, ghost, 1, n, n) - sparse(ghost, mirror, 1, n, n);
b(ghost) = 0;

end
