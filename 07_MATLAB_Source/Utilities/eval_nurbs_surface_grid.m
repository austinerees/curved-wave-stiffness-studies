function [X, Y, Z] = eval_nurbs_surface_grid(nurbs, uVec, vVec)
%EVAL_NURBS_SURFACE_GRID Vectorized Cox-de Boor evaluation of IGES Type-128 NURBS patch.
Bu = bspline_basis_matrix(uVec, nurbs.S, nurbs.K1, nurbs.M1); % Nu x (K1+1)
Bv = bspline_basis_matrix(vVec, nurbs.T, nurbs.K2, nurbs.M2); % Nv x (K2+1)

W = nurbs.W;
denom = max(Bu * W * Bv', 1e-15);
X = (Bu * (W .* nurbs.Px) * Bv') ./ denom;
Y = (Bu * (W .* nurbs.Py) * Bv') ./ denom;
Z = (Bu * (W .* nurbs.Pz) * Bv') ./ denom;
end
