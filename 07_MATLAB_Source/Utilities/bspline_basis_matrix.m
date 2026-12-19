function B = bspline_basis_matrix(uVec, knots, K, M)
%BSPLINE_BASIS_MATRIX Exact Cox-de Boor B-spline basis evaluation at uVec.
uVec  = uVec(:);
knots = knots(:)';
Nu    = numel(uVec);
nSpans = numel(knots) - 1;
N = zeros(Nu, nSpans);
uMax = knots(end);

for j = 1:nSpans
    if knots(j) < knots(j+1)
        mask = (uVec >= knots(j)) & (uVec < knots(j+1));
        if abs(knots(j+1) - uMax) < 1e-14
            mask = mask | (abs(uVec - uMax) < 1e-14);
        end
        N(mask, j) = 1.0;
    end
end

for p = 1:M
    nCur = nSpans - p;
    Nnew = zeros(Nu, nCur);
    for j = 1:nCur
        d1 = knots(j + p) - knots(j);
        d2 = knots(j + p + 1) - knots(j + 1);
        if d1 > 0
            Nnew(:, j) = Nnew(:, j) + ((uVec - knots(j)) / d1) .* N(:, j);
        end
        if d2 > 0
            Nnew(:, j) = Nnew(:, j) + ((knots(j + p + 1) - uVec) / d2) .* N(:, j + 1);
        end
    end
    N = Nnew;
end

B = N(:, 1:(K + 1));
end
