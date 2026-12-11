function [Q, R] = qr_cgs(A)
[m, n] = size(A);
if m < n
    error('qr_cgs:DimensionError', 'La matrice A deve avere m >= n.');
end

Q = zeros(m, n);
R = zeros(n, n);

for j = 1:n
    v = A(:, j);
    for i = 1:j-1
        R(i, j) = Q(:, i)' * A(:, j);
        v = v - R(i, j) * Q(:, i);
    end
    R(j, j) = norm(v);
    Q(:, j) = v / R(j, j);
end
end