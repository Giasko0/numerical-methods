function [Q, R] = givens_qr(A)
[n, m] = size(A);
Q = eye(n, 'like', A);
R = A;

for k = 1:min(n-1, m)
    for h = n:-1:k+1
        if R(h, k) ~= 0
            B = snecs([R(h-1, k); R(h, k)]);
            R(h-1:h, k:m) = B * R(h-1:h, k:m);
            R(h, k) = 0;
            Q(:, h-1:h) = Q(:, h-1:h) * B';
        end
    end
end
end

function G = snecs(x)
% snecs Rotazione piana di Givens per vettori colonna 2x1.
% G = snecs(x) restituisce una matrice unitaria 2x2 G
% tale che la seconda componente di G*x sia nulla.

if x(2) ~= 0
    r = norm(x);
    G = [x'; -x(2), x(1)] / r;
else
    G = eye(2, 'like', x);
end
end

% Esempio
[Q, R] = givens_qr(A);
C = Q * R;