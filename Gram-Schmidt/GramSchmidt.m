5function [Q, R] = qr_cgs(A)
% QR_CGS Fattorizzazione QR ridotta tramite Classical Gram-Schmidt (CGS).
%   [Q, R] = qr_cgs(A) calcola la decomposizione A = Q * R di una matrice A
%   di dimensioni m x n (con m >= n e colonne linearmente indipendenti), dove:
%     - Q (m x n) ha colonne ortonormali (Q' * Q = I_n)
%     - R (n x n) è triangolare superiore
%
%   Nota numerica: CGS proietta simultaneamente sul vettore originale A(:,j),
%   risultando numericamente instabile (perdita di ortogonalità in Q) su
%   matrici mal condizionate rispetto al Modified Gram-Schmidt (MGS).

% Estrazione delle dimensioni della matrice in ingresso
[m, n] = size(A);
if m < n
    error('qr_mgs:DimensionError', 'La matrice A deve avere m >= n.');
end

Q = zeros(m, n);
R = zeros(n, n);

% Iterazione principale sulle colonne di A
for j = 1:n
    % Inizializziamo il vettore candidato v con la j-esima colonna originale di A
    v = A(:, j);

    % Ortogonalizzazione rispetto ai versori già calcolati q_1, ..., q_{j-1}
    % (saltata alla prima iterazione j = 1, dove non ci sono vettori precedenti)
    if j > 1
        % Calcolo vettorizzato dei coefficienti di proiezione r_{ij} = q_i^T * a_j
        % per i = 1, ..., j-1. In CGS tutte le proiezioni sono calcolate
        % rispetto al vettore originale A(:, j) e non al vettore aggiornato.
        R(1:j-1, j) = Q(:, 1:j-1)' * A(:, j);

        % Sottrazione in blocco delle componenti lungo il sottospazio span(q_1, ..., q_{j-1}):
        % v = a_j - sum_{i=1}^{j-1} (q_i^T * a_j) * q_i
        v = v - Q(:, 1:j-1) * R(1:j-1, j);
    end

    % L'elemento diagonale r_{jj} è la norma euclidea del residuo ortogonale v
    R(j, j) = norm(v);

    % Normalizzazione: otteniamo il j-esimo versore ortonormale q_j = v / ||v||_2
    % (se le colonne fossero linearmente dipendenti, R(j,j) risulterebbe ~ 0)
    Q(:, j) = v / R(j, j);
end
end

[Q, R] = qr_mgs(A);
C = Q * R;
