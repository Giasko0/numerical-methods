function [Q, R] = qr_mgs(A)
% QR_MGS Fattorizzazione QR ridotta tramite Modified Gram-Schmidt (MGS).
%   [Q, R] = qr_mgs(A) calcola la decomposizione A = Q * R di una matrice A
%   di dimensioni m x n (con m >= n e colonne linearmente indipendenti), dove:
%     - Q (m x n) ha colonne ortonormali (Q' * Q = I_n)
%     - R (n x n) è triangolare superiore
%
%   Nota numerica: a differenza di CGS, MGS aggiorna immediatamente le colonne
%   successive sottraendo la componente lungo ciascun versore q_i appena
%   calcolato. Questo riduce drasticamente l'accumulo di errori di
%   arrotondamento e preserva molto meglio l'ortogonalità di Q.

% Estrazione delle dimensioni della matrice in ingresso
[m, n] = size(A);

% Verifica del vincolo dimensionale: la QR ridotta richiede m >= n
if m < n
    error('qr_mgs:DimensionError', 'La matrice A deve avere m >= n.');
end

% Pre-allocazione delle matrici di output per ottimizzare le prestazioni
Q = zeros(m, n);
R = zeros(n, n);

% Copia di lavoro di A: conterrà i vettori residui progressivamente
% ortogonalizzati rispetto ai versori q_1, ..., q_{i-1}
V = A;

% Iterazione principale: al passo i fissiamo il versore q_i e ripuliamo
% tutte le colonne successive dalla sua componente
for i = 1:n
    % L'elemento diagonale r_{ii} è la norma euclidea del residuo corrente v_i
    R(i, i) = norm(V(:, i));

    % Normalizzazione per ottenere l'i-esimo versore ortonormale q_i
    Q(:, i) = V(:, i) / R(i, i);

    % Aggiornamento immediato di tutte le colonne successive j = i+1, ..., n
    % (saltato all'ultima iterazione i = n, dove non restano colonne a destra)
    if i < n
        % Calcolo vettorizzato della i-esima riga di R (elementi r_{ij} per j > i):
        % proiettiamo le colonne residue V(:, i+1:n) sul versore q_i appena trovato
        R(i, i+1:n) = Q(:, i)' * V(:, i+1:n);

        % Sottrazione tramite prodotto esterno (rank-1 update):
        % rimuoviamo da ogni colonna residua la componente lungo q_i prima
        % di passare alle iterazioni successive
        V(:, i+1:n) = V(:, i+1:n) - Q(:, i) * R(i, i+1:n);
    end
end
end

[Q, R] = qr_mgs(A);
C = Q * R;
