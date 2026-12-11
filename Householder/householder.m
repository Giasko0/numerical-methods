function [Q, R] = householder(A)

[m, n] = size(A);

Q = eye(m);
R = A;

%% ciclo per triangolarizzare tramite riflessioni di Householder
% min(m-1, n) permette di gestire sia matrici quadrate che rettangolari
% se vogliamo usare solo quadrate sostituire il for con for k = 1:n-1
for k = 1:min(m-1, n)

    % costruiamo il sottovettore colonna (dall'elemento diagonale fino all'ultima riga)
    v = R(k:end, k);

    % scelta del segno per evitare la cancellazione numerica
    % settiamo anche theta a 1 se v(1) = 0 per evitare di moltiplicare per 0
    theta = sign(v(1));
    if theta == 0
        theta = 1;
    end

    % costruiamo il vettore w: riflettendo v rispetto all'iperpiano ortogonale a w, lo allineiamo al primo asse, azzerando le componenti dalla seconda in poi
    w = v;
    w(1) = w(1) + theta * norm(v);

    % se w è nullo, il sottovettore v ha già tutti zeri sotto la diagonale, quindi saltiamo il passo per evitare una divisione per zero
    if norm(w) > 0

        beta = 2 / (w' * w);

        % aggiorniamo R applicando la riflessione a sinistra sulla sottomatrice attiva B
        B = R(k:end, k:end);
        u = w' * B;
        R(k:end, k:end) = B - (beta * w) * u;

        % accumuliamo Q moltiplicando a destra sulle colonne attive
        Q(:, k:end) = Q(:, k:end) - (Q(:, k:end) * w) * (beta * w');

    end
end
end
