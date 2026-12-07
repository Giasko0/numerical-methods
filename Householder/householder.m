clear; clc;

rng(42);
% se m>n matrice rettangolare alta
m = 5;
n = 3;

% per numeri interi: A = randi([-10, 10], m, n);
A = randn(m, n);

% Q accumula il prodotto delle riflessioni ortogonali, R viene progressivamente triangolarizzata
Q = eye(m);
R = A;

%% ciclo per triangolarizzare tramite riflessioni di Householder
% min(m-1, n) permette di gestire sia matrici quadrate che rettangolari
% se vogliamo usare solo quadrate sostituire il for con for k = 1:n-1
for k = 1:min(m-1, n)

    % costruiamo il sottovettore colonna (dall'elemento diagonale fino all'ultima riga)
    v = R(k:end, k);

    % scelta del segno per evitare la cancellazione numerica
    % bisogna sommare v(1) e norm(v) con lo stesso segno per non sottrarre due numeri quasi uguali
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

        % scalare beta del riflettore P_k = I - beta * w * w'
        beta = 2 / (w' * w);

        % aggiorniamo R applicando la riflessione a sinistra sulla sottomatrice attiva B
        B = R(k:end, k:end);
        u = w' * B;
        R(k:end, k:end) = B - (beta * w) * u;

        % accumuliamo Q moltiplicando a destra sulle colonne attive: poiché A = Q*R e ad ogni passo moltiplichiamo a sinistra per P_k, abbiamo P_n*...*P_1*A = R
        % Essendo ogni P_k simmetrica (P_k' = P_k) e ortogonale (P_k^-1 = P_k), invertendo il prodotto si ottiene Q = P_1 * P_2 * ... * P_n
        Q(:, k:end) = Q(:, k:end) - (Q(:, k:end) * w) * (beta * w');

    end

    fprintf('\nPasso k = %d: R = \n', k);
    disp(R);
end

%% verifica finale dei risultati e confronto con lib ufficiale
fprintf('\nMatrice ortogonale Q:\n');
disp(Q);

fprintf('\nMatrice triangolare superiore R:\n');
disp(R);

% verifica della ricostruzione: ||A - Q*R|| deve essere vicino alla precisione di macchina
err_ricostruzione = norm(A - Q * R);

% verifica dell'ortogonalità di Q: Q'*Q deve coincidere con l'identità
err_ortogonalita = norm(Q' * Q - eye(m));

% confronto con qr() di MATLAB: usiamo abs() perché la fattorizzazione QR è unica a meno del segno delle righe di R (e colonne di Q) e MATLAB può scegliere segni opposti rispetto alla nostra convenzione
[~, R_matlab] = qr(A);
diff_matlab = norm(abs(R) - abs(R_matlab));

fprintf('\nErrore di ricostruzione ||A - Q*R||: %.2e\n', err_ricostruzione);
fprintf('Errore di ortogonalità ||Q''*Q - I||: %.2e\n', err_ortogonalita);
fprintf('Differenza rispetto a qr() di MATLAB: %.2e\n', diff_matlab);
