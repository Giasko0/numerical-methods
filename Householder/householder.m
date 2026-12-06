clear; clc;

rng(42);
% se m>n matrice rettangolare alta
m = 5;
n = 3;

% per numeri interi: A = randi([-10, 10], m, n);)
A = randn(m, n);

% Q accumula il prodotto delle riflessioni ortogonali, R viene progressivamente triangolarizzata
Q = eye(m);
R = A;

%% ciclo per triangolarizzare tramite riflessioni di Householder
% min(m-1, n) permette di gestire sia matrici quadrate che rettangolari
% se vogliamo usare solo quadrate sostituire il for con for k = 1:n-1
for k = 1:min(m-1, n)

    % costruiamo il sottovettore colonna (dall'elemento diagonale fino all'ultima riga)
    x = R(k:end, k);

    % costruiamo il primo vettore della base canonica e1 = [1; 0; ...; 0]
    e1 = zeros(length(x), 1);
    e1(1) = 1;

    % scelta del segno per evitare la cancellazione numerica
    % bisogna sommare x(1) e norm(x) con lo stesso segno per non sottrarre due numeri quasi uguali
    % settiamo anche s a 1 se x(1) = 0 per evitare di moltiplicare per 0
    s = sign(x(1));
    if s == 0
        s = 1;
    end

    % Il vettore di Householder v definisce l'iperpiano ortogonale ad esso attraverso cui riflettiamo x per allinearlo a e1 (azzerando le componenti dalla seconda in poi)
    % https://youtu.be/rQXv7FKc7v4?si=d1NVdLlflbEZWcv4&t=94
    % norm(x) calcola la norma euclidea (norma 2)
    v = x + s * norm(x) * e1;

    % se v è nullo, il sottovettore x ha già tutti zeri sotto la diagonale, quindi saltiamo il passo per evitare una divisione per zero
    if norm(v) > 0

        % riflettore elementare ridotto H_sub di dimensione (m-k+1) x (m-k+1)
        H_sub = eye(length(x)) - (2 / (v' * v)) * (v * v');

        % costruiamo la matrice di riflessione H_k (m x m) inserendo H_sub nel blocco in basso a destra e lasciando l'identità in alto a sinistra
        % https://youtu.be/rQXv7FKc7v4?si=r2XWqoxLxnqNy83q&t=277
        H_k = eye(m);
        H_k(k:end, k:end) = H_sub;

        % aggiorniamo R applicando la riflessione a sinistra
        R = H_k * R;

        % accumuliamo Q moltiplicando a destra per H_k: poiché A = Q*R e ad ogni passo moltiplichiamo a sinistra per H_k, abbiamo H_n*...*H_1*A = R
        % Essendo ogni H_k simmetrica (H_k' = H_k) e ortogonale (H_k^-1 = H_k), invertendo il prodotto si ottiene Q = H_1 * H_2 * ... * H_n
        % https://youtu.be/n0zDgkbFyQk?si=3iGCsrGom2RXdnkV&t=27
        Q = Q * H_k;

    end

    fprintf('\nPasso k = %d: R = \n', k);
    disp(R);
end

%% verifica finale dei risultati e confronto con MATLAB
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
