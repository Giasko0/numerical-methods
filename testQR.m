%% Suite di test per fattorizzazioni QR (CGS, MGS, Givens, Householder)
clear; clc; close all;

% Aggiunge al path le cartelle del repository
addpath('Gram-Schmidt', 'Givens', 'Householder');

% Elenco dei casi di test: {Nome, Matrice}
tests = {
    'Random 1000x1000',     randn(100);
    'Rettangolare 80x30',   randn(80, 30);
    'Hilbert n=10',         hilb(10);
    'Hilbert n=12',         hilb(12);
    'Kahan n=30',           gallery('kahan', 30);
    'Sparsa 500x500',  full(sprandn(500, 500, 0.03));
    'Hessenberg 1000x1000', triu(randn(100), -5)
    };

fprintf('%-20s | %-12s | %-13s | %-13s | %-10s\n', ...
    'Test Case', 'Metodo', '||A-QR||/||A||', '||Q''Q - I||', 'Tempo (ms)');
fprintf('%s\n', repmat('-', 1, 80));

for t = 1:size(tests, 1)
    nome = tests{t, 1};
    A = tests{t, 2};
    normA = norm(A, 'fro');

    % Nota: CGS/MGS restituiscono Q thin (m x n), Givens e Householder Q full (m x m)
    metodi = {
        'CGS',         @GramSchmidt;
        'MGS',         @GramSchmidtModified;
        'Givens',      @givens;
        'Householder', @householder
        };

    for k = 1:size(metodi, 1)
        m_nome = metodi{k, 1};
        fn = metodi{k, 2};

        tic;
        [Q, R] = fn(A);
        dt = toc * 1000;

        % Adattamento automatico per QR completa (m x m) vs QR ridotta (m x n)
        I_check = eye(size(Q, 2));

        err_rec  = norm(A - Q * R, 'fro') / normA;
        err_orth = norm(Q' * Q - I_check, 'fro');

        fprintf('%-20s | %-12s | %.2e      | %.2e      | %8.3f\n', ...
            nome, m_nome, err_rec, err_orth, dt);
    end
    fprintf('%s\n', repmat('-', 1, 80));
end

%% Grafico comparativo stabilità su Hilbert n = 2..13
ns = 2:13;
orth_cgs = zeros(size(ns));
orth_mgs = zeros(size(ns));
orth_giv = zeros(size(ns));
orth_hou = zeros(size(ns));

for idx = 1:length(ns)
    H = hilb(ns(idx));
    [Qc, ~] = GramSchmidt(H);
    [Qm, ~] = GramSchmidtModified(H);
    [Qg, ~] = givens(H);
    [Qh, ~] = householder(H);

    orth_cgs(idx) = norm(Qc' * Qc - eye(size(Qc, 2)), 'fro');
    orth_mgs(idx) = norm(Qm' * Qm - eye(size(Qm, 2)), 'fro');
    orth_giv(idx) = norm(Qg' * Qg - eye(size(Qg, 2)), 'fro');
    orth_hou(idx) = norm(Qh' * Qh - eye(size(Qh, 2)), 'fro');
end

figure;
semilogy(ns, orth_cgs, '-o', 'LineWidth', 1.5); hold on;
semilogy(ns, orth_mgs, '-s', 'LineWidth', 1.5);
semilogy(ns, orth_giv, '-^', 'LineWidth', 1.5);
semilogy(ns, orth_hou, '-d', 'LineWidth', 1.5);
grid on;
xlabel('Dimensione n della matrice di Hilbert');
ylabel('||Q^T Q - I||_F (scala logaritmica)');
title('Perdita di ortogonalità: CGS vs MGS vs Givens vs Householder');
legend('Classical Gram-Schmidt', 'Modified Gram-Schmidt', ...
    'Givens Rotations', 'Householder Reflections', 'Location', 'northwest');