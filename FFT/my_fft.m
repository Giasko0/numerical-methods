function res = my_fft(x)
    N = length(x); % Lunghezza del segnale
    
    if N == 1 % Caso base
        res = x;
    else
        % Dividiamo il problema in due parti più piccole, separando indici
        % pari e dispari
        X_even = my_fft(x(1:2:end));
        X_odd = my_fft(x(2:2:end));

        w = exp(-2*pi*1i/N); % L'n-esima radice dell'unità
        J = (1:N/2)';
        wJ_Xodd = (w.^J).*X_odd(J);
        
        res = [X_even(J) + wJ_Xodd; X_even(J) - wJ_Xodd]; % Concateniamo X_even e X_odd per ottenere la soluzione completa
    end
end