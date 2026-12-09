Fs = 1000;            % Frequenza di campionamento                 
T = 1/Fs;             % Periodo
L = 1024;             % Lunghezza del segnale
t = (0:L-1)*T;        % Vettore tempo

S = 0.8 + 0.7*sin(2*pi*50*t) + sin(2*pi*120*t); % Generazione del segnale
X = S; %+ 2*randn(size(t));

plot(1000*t,X)
title("Segnale originale")
xlabel("t (millisecondi)")
ylabel("X(t)")
xlim([0 1024])
ylim([-10 10])

Y = my_fft(X);

plot(Fs/L*(0:L-1),abs(Y),"LineWidth",3)
title("Fast Fourier Transform")
xlabel("f (Hz)")
ylabel("|fft(X)|")