% Laborório 2
% Exp 2

clear
clc
close all

% FT do sistema dado
s = tf('s');
g1 = (10*(s+1)) / ((s+5)*(s+10));
g2 = (10*(s-1)) / ((s+5)*(s+10));
g3 = (10*(s+1)) / ((s+5)*(s-10));

polos_g1 = pole(g1);
disp("Polos do sistema G1:");
disp(polos_g1);

polos_g2 = pole(g2);
disp("Polos do sistema G2:");
disp(polos_g2);

polos_g3 = pole(g3);
disp("Polos do sistema G3:");
disp(polos_g3);

% Plot Mapa de Polos e Zero dos 3 sistemas
figure(1);
pzmap(minreal(g1));
title('Mapa de Polos e Zeros Sistema G1');
grid on;

figure(2);
pzmap(minreal(g2));
title('Mapa de Polos e Zeros Sistema G2');
grid on;

figure(3);
pzmap(minreal(g3));
title('Mapa de Polos e Zeros Sistema G3');
grid on;

% Plot Diagrama de Bode dos 3 sistemas
figure(4)
hold on
bode(g1, 'b', g2, 'r', g3, 'g');
legend('g1(s)', 'g2(s)', 'g3(s)');
title('Diagramas de Bode dos 3 sistemas');
grid on

% Resposta ao degrau
figure(5);
step(g1, 'b', g2, 'r');
legend('g1(s)', 'g2(s)');
title('Respostas ao Degrau de g1(s) e g2(s)');
xlabel('Tempo [s]');
ylabel('Amplitude');
grid on;
