% Laborório 2
% Exp 1

clear
clc
close all

% FT do sistema dado
s = tf('s');
g1 = 10 / ((s+1)*(s+5));
g2 = 20 / (s+2);
g3 = 16 / ((s+8)*(s+20));
g4 = 10 / (s+10);

% Matriz G(s)
G = [g1 g2;
    g3 g4];

% Matriz Identidade
I = eye(2);

% Operações para validar estabilidade de Nyquist
somaIG = G + I;
detIG = (somaIG(1,1) * somaIG(2,2)) - (somaIG(1,2) * somaIG(2,1));
polosIG = detIG - 1;

polos = pole(polosIG);
disp("Polos do sistema:");
disp(polos);

% Plot Diagramde Nyquist
figure(1);
nyquist(polosIG);
xlabel("Eixo Real");
ylabel("Eixo Imaginário");
title('Diagrama de Nyquist de det(I + G(s))');
grid on;

polos_mf = pole(minreal(1/polosIG));

% Verificação de estabilidade
if all(real(polos_mf) < 0)
    disp('Sistema em malha fechada é ESTÁVEL');
else
    disp('Sistema em malha fechada é INSTÁVEL');
end

% Polos em malha fechada
figure(2);
pzmap(minreal(1/polosIG));
title('Mapa de Polos e Zeros do Sistema em Malha Fechada');
grid on;

