clc;
clear;
close all;

%% Modelo
Ap = [-3.488  1.169
      -0.597 -1.847];
Bp = [0.0655 4.3839
      0.0755 0.9098];
Cp = [1 0
      0 1];
Gp = ss(Ap, Bp, Cp, 0);

%% helpers
n = size(Ap,1);
if rank(ctrb(Ap,Bp)) == n
    disp('Gp Controlável');
else
    disp('Gp Não controlável')
end
if rank(obsv(Ap,Cp)) == n
    disp('Gp Observável');
else
    disp('Gp Não observável')
end

w = {1e-2, 1e3};

t = linspace(0, 5, 5000);

s = tf('s');

%% a)
figure(1);
sigma(Gp, w);
grid on;
grid minor;
title('Valores singulares do sistema');

%% b)
up = ones(length(t), 2);

figure(2);
lsimplot(Gp, up, t);
grid on;
grid minor;
title('Saídas do sistema para entradas degrau unitário');

%% c) 
num = {1 0; 0 1};
den = {[1 0] [1 0]; [1 0] [1 0]};
int = tf(num, den);
Gn = Gp*int;
[A, B, C, D] = dssdata(Gn);

%% helpers
I = eye(size(A));

n = size(A,1);
if rank(ctrb(A,B)) == n
    disp('Gn Controlável');
else
    disp('Gn Não controlável')
end
if rank(obsv(A,C)) == n
    disp('Gn Observável');
else
    disp('Gn Não observável')
end

disp('Gn: ')
size(Gn)

%% d) 
figure(3);
sigma(Gn, w);
grid on;
grid minor;
title('Valores singulares do sistema aumentado');

%% e)
u = ones(length(t), 2);

figure(4);
lsimplot(Gn, u, t);
grid on;
grid minor;
title('Saídas do sistema aumentado para entradas degrau unitário');

%% f)
H = [-4.7488  33.481
     0.88541 -0.70226
     0.90584    0
        0     0.8344];


Gkf = ss(A, H, C, 0); % malha objetivo

% Ajuste para cross-over a 1 rad/s
Gjw = evalfr(Gkf, 1j*1);
sigma_M = svd(evalfr(Gkf, 1j*1));

H = 1/sigma_M(1) * H;

Gkf = C*inv(s*I - A)*H;

figure(5);
sigma(Gkf, w); 
grid on;
grid minor;
title('Valores singulares da malha objetivo');

%% g)
rho = [1 1e-1 1e-3 1e-9];
Q = C'*C;
R = {}; K = {}; G = {}; K_s = {};

figure(6);
sigma(Gkf, w);
hold on;
for i = 1:length(rho)
    R{i} = rho(i)*eye(2);
    K{i} = are(A, (1/rho(i))*B*B', Q);
    G{i} = (1/rho(i))*B'*K{i};
    K_s{i} = G{i}*inv(s*I - A + B*G{i} + H*C)*H;
    sigma(Gn*K_s{i}, w)
end
grid on;
grid minor;
title('Malha Objetivo e Valores Singulares G(s)K(s)');
xlabel('Frequência');
ylabel('Valores Singulares');
legend('Malha objetivo', '\rho=1', '\rho=10^{-1}', '\rho=10^{-3}', '\rho=10^{-9}');

%% h)
figure(7);
legenda = ["Polos de Malha Aberta"];
polos_ma = eig(A);
h_polos = plot(real(polos_ma), imag(polos_ma), 'kx');
hold on;
for i = 1:length(rho)
    zeros_compensador = tzero(minreal(K_s{i}));

    if ~isempty(zeros_compensador)
        plot(real(zeros_compensador), imag(zeros_compensador), 'o');
        legenda(end+1) = "Zeros para \rho = " + string(rho(i));
    else
        disp("Não há zeros para \rho = " + string(rho(i)))
    end
end
grid on;
grid minor;
xlabel('Parte Real');
ylabel('Parte Imaginária');
title('Polos da Malha Aberta e Zeros do Compensador para cada \rho');
legend(legenda);

%% i) 
figure(8);
hold on;
legenda = [];

for i = 1:length(rho)
    A_ctrl = A - B*G{i};
    polos_mf = eig(A_ctrl);

    if ~isempty(polos_mf)
        plot(real(polos_mf), imag(polos_mf), 'x');
        legenda = [legenda, "\rho = " + string(rho(i))];
    else
        disp("Não há polos para \rho = " + string(rho(i)));
    end
end
grid on;
grid minor;
xlabel('Parte Real');
ylabel('Parte Imaginária');
title('Polos de Malha Fechada para cada \rho');
legend(legenda);

%% j)
figure(9);
sigma(Gn*K_s{4}*inv(eye(2) + Gn*K_s{4}), w);
grid on;
grid minor;
title('Valores singulares da Malha Fechada');

%% Extras
G_mf = ss(A - B*G{4}, B, C, 0);

figure(10)
subplot(2,2,1)
lsimplot(Gn, u, t);
subplot(2,2,2)
lsimplot(Gn*K_s{4}, u, t);
subplot(2,2,3)
lsimplot(G_mf, u, t);
subplot(2,2,4)
lsimplot(Gn*K_s{4}*inv(eye(2) + Gn*K_s{4}), u, t);