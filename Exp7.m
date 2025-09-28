clear;
clc;
close all;

% Matriz A do sistema nominal
A = [1 0 0;
     0 3 1;
     2 0 6];

% Matriz B do sistema nominal
B = [1 0;
     0 1;
     1 1];

% Matriz C do sistema nominal (nível dos tanques 1 e 2)
C = [1 0 0;
     0 1 0];

D = zeros(2, 2);

% Criação do sistema no MATLAB
G = ss(A, B, C, D);

%% 7(a) Verificação da Controlabilidade
controlabilidade = ctrb(A, B);

fprintf('Posto da matriz de controlabilidade: %d\n', rank(controlabilidade));

Co = ctrb(A, B);
rank_Co = rank(Co);

if rank_Co == size(A, 1)
    disp('O sistema é controlável');
else
    disp('O sistema não é controlável');
end

%% 7(b) Verificação da Observabilidade
obs = obsv(A, C);
disp('Rank da matriz de observabilidade:')
disp(rank(obs))

%% 7(c) Estabilidade em malha fechada (Nyquist)

G_FT = tf(G);

% Matriz Identidade
I = eye(2);

% Operações para validar estabilidade de Nyquist
somaIG = G_FT + I;
detIG = (somaIG(1,1) * somaIG(2,2)) - (somaIG(1,2) * somaIG(2,1));
polosIG = detIG - 1;

polos = pole(polosIG);
disp("Polos do sistema:");
disp(polos);

% Diagramde de Nyquist
figure(1);
nyquist(polosIG);
xlabel("Eixo Real");
ylabel("Eixo Imaginário");
title('Diagrama de Nyquist de det(I + G(s))');
grid on;

% Mapa de polos
figure(2)
pzmap(polosIG)
title('Polos da Malha Fechada (LQR)')
grid on

%% 7(d) Adição de integradores para erro estacionário nulo
A_int = [zeros(2), zeros(2,3);
         B, A];

B_int = [eye(2); zeros(3,2)];

C_int = [zeros(2), C];

G_int = ss(A_int, B_int, C_int, D);

figure(3)
w_faixa = logspace (-4, 4, 1000);
hold on
sigma(G, w_faixa);
sigma(G_int, w_faixa);
grid on;
title("Gráfico Magnitude de Bode Planta Nominal e Planta Aumentada");
legend("Planta Nominal", "Planta Aumentada")
xlabel("Frequência")
ylabel("Magnitude")

%% 7(e) Determinando as barreiras de desempenho
% Acompanhamento do sinal de referência com erro não superior a 9% para ω ≤ 0,05 rad/s;
a_ref= 0.09;
w_ref = 0.06;
barreira_ref = 20*log10(1/a_ref - 1);
vetor_ref = barreira_ref*ones(1, 100);
vetor_ref(end) = -80;
vetor_w_ref = logspace(-2, log10(w_ref), 100);

% Rejeição de perturbações com erro não superior a 20% para ω ≤ 0,08 rad/s
a_pert = 0.20;
w_pert = 0.08;
barreira_pert = 20*log10(1/a_pert - 1);
vetor_pert = barreira_pert*ones(1, 100);
vetor_pert(end) = -80;
vetor_w_pert = logspace(-2, log10(w_pert), 100);

% Sensibilidade a variações na planta não superior a 40% para ω ≤ 0,15 rad/s
a_delta = 0.40;
w_delta = 0.15;
barreira_delta = 20*log10(1/a_delta - 1);
vetor_delta = barreira_delta*ones(1, 100);
vetor_delta(end) = -80;
vetor_w_delta = logspace(-2, log10(w_delta), 100);

% Rejeição do ruído de medida com erro não superior a 5% para ω ≥ 80 rad/s
a_ruido = 0.05;
w_ruido = 80;
barreira_ruido = 20*log10(a_ruido);
vetor_ruido = barreira_ruido*ones(1, 100);
vetor_ruido(1) = 100;
vetor_w_ruido = logspace(log10(w_ruido), 5, 100);

%% Plot todas as barreiras de desempenho juntas
figure(4)
semilogx(vetor_w_ref, vetor_ref);
hold on;
grid on;
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida")
title("Barreiras de desempenho");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

%% 7(f) - Barreira de robustez de estabilidade

% Variaveis auxiliares para encontrar a barreira de estabilidade
w_faixa = logspace(-4, 4, 1000);
zeta_faixa = linspace(0.01, 0.2, 10);
s = tf('s');
vetor_zeta = [];

% Barreiras de estabilidade
figure(5);
hold on;
grid on;
legendas = strings(length(zeta_faixa), 1);  % para armazenar os nomes da legenda
for k = 1:length(zeta_faixa)
    zeta = zeta_faixa(k);
    g = 6500/(s^2+1600*zeta*s + 6500);
    eM = g*I - I;
    hold on
    sigma(1/eM, w_faixa);
    legendas(k) = sprintf('\\zeta = %.2f', zeta);
end
title("Barreiras de Robustez para diferentes valores de \\zeta")
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")
legend(legendas, 'Location', 'best')

% Pelo gráfico da Figura 5, zeta = 0.01 é a barreira de estabilidade

zeta_estab = 0.01;
g = 6500/(s^2+1600*zeta_estab*s + 6500);
eM = g*I - I;

% Plot todas as barreiras juntas (desempenho + estabilidade)
figure(6)
sigma(G_int, w_faixa);
hold on;
grid on;
sigma(1/eM, w_faixa);
hold on;
semilogx(vetor_w_ref, vetor_ref);
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Planta Aumentada", "Estabilidade", "Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida");
title("Resposta da planta aumentada com barreiras de desempenho e estabilidade");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

% Determinando a malha objetivo

%% Tentativa 1: Escolha dos valores de u e L - 

u = 0.2;

L_L = -(C*A^(-1)*B)^(-1);
L_H = C'*(C*C')^(-1);
L = [L_L; L_H];

funcao_L_u = 1/sqrt(u) * C_int * (s*eye(5)-A_int)^(-1) * L;

figure(7)
%sigma(G_int, w_faixa);
%hold on;
sigma(1/eM, w_faixa);
hold on;
grid on;
semilogx(vetor_w_ref, vetor_ref);
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
sigma(funcao_L_u, w_faixa);
hold on;
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Estabilidade", "Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida", "Malha Objetivo");
title("Comparação malha objetivo e barreiras de desempenho e estabilidade");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

%% Ganhos do Filtro de Kalman

A_ricatti = G_int.A';
B_ricatti = 1/u * G_int.C' * G_int.C;
C_ricatti = L * L';

Sigma = are(A_ricatti, B_ricatti, C_ricatti);

H = 1/u * Sigma * G_int.C';

G_KF = ss(G_int.A, H, G_int.C, 0);

%% Plot dos valores singulares de H com barreiras
figure(8)
%sigma(G_int, w_faixa);
%hold on;
%grid on;
sigma(1/eM, w_faixa);
hold on;
grid on;
semilogx(vetor_w_ref, vetor_ref);
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
sigma(funcao_L_u, w_faixa);
hold on;
sigma(G_KF, w_faixa);
hold on;
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Estabilidade", "Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida", "Malha Objetivo", "Ganho G_{KF}");
title("Malha objetivo e Ganho G_{KF}");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

%% Função de malha fechada

GKF_MF = feedback(G_KF, eye(2));

figure(9)
sigma(G, w_faixa);
hold on;
grid on;
sigma(1/eM, w_faixa);
hold on;
semilogx(vetor_w_ref, vetor_ref);
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
sigma(funcao_L_u, w_faixa);
hold on;
sigma(GKF_MF, w_faixa);
hold on;
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Planta aumentada", "Estabilidade", "Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida", "Malha Objetivo", "G_{KF} Malha Fechada");
title("Tentativa 1: Sistema em malha fechada com Ganho G_{KF}");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

%% Tentativa 2: Configurando empíricamente
u = 0.1;

%L = 2.*B_int;
L = [1,1;0,1;0,0;0,-1;-1,-1;];

funcao_L_u = 1/sqrt(u) * C_int * (s*eye(5)-A_int)^(-1) * L;
A_ricatti = G_int.A';
B_ricatti = 1/u * G_int.C' * G_int.C;
C_ricatti = L * L';

Sigma = are(A_ricatti, B_ricatti, C_ricatti);

H = 1/u * Sigma * G_int.C';

G_KF = ss(G_int.A, H, G_int.C, 0);
GKF_MF = feedback(G_KF, eye(2));

figure(10)
sigma(G, w_faixa);
hold on;
grid on;
sigma(1/eM, w_faixa);
hold on;
semilogx(vetor_w_ref, vetor_ref);
semilogx(vetor_w_pert, vetor_pert);
semilogx(vetor_w_delta, vetor_delta);
semilogx(vetor_w_ruido, vetor_ruido);
sigma(funcao_L_u, w_faixa);
hold on;
sigma(GKF_MF, w_faixa);
hold on;
ylim([-40, 80])
xlim([10e-3, 10e3])
legend("Planta aumentada", "Estabilidade", "Acompanhamento de referência", "Rejeição Perturbação", "Sensiblidade planta", "Ruído de medida", "Malha Objetivo", "G_{KF} Malha Fechada");
title("Tentativa 2: Sistema em malha fechada com Ganho G_{KF}");
xlabel("Frequência [rad/s]")
ylabel("Magnitude [dB]")

%% Tentativa 3 - Análise randoômica
% Intervalo de valores possíveis para u
u_vals = logspace(-3, 0, 10);

% Inicialização
melhor_score = Inf;
num_trials = 10000;

% Interpolação das barreiras para toda w_faixa
ref_interp = interp1(log10(vetor_w_ref), vetor_ref, log10(w_faixa), 'linear', 'extrap');
pert_interp = interp1(log10(vetor_w_pert), vetor_pert, log10(w_faixa), 'linear', 'extrap');
delta_interp = interp1(log10(vetor_w_delta), vetor_delta, log10(w_faixa), 'linear', 'extrap');
ruido_interp = interp1(log10(vetor_w_ruido), vetor_ruido, log10(w_faixa), 'linear', 'extrap');

% Estabilidade
[mag_estab, ~] = sigma(1/eM, w_faixa);
barreira_estab = 20*log10(squeeze(mag_estab(1,:,:)));

% Limite inferior entre todas as barreiras
limite_total_dB = min([ref_interp; pert_interp; delta_interp; ruido_interp; barreira_estab], [], 1);

% Loop de tentativa
for i = 1:num_trials
    u_rand = u_vals(randi(length(u_vals)));
    L_rand = randn(5,2);

    try
        Sigma = are(G_int.A', 1/u_rand * G_int.C' * G_int.C, L_rand * L_rand');
        H = 1/u_rand * Sigma * G_int.C';
        G_KF = ss(G_int.A, H, G_int.C, 0);
        GKF_MF = feedback(G_KF, eye(2));

        [mag, ~] = sigma(GKF_MF, w_faixa);
        mag_dB = 20*log10(squeeze(mag(1,:,:)));

        if all(mag_dB < limite_total_dB)
            score = norm(mag_dB);
            if score < melhor_score
                melhor_score = score;
                melhor_u = u_rand;
                melhor_L = L_rand;
                melhor_GKF = GKF_MF;
            end
        end
    catch
        continue
    end
end

%% Exibir resultados da busca aleatória
if exist('melhor_GKF', 'var')
    disp('Melhor valor de u encontrado:');
    disp(melhor_u);

    disp('Melhor matriz L encontrada:');
    disp(melhor_L);

    % Plot do melhor resultado
    figure(11);
    sigma(melhor_GKF, w_faixa);
    hold on;
    semilogx(w_faixa, limite_total_dB, 'k--', 'LineWidth', 1.5);
    grid on;
    title('Melhor resposta dentro das barreiras');
    xlabel('Frequência [rad/s]');
    ylabel('Magnitude [dB]');
    legend('Malha Fechada G_{KF}', 'Limite das Barreiras');
else
    disp('Nenhuma combinação encontrada que respeite todas as barreiras.');
end