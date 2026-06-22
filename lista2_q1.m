% Questao1_Cananeia.m
clear all; close all; clc

Ano = Cananeia2020.Ano;
Mes = Cananeia2020.Mes;
Dia = Cananeia2020.Dia;
Hora = Cananeia2020.Hora;
NivelMar = Cananeia2020.NivelMar;

% Subtrai a média do nível do mar
media_nivel = mean(nivel);
nivel_sm = nivel - media_nivel;
fprintf('Media original: %.3f m\n', media_nivel)
fprintf('Serie apos subtracao: media = %.6f m\n', mean(nivel_sm))

% Cria vetor de tempo para os gráficos (minuto e segundo = 0)
minuto = zeros(size(ano));
segundo = zeros(size(ano));
tempo_dn = datenum([ano, mes, dia, hora, minuto, segundo]);

% Figura 1: série temporal (nível observado com média zero)
figure(1)
plot(tempo_dn, nivel_sm, 'b-', 'LineWidth', 1)
datetick('x', 'dd/mm')
grid on
xlabel('Data')
ylabel('Nivel do mar (m) - desvio da media')
title('Cananeia - Serie horaria (media zero)')

% Análise harmônica de maré com t_tide
latitude = -25.0166667;   % 25°01,0'S
dados_tide = [ano, mes, dia, hora, minuto, segundo, nivel_sm];
[estrutura, previsao_struct] = t_tide(dados_tide, ...
    'interval', 1, ...
    'start', datenum([ano(1), mes(1), dia(1), hora(1), 0, 0]), ...
    'latitude', latitude, ...
    'error', 'linear', ...
    'synthesis', 2, ...
    'rayleigh', 1, ...
    'output', 'none');
previsao = previsao_struct(:,2);   % previsão de maré (também com média zero)

% Figura 2: observado vs previsão
figure(2)
plot(tempo_dn, nivel_sm, 'b-', 'LineWidth', 1); hold on
plot(tempo_dn, previsao, 'r-', 'LineWidth', 1)
datetick('x', 'dd/mm')
grid on
xlabel('Data')
ylabel('Nivel (m)')
title('Cananeia - Observado (azul) e Previsao de mare (vermelho)')
legend('Observado', 'Previsao')