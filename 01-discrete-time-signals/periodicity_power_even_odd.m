%% Discrete-time signals: periodicity, average power and even/odd decomposition
% x[n] = 2cos(0.4*pi*n + pi/3) + sin(0.25*pi*n)  -> fundamental period, power
% v[n] = {1, 3, 2, -1, 0, 4, 1}, -3 <= n <= 3     -> even and odd parts
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end
x = @(n) 2*cos(0.4*pi*n + pi/3) + sin(0.25*pi*n);

%% periods
% 0.4*pi  = 2*pi*(1/5) -> N1 = 5 ;  0.25*pi = 2*pi*(1/8) -> N2 = 8 ;  N = lcm(5,8) = 40
N1 = 5; N2 = 8; N = lcm(N1,N2);
fprintf('N1 = %d, N2 = %d, N = lcm = %d\n', N1, N2, N);
nn = -100:100;
for Nt = 1:60
    if max(abs(x(nn+Nt)-x(nn))) < 1e-10
        fprintf('Smallest N with x[n+N]=x[n] (numerical): %d\n', Nt); break;
    end
end

%% plot 0..79 and verify period 40
n = 0:79;
figure; stem(n,x(n),'filled'); grid on; hold on;
xline(40,'r--','n = 40'); xlabel('n'); ylabel('x[n]'); title('X[n], 0 \leq n \leq 79');
exportgraphics(gcf,fullfile('figures','periodic_signal.png'),'Resolution',200);
figure; stem(0:39,x(0:39),'filled'); hold on; plot(0:39,x(40:79),'ro');
grid on; xlabel('n'); ylabel('x[n]'); legend('x[n], 0..39','x[n+40]'); title('First and second period overlap');
exportgraphics(gcf,fullfile('figures','period_overlap.png'),'Resolution',200);

%% average power over one period
n = 0:N-1;
P_an  = 2^2/2 + 1/2;          % cross term averages to zero
P_num = mean(x(n).^2);
fprintf('P analytic = %.4f, P numeric (one period) = %.4f\n', P_an, P_num);

%% even / odd parts
nv = -3:3; v = [1 3 2 -1 0 4 1];
ve = (v + fliplr(v))/2;  vo = (v - fliplr(v))/2;
disp(table(nv.', v.', ve.', vo.', 'VariableNames', {'n','v','ve','vo'}));
figure;
subplot(2,2,1); stem(nv,v,'filled');  grid on; xlabel('n'); ylabel('v[n]');  title('V[n]');
subplot(2,2,2); stem(nv,ve,'filled'); grid on; xlabel('n'); ylabel('v_e[n]'); title('Even part v_e[n]');
subplot(2,2,3); stem(nv,vo,'filled'); grid on; xlabel('n'); ylabel('v_o[n]'); title('Odd part v_o[n]');
subplot(2,2,4); stem(nv,ve+vo,'filled'); grid on; xlabel('n'); ylabel('v_e+v_o'); title('V_e[n] + v_o[n]');
exportgraphics(gcf,fullfile('figures','even_odd_parts.png'),'Resolution',200);
fprintf('max|v - (ve+vo)| = %g\n', max(abs(v-(ve+vo))));
