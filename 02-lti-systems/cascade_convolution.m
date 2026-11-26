%% Cascade of an FIR and a first-order IIR system
% S_A: yA[n] = x[n] + 2x[n-1] + x[n-2]      (FIR)
% S_B: y[n] - 0.5y[n-1] = yA[n]             (IIR)
% Impulse responses, closed form h[n] = d[n] + 2.5d[n-1] + 9(0.5)^n u[n-2],
% BIBO stability and convolution by hand vs. conv()
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end

bA = [1 2 1];          % S_A : yA[n] = x[n] + 2x[n-1] + x[n-2]
aB = [1 -0.5];         % S_B : y[n] - 0.5y[n-1] = yA[n]

%% impulse responses hA, hB and h = hA * hB, 0<=n<=7
n = 0:7;
d = double(n==0);                     % unit impulse
hA = filter(bA,1,d);
hB = filter(1,aB,d);                  % = 0.5^n u[n]
hc = conv(hA,hB);  hc = hc(1:numel(n));   % h = hA * hB (convolution)
hf = filter(bA,aB,d);                 % cascade simulated directly (check)
% closed form: h[n] = 0.5^n u[n] + 2(0.5)^(n-1) u[n-1] + (0.5)^(n-2) u[n-2]
%            -> h[0] = 1, h[1] = 2.5, h[n] = 9(0.5)^n for n >= 2
h_cf = 0.5.^n.*(n>=0) + 2*0.5.^(n-1).*(n>=1) + 0.5.^(n-2).*(n>=2);
disp(table(n.', hA.', hB.', hc.', h_cf.', 'VariableNames', {'n','hA','hB','h_conv','h_closed'}));
fprintf('max|conv - closed form| = %g,  max|conv - filter| = %g\n', max(abs(hc-h_cf)), max(abs(hc-hf)));

figure;
subplot(3,1,1); stem(n,hA,'filled'); grid on; xlabel('n'); ylabel('h_A[n]'); title('H_A[n]');
subplot(3,1,2); stem(n,hB,'filled'); grid on; xlabel('n'); ylabel('h_B[n]'); title('H_B[n] = (0.5)^n u[n]');
subplot(3,1,3); stem(n,hc,'filled'); hold on; plot(n,h_cf,'rx','MarkerSize',10,'LineWidth',1.5);
grid on; xlabel('n'); ylabel('h[n]'); title('H[n] = h_A[n] * h_B[n]'); legend('conv','closed form');
exportgraphics(gcf,fullfile('figures','cascade_impulse_response.png'),'Resolution',200);

%% BIBO stability: sum |h[n]|
nl = 0:200; dl = double(nl==0);
hl = filter(bA,aB,dl);
fprintf('sum|h[n]| (n = 0..200) = %.6f   (analytic: 1 + 2.5 + 9*0.5 = 8)\n', sum(abs(hl)));

%% yA[n] = x[n] * hA[n]  for x = {1,-1,2,0,1}
x  = [1 -1 2 0 1];
yA = conv(x,hA(1:3));
ny = 0:numel(yA)-1;
disp(table(ny.', yA.', 'VariableNames', {'n','yA'}));
figure;
subplot(3,1,1); stem(0:4,x,'filled');     grid on; xlabel('n'); ylabel('x[n]');   title('İnput x[n]'); xlim([-0.5 6.5]);
subplot(3,1,2); stem(0:2,hA(1:3),'filled'); grid on; xlabel('n'); ylabel('h_A[n]'); title('H_A[n]');  xlim([-0.5 6.5]);
subplot(3,1,3); stem(ny,yA,'filled');     grid on; xlabel('n'); ylabel('y_A[n]'); title('Y_A[n] = x[n] * h_A[n]'); xlim([-0.5 6.5]);
exportgraphics(gcf,fullfile('figures','convolution.png'),'Resolution',200);
