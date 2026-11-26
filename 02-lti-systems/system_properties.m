%% LTI system properties: linearity, time-invariance, causality, stability
% S1: y(n) = x(n) + 0.8x(n-1) - 0.2x(n-3)  (output and time-shift test)
% S2: y(n) = x(n)cos(0.2*pi*n),  S3: y(n) = x(n)^2  (numerical counter-examples)
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end
n  = -5:10;                          % common time axis
sh = @(s,k) [zeros(1,k) s(1:end-k)]; % delay by k samples (k>=0)

%% x(n)
x = 3*(n>=0 & n<=3);
figure; stem(n,x,'filled'); grid on;
xlabel('n'); ylabel('x(n)'); title('X(n)');
exportgraphics(gcf,fullfile('figures','input_signal.png'),'Resolution',200);

%% y(n) = x(n) + 0.8x(n-1) - 0.2x(n-3),  -1<=n<=8
y   = x + 0.8*sh(x,1) - 0.2*sh(x,3);
idx = (n>=-1 & n<=8);
disp(table(n(idx).', y(idx).', 'VariableNames', {'n','y_n'}));
figure; stem(n(idx),y(idx),'filled'); grid on;
xlabel('n'); ylabel('y(n)'); title('Y(n)');
exportgraphics(gcf,fullfile('figures','output_signal.png'),'Resolution',200);

%% shifted input x2(n) = x(n-2)
x2 = sh(x,2);
y2 = x2 + 0.8*sh(x2,1) - 0.2*sh(x2,3);   % T[x2(n)]
ys = sh(y,2);                             % y(n-2)
figure;
subplot(2,1,1); stem(n,y2,'filled'); grid on; xlabel('n'); ylabel('y_2(n)'); title('Y_2(n) = T[x(n-2)]');
subplot(2,1,2); stem(n,ys,'filled'); grid on; xlabel('n'); ylabel('y(n-2)'); title('Y(n-2)');
exportgraphics(gcf,fullfile('figures','time_shift_test.png'),'Resolution',200);
fprintf('max|y2(n) - y(n-2)| = %g\n', max(abs(y2-ys)));

%% numerical counter-example checks
S2 = @(x,n) x.*cos(0.2*pi*n);
S3 = @(x,n) x.^2;
d0 = double(n==0);
fprintf('S3 homogeneity (a = -1): max|S3(-d) - (-S3(d))| = %g  (nonzero -> not linear)\n', max(abs(S3(-d0,n)+S3(d0,n))));
fprintf('S2 time-invariance (shift 5): max|S2(d(n-5)) - S2(d)(n-5)| = %g  (nonzero -> time-varying)\n', max(abs(S2(sh(d0,5),n)-sh(S2(d0,n),5))));
