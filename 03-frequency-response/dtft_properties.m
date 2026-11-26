%% DTFT properties of x[n] = (0.7)^n u[n]
% Magnitude/phase, Parseval's theorem, time delay (linear phase),
% modulation by cos(0.5*pi*n) and the DTFT of a 5-sample rectangular pulse
clear; close all; clc;
if ~isfolder('figures'), mkdir('figures'); end
% x[n] = (0.7)^n u[n]   ->   X(e^{jw}) = 1 / (1 - 0.7 e^{-jw})
X = @(w) 1 ./ (1 - 0.7*exp(-1j*w));
w = linspace(-pi,pi,4001);

%% |X| and angle X at w = 0, pi/2, pi
wk = [0 pi/2 pi];
disp(table({'0';'pi/2';'pi'}, abs(X(wk)).', angle(X(wk)).', angle(X(wk)).'*180/pi, ...
     'VariableNames', {'w','absX','angleX_rad','angleX_deg'}));
figure;
subplot(2,1,1); plot(w/pi,abs(X(w)),'LineWidth',1.3); hold on;
plot(wk/pi,abs(X(wk)),'ro','MarkerSize',7,'LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('|X(e^{j\omega})|'); title('Magnitude of X(e^{j\omega})');
subplot(2,1,2); plot(w/pi,angle(X(w)),'LineWidth',1.3); hold on;
plot(wk/pi,angle(X(wk)),'ro','MarkerSize',7,'LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('\angle X(e^{j\omega}) [rad]'); title('Phase of X(e^{j\omega})');
exportgraphics(gcf,fullfile('figures','dtft_magnitude_phase.png'),'Resolution',200);

%% Parseval
n = 0:200;  x = 0.7.^n;
E_time  = sum(abs(x).^2);                                   % time domain
E_freq  = integral(@(w) abs(X(w)).^2, -pi, pi) / (2*pi);    % frequency domain
E_exact = 1/(1-0.49);
fprintf('sum|x[n]|^2 = %.6f,  (1/2pi) int |X|^2 dw = %.6f,  exact 1/(1-0.49) = %.6f\n', E_time, E_freq, E_exact);

%% y[n] = x[n-3]  ->  Y = e^{-j3w} X
Y = @(w) exp(-3j*w) .* X(w);
figure;
subplot(3,1,1); plot(w/pi,abs(X(w)),'LineWidth',1.5); hold on; plot(w/pi,abs(Y(w)),'r--','LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('magnitude'); legend('|X(e^{j\omega})|','|Y(e^{j\omega})|'); title('|Y| = |X|');
subplot(3,1,2); plot(w/pi,angle(X(w)),'LineWidth',1.3); hold on; plot(w/pi,angle(Y(w)),'r','LineWidth',1.1); grid on;
xlabel('\omega/\pi'); ylabel('phase [rad]'); legend('\angle X','\angle Y (wrapped)'); title('Phase (wrapped)');
uY = unwrap(angle(Y(w)));  [~,i0] = min(abs(w)); uY = uY - uY(i0);   % reference: angle Y(e^j0) = 0
subplot(3,1,3); plot(w/pi,uY,'r','LineWidth',2.5); hold on; plot(w/pi,angle(X(w))-3*w,'k--'); grid on;
xlabel('\omega/\pi'); ylabel('phase [rad]'); legend('unwrap(\angle Y)','\angle X - 3\omega'); title('\angle Y = \angle X - 3\omega (linear phase shift)');
exportgraphics(gcf,fullfile('figures','time_delay.png'),'Resolution',200);
fprintf('max| |Y|-|X| | = %g\n', max(abs(abs(Y(w))-abs(X(w)))));

%% w[n] = x[n] cos(0.5 pi n)  ->  W = 0.5[X(e^{j(w-0.5pi)}) + X(e^{j(w+0.5pi)})]
W = @(w) 0.5*(X(w-0.5*pi) + X(w+0.5*pi));
W05 = W(0.5*pi);
nw = 0:300;  wn = 0.7.^nw .* cos(0.5*pi*nw);
W05_num = sum(wn .* exp(-1j*0.5*pi*nw));                 % direct DTFT sum
fprintf('W(e^{j0.5pi}) formula = %.6f %+.6fj,   direct sum = %.6f %+.6fj\n', real(W05), imag(W05), real(W05_num), imag(W05_num));
fprintf('exact: 0.5*(1/0.3 + 1/1.7) = %.6f\n', 0.5*(1/0.3+1/1.7));
figure; plot(w/pi,abs(W(w)),'LineWidth',1.3); hold on;
plot(w/pi,abs(X(w)),'k:'); plot([0.5 -0.5],abs(W([0.5 -0.5]*pi)),'ro','LineWidth',1.3); grid on;
xlabel('\omega/\pi'); ylabel('|W(e^{j\omega})|'); legend('|W(e^{j\omega})|','|X(e^{j\omega})|','\omega = \pm0.5\pi');
title('|W(e^{j\omega})|, spectrum shifted to \pm0.5\pi');
exportgraphics(gcf,fullfile('figures','modulation.png'),'Resolution',200);

%% r[n] = 1, 0<=n<=4  ->  R = e^{-j2w} sin(5w/2)/sin(w/2)
R  = @(w) sum(exp(-1j*w(:)*(0:4)),2).';
Rc = @(w) exp(-2j*w) .* sin(2.5*w) ./ sin(w/2);
wz = 2*pi*(-2:2)/5;  wz(wz==0) = [];
fprintf('Zeros of R: w/pi = %s\n', num2str(wz/pi));
fprintf('|R| at zeros: %s\n', num2str(abs(R(wz)),3));
wt = w(abs(w)>1e-6);
fprintf('max|R_sum - R_closed| = %g\n', max(abs(R(wt)-Rc(wt))));
figure; plot(w/pi,abs(R(w)),'LineWidth',1.3); hold on;
plot(wz/pi,zeros(size(wz)),'ro','MarkerSize',8,'LineWidth',1.5); grid on;
xlabel('\omega/\pi'); ylabel('|R(e^{j\omega})|'); legend('|R(e^{j\omega})|','zeros at \pm0.4\pi, \pm0.8\pi');
title('|R(e^{j\omega})| = |sin(5\omega/2) / sin(\omega/2)|');
exportgraphics(gcf,fullfile('figures','rectangular_pulse.png'),'Resolution',200);
