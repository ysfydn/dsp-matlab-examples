%% Block diagrams and FFT signal-flow graph drawn with plain MATLAB graphics
% FIR direct form, first-order IIR feedback loop, cascade connection and
% a 4-point radix-2 decimation-in-time butterfly
if ~isfolder('figures'), mkdir('figures'); end
clear; close all;

%% ---------- S_A : FIR, direct form ----------
f = newfig([0 0 760 330]);
txt(-0.25,2,'x[n]','right');
arr(0,2,0.9,2); dot(1,2);
arr(1,2,1.6,2); dly(2,2); arr(2.4,2,2.9,2); dot(3,2);
arr(3,2,3.6,2); dly(4,2); arr(4.4,2,4.9,2); dot(5,2);
arr(1,2,1,1.35); gain(1,1.1,'1','down'); arr(1,0.85,1,0.2);
arr(3,2,3,1.35); gain(3,1.1,'2','down'); arr(3,0.85,3,0.2);
arr(5,2,5,1.35); gain(5,1.1,'1','down'); arr(5,0.85,5,0.2);
adder(3,0); adder(5,0);
plot([1 1],[0.2 0],'k','LineWidth',1.2); arr(1,0,2.8,0);
arr(3.2,0,4.8,0); arr(5.2,0,6.3,0); txt(6.4,0,'y_A[n]','left');
title('S_A :  y_A[n] = x[n] + 2x[n-1] + x[n-2]','FontSize',13);
axis([-1 7.5 -0.6 2.6]); exportgraphics(f,fullfile('figures','block_fir.png'),'Resolution',200);

%% ---------- S_B : first-order recursive ----------
f = newfig([0 0 700 330]);
txt(-0.25,2,'y_A[n]','right');
arr(0,2,1.8,2); adder(2,2); arr(2.2,2,3.9,2); dot(4,2); arr(4,2,5.3,2); txt(5.4,2,'y[n]','left');
arr(4,2,4,1.4); dly(4,1); plot([4 4],[0.6 0],'k','LineWidth',1.2);
arr(4,0,3.35,0); gain(3.1,0,'0.5','left'); plot([2.85 2],[0 0],'k','LineWidth',1.2); arr(2,0,2,1.8);
txt(4.5,1,'y[n-1]','left'); txt(2.1,1.65,'+','left');
title('S_B :  y[n] = y_A[n] + 0.5 y[n-1]','FontSize',13);
axis([-1.2 6.5 -0.6 2.6]); exportgraphics(f,fullfile('figures','block_iir.png'),'Resolution',200);

%% ---------- cascade ----------
f = newfig([0 0 900 260]);
txt(-0.1,1,'x[n]','right'); arr(0,1,0.8,1);
box(0.8,0.5,2.4,1,{'S_A','H_A(z) = 1 + 2z^{-1} + z^{-2}'});
arr(3.2,1,4.4,1); txt(3.8,1.25,'y_A[n]','center');
box(4.4,0.5,2.4,1,{'S_B','H_B(z) = 1 / (1 - 0.5z^{-1})'});
arr(6.8,1,7.6,1); txt(7.7,1,'y[n]','left');
txt(4,0.05,'H(z) = H_A(z) H_B(z) = (1 + z^{-1})^2 / (1 - 0.5z^{-1}),   h[n] = h_A[n] * h_B[n]','center');
title('Cascade connection of S_A and S_B','FontSize',13);
axis([-1 8.8 -0.2 1.8]); exportgraphics(f,fullfile('figures','block_cascade.png'),'Resolution',200);

%% ---------- radix-2 DIT butterfly, 4-point DFT of {2,1,0,1} ----------
f = newfig([0 0 900 480]);
xin = {'x[0] = 2','x[2] = 0','x[1] = 1','x[3] = 1'};
mid = {'G[0] = 2','G[1] = 2','H[0] = 2','H[1] = 0'};
out = {'X[0] = 4','X[1] = 2','X[2] = 0','X[3] = 2'};
yy = [3 2 1 0]; c0 = 0; c1 = 3; c2 = 6;
for i = 1:4
    dot(c0,yy(i)); dot(c1,yy(i)); dot(c2,yy(i));
    txt(c0-0.15,yy(i),xin{i},'right'); txt(c2+0.15,yy(i),out{i},'left');
    if i <= 2, text(c1+0.12,yy(i)+0.2,mid{i},'HorizontalAlignment','left','FontSize',10,'Color',[0 0.3 0.7]);
    else,      text(c1-0.12,yy(i)+0.2,mid{i},'HorizontalAlignment','right','FontSize',10,'Color',[0 0.3 0.7],'BackgroundColor','w','Margin',1); end
end
% stage 1: 2-point DFTs (x0,x2) and (x1,x3)
for p = [1 3]
    a = yy(p); b = yy(p+1);
    arr(c0,a,c1,a); arr(c0,a,c1,b); arr(c0,b,c1,a); arr(c0,b,c1,b);
    text(c1-0.45,b-0.15,'-1','FontSize',11,'Color','r');
end
% stage 2: twiddles W_4^0 = 1, W_4^1 = -j
pairs = [1 3; 2 4]; tw = {'W_4^0 = 1','W_4^1 = -j'};
for q = 1:2
    a = yy(pairs(q,1)); b = yy(pairs(q,2));
    arr(c1,a,c2,a); arr(c1,a,c2,b); arr(c1,b,c2,a); arr(c1,b,c2,b);
    text(c1+0.25,b-0.2,tw{q},'FontSize',10,'Color',[0 0.5 0]);
    text(c2-0.45,b-0.15,'-1','FontSize',11,'Color','r');
end
uistack(findobj(gca,'Type','text'),'top');
text(1.5,3.75,'Stage 1: 2-point DFTs','HorizontalAlignment','center','FontSize',11);
text(4.5,3.75,'Stage 2: combine with twiddle factors','HorizontalAlignment','center','FontSize',11);
title('Radix-2 DIT signal-flow graph, 4-point DFT of \{2, 1, 0, 1\}','FontSize',13);
axis([-1.8 7.8 -0.6 4.1]); exportgraphics(f,fullfile('figures','fft_butterfly.png'),'Resolution',200);

%% ---------- helpers ----------
function f = newfig(pos)
f = figure('Color','w','Position',pos); axes('Position',[0.02 0.02 0.96 0.86]); hold on; axis off;
end
function arr(x1,y1,x2,y2)
plot([x1 x2],[y1 y2],'k','LineWidth',1.2);
d = [x2-x1 y2-y1]; L = norm(d); u = d/L; nrm = [-u(2) u(1)]; s = 0.09;
tip = [x2 y2]; base = tip - s*u;
patch([tip(1) base(1)+0.45*s*nrm(1) base(1)-0.45*s*nrm(1)], [tip(2) base(2)+0.45*s*nrm(2) base(2)-0.45*s*nrm(2)],'k');
end
function dot(x,y), plot(x,y,'ko','MarkerFaceColor','k','MarkerSize',5); end
function txt(x,y,s,al), text(x,y,s,'HorizontalAlignment',al,'FontSize',12); end
function dly(x,y)
rectangle('Position',[x-0.4 y-0.4 0.8 0.8],'LineWidth',1.2);
text(x,y,'z^{-1}','HorizontalAlignment','center','FontSize',12);
end
function adder(x,y)
t = linspace(0,2*pi,60); plot(x+0.2*cos(t),y+0.2*sin(t),'k','LineWidth',1.2);
text(x,y,'+','HorizontalAlignment','center','FontSize',14);
end
function gain(x,y,s,dirn)
h = 0.25;
switch dirn
    case 'down', px = [x-h x+h x]; py = [y+h y+h y-h];
    case 'left', px = [x+h x+h x-h]; py = [y+h y-h y];
end
patch(px,py,'w','EdgeColor','k','LineWidth',1.2);
if strcmp(dirn,'left'), text(x,y+0.45,s,'FontSize',12,'Color',[0.6 0 0],'HorizontalAlignment','center'); else, text(x+0.35,y+0.05,s,'FontSize',12,'Color',[0.6 0 0]); end
end
function box(x,y,w,h,s)
rectangle('Position',[x y w h],'LineWidth',1.3,'Curvature',0.05);
text(x+w/2,y+h/2,s,'HorizontalAlignment','center','FontSize',11);
end
