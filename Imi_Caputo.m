% Caputo
clc;clear;close all;
h=0.5;            % step size
t(1)=0;         % initial time 
tfinal=150;        % final time
t=t(1):h:tfinal;   % time step
N=ceil((tfinal-t(1))/h);
alpha = 1.0;

% initial value
S(1)=0.9988; 
V(1)=0.001;
IS(1)=0.0001;
IV(1)=0.0001;
R(1)=0.0;
x(1) = 0.01;
 
% Parameters
beta = 0.8333;
pai = 0.0;
gama = 0.3333;
eta = 0.9;
Cv = 0.1;
kappa = 0.1;
WV = -0.5;
WNV = -0.5;
a = 1.0;
sigmaa = 0.0;
sigman = 0.0;
% Fractional-order ODE

pic= -Cv*V - (Cv + 1)*IV;
pid = -IS;

PNV_V = 1/(1 + exp(- (pic - pid)/kappa));
PV_NV = 1/(1 + exp(-(pid - pic)/kappa));
PV = 1/(1 + exp(-(WV - pic)/kappa));
PNV = 1/(1 + exp(-(WNV - pid)/kappa));
    
f1 = @(t,S,V,IS,IV,R,x)(-beta*(1 - pai)*S.*(IS + IV) - x.*S + sigmaa*V + sigman*R);
f2 = @(t,S,V,IS,IV,R,x)(x.*S - beta*(1 - pai)*(1 - eta)*V.*(IS + IV) - sigmaa*V);
f3 = @(t,S,V,IS,IV,R,x)(beta*(1 - pai)*S.*(IS + IV) - gama*IS);
f4 = @(t,S,V,IS,IV,R,x)(beta*(1 - pai)*(1 - eta)*V.*(IS + IV) - gama*IV);
f5 = @(t,S,V,IS,IV,R,x)(gama*(IS + IV) - sigman*R);
f6 = @(t,S,V,IS,IV,R,x)(a*x.*(1 - x).*(PNV_V - PV_NV) + (1 - a).*((1-x)*PNV - x*PV));

tic;
% Algorithom

for n=1:N
    k=2:n;
    S(n+1)=S(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f1(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f1(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    
    V(n+1)=V(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f2(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f2(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    IS(n+1)=IS(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f3(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f3(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
    
    IV(n+1)=IV(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f4(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f4(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    R(n+1)=R(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f5(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f5(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    x(n+1)=x(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f6(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f6(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
   
    t(n+1)=t(n)+h;
end
toc;
% plot(t,S,'b',t,V,'g',t,IS+IV,'r',t,R,'k','linewidth', 3)
figure (1)
plot(t,IS+IV,'r','linewidth', 3)
hold on
figure (2)
plot(t,V,'r','linewidth', 3)
hold on
figure (3)
plot(t,R,'r','linewidth', 3)
hold on
% % Make a table
% Table = table(transpose(t), transpose(V), transpose(IS+IV), transpose(R)); 
% FileName = append('FEED_BACK','_WV_',num2str(WV),'_WNV_',num2str(WNV),'_a_',num2str(a),'.xlsx'); 
% writetable(Table,FileName); 
% xlswrite(FileName, {'t', 'V', 'I', 'R'}, 'A1:D1');
%%
alpha = 0.95;

tic;
% Algorithom

for n=1:N
    k=2:n;
    S(n+1)=S(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f1(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f1(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    
    V(n+1)=V(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f2(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f2(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    IS(n+1)=IS(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f3(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f3(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
    
    IV(n+1)=IV(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f4(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f4(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    R(n+1)=R(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f5(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f5(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    x(n+1)=x(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f6(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f6(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
   
    t(n+1)=t(n)+h;
end
toc;

figure (1)
plot(t,IS+IV,'g','linewidth', 3)
hold on
figure (2)
plot(t,V,'g','linewidth', 3)
hold on
figure (3)
plot(t,R,'g','linewidth', 3)
hold on
%%
alpha = 0.90;

tic;
% Algorithom

for n=1:N
    k=2:n;
    S(n+1)=S(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f1(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f1(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    
    V(n+1)=V(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f2(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f2(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    IS(n+1)=IS(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f3(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f3(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
    
    IV(n+1)=IV(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f4(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f4(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    R(n+1)=R(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f5(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f5(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    x(n+1)=x(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f6(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f6(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
   
    t(n+1)=t(n)+h;
end
toc;

figure (1)
plot(t,IS+IV,'b','linewidth', 3)
hold on
figure (2)
plot(t,V,'b','linewidth', 3)
hold on
figure (3)
plot(t,R,'b','linewidth', 3)
hold on
%%
alpha = 0.85;

tic;
% Algorithom

for n=1:N
    k=2:n;
    S(n+1)=S(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f1(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f1(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    
    V(n+1)=V(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f2(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f2(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    IS(n+1)=IS(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f3(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f3(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
    
    IV(n+1)=IV(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f4(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f4(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    R(n+1)=R(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f5(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f5(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    x(n+1)=x(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f6(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f6(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
   
    t(n+1)=t(n)+h;
end
toc;

figure (1)
plot(t,IS+IV,'m','linewidth', 3)
hold on
figure (2)
plot(t,V,'m','linewidth', 3)
hold on
figure (3)
plot(t,R,'m','linewidth', 3)
hold on
%%
alpha = 0.80;

tic;
% Algorithom

for n=1:N
    k=2:n;
    S(n+1)=S(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f1(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f1(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    
    V(n+1)=V(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f2(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f2(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    IS(n+1)=IS(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f3(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f3(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
    
    IV(n+1)=IV(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f4(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f4(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    R(n+1)=R(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f5(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f5(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));

    x(n+1)=x(1)+((h.^alpha)./(alpha.*(1+alpha).*gamma(alpha))).*...
        sum(((n+1-k).^alpha.*(n-k+2+alpha)-(n-k).^alpha.*(n-k+2+2.*alpha)).*f6(t(k),S(k),V(k),IS(k),IV(k),R(k),x(k))-...
        ((n+1-k).^(alpha+1)-(n-k).^alpha.*(n-k+1+alpha)).*f6(t(k-1),S(k-1),V(k-1),IS(k-1),IV(k-1),R(k-1),x(k-1)));
   
    t(n+1)=t(n)+h;
end
toc;

figure (1)
plot(t,IS+IV,'k','linewidth', 3)
set(gca,'Fontsize',15,'LineWidth',1.5,'XColor','k','YColor','k') %increase the size of tickmarks
% ylim([0 0.2])
legend('\alpha=1.00','\alpha=0.95','\alpha=0.90','\alpha=0.85','\alpha=0.80')
hold off
figure (2)
plot(t,V,'k','linewidth', 3)
set(gca,'Fontsize',15,'LineWidth',1.5,'XColor','k','YColor','k') %increase the size of tickmarks
% ylim([0 1.0])
hold off
figure (3)
plot(t,R,'k','linewidth', 3)
set(gca,'Fontsize',15,'LineWidth',1.5,'XColor','k','YColor','k') %increase the size of tickmarks
% ylim([0 1.0])
hold off