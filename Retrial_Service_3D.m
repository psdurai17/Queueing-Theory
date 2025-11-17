%3d plot
clc
clear
a1=2:1:6;
m1=7:1:11;
[a1,m1]=meshgrid(a1,m1);
lam1=1;
lam2=1;
lam=lam1+lam2;
a2=3;
m2=5;
m3=10;
the=1;
p=0.6;
q=1-p;
e1=1./m1;            %Service First Moment
e2=1./m2;            %Complete vacation First Moment
f1=2./(m1.^2);        %Service Second Moment
f2=2./(m2.^2);        %Complete vacation Second Moment
W=m3./(m3+the);      %Working vacation LST
W1=m3./((the+m3).^2); %First derivative of WV
W11=m3./(lam+the+m3);
A1=a1./(lam1+a1);      %LST for retrial orbit-1
A11=(1-A1)./(lam1);  
A2=a2./(lam2+a2);      %LST for retrial orbit-2
A22=(1-A2)./(lam2);
r1=(p.*A1)-(q.*(1-A2))-(lam.*e1);
nrr=lam.*r1;
dr1=(lam.*((p.*A11)+(q.*A22)))+(p.*A1)-(q.*(1-A2));
dr2=(q.*((A1.*A22)-(A2.*A11)))+((q+(lam.*e1)).*A11)+(e1.*A1);
drr=((lam+the).*(r1))+((lam.^2).*(((1-W)./the)+(W11.*e2)).*dr1)+((lam.*((lam.*(1-W))+the)).*dr2);
Q0=nrr./drr;
nrr1=the.*r1;
P0=nrr1./drr;
DR2=-((lam.^2).*f1)-((2.*lam.*e1).*(1-(p.*A1)+(q.*(1-A2))))-(2.*q.*(1-A2));
NR1=((lam+the+(((lam.^2)./the).*(1-W))+((lam.^2).*W11.*e2)).*r1)+(lam.*((p.*A11)+(q.*A22).*e1).*(((lam.^2).*W11.*e2)+((lam.^2).*(((1-W)./the)))));
NR11=(lam.*((lam.*(1-W))+the)).*((q.*A11)+(lam.*e1.*A11)-(q.*((A2.*A11)-(A1.*A22)))+(e1.*A1));
U1=NR1+NR11;
NRR=(2.*(lam.^2).*(((lam.*W1)./the)+((lam.*(1-W))./((the).^2)))).*((p.*A1)-(q.*(1-A2))+((lam+the+(lam.*the.*e1)).*((p.*A11)+(q.*A22)))+(the.*((q.*A22)+((lam.*f1)./2)+e1)));
NRR1=(lam.*((lam.*(1-W))+the)).*(((2.*q.*(1+(lam.*e1))).*((A22.*A1)+((1-A2).*A11)))+(A11.*((2.*lam.*e1)+((lam.^2).*f1))+(lam.*f1.*A1)));
NRR2=((lam+the+(((lam.^2)./the).*(1-W))+((lam.^2).*W11.*e2)).*DR2)+(((lam.^3).*W11.*f2).*((p.*A1)-(q.*(1-A2))+(lam.*((p.*A11)+(q.*A22)))));
NRR3=(2.*lam.*(-((lam.^2).*W1)+(((lam.^2).*W11.*e2)))).*(A11+(q.*(((1-A1).*A22)-((1-A2).*A11)))+(q.*(1+(lam.*e1)).*(A22-A11))+((lam.*f1)./2)+(e1.*(1-A1)));
U2=NRR+NRR1+NRR2+NRR3;
Lq=Q0.*(((U2.*nrr)-((lam.*DR2).*U1))./(2.*(nrr.^2)));
Wq=Lq./lam;
surf(a1,m1,P0)
xlabel('Retrial(a_1)','FontName','Script MT Bold')
ylabel('Service(\it\eta)')
zlabel('\itP_0')
