%2-D plot for arrival
clc
clear
lam1=1:0.5:3;
lam2=0.5;
lam=lam1+lam2;
a1=12;
a2=3;
m1=20;
m2=5; 
m3=10;
the=1;
p=0.7;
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
NR1=((lam+the+(((lam.^2)./the).*(1-W))).*r1)+(lam.*((p.*A11)+(q.*A22)).*(((lam.^2).*W11.*e2)+((lam.^2).*(((1-W)./the)))));
NR11=(lam.*((lam.*(1-W))+the)).*((q.*A22)+(lam.*e1.*A11)-(q.*(((1-A1).*A22)-((1-A2).*A11))));
U1=NR1+NR11;
NRR=(2.*(lam.^2).*(((lam.*W1)./the)+((lam.*(1-W))./((the).^2)))).*(r1+((lam+the+(lam.*the.*e1)).*((p.*A11)+(q.*A22)))+(the.*q.*A22));
NRR1=(lam.*((lam.*(1-W))+the)).*(((2.*q.*(1+(lam.*e1))).*((A22.*A1)+((1-A2).*A11)))+(A11.*((2.*lam.*e1)+((lam.^2).*f1))));
NRR2=((lam+the+(((lam.^2)./the).*(1-W))).*DR2)+(((lam.^4).*W11.*f2).*((p.*A11)+(q.*A22)));
NRR3=(2.*lam.*(-((lam.^2).*W1)+(((lam.^2).*W11.*e2)))).*(A11+(q.*(((1-A1).*A22)-((1-A2).*A11)))+(q.*(1+(lam.*e1)).*(A22-A11)));
U2=NRR+NRR1+NRR2+NRR3;
Lq=Q0.*(((U2.*nrr)-((lam.*DR2).*U1))./(2.*(nrr.^2)));
Wq=Lq./lam;
E1=2./m1;                    %Service First Moment
E2=2./m2;                    %Complete vacation First Moment
F1=6./(m1.^2);                %Service Second Moment
F2=6./(m2.^2);                %Complete vacation Second Moment
EW=(m3.^2)./((m3+the).^2);      %EWorking vacation LST
EW1=(2.*(m3.^2))./((m3+the).^3); %First derivative of EWV
EW11=(m3.^2)./((lam+the+m3).^2);
EA1=(a1.^2)./((lam1+a1).^2);              %LST for retrial orbit-1
EA11=(1-EA1)./(lam1);  
EA2=(a2.^2)./((lam2+a2).^2);              %LST for retrial orbit-2
EA22=(1-EA2)./(lam2);
Er1=(p.*EA1)-(q.*(1-EA2))-(lam.*E1);
Enrr=lam.*Er1;
Edr1=(lam.*((p.*EA11)+(q.*EA22)))+(p.*EA1)-(q.*(1-EA2));
Edr2=(q.*((EA1.*EA22)-(EA2.*EA11)))+((q+(lam.*E1)).*EA11)+(E1.*EA1);
Edrr=((lam+the).*(Er1))+((lam.^2).*(((1-EW)./the)+(EW11.*E2)).*Edr1)+((lam.*((lam.*(1-EW))+the)).*Edr2);
EQ0=Enrr./Edrr;
Enrr1=the.*Er1;
EP0=Enrr1./Edrr;
EDR2=-((lam.^2).*F1)-((2.*lam.*E1).*(1-(p.*EA1)+(q.*(1-EA2))))-(2.*q.*(1-EA2));
ENR1=((lam+the+(((lam.^2)./the).*(1-EW))).*Er1)+(lam.*((p.*EA11)+(q.*EA22)).*(((lam.^2).*EW11.*E2)+((lam.^2).*(((1-EW)./the)))));
ENR11=(lam.*((lam.*(1-EW))+the)).*((q.*EA22)+(lam.*E1.*EA11)-(q.*(((1-EA1).*EA22)-((1-EA2).*EA11))));
EU1=ENR1+ENR11;
ENRR=(2.*(lam.^2).*(((lam.*EW1)./the)+((lam.*(1-EW))./((the).^2)))).*(Er1+((lam+the+(lam.*the.*E1)).*((p.*EA11)+(q.*EA22)))+(the.*q.*EA22));
ENRR1=(lam.*((lam.*(1-EW))+the)).*(((2.*q.*(1+(lam.*E1))).*((EA22.*EA1)+((1-EA2).*EA11)))+(EA11.*((2.*lam.*E1)+((lam.^2).*F1))));
ENRR2=((lam+the+(((lam.^2)./the).*(1-EW))).*EDR2)+(((lam.^4).*EW11.*F2).*((p.*EA11)+(q.*EA22)));
ENRR3=(2.*lam.*(-((lam.^2).*EW1)+(((lam.^2).*EW11.*E2)))).*(EA11+(q.*(((1-EA1).*EA22)-((1-EA2).*EA11)))+(q.*(1+(lam.*E1)).*(EA22-EA11))); 
EU2=ENRR+ENRR1+ENRR2+ENRR3;
ELq=EQ0.*(((EU2.*Enrr)-((lam.*EDR2).*EU1))./(2.*(Enrr.^2)));
EWq=ELq./lam;
c=0.5;
He1=(c./m1)+((1-c)./(m1.^2));            %Service First Moment
He2=(c./m2)+((1-c)./(m2.^2));            %Complete vacation First Moment
Hf1=((2.*c)./(m1.^2))+((2.*(1-c))./(m1.^4));        %Service Second Moment
Hf2=((2.*c)./(m2.^2))+((2.*(1-c))./(m2.^4));        %Complete vacation Second Moment
HW=((c.*m3)./(m3+the))+(((1-c).*(m3.^2))./(the+(m3.^2)));      %HWorking vacation LST
HW1=((c.*m3)./((m3+the).^2))+(((1-c).*(m3.^2))./((the+(m3.^2)).^2));  %First derivative of HWV
HW11=((c.*m3)./(m3+lam+the))+(((1-c).*(m3.^2))./(the+lam+(m3.^2)));
HA1=((c.*a1)./(a1+lam1))+(((1-c).*(a1.^2))./(lam1+(a1.^2)));       %LST for retrial orbit-1
HA11=(1-HA1)./(lam1);  
HA2=((c.*a2)./(a2+lam2))+(((1-c).*(a2.^2))./(lam2+(a2.^2)));       %LST for retrial orbit-2
HA22=(1-HA2)./(lam2);
Hr1=(p.*HA1)-(q.*(1-HA2))-(lam.*He1);
Hnrr=lam.*Hr1;
Hdr1=(lam.*((p.*HA11)+(q.*HA22)))+(p.*HA1)-(q.*(1-HA2));
Hdr2=(q.*((HA1.*HA22)-(HA2.*HA11)))+((q+(lam.*He1)).*HA11)+(He1.*HA1);
Hdrr=((lam+the).*(Hr1))+((lam.^2).*(((1-HW)./the)+(HW11.*He2)).*Hdr1)+((lam.*((lam.*(1-HW))+the)).*Hdr2);
HQ0=Hnrr./Hdrr;
Hnrr1=the.*Hr1;
HP0=Hnrr1./Hdrr;
HDR2=-((lam.^2).*Hf1)-((2.*lam.*He1).*(1-(p.*HA1)+(q.*(1-HA2))))-(2.*q.*(1-HA2));
HNR1=((lam+the+(((lam.^2)./the).*(1-HW))).*Hr1)+(lam.*((p.*HA11)+(q.*HA22)).*(((lam.^2).*HW11.*He2)+((lam.^2).*(((1-HW)./the)))));
HNR11=(lam.*((lam.*(1-HW))+the)).*((q.*HA22)+(lam.*He1.*HA11)-(q.*(((1-HA1).*HA22)-((1-HA2).*HA11))));
HU1=HNR1+HNR11;
HNRR=(2.*(lam.^2).*(((lam.*HW1)./the)+((lam.*(1-HW))./((the).^2)))).*(Hr1+((lam+the+(lam.*the.*He1)).*((p.*HA11)+(q.*HA22)))+(the.*q.*HA22));
HNRR1=(lam.*((lam.*(1-HW))+the)).*(((2.*q.*(1+(lam.*He1))).*((HA22.*HA1)+((1-HA2).*HA11)))+(HA11.*((2.*lam.*He1)+((lam.^2).*Hf1))));
HNRR2=((lam+the+(((lam.^2)./the).*(1-HW))).*HDR2)+(((lam.^4).*HW11.*Hf2).*((p.*HA11)+(q.*HA22)));
HNRR3=(2.*lam.*(-((lam.^2).*HW1)+(((lam.^2).*HW11.*He2)))).*(HA11+(q.*(((1-HA1).*HA22)-((1-HA2).*HA11)))+(q.*(1+(lam.*He1)).*(HA22-HA11)));
HU2=HNRR+HNRR1+HNRR2+HNRR3;
HLq=HQ0.*(((HU2.*Hnrr)-((lam.*HDR2).*HU1))./(2.*(Hnrr.^2)));
HWq=HLq./lam;
%plot(lam1,P0,'b',lam1,EP0,'g',lam1,HP0,'r')
plot(lam1,Lq,'b',lam1,ELq,'g',lam1,HLq,'r')
xlabel('Regular orbit Arrival(\it\lambda_R)')
%ylabel('\it P_0')
ylabel('\itL_q','FontSize',12)
legend('Exponential','Erlang-2','Hyper-exponential','Fontsize',8)



